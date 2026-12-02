"""Download Copernicus Urban Atlas land use/land cover from the EEA REST service."""

from __future__ import annotations

import hashlib
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import shapely.geometry
from shapely.errors import ShapelyError
from shapely.geometry import box
from shapely.validation import make_valid

from ...model import Bounds, GeometryType, Landuse, LanduseClasses
from ...model.geometry import MultiSurface, Surface
from .. import HttpTransportError, Timeout, http_client
from ..vector_utils import set_geometry_crs
from .cache import cache_dir
from .logging import info, warning

try:
    import geopandas as gpd

    HAS_GEOPANDAS = True
except ImportError:
    HAS_GEOPANDAS = False


# 2012 is the newest year the EEA serves anonymously; later years need a
# Copernicus account to download.
URBAN_ATLAS_SUPPORTED_YEARS = (2012,)
URBAN_ATLAS_SERVICE_URL = (
    "https://image.discomap.eea.europa.eu/arcgis/rest/services/UrbanAtlas/"
    "UA_UrbanAtlas_{year}/MapServer/2/query"
)
URBAN_ATLAS_DOI = {2012: "https://doi.org/10.2909/debc1869-a4a2-4611-ae95-daeefce23490"}
URBAN_ATLAS_ATTRIBUTION = "Generated using European Union's Copernicus Land Monitoring Service information; {doi}"
URBAN_ATLAS_PAGE_SIZE = 1000
# Stops paging if the service keeps reporting more results (a million features).
URBAN_ATLAS_MAX_PAGES = 1000
URBAN_ATLAS_CACHE_VERSION = 3
# "Other roads" is one polygon per Functional Urban Area (Göteborg: 8,126 ha).
# Unsimplified bbox queries that include it fail with HTTP 500,
# so it is fetched separately with server-side simplification.
URBAN_ATLAS_ROAD_CODE = "12220"
URBAN_ATLAS_ROAD_SIMPLIFY_M = 0.5
URBAN_ATLAS_CONNECT_TIMEOUT_SECONDS = float(
    os.environ.get("DTCC_URBAN_ATLAS_CONNECT_TIMEOUT", "10")
)
URBAN_ATLAS_READ_TIMEOUT_SECONDS = float(
    os.environ.get("DTCC_URBAN_ATLAS_READ_TIMEOUT", "120")
)
_MIN_PIECE_AREA_M2 = 0.01
URBAN_ATLAS_COLUMNS = ["ua_code", "ua_class", "fua_name", "geometry"]

# The 27 Urban Atlas classes mapped onto the coarser LanduseClasses.
# The original code and label are kept as surface-aligned attributes.
URBAN_ATLAS_LANDUSE_MAP = {
    "11100": LanduseClasses.HEAVY_URBAN,  # Continuous urban fabric (>80%)
    "11210": LanduseClasses.URBAN,  # Discontinuous dense (50-80%)
    "11220": LanduseClasses.URBAN,  # Discontinuous medium density (30-50%)
    "11230": LanduseClasses.LIGHT_URBAN,  # Discontinuous low density (10-30%)
    "11240": LanduseClasses.LIGHT_URBAN,  # Discontinuous very low density (<10%)
    "11300": LanduseClasses.LIGHT_URBAN,  # Isolated structures
    "12100": LanduseClasses.INDUSTRIAL,  # Industrial, commercial, public, military
    "12210": LanduseClasses.ROAD,  # Fast transit roads
    "12220": LanduseClasses.ROAD,  # Other roads
    "12230": LanduseClasses.RAIL,  # Railways
    "12300": LanduseClasses.INDUSTRIAL,  # Port areas
    "12400": LanduseClasses.INDUSTRIAL,  # Airports
    "13100": LanduseClasses.INDUSTRIAL,  # Mineral extraction and dump sites
    "13300": LanduseClasses.INDUSTRIAL,  # Construction sites
    "13400": LanduseClasses.GRASS,  # Land without current use
    "14100": LanduseClasses.GRASS,  # Green urban areas
    "14200": LanduseClasses.GRASS,  # Sports and leisure facilities
    "21000": LanduseClasses.FARMLAND,  # Arable land
    "22000": LanduseClasses.FARMLAND,  # Permanent crops
    "23000": LanduseClasses.FARMLAND,  # Pastures
    "24000": LanduseClasses.FARMLAND,  # Complex and mixed cultivation
    "25000": LanduseClasses.FARMLAND,  # Orchards
    "31000": LanduseClasses.FOREST,  # Forests
    "32000": LanduseClasses.GRASS,  # Herbaceous vegetation associations
    "33000": LanduseClasses.GRASS,  # Open spaces with little or no vegetation
    "40000": LanduseClasses.WATER,  # Wetlands
    "50000": LanduseClasses.WATER,  # Water
}


def download_urban_atlas(
    bounds: Bounds, year: int = 2012, use_cache: bool = True
) -> Landuse:
    """Download Urban Atlas land use for ``bounds`` as a :class:`Landuse`.

    Parameters
    ----------
    bounds : Bounds
        Area of interest in EPSG:3006.
    year : int, default 2012
        Urban Atlas reference year. Only 2012 is served anonymously.
    use_cache : bool, default True
        Reuse a cached download for the same bounds and year.

    Returns
    -------
    Landuse
        One surface per Urban Atlas polygon piece, clipped to ``bounds``, with
        surface-aligned ``ua_code``, ``ua_class`` and ``fua_name`` attributes
        and a ``requested_bounds`` attribute.

    Raises
    ------
    DatasetUpstreamError
        If the EEA service cannot be reached or returns an error or an
        invalid response. Its ``failure_class`` tells transient failures
        (connection, timeout, HTTP 5xx) from others.
    """
    bounds = _ensure_bounds(bounds)
    gdf = download_urban_atlas_geodataframe(bounds, year=year, use_cache=use_cache)
    landuse = landuse_from_urban_atlas(gdf, year=year)
    landuse.attributes["requested_bounds"] = list(bounds.tuple)
    return landuse


def download_urban_atlas_geodataframe(
    bounds: Bounds, year: int = 2012, use_cache: bool = True
):
    """Download Urban Atlas polygons clipped to ``bounds`` as a GeoDataFrame.

    The result is in EPSG:3006 with columns ``ua_code``, ``ua_class`` and
    ``fua_name``, one row per polygon piece. Only complete downloads are
    cached, keyed by the exact bounds. Raises :class:`DatasetUpstreamError`
    as :func:`download_urban_atlas` does. Both queries share the HTTP client
    download budget (100 MiB); exceeding it raises a resource_limit error.
    """
    if not HAS_GEOPANDAS:
        raise ImportError("GeoPandas is required to download Urban Atlas data.")
    if year not in URBAN_ATLAS_SUPPORTED_YEARS:
        raise ValueError(
            f"Unsupported Urban Atlas year {year}. "
            f"Supported years: {URBAN_ATLAS_SUPPORTED_YEARS}."
        )
    bounds = _ensure_bounds(bounds)

    cache_path = _cache_path(bounds, year)
    if use_cache and cache_path.exists():
        info(f"Using cached Urban Atlas {year} data from {cache_path}")
        return gpd.read_file(cache_path)

    info(f"Downloading Urban Atlas {year} land use from the EEA service")
    timeout = Timeout(
        connect=URBAN_ATLAS_CONNECT_TIMEOUT_SECONDS,
        read=URBAN_ATLAS_READ_TIMEOUT_SECONDS,
    )
    with http_client(timeout=timeout, retries=0, trust_env=True) as client:
        features = _query_features(
            client, bounds, year, f"code_{year} <> '{URBAN_ATLAS_ROAD_CODE}'"
        )
        features.extend(
            _query_features(
                client,
                bounds,
                year,
                f"code_{year} = '{URBAN_ATLAS_ROAD_CODE}'",
                simplify=URBAN_ATLAS_ROAD_SIMPLIFY_M,
            )
        )
    gdf = _clip_features(features, bounds, year)
    if len(gdf) == 0:
        warning(
            f"No Urban Atlas {year} data in bounds {bounds.tuple}. Urban Atlas only "
            "covers Functional Urban Areas."
        )

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=cache_path.parent) as tmpdir:
        tmp_path = Path(tmpdir) / cache_path.name
        gdf.to_file(tmp_path, layer="urban_atlas", driver="GPKG")
        os.replace(tmp_path, cache_path)
    return gdf


def landuse_from_urban_atlas(gdf, year: int = 2012) -> Landuse:
    """Convert an Urban Atlas GeoDataFrame to a :class:`Landuse`."""
    landuse = Landuse()
    surfaces = MultiSurface()
    codes, classes, fua_names = [], [], []
    for row in gdf.itertuples(index=False):
        code = str(row.ua_code)
        surfaces.surfaces.append(Surface().from_polygon(row.geometry, 0))
        landuse.landuses.append(
            URBAN_ATLAS_LANDUSE_MAP.get(code, LanduseClasses.UNKNOWN)
        )
        codes.append(code)
        classes.append(row.ua_class)
        fua_names.append(row.fua_name)
    landuse.add_geometry(surfaces, GeometryType.MULTISURFACE)
    set_geometry_crs(landuse, "EPSG:3006")
    landuse.attributes = {
        "ua_code": codes,
        "ua_class": classes,
        "fua_name": fua_names,
        **source_metadata(year),
    }
    return landuse


def source_metadata(year: int) -> dict:
    """Return the provenance shared by the model and vector exports."""
    doi = URBAN_ATLAS_DOI.get(year, "")
    return {
        "year": year,
        "source": f"Copernicus Urban Atlas {year}",
        "doi": doi,
        "attribution": URBAN_ATLAS_ATTRIBUTION.format(doi=doi),
    }


def _upstream_error(
    year: int, url: str, failure_class: str, message: str, status_code=None
):
    from ...datasets.dataset import DatasetUpstreamError

    return DatasetUpstreamError(
        dataset="urban_atlas",
        operation="query_features",
        target=url,
        failure_class=failure_class,
        status_code=status_code,
        message=f"Urban Atlas {year} query failed: {message}",
    )


def _query_features(
    client, bounds: Bounds, year: int, where: str, simplify: float | None = None
):
    url = URBAN_ATLAS_SERVICE_URL.format(year=year)
    params = {
        "geometry": ",".join(str(v) for v in bounds.tuple),
        "geometryType": "esriGeometryEnvelope",
        "inSR": 3006,
        "outSR": 3006,
        "spatialRel": "esriSpatialRelIntersects",
        "where": where,
        "outFields": f"code_{year},class_{year},fua_name",
        "orderByFields": "OBJECTID",
        "resultRecordCount": URBAN_ATLAS_PAGE_SIZE,
        "f": "geojson",
    }
    if simplify is not None:
        params["maxAllowableOffset"] = simplify

    features = []
    for _ in range(URBAN_ATLAS_MAX_PAGES):
        # The service may return fewer records than requested (its own
        # maxRecordCount), so the next page starts after the records received.
        params["resultOffset"] = len(features)
        try:
            payload = client.json(url, params=params)
        except HttpTransportError as exc:
            kind = {"certificate": "tls", "decoding": "invalid_json"}.get(
                exc.kind, exc.kind
            )
            if kind == "http_status":
                if 400 <= exc.status < 500:
                    kind = "http_4xx"
                elif 500 <= exc.status < 600:
                    kind = "http_5xx"
            raise _upstream_error(year, url, kind, str(exc), exc.status) from exc
        page = _checked_page(payload, year, url)
        features.extend(page)
        properties = payload.get("properties", {})
        if not isinstance(properties, dict):
            raise _upstream_error(
                year, url, "invalid_payload", "invalid collection properties"
            )
        exceeded = payload.get(
            "exceededTransferLimit", properties.get("exceededTransferLimit", False)
        )
        if not isinstance(exceeded, bool):
            raise _upstream_error(
                year, url, "invalid_payload", "invalid exceededTransferLimit flag"
            )
        if not exceeded:
            return features
        if not page:
            raise _upstream_error(
                year,
                url,
                "invalid_payload",
                "the service reported more results but returned an empty page",
            )
    raise _upstream_error(
        year,
        url,
        "invalid_payload",
        f"the service still reported more results after {URBAN_ATLAS_MAX_PAGES} pages",
    )


def _checked_page(payload, year: int, url: str) -> list:
    """Return the features of one response page, or raise for an error or invalid page."""
    if not isinstance(payload, dict):
        raise _upstream_error(
            year, url, "invalid_payload", "the response is not a JSON object"
        )
    if "error" in payload:
        error = payload["error"]
        code = error.get("code") if isinstance(error, dict) else None
        failure_class = (
            "http_5xx" if isinstance(code, int) and code >= 500 else "invalid_payload"
        )
        raise _upstream_error(
            year,
            url,
            failure_class,
            f"service error: {error}",
            status_code=code if isinstance(code, int) else None,
        )
    page = payload.get("features")
    if not isinstance(page, list):
        raise _upstream_error(
            year, url, "invalid_payload", "the response has no 'features' list"
        )
    for index, feature in enumerate(page):
        props = feature.get("properties") if isinstance(feature, dict) else None
        if not isinstance(props, dict) or not props.get(f"code_{year}"):
            raise _upstream_error(
                year, url, "invalid_payload", f"feature {index} has no code_{year}"
            )
        if not feature.get("geometry"):
            raise _upstream_error(
                year, url, "invalid_payload", f"feature {index} has no geometry"
            )
    return page


def _clip_features(features, bounds: Bounds, year: int):
    area = box(*bounds.tuple)
    rows = []
    for index, feature in enumerate(features):
        props = feature["properties"]
        try:
            clipped = _clip_polygon(feature["geometry"], area)
        except (
            TypeError,
            ValueError,
            KeyError,
            IndexError,
            OverflowError,
            ShapelyError,
        ) as exc:
            raise _upstream_error(
                year,
                URBAN_ATLAS_SERVICE_URL.format(year=year),
                "invalid_payload",
                f"feature {index} has invalid geometry: {exc}",
            ) from exc
        for piece in getattr(clipped, "geoms", [clipped]):
            if piece.geom_type != "Polygon" or piece.area < _MIN_PIECE_AREA_M2:
                continue
            rows.append(
                {
                    "ua_code": str(props.get(f"code_{year}")),
                    "ua_class": props.get(f"class_{year}"),
                    "fua_name": props.get("fua_name"),
                    "geometry": piece,
                }
            )
    return gpd.GeoDataFrame(rows, columns=URBAN_ATLAS_COLUMNS, crs="EPSG:3006")


def _clip_polygon(geometry, area):
    """Validate polygon rings before topology repair and intersection."""
    if not isinstance(geometry, dict) or geometry.get("type") not in (
        "Polygon",
        "MultiPolygon",
    ):
        raise ValueError("expected a Polygon or MultiPolygon")
    coordinates = geometry["coordinates"]
    polygons = [coordinates] if geometry["type"] == "Polygon" else coordinates
    if not polygons:
        raise ValueError("empty polygon geometry")
    for rings in polygons:
        if not rings:
            raise ValueError("polygon has no exterior ring")
        for ring in rings:
            points = np.asarray(ring)
            if (
                points.ndim != 2
                or len(points) < 4
                or points.shape[1] not in (2, 3)
                or points.dtype.kind not in "iuf"
                or not np.isfinite(points).all()
                or not np.array_equal(points[0], points[-1])
            ):
                raise ValueError("expected a finite, closed polygon ring")
    # Repair can add lines or points (from spikes or collapsed edges); keep only
    # the polygonal parts, since older GEOS cannot intersect mixed collections.
    repaired = shapely.get_parts(
        shapely.get_parts(make_valid(shapely.geometry.shape(geometry)))
    )
    polygons = [part for part in repaired if part.geom_type == "Polygon"]
    return shapely.geometry.MultiPolygon(polygons).intersection(area)


def empty_urban_atlas_geodataframe():
    """Return an empty Urban Atlas GeoDataFrame with the usual columns, in EPSG:3006."""
    return gpd.GeoDataFrame(
        columns=URBAN_ATLAS_COLUMNS, geometry="geometry", crs="EPSG:3006"
    )


def _ensure_bounds(bounds) -> Bounds:
    """Return ``bounds`` as Bounds; sequences are [minx, miny, maxx, maxy] or 3D."""
    if isinstance(bounds, Bounds):
        return bounds
    values = list(bounds)
    if len(values) == 4:
        return Bounds(*values)
    if len(values) == 6:
        minx, miny, _, maxx, maxy, _ = values
        return Bounds(minx, miny, maxx, maxy)
    raise ValueError(
        "bounds must be [minx, miny, maxx, maxy] or [minx, miny, minz, maxx, maxy, maxz], "
        f"got {len(values)} values"
    )


def _cache_path(bounds: Bounds, year: int) -> Path:
    exact = ",".join(repr(float(value)) for value in bounds.tuple)
    digest = hashlib.sha256(exact.encode("ascii")).hexdigest()[:16]
    return (
        Path(cache_dir)
        / "downloaded_urban_atlas"
        / f"urban_atlas_v{URBAN_ATLAS_CACHE_VERSION}_{year}_{digest}.gpkg"
    )


__all__ = [
    "URBAN_ATLAS_LANDUSE_MAP",
    "URBAN_ATLAS_SUPPORTED_YEARS",
    "download_urban_atlas",
    "download_urban_atlas_geodataframe",
    "empty_urban_atlas_geodataframe",
    "landuse_from_urban_atlas",
]
