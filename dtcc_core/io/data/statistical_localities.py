"""Read SCB statistical localities from the national WFS layers."""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from math import isfinite

import requests
from shapely.errors import ShapelyError
from shapely.geometry import box, shape

from ...model import Bounds
from .bbox import as_bounds
from .deso import SCB_DESO_WFS_URL as SCB_WFS_URL
from .deso import SCB_WFS_REQUEST_HEADERS, _scb_request_timeout

LOCALITY_YEARS = (1980, 1990, 1995, 2000, 2005, 2010, 2015, 2018, 2020, 2023, 2025)
LOCALITY_CRS = "EPSG:3006"
LOCALITY_COLUMNS = ("code", "name", "population", "year", "land_area_ha", "geometry")
_PAGE_SIZE = 250
_SOURCE_CRS = {"type": "name", "properties": {"name": "urn:ogc:def:crs:EPSG::3006"}}


def download_statistical_localities_geodataframe(
    bounds: Bounds | Sequence[float], year: int = LOCALITY_YEARS[-1]
):
    """Return whole SCB localities intersecting an EPSG:3006 bounding box.

    Each row carries the edition's locality code, name, population, reference
    year and land area in hectares (missing when SCB does not publish it).
    """
    import geopandas as gpd

    bounds = as_bounds(bounds)
    if bounds.width <= 0 or bounds.height <= 0:
        raise ValueError(
            "Statistical locality bounds require positive width and height"
        )
    if type(year) is not int or year not in LOCALITY_YEARS:
        raise ValueError(
            f"Unsupported SCB locality year {year!r}. Choose {LOCALITY_YEARS}."
        )

    selection = box(*bounds.tuple)
    rows = []
    seen = set()
    for feature in _wfs_features(bounds, year):
        row = _locality_record(feature, year)
        code = row["code"]
        if code in seen:
            raise ValueError(
                f"SCB returned locality {code!r} more than once for {year}"
            )
        seen.add(code)
        if row["geometry"].intersects(selection):
            rows.append(row)
    return gpd.GeoDataFrame(
        rows, columns=LOCALITY_COLUMNS, geometry="geometry", crs=LOCALITY_CRS
    ).astype({"population": "int64", "year": "int64", "land_area_ha": "float64"})


def _wfs_features(bounds: Bounds, year: int) -> Iterator[dict]:
    params = {
        "service": "WFS",
        "version": "2.0.0",
        "request": "GetFeature",
        "typeNames": f"stat:Tatorter_{year}",
        "outputFormat": "application/json",
        "srsName": LOCALITY_CRS,
        "bbox": ",".join(map(str, (*bounds.tuple, LOCALITY_CRS))),
        "sortBy": "objectid",
        "count": _PAGE_SIZE,
    }
    offset = 0
    expected = None
    while True:
        response = requests.get(
            SCB_WFS_URL,
            params={**params, "startIndex": offset},
            headers=SCB_WFS_REQUEST_HEADERS,
            timeout=_scb_request_timeout(),
        )
        response.raise_for_status()
        page, total = _read_page(response.json())
        if expected is not None and total != expected:
            raise ValueError("SCB's locality count changed during paging")
        expected = total
        offset += len(page)
        if offset > total or (not page and offset < total):
            raise ValueError(f"SCB reported {total} localities but returned {offset}")
        yield from page
        if offset == total:
            return


def _read_page(payload: dict) -> tuple[list, int]:
    if not isinstance(payload, dict) or payload.get("type") != "FeatureCollection":
        raise ValueError("SCB locality WFS did not return a FeatureCollection")
    page = payload.get("features")
    total = payload.get("numberMatched")
    if not isinstance(page, list) or type(total) is not int or total < 0:
        raise ValueError("SCB locality WFS returned an invalid feature list or count")
    if payload.get("numberReturned") != len(page):
        raise ValueError("SCB locality WFS page size does not match the reported count")
    if page and payload.get("crs") != _SOURCE_CRS:
        raise ValueError(f"SCB locality WFS response must use {LOCALITY_CRS}")
    return page, total


def _locality_record(feature: dict, year: int) -> dict:
    try:
        props = feature["properties"]
        code = props["kod"]
        name = props["officielltnamn"]
        population = props["befolkning"]
        reference = props["referensperiod_fran"]
        geometry = shape(feature["geometry"])
    except (
        AttributeError,
        IndexError,
        KeyError,
        TypeError,
        ValueError,
        ShapelyError,
    ) as exc:
        raise ValueError("SCB returned an unreadable locality feature") from exc

    if (
        not isinstance(code, str)
        or not code.strip()
        or not isinstance(name, str)
        or not name.strip()
        or type(population) is not int
        or population < 0
        or not isinstance(reference, str)
        or not reference.startswith(f"{year}-")
    ):
        raise ValueError(
            f"SCB returned invalid locality attributes for {code!r} ({year})"
        )
    if geometry.geom_type not in ("Polygon", "MultiPolygon") or not geometry.is_valid:
        raise ValueError(f"SCB returned invalid polygon geometry for locality {code!r}")
    if geometry.is_empty:
        raise ValueError(f"SCB returned empty geometry for locality {code!r}")
    land_area = props.get("landareal_varde")
    if land_area is not None and (
        type(land_area) not in (int, float)
        or not isfinite(land_area)
        or land_area < 0
        or props.get("landareal_enhet") != "hektar"
    ):
        raise ValueError(f"SCB returned invalid land area for locality {code!r}")
    return {
        "code": code,
        "name": name,
        "population": population,
        "year": year,
        "land_area_ha": land_area,
        "geometry": geometry,
    }


__all__ = ["download_statistical_localities_geodataframe"]
