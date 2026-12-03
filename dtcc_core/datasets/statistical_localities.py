"""SCB statistical localities within a Swedish area of interest."""

from math import isnan
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Literal

import requests
from pydantic import Field

from dtcc_core.io.data.bbox import as_bounds
from dtcc_core.io.data.statistical_localities import (
    LOCALITY_COLUMNS,
    LOCALITY_CRS,
    LOCALITY_YEARS,
    SCB_WFS_URL,
    download_statistical_localities_geodataframe,
)
from dtcc_core.model import GeometryType, MultiSurface, Object, Surface

from .dataset import DatasetBaseArgs, DatasetDescriptor, DatasetUpstreamError
from .providers import provider_entry

SOURCE = (
    "https://www.scb.se/vara-tjanster/oppna-data/oppna-geodata/statistiska-tatorter/"
)
TERMS = "https://www.scb.se/om-scb/om-scb.se-och-anvandningsvillkor"
Year = Literal[1980, 1990, 1995, 2000, 2005, 2010, 2015, 2018, 2020, 2023, 2025]
PACKAGE_WEB_EXCLUSION = "Use the dataset's GeoJSON export for locality polygons"


class StatisticalLocalitiesArgs(DatasetBaseArgs):
    """Bounds and reference edition for SCB statistical localities."""

    year: Year = Field(LOCALITY_YEARS[-1], description="SCB reference edition year")
    format: Literal["pb", "geojson", "gpkg"] | None = Field(
        None, description="Protobuf, WGS84 GeoJSON or EPSG:3006 GeoPackage bytes"
    )


class StatisticalLocalitiesDataset(DatasetDescriptor):
    """Official statistical localities from Statistics Sweden (SCB)."""

    name = "statistical_localities"
    title = "Swedish Statistical Localities"
    description = (
        "SCB boundaries, population and land area for whole statistical localities "
        "intersecting the requested bounds in EPSG:3006."
    )
    ArgsModel = StatisticalLocalitiesArgs
    data_category = "raw"
    result_kind = "statistical_localities"
    python_return_type = "dtcc_core.model.Object"
    default_crs = LOCALITY_CRS
    provider = [
        provider_entry("scb", role="source_provider"),
        provider_entry("dtcc-platform", role="processor"),
    ]
    source = [
        {
            "name": "SCB WFS statistical localities",
            "role": "source_provider",
            "url": SOURCE,
            "service": SCB_WFS_URL,
            "layer_pattern": "stat:Tatorter_{year}",
            "supported_years": list(LOCALITY_YEARS),
            "license_url": TERMS,
        }
    ]
    license = "CC0 1.0 Universal (SCB open geodata)"
    geographic_coverage = "Sweden"
    collection_period = "Published SCB statistical locality editions from 1980 to 2025"
    update_frequency = "Selected editions published by SCB"
    data_types = ["vector", "polygons", "population"]
    processing_steps = [
        "Query the national SCB WFS layer for the selected edition and bounds",
        "Select intersecting localities with their full polygon geometry and counts",
        "Map SCB attributes to locality code, name, population, year and land area in hectares",
    ]
    presentation_limitations = [
        "Population and land area describe the entire locality, including any parts outside the request.",
        "Locality boundaries and codes can change across editions.",
    ]
    export_capabilities = [
        {
            "product": None,
            "canonical": True,
            "web_formats": [],
            "constraints": {},
            "options": {},
            "exclusions": [
                {"formats": ["geojson", "png", "tif"], "reason": PACKAGE_WEB_EXCLUSION}
            ],
        }
    ]

    def build(self, args: StatisticalLocalitiesArgs):
        bounds = as_bounds(args.bounds)
        try:
            gdf = download_statistical_localities_geodataframe(bounds, args.year)
        except ValueError as exc:
            raise DatasetUpstreamError(
                dataset=self.name,
                operation="read SCB WFS localities",
                target=f"stat:Tatorter_{args.year}",
                failure_class="invalid_payload",
                message=f"Invalid SCB statistical locality response for {args.year}: {exc}",
            ) from exc
        except requests.RequestException as exc:
            raise self.build_upstream_error(
                self.name, "download SCB WFS localities", SCB_WFS_URL, exc
            ) from exc
        if args.format in ("geojson", "gpkg"):
            return _vector_bytes(gdf, args.format)
        result = _localities_model(gdf, args.year)
        if args.format == "pb":
            return result.to_proto().SerializeToString()
        return result

    def plot(
        self, localities: Object, *, label_count: int | None = 5, ax=None, show=True
    ):
        """Color whole localities and list the largest by population.

        Set ``label_count=None`` to list every locality with its resident count.
        """
        from matplotlib.legend import Legend

        from dtcc_core.plotting.style import (
            DTCC_COLORS,
            apply_dtcc_style,
            get_theme,
            require_matplotlib,
            show_plot,
        )

        gdf = _model_geodataframe(localities)
        if ax is None:
            figure, ax = require_matplotlib().subplots(figsize=(12, 8))
            if not gdf.empty and label_count != 0:
                figure.subplots_adjust(left=0.05, right=0.68)
        colors = get_theme()
        if gdf.empty:
            ax.text(
                0.5,
                0.5,
                "No statistical localities in this area",
                transform=ax.transAxes,
                ha="center",
                color=colors["text"],
            )
        else:
            _draw_locality_colors(ax, gdf, label_count, colors)

        context = localities.dataset_context
        if context is not None and context.request.bounds is not None:
            xmin, ymin, xmax, ymax = as_bounds(context.request.bounds).tuple
            [selection] = ax.plot(
                [xmin, xmax, xmax, xmin, xmin],
                [ymin, ymin, ymax, ymax, ymin],
                color=DTCC_COLORS["yellow"],
                linestyle="--",
                linewidth=1.5,
            )
            ax.add_artist(
                Legend(
                    ax,
                    [selection],
                    ["Area used to select localities"],
                    loc="upper center",
                    bbox_to_anchor=(0.5, 0),
                    frameon=False,
                    labelcolor=colors["text"],
                )
            )
        apply_dtcc_style(ax, equal_aspect=True, axis="off")
        ax.set_title(
            f"SCB statistical localities · {localities.attributes['year']}",
            color=colors["text"],
        )
        show_plot(show)
        return ax


def _draw_locality_colors(ax, gdf, label_count, colors):
    from matplotlib import colormaps
    from matplotlib.patches import Patch

    palette = colormaps["tab20"].colors
    palette = (*palette[::2], *palette[1::2])
    ordered = gdf.sort_values(["population", "code"], ascending=[False, True])
    facecolors = [palette[i % len(palette)] for i in range(len(ordered))]
    ordered.plot(ax=ax, facecolor=facecolors, edgecolor=colors["axes"], linewidth=0.65)

    displayed = ordered if label_count is None else ordered.head(max(label_count, 0))
    handles = []
    for i, row in enumerate(displayed.itertuples(index=False)):
        rank = i + 1
        point = row.geometry.representative_point()
        ax.annotate(
            str(rank),
            (point.x, point.y),
            ha="center",
            va="center",
            fontsize=8,
            color=colors["text"],
            bbox={
                "boxstyle": "circle,pad=0.22",
                "facecolor": colors["axes"],
                "edgecolor": "none",
            },
        )
        handles.append(
            Patch(
                facecolor=facecolors[i],
                label=f"{rank}. {row.name.strip()} · {row.population:,}",
            )
        )
    if handles:
        legend = ax.legend(
            handles=handles,
            title="Locality · residents",
            loc="center left",
            bbox_to_anchor=(1, 0.5),
            frameon=False,
            labelcolor=colors["text"],
        )
        legend.get_title().set_color(colors["text"])


def _localities_model(gdf, year: int) -> Object:
    result = Object(id="statistical_localities", attributes={"year": year})
    result.transform.srs = LOCALITY_CRS
    for row in gdf.itertuples(index=False):
        area = row.land_area_ha
        if area is not None and isnan(area):
            area = None
        locality = Object(
            id=row.code,
            attributes={
                "code": row.code,
                "name": row.name,
                "population": row.population,
                "year": row.year,
                "land_area_ha": area,
            },
        )
        locality.transform.srs = LOCALITY_CRS
        polygons = (
            row.geometry.geoms
            if row.geometry.geom_type == "MultiPolygon"
            else [row.geometry]
        )
        surface = MultiSurface(
            surfaces=[Surface().from_polygon(part) for part in polygons]
        )
        locality.add_geometry(surface, GeometryType.LOD0)
        result.add_child(locality)
    return result


def _model_geodataframe(localities: Object):
    import geopandas as gpd
    from shapely.geometry import MultiPolygon

    rows = []
    for locality in localities.get_children(Object):
        parts = locality.get_geometry(GeometryType.LOD0).surfaces
        geometry = MultiPolygon([part.to_polygon(simplify=0.0) for part in parts])
        rows.append({**locality.attributes, "geometry": geometry})
    return gpd.GeoDataFrame(
        rows, columns=LOCALITY_COLUMNS, geometry="geometry", crs=LOCALITY_CRS
    )


def _vector_bytes(gdf, output_format: str) -> bytes:
    with TemporaryDirectory() as tmpdir:
        path = Path(tmpdir) / f"statistical_localities.{output_format}"
        if output_format == "geojson":
            gdf.to_file(path, driver="GeoJSON", index=False, RFC7946="YES")
        else:
            gdf.to_file(
                path,
                driver="GPKG",
                layer="statistical_localities",
                index=False,
                engine="pyogrio",
                geometry_type="MultiPolygon",
                promote_to_multi=True,
            )
        return path.read_bytes()


__all__ = ["StatisticalLocalitiesArgs", "StatisticalLocalitiesDataset"]
