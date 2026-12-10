import tempfile
from pathlib import Path
from typing import Literal

from pydantic import Field

import dtcc_core
from dtcc_core.io.data.population_grid import (
    COVERAGE_DESO_YEAR,
    POPULATION_GRID_DEFAULT_YEAR,
    POPULATION_GRID_YEARS,
)
from dtcc_core.model import PopulationGrid

from .dataset import DatasetBaseArgs, DatasetDescriptor
from .providers import provider_entry

Year = Literal[2015, 2016, 2017, 2018, 2019, 2020, 2021, 2022, 2023, 2024, 2025]
Variable = Literal[
    "total",
    "men",
    "women",
    "age_0_4",
    "age_5_9",
    "age_10_14",
    "age_15_19",
    "age_20_24",
    "age_25_29",
    "age_30_34",
    "age_35_39",
    "age_40_44",
    "age_45_49",
    "age_50_54",
    "age_55_59",
    "age_60_64",
    "age_65_69",
    "age_70_74",
    "age_75_79",
    "age_80_84",
    "age_85_89",
    "age_90_94",
    "age_95_99",
    "age_100_plus",
]


class PopulationGridArgs(DatasetBaseArgs):
    """Arguments for the SCB 1 km population grid dataset."""

    year: Year = Field(
        POPULATION_GRID_DEFAULT_YEAR,
        description="Reference year; population registered on 31 December.",
    )
    variable: Variable = Field(
        "total",
        description=(
            "Population variable for the raster result: total, men, women or a five-year age band. "
            "GeoPackage and GeoJSON exports include all population variables."
        ),
    )
    format: Literal["tif", "gpkg", "geojson"] | None = Field(
        None,
        description=(
            "Output format (tif for the selected variable as GeoTIFF bytes, "
            "with nodata -1 outside Sweden; "
            "gpkg/geojson for all variables as 1 km cell polygons)"
        ),
    )


class PopulationGridDataset(DatasetDescriptor):
    """Population grid dataset, registered as ``population_grid``.

    SCB registered population per 1 km cell for the requested bounds, returned
    as a PopulationGrid raster in EPSG:3006 for one variable (total, sex or age band).

    Call it with keyword arguments defined by ``PopulationGridArgs``.
    """

    name = "population_grid"
    title = "Population Grid (1 km)"
    description = (
        "SCB registered population per 1 km cell for the requested bounds, "
        "returned as a PopulationGrid raster in EPSG:3006 for total population, sex or a "
        "five-year age band."
    )
    ArgsModel = PopulationGridArgs
    data_category = "raw"
    result_kind = "raster"
    python_return_type = "dtcc_core.model.PopulationGrid"
    export_capabilities = [
        {
            "product": None,
            "canonical": True,
            "web_formats": ["png", "tif"],
            "constraints": {},
            "options": {
                "colormap": {"formats": ["png"], "default": "viridis"},
                "value_range": {"formats": ["png"], "default": "valid min/max"},
                "unit": {"formats": ["png", "tif"], "default": "persons per cell"},
            },
            "exclusions": [],
        }
    ]
    default_crs = "EPSG:3006"
    provider = [
        provider_entry("scb", role="source_provider"),
        provider_entry("dtcc-platform", role="processor"),
    ]
    source = [
        {
            "name": "SCB WFS stat:befolkning_1km_{year}",
            "role": "source_provider",
            "service": "geodata.scb.se/geoserver/stat/wfs",
            "supported_years": list(POPULATION_GRID_YEARS),
            "source_terms_status": "requires_review",
        },
        {
            "name": f"SCB DeSO {COVERAGE_DESO_YEAR} boundaries",
            "role": "source_provider",
            "service": "geodata.scb.se/geoserver/stat/wfs",
            "source_terms_status": "requires_review",
        },
    ]
    license = (
        "CC0 1.0 Universal (SCB open geodata). No attribution is required; "
        'citing "Source: Statistics Sweden (SCB)" is recommended.'
    )
    collection_period = "Registered population on 31 December, 2015-2025"
    data_types = ["raster", "population_grid", "vector", "polygons"]
    geographic_coverage = "Sweden, constrained by requested bounds"
    update_frequency = "Yearly"
    processing_steps = [
        "Extend the requested bounds outward to whole 1 km SCB grid cells",
        "Query the SCB WFS for those cells in pages, rejecting incomplete or malformed responses",
        "Keep the cells whose corners align with the whole-cell bounds",
        "Rename SCB fields to total, men, women and age_<from>_<to> variables",
        "Place the selected variable on the 1 km SCB grid, extended outward to whole cells",
        "Fill omitted cells with 0 inside DeSO coverage and nodata outside it",
        "Return a PopulationGrid raster or serialize GeoTIFF, GeoPackage or GeoJSON bytes",
    ]
    presentation_headline = "Population per Square Kilometre"
    presentation_summary = (
        "Official registered population per 1 km cell from Statistics Sweden, "
        "with sex and five-year age bands, every year from 2015."
    )
    presentation_narrative = [
        {
            "heading": "What you are seeing",
            "body": (
                "Each 1 km cell holds the number of people registered as living "
                "there on 31 December of the chosen year, for the chosen variable."
            ),
        },
        {
            "heading": "How to interpret it",
            "body": (
                "Counts come from the Swedish population register. "
                "SCB protects individual data by adjusting published counts, "
                "so sums of age bands or sex categories can differ from the published total."
            ),
        },
        {
            "heading": "Limitations",
            "body": (
                "In cities a 1 km cell spans several DeSO areas; use the deso "
                "dataset for finer areas. Cells are whole, so the raster can "
                "extend slightly beyond the requested bounds."
            ),
        },
    ]
    key_points = [
        "Persons per 1 km cell from the Swedish population register",
        "Total, men, women, five-year age bands and ages 100+",
        "Yearly 2015-2025; 2025 by default",
        "CC0 licence",
    ]
    presentation_legend = {
        "title": "Population grid",
        "entries": [
            {
                "label": "Raster value",
                "meaning": "Persons in the 1 km cell for the selected variable",
            },
            {
                "label": "0",
                "meaning": "Zero for the selected variable or an omitted cell in Sweden",
            },
            {"label": "nodata", "meaning": "Outside Sweden"},
        ],
    }
    view_hints = {
        "preferred_geometry": "raster",
        "alternate_geometry": "polygons",
        "default_crs": "EPSG:3006",
        "value_units": "persons per cell",
    }
    presentation_warnings = [
        "Privacy adjustments mean sex and age bands may not sum exactly to the total.",
    ]
    presentation_limitations = [
        "1 km cells are coarser than DeSO areas in cities.",
        "Counts are for whole 1 km cells, which extend beyond the requested bounds.",
    ]

    def build(self, args: PopulationGridArgs):
        bounds = self.parse_bounds(args.bounds)
        if args.format in ("gpkg", "geojson"):
            gdf = (
                dtcc_core.io.data.population_grid.download_population_grid_geodataframe(
                    bounds=bounds, year=args.year
                )
            )
            return self._export_gdf_to_bytes(gdf, args.format)

        raster: PopulationGrid = dtcc_core.io.data.download_population_grid(
            bounds=bounds, year=args.year, variable=args.variable
        )
        if args.format == "tif":
            # GeoTIFF needs a numeric nodata; counts are never negative.
            return self.export_to_bytes(raster.to_raster(nodata=-1.0), "tif")
        return raster

    @staticmethod
    def _export_gdf_to_bytes(gdf, format: str) -> bytes:
        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / f"population_grid.{format}"
            if format == "geojson":
                gdf.to_file(path, driver="GeoJSON", index=False, RFC7946="YES")
            else:
                gdf.to_file(path, layer="population_grid", driver="GPKG", index=False)
            return path.read_bytes()


__all__ = ["PopulationGridArgs", "PopulationGridDataset"]
