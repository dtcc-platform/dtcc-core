from typing import Literal

from pydantic import Field

import dtcc_core
from dtcc_core.common.progress import ProgressTracker
from dtcc_core.model import City, GeometryType

from ._city_mesh_common import prepare_city_from_bounds
from .centering import (
    CENTER_ON_ORIGIN_DESCRIPTION,
    CENTER_ON_ORIGIN_PROCESSING_STEP,
    center_result_if_requested,
    warn_if_far_from_origin,
)
from .dataset import DatasetBaseArgs, DatasetDescriptor
from .providers import provider_entry


class CityFlatMeshArgs(DatasetBaseArgs):
    """Arguments for the city flat mesh dataset."""

    max_mesh_size: float | None = Field(
        10.0, description="Maximum triangle size in meters"
    )
    min_mesh_angle: float = Field(25.0, description="Minimum triangle angle in degrees")
    raster_cell_size: float = Field(
        2.0, description="Cell size for terrain raster in meters"
    )
    raster_radius: float = Field(
        3.0, description="Radius for terrain raster interpolation"
    )
    remove_outliers: bool = Field(
        True, description="Whether to remove global outliers from point cloud"
    )
    outlier_threshold: float = Field(
        3.0, description="Threshold for outlier removal (standard deviations)"
    )
    min_building_detail: float = Field(
        0.5, description="Minimum building feature size to resolve in meters"
    )
    min_building_area: float = Field(
        15.0, description="Smallest building footprint area to include (m²)"
    )
    show_footprints: bool = Field(
        False,
        description="Whether to show a live matplotlib view of raw vs conditioned footprints before meshing",
    )
    footprint_cleaning_plot_block: bool = Field(
        True,
        description="Whether the optional footprint cleaning plot should block until the window is closed",
    )
    mesher: Literal["auto", "dtcc_mesher", "triangle"] | None = Field(
        None,
        description="2D meshing backend to use for the flat-mesh triangulation",
    )
    report_mesh_quality: bool = Field(
        True,
        description="Whether to log a mesh-quality summary after meshing",
    )
    stage_audit_enabled: bool = Field(
        False,
        description="Whether to attach per-stage audit data to the returned mesh",
    )
    pipeline_mode: Literal["strict"] = Field(
        "strict",
        description="Meshing pipeline mode",
    )
    center_on_origin: bool = Field(False, description=CENTER_ON_ORIGIN_DESCRIPTION)
    format: Literal["obj", "stl", "vtu"] | None = Field(
        None, description="Output file format"
    )


class CityFlatMeshDataset(DatasetDescriptor):
    """City Flat Mesh dataset, registered as ``city_flat_mesh``.

    Flat 2D triangular mesh at z=0 with conditioned building footprints marked
    as subdomains for analysis or preprocessing.

    Call it with keyword arguments defined by ``CityFlatMeshArgs``.
    """

    name = "city_flat_mesh"
    title = "City Flat Mesh"
    description = (
        "Flat 2D triangular mesh at z=0 with conditioned building footprints "
        "marked as subdomains for analysis or preprocessing."
    )
    ArgsModel = CityFlatMeshArgs
    data_category = "derived"
    result_kind = "mesh"
    python_return_type = "dtcc_core.model.Mesh"
    glb_ground_markers = True
    export_capabilities = [
        {
            "product": None,
            "canonical": True,
            "web_formats": ["geojson", "glb"],
            "constraints": {
                "geojson": {
                    "arguments": {},
                    "preconditions": ["flat_in_exported_frame"],
                }
            },
            "options": {},
            "exclusions": [],
        },
    ]
    provider = [
        provider_entry("lantmateriet", role="source_provider"),
        provider_entry("dtcc-platform", role="processor"),
    ]
    source = [
        {
            "name": "DTCC/Lantmäteriet point cloud backend/cache",
            "role": "upstream_dataset",
            "source_terms_status": "requires_review",
        },
        {
            "name": "DTCC/Lantmäteriet footprint backend/cache",
            "role": "upstream_dataset",
            "source_terms_status": "requires_review",
        },
    ]
    license = (
        "Requires review: derived from upstream point cloud and footprint data; "
        "verify source terms before redistribution."
    )
    collection_period = (
        "Requires review: inherits point cloud acquisition date and footprint "
        "provider/cache vintage, which are not currently surfaced in the result."
    )
    default_crs = "EPSG:3006"
    lod = "Flat 2D mesh with LOD0 building-footprint subdomains"
    data_types = ["flat_mesh", "building_subdomains", "terrain_derived", "mesh"]
    geographic_coverage = "Sweden, constrained by requested bounds and source coverage"
    update_frequency = "derived on demand from upstream source data"
    processing_steps = [
        "Download point cloud and DTCC footprint data for the requested bounds in EPSG:3006",
        "Optionally remove global point-cloud outliers using outlier_threshold",
        "Build a terrain raster with raster_cell_size and raster_radius for height context",
        "Extract roof points and compute building heights before city assembly",
        "Clean LOD0 footprints with clean_footprints at min_building_detail (footprints closer than that are merged) and drop those smaller than min_building_area",
        "Generate a flat z=0 triangular mesh with building subdomains using max_mesh_size, min_mesh_angle, mesher, and mesh-quality reporting settings",
        "Return the native Mesh object or serialize the requested mesh format",
        CENTER_ON_ORIGIN_PROCESSING_STEP,
    ]
    derived_from = [
        {
            "name": "point_cloud",
            "relationship": "terrain and height context during city preparation",
            "source_terms_status": "requires_review",
        },
        {
            "name": "building_footprints",
            "relationship": "LOD0 building subdomain outlines",
            "source_terms_status": "requires_review",
        },
    ]
    presentation_headline = "Flat City Mesh With Building Subdomains"
    presentation_summary = (
        "Flat 2D city mesh for the requested bounds, with building footprints "
        "represented as subdomains."
    )
    presentation_narrative = [
        {
            "heading": "What you are seeing",
            "body": (
                "The result is a planar triangular mesh. Building footprints are "
                "represented as subdomains, while terrain elevation is not present "
                "in the final geometry."
            ),
        },
        {
            "heading": "How it is made",
            "body": (
                "The dataset prepares source terrain and building information, "
                "conditions LOD0 footprints, and triangulates a flat coverage mesh "
                "with the requested size, angle, backend, and diagnostic settings."
            ),
        },
        {
            "heading": "Limitations",
            "body": (
                "The mesh is useful for 2D analysis or as a preprocessing layer. "
                "It does not contain real terrain height, building volumes, or "
                "simulation boundary conditions."
            ),
        },
    ]
    key_points = [
        "LOD0 footprints become building subdomains in a flat z=0 mesh",
        "max_mesh_size=None allows the backend to choose size behavior",
        "min_building_area and min_building_detail condition small or complex footprints",
        "report_mesh_quality controls logging; stage_audit_enabled requests diagnostic data from the builder",
    ]
    presentation_legend = {
        "title": "Flat mesh layers",
        "entries": [
            {"label": "Ground triangle", "meaning": "2D mesh element at z=0"},
            {
                "label": "Building subdomain",
                "meaning": "conditioned LOD0 footprint area",
            },
            {
                "label": "Subdomain boundary",
                "meaning": "building or coverage edge used by the mesher",
            },
        ],
    }
    view_hints = {
        "preferred_geometry": "flat_mesh",
        "default_crs": "EPSG:3006",
        "mesh_role": "2d_analysis_or_preprocessing",
        "z_behavior": "flat_z0",
    }
    presentation_warnings = [
        "Source and license terms inherit upstream point-cloud and footprint review status.",
        "Flat meshes remove terrain elevation and are not a replacement for surface or volume meshes.",
        "Subdomain quality depends on source footprints and selected conditioning parameters.",
    ]
    presentation_limitations = [
        "Point-cloud acquisition date, density, and footprint cache vintage are not currently surfaced in the result.",
        "The final mesh does not include building heights, walls, roofs, or terrain topography.",
        "Mesh-quality reports are builder diagnostics and do not replace downstream model validation.",
    ]

    def _build_mesh_from_city(self, city: City, args: CityFlatMeshArgs):
        stage_audit = {} if args.stage_audit_enabled else None
        flat_mesh = dtcc_core.builder.build_city_flat_mesh(
            city,
            lod=GeometryType.LOD0,
            max_mesh_size=args.max_mesh_size,
            min_mesh_angle=args.min_mesh_angle,
            min_building_detail=args.min_building_detail,
            min_building_area=args.min_building_area,
            show_footprints=args.show_footprints,
            footprint_cleaning_plot_block=args.footprint_cleaning_plot_block,
            mesher=args.mesher,
            report_mesh_quality=args.report_mesh_quality,
            pipeline_mode=args.pipeline_mode,
            stage_audit=stage_audit,
        )
        return flat_mesh

    def build_from_city(self, city: City, **kwargs):
        args = self.validate(kwargs)
        flat_mesh = self._build_mesh_from_city(city, args)
        flat_mesh = center_result_if_requested(flat_mesh, args)
        warn_if_far_from_origin(flat_mesh, args.format)
        if args.format is not None:
            return self.export_to_bytes(flat_mesh, args.format)
        return flat_mesh

    def build(self, args: CityFlatMeshArgs):
        progress_phases = {
            "download_pointcloud": 0.15,
            "download_footprints": 0.10,
            "remove_outliers": 0.05,
            "build_terrain": 0.10,
            "extract_roof_points": 0.05,
            "compute_building_heights": 0.05,
            "build_city": 0.03,
            "build_mesh": 0.42,
            "export": 0.05,
        }
        with ProgressTracker(total=1.0, phases=progress_phases) as progress:
            bounds = self.parse_bounds(args.bounds)
            city = prepare_city_from_bounds(
                bounds,
                raster_cell_size=args.raster_cell_size,
                raster_radius=args.raster_radius,
                remove_outliers=args.remove_outliers,
                outlier_threshold=args.outlier_threshold,
                progress=progress,
            )

            with progress.phase("build_mesh", "Building city flat mesh..."):
                flat_mesh = self._build_mesh_from_city(city, args)

            with progress.phase(
                "export",
                (
                    f"Exporting to {args.format}..."
                    if args.format
                    else "Preparing flat mesh..."
                ),
            ):
                flat_mesh = center_result_if_requested(flat_mesh, args)
                warn_if_far_from_origin(flat_mesh, args.format)
                if args.format is not None:
                    return self.export_to_bytes(flat_mesh, args.format)
                return flat_mesh
