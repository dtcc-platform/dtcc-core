from typing import TYPE_CHECKING, TypeVar

from dtcc_core.logging import info, warning

from ....model.geometry import Mesh, PointCloud, VolumeMesh
from ....model.object import GeometryType

if TYPE_CHECKING:
    from shapely.geometry import Polygon

    from ....model.object import City
    from ....model.object.tree import Tree

    T_City = TypeVar("T_City", bound=City)
    T_Tree = TypeVar("T_Tree", bound=Tree)


class CityBuilderMixin:
    """Methods for building city geometry, mixed into ``City``.

    Covers terrain, LOD1 and LOD2 buildings, flat, surface and volume meshes,
    and trees from the point cloud.
    """

    def build_terrain(
        self: "T_City",
        pc: PointCloud = None,
        cell_size: float = 2.0,
        build_mesh=True,
        max_triangle_size=5.0,
        smoothing=3,
        mesher: str | None = None,
    ) -> "T_City":
        """
        Build terrain for a city using a point cloud.

        Parameters
        ----------
        self : City
            The city object to build terrain for.
        pc : PointCloud
            The point cloud to use for building the terrain.
        cell_size : float
            The size of the cells in the raster (default is 2).

        Returns
        -------
        City
            The city object with the terrain added.
        """
        from dtcc_core.builder import build_terrain_raster, build_terrain_surface_mesh

        from ....model.object import Terrain

        if pc is not None and not isinstance(pc, PointCloud):
            raise ValueError("pc must be a PointCloud object")

        if pc is None:
            pc = self.pointcloud
            if pc is None:
                raise ValueError(
                    "No point cloud provided and city has no point cloud geometry\n"
                )

        if len(pc.points) == 0:
            raise ValueError("Point cloud has no points")

        raster = build_terrain_raster(pc, cell_size=cell_size, ground_only=True)

        terrain = Terrain()
        terrain.add_raster(raster)
        if build_mesh:
            mesh = build_terrain_surface_mesh(
                raster,
                max_mesh_size=max_triangle_size,
                smoothing=smoothing,
                mesher=mesher,
            )
            terrain.add_mesh(mesh)

        self.add_terrain(terrain)
        return self

    def build_lod1_buildings(
        self: "T_City",
        default_ground_height: float | None = None,
        min_building_height: float = 2.5,
        always_use_default=False,
        rebuild=True,
        calculate_heights=True,
        building_height_attribute: str = "measured_height",
    ) -> "T_City":
        """
        Build LOD1 buildings for a city.

        Heights and coordinates must be in metres. Modelling values are stored
        as estimated_height; measured_height is preserved. With attribute input,
        missing or smaller heights use min_building_height for geometry.
        Where the terrain has no value and no default_ground_height is given, a
        building keeps its footprint but gets no estimated_height or LOD1, and a
        warning lists it.

        Parameters
        ----------
        self : City
            The city object to build LOD1 buildings for.
        default_ground_height : float, optional
            The ground height to use where the terrain has no value. By default
            none is assumed.
        always_use_default : bool
            Whether to always use the default ground height, or 0 without one,
            instead of the ground_height from the terrain.
        rebuild : bool
            Whether to rebuild the LOD1 buildings if they already exist.
        calculate_heights : bool
            Whether to calculate building heights from the point cloud or get
            it from an attribute.
        building_height_attribute : str
            The attribute to use for building heights if calculate_heights is
            False.

        Returns
        -------
        City
            The city object with LOD1 buildings added.
        """
        from dtcc_core.builder import (
            build_lod1_buildings,
            building_heights_from_pointcloud,
            set_building_heights_from_attribute,
        )

        if always_use_default and default_ground_height is None:
            default_ground_height = 0.0

        if len(self.buildings) == 0:
            raise ValueError(
                "City has no buildings to build LOD1 geometry for\nload building footprints first."
            )

        if not always_use_default and self.terrain.raster is None:
            info("City has no terrain, generating terrain from point cloud")
            self.build_terrain(pc=self.pointcloud)

        if calculate_heights:
            if self.pointcloud is None:
                raise ValueError(
                    "City has no point cloud geometry\nAdd a point cloud to the city to calculate building heights."
                )

            buildings_with_heights = building_heights_from_pointcloud(
                self.buildings,
                self.pointcloud,
                self.terrain.raster,
                statistical_outlier_remover=True,
                roof_outlier_neighbors=5,
                roof_outlier_margin=1.5,
                overwrite=True,
                default_ground_height=default_ground_height,
            )
            self.remove_buildings()
            self.add_buildings(buildings_with_heights)
        else:
            set_building_heights_from_attribute(
                self.buildings,
                self.terrain.raster,
                height_attribute=building_height_attribute,
                default_ground_height=default_ground_height,
                always_use_default_ground=always_use_default,
                min_building_height=min_building_height,
                default_building_height=min_building_height,
            )
        lod1_buildings = build_lod1_buildings(
            self.buildings,
            default_ground_height=default_ground_height,
            always_use_default_ground=always_use_default,
            rebuild=rebuild,
        )
        self.remove_buildings()
        self.add_buildings(lod1_buildings)

        return self

    def build_lod2_buildings(
        self: "T_City",
        rebuild: bool = True,
        calculate_heights: bool = True,
        log_rejections: bool = False,
        lod2_method: str = "catalogue",
        default_ground_height: float | None = None,
    ) -> "T_City":
        """
        Build LOD2 buildings using catalogue roofs or ``lod2_method='ransac'``.

        The generated LOD2 geometry is stored only when the builder validates a
        watertight shell. Buildings that cannot produce LOD2 keep or receive
        LOD1 fallback geometry. Where the terrain has no value,
        ``default_ground_height`` is the ground if given. Otherwise a building
        keeps its footprint but gets no height, LOD1 or LOD2, and a warning
        lists it.
        """
        from dtcc_core.builder import (
            build_lod2_buildings,
            building_heights_from_pointcloud,
        )

        if len(self.buildings) == 0:
            raise ValueError(
                "City has no buildings to build LOD2 geometry for\nload building footprints first."
            )

        if calculate_heights:
            if self.pointcloud is None:
                raise ValueError(
                    "City has no point cloud geometry\nAdd a point cloud to the city to calculate building heights."
                )
            if self.terrain.raster is None:
                info("City has no terrain, generating terrain from point cloud")
                self.build_terrain(pc=self.pointcloud)
            buildings_with_roof_points = building_heights_from_pointcloud(
                self.buildings,
                self.pointcloud,
                self.terrain.raster,
                statistical_outlier_remover=True,
                roof_outlier_neighbors=5,
                roof_outlier_margin=1.5,
                overwrite=True,
                keep_roof_points=True,
                default_ground_height=default_ground_height,
            )
            self.remove_buildings()
            self.add_buildings(buildings_with_roof_points)

        lod2_buildings = build_lod2_buildings(
            self.buildings,
            default_ground_height=default_ground_height,
            rebuild=rebuild,
            build_lod1_fallback=True,
            log_rejections=log_rejections,
            lod2_method=lod2_method,
        )
        self.remove_buildings()
        self.add_buildings(lod2_buildings)

        return self

    def build_surface_mesh(
        self: "T_City",
        lod: str | GeometryType = "lod1",
        min_building_detail: float = 0.5,
        min_building_area: float = 15.0,
        building_mesh_triangle_size: float = 5.0,
        max_mesh_size: float = 10.0,
        min_mesh_angle: float = 25.0,
        merge_meshes: bool = True,
        smoothing: int = 0,
        sort_triangles: bool = False,
        show_footprints: bool = False,
        footprint_cleaning_plot_block: bool = True,
        mesher: str | None = None,
        pipeline_mode: str = "strict",
        isolated: bool = False,
        *,
        lod2_method: str = "catalogue",
        roof_options=None,
        compact_surface=None,
        stage_audit=None,
        report_mesh_quality: bool = True,
    ) -> Mesh:
        """
        Build a city surface mesh from the buildings and terrain.

        Building footprints are cleaned in unison with ``clean_footprints``
        unless the city was already cleaned at ``min_building_detail``. With
        ``isolated=True`` each building is cleaned on its own and the result
        is a mesh for visualization: the terrain plus one shell per building,
        not welded and possibly intersecting (see
        :func:`dtcc_core.builder.build_city_surface_mesh`).

        Parameters
        ----------
        `min_building_detail` : float, optional
            The scale of footprint cleaning (minimum feature size, fidelity
            and merge distance), by default 0.5.
        `min_building_area` : float, optional
            The smallest cleaned building to include, by default 15.0.
        `max_mesh_size` : float, optional
            The maximum size of the mesh, by default 10.0.
        `min_mesh_angle` : float, optional
            The minimum angle of the mesh, by default 25.0.
        `merge_meshes` : bool, optional
            Whether to merge the meshes to a single mesh, by default True.
        `smoothing` : int, optional
            The smoothing of the mesh, by default 0.
        `mesher` : {"auto", "dtcc_mesher", "triangle"}, optional
            Select the 2D meshing backend used to triangulate the ground and
            surface shell.
        `lod` : {"lod1", "lod2"} or GeometryType, optional
            Requested output level, default "lod1". LOD2 reconstructs roofs from
            observations in either isolation mode; it does not support volumes.
        `lod2_method` : {"catalogue", "ransac"}, keyword-only
            LOD2 reconstruction algorithm, default "catalogue".
        `roof_options` : RoofFitOptions or None, keyword-only
            Catalogue shapes and fit thresholds (see builder.roofs).
        `compact_surface` : CompactSurfaceOptions or None, keyword-only
            None selects bounded compact catalogue meshing with dtcc_mesher.
            CompactSurfaceOptions(budgeted=False) disables optional points.
            Mesh sizes govern reference terrain; see docs/compact_mesher_interface.md.
        `stage_audit` : dict or None, keyword-only
            Receives source, fitting, topology and fallback diagnostics.
        `show_footprints` : bool, optional
            Show a live Matplotlib comparison of raw and conditioned
            footprints before meshing.

        Returns
        -------
        Mesh
            The city surface mesh.
        """
        from dtcc_core.builder import build_city_surface_mesh

        surface_mesh = build_city_surface_mesh(
            self,
            lod=lod,
            min_building_detail=min_building_detail,
            min_building_area=min_building_area,
            building_mesh_triangle_size=building_mesh_triangle_size,
            max_mesh_size=max_mesh_size,
            min_mesh_angle=min_mesh_angle,
            merge_meshes=merge_meshes,
            smoothing=smoothing,
            sort_triangles=sort_triangles,
            show_footprints=show_footprints,
            footprint_cleaning_plot_block=footprint_cleaning_plot_block,
            mesher=mesher,
            pipeline_mode=pipeline_mode,
            isolated=isolated,
            lod2_method=lod2_method,
            roof_options=roof_options,
            report_mesh_quality=report_mesh_quality,
            **(
                {"compact_surface": compact_surface}
                if compact_surface is not None
                else {}
            ),
            stage_audit=stage_audit,
        )
        return surface_mesh

    def build_flat_mesh(
        self: "T_City",
        lod: GeometryType | None = None,
        max_mesh_size: float | None = 10.0,
        min_mesh_angle: float = 25.0,
        min_building_detail: float = 0.5,
        min_building_area: float = 15.0,
        show_footprints: bool = False,
        footprint_cleaning_plot_block: bool = True,
        mesher: str | None = None,
        pipeline_mode: str = "strict",
        isolated: bool = False,
    ) -> Mesh:
        """Build a flat 2D triangular mesh of the city with building markers.

        Delegates to :func:`dtcc_core.builder.build_city_flat_mesh`,
        passing ``self`` as the *city* argument.

        The mesh lies in the z = 0 plane. Triangle edges conform to
        building footprint boundaries and each triangle carries an
        integer marker indicating building membership.

        Parameters
        ----------
        lod : GeometryType, optional
            Level-of-Detail for footprint extraction. When omitted, each
            building resolves the first available geometry in the order
            ``LOD1 -> LOD2 -> LOD3 -> LOD0``.
        max_mesh_size : float | None, optional
            Maximum target triangle edge length in meters. Set to ``None``
            to disable the global size cap and let geometry plus
            ``min_mesh_angle`` drive refinement.
        min_mesh_angle : float, optional
            Minimum angle quality constraint (default 25.0).
        min_building_detail : float, optional
            Scale of footprint cleaning (default 0.5).
        min_building_area : float, optional
            Minimum cleaned footprint area (default 15.0).
        mesher : {"auto", "dtcc_mesher", "triangle"}, optional
            Select the 2D meshing backend.
        show_footprints : bool, optional
            Show a live Matplotlib comparison of raw and conditioned
            footprints before meshing.
        isolated : bool, optional
            Must be False: a flat mesh needs the buildings cleaned in unison.

        Returns
        -------
        Mesh
            A flat (z = 0) triangular mesh with per-face building markers.
        """
        from dtcc_core.builder import build_city_flat_mesh

        flat_mesh = build_city_flat_mesh(
            self,
            lod=lod,
            max_mesh_size=max_mesh_size,
            min_mesh_angle=min_mesh_angle,
            min_building_detail=min_building_detail,
            min_building_area=min_building_area,
            show_footprints=show_footprints,
            footprint_cleaning_plot_block=footprint_cleaning_plot_block,
            mesher=mesher,
            pipeline_mode=pipeline_mode,
            isolated=isolated,
        )
        return flat_mesh

    def build_volume_mesh(
        self: "T_City",
        lod: str | GeometryType = "lod1",
        domain_height: float = 100.0,
        max_mesh_size: float = 10.0,
        min_mesh_angle: float = 25.0,
        min_building_detail: float = 0.5,
        min_building_area: float = 15.0,
        smoothing: int = 0,
        boundary_face_markers: bool = True,
        tetgen_switches=None,
        tetgen_switch_overrides=None,
        *,
        lod2_method: str = "catalogue",
        roof_options=None,
        compact_surface=None,
        show_footprints: bool = False,
        footprint_cleaning_plot_block: bool = True,
        mesher: str | None = None,
        pipeline_mode: str = "strict",
        top_cap_max_mesh_size: float | None = None,
        max_volume: float | None = None,
        isolated: bool = False,
        repair_boundary_corners: bool = False,
    ) -> VolumeMesh:
        """Build a 3D tetrahedral volume mesh for the city.

        Delegates to :func:`dtcc_core.builder.build_city_volume_mesh`,
        passing ``self`` as the *city* argument.

        Parameters
        ----------
        lod : {"lod1", "lod2"}, optional
            Requested output detail, default "lod1". LOD2 uses the joint fitted
            surface pipeline and catalogue roofs by default.
        lod2_method : {"catalogue", "ransac"}, optional
            Select the LOD2 roof reconstruction method.
        roof_options, compact_surface : optional
            LOD2 fitting and triangulation options, as in build_surface_mesh.
        domain_height : float, optional
            Height of the volume domain above terrain (default 100.0).
        max_mesh_size : float, optional
            Maximum target edge size for the 2D ground and shell meshing stages
            (default 10.0).
        top_cap_max_mesh_size : float, optional
            Optional maximum edge length for the lifted top cap triangulation.
        min_mesh_angle : float, optional
            Minimum mesh angle quality constraint (default 25.0).
        min_building_detail : float, optional
            Scale of footprint cleaning (default 0.5).
        min_building_area : float, optional
            Minimum cleaned footprint area (default 15.0).
        smoothing : int, optional
            Number of smoothing iterations (default 0).
        boundary_face_markers : bool, optional
            Annotate boundary faces with integer markers (default True):
            `-1` ground, `-2` top, `-3` west/xmin, `-4` east/xmax,
            `-5` south/ymin, `-6` north/ymax.
        repair_boundary_corners : bool, optional
            Remove geometric singleton corners before final quality reporting
            (default False).
        max_volume : float, optional
            Optional maximum tetrahedron volume passed to TetGen.
        tetgen_switches : dict, optional
            High-level TetGen parameters.
        tetgen_switch_overrides : dict, optional
            Low-level TetGen switch overrides.
        mesher : {"auto", "dtcc_mesher", "triangle"}, optional
            Select the 2D meshing backend used for the intermediate flat and
            surface mesh stages. ``None`` and ``"auto"`` both resolve to
            ``dtcc_mesher`` in the strict volume path.
        show_footprints : bool, optional
            Show a live Matplotlib comparison of raw and conditioned
            footprints before meshing.
        isolated : bool, optional
            Must be False: a volume mesh needs the buildings cleaned in
            unison.

        Returns
        -------
        VolumeMesh
            The 3D tetrahedral volume mesh.
        """
        from dtcc_core.builder import build_city_volume_mesh

        volume_mesh = build_city_volume_mesh(
            self,
            lod=lod,
            lod2_method=lod2_method,
            roof_options=roof_options,
            compact_surface=compact_surface,
            domain_height=domain_height,
            max_mesh_size=max_mesh_size,
            top_cap_max_mesh_size=top_cap_max_mesh_size,
            min_mesh_angle=min_mesh_angle,
            min_building_detail=min_building_detail,
            min_building_area=min_building_area,
            smoothing=smoothing,
            boundary_face_markers=boundary_face_markers,
            max_volume=max_volume,
            tetgen_switches=tetgen_switches,
            tetgen_switch_overrides=tetgen_switch_overrides,
            show_footprints=show_footprints,
            footprint_cleaning_plot_block=footprint_cleaning_plot_block,
            mesher=mesher,
            pipeline_mode=pipeline_mode,
            isolated=isolated,
            repair_boundary_corners=repair_boundary_corners,
        )
        return volume_mesh

    def build_trees_from_pointcloud(
        self: "T_City", tree_type: str = "urban"
    ) -> list["T_Tree"]:
        from dtcc_core.builder import trees_from_pointcloud

        pc: PointCloud = self.pointcloud
        if pc is None or len(pc.points) == 0:
            raise ValueError(
                "City has no point cloud geometry. Please add a point cloud first."
            )
        terrain = self.terrain

        if terrain is None or terrain.raster is None:
            info("building city terrain raster from point cloud")
            self.build_terrain(cell_size=0.5, build_mesh=False)
        terrain_raster = self.terrain.raster
        if terrain_raster is None:
            raise ValueError("Failed to find or build terrain raster")

        trees = trees_from_pointcloud(pc, terrain_raster, tree_type=tree_type)
        self.add_trees(trees)
        return trees

    def footprint_polygons(self: "T_City") -> list["Polygon"]:
        buildings = self.buildings
        if not buildings:
            return []

        footprints = [b.get_footprint() for b in buildings]
        footprint_polygons = [fp.to_polygon() for fp in footprints if fp is not None]
        if len(footprint_polygons) != len(footprints):
            warning(
                f"failed to create polygons for {len(buildings) - len(footprint_polygons)} buildings."
            )
        return footprint_polygons
