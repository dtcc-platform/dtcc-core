from copy import deepcopy

import numpy as np

from dtcc_core.builder.logging import warning
from dtcc_core.builder.polygons.surface import clean_multisurface, clean_surface

from ...model import Mesh, MultiSurface, Surface
from .. import _dtcc_builder
from ..model_conversion import (
    _check_mesh_metadata,
    builder_mesh_to_mesh,
    create_builder_multisurface,
    create_builder_surface,
)
from .backends import resolve_2d_mesher
from .dtcc_mesher_backend import mesh_surface_with_dtcc_mesher
from .orientation import orient_faces_consistently


def _mesh_surface_with_builder(
    surface: Surface,
    triangle_size: float | None = None,
    min_mesh_angle: float = 20.7,
    mesher: str = "auto",
) -> Mesh:
    builder_surface = create_builder_surface(surface)
    if triangle_size is None or triangle_size < 0:
        triangle_size = -1
    builder_mesh = _dtcc_builder.mesh_surface(
        builder_surface,
        triangle_size,
        min_mesh_angle,
        mesher,
    )
    return builder_mesh_to_mesh(builder_mesh)


def _with_transform(mesh: Mesh, source) -> Mesh:
    """Give ``mesh`` its own copy of the transform of ``source``.

    Meshing keeps vertices in the source's local coordinates, so the mesh
    needs the source's transform and SRS to sit in the same place.
    """
    if source is not None:
        mesh.transform = deepcopy(source.transform)
    return mesh


def _mesh_surface_local(s: Surface, triangle_size, mesher: str) -> Mesh:
    """Triangulate ``s`` in its local coordinates, leaving the identity transform."""
    if mesher == "dtcc_mesher":
        return mesh_surface_with_dtcc_mesher(
            s,
            triangle_size=triangle_size,
            min_mesh_angle=20.7,
        )
    return _mesh_surface_with_builder(s, triangle_size, 20.7, mesher)


def _check_surface_collection_time_series(collection):
    if collection.time_series or any(
        surface.time_series for surface in collection.surfaces
    ):
        raise NotImplementedError("Triangulation cannot transfer time series")


def mesh_multisurface(
    ms: MultiSurface,
    triangle_size=None,
    weld=False,
    snap=0,
    clean=False,
    mesher: str | None = None,
) -> Mesh:
    """
    Mesh a MultiSurface into a triangular Mesh.

    Parameters
    ----------
    ms : MultiSurface
        MultiSurface to mesh.
    triangle_size : float, optional
        Maximum triangle size; ``None`` leaves it unconstrained.
    weld : bool, optional
        Whether to weld mesh vertices.
    snap : float, optional
        Snap distance for mesh vertices.
    clean : bool, optional
        Whether to clean the MultiSurface before meshing. Warning: meshing an
        invalid MultiSurface with a max triangle size may crash or produce
        unexpected results.
    mesher : {"auto", "dtcc_mesher", "triangle"}, optional
        Select the 2D meshing backend. ``"auto"`` prefers ``dtcc_mesher``
        when it is installed, then ``triangle``.

    Returns
    -------
    Mesh
        Triangular mesh representation of the MultiSurface, with a copy of
        its transform and SRS.

    Notes
    -----
    Semantic regions are copied and reindexed onto output triangles. This path
    preserves the enclosing transform and leaves the input unchanged. It requires
    nonzero-area rings and surfaces in the enclosing coordinate frame; cleaning,
    welding/snapping and attached field interpolation are not supported.
    Triangulation requires input without attached time series.
    """
    if ms is not None and any(surface.regions for surface in ms.surfaces):
        raise NotImplementedError(
            "Semantic regions must belong to the MultiSurface, not its individual surfaces"
        )
    if ms is not None and ms.regions:
        return _mesh_surface_collection(ms, triangle_size, weld, snap, clean, mesher)
    if ms is not None:
        _check_surface_collection_time_series(ms)
    # Take the transform from the input, not from the cleaned copy.
    source = ms
    if clean:
        ms = clean_multisurface(ms)
    if ms is None:
        warning("Failed to clean multisurface.")
        return _with_transform(Mesh(), source)
    active_mesher = resolve_2d_mesher(mesher)

    if active_mesher == "dtcc_mesher":
        meshes = [
            _mesh_surface_local(surface, triangle_size, active_mesher)
            for surface in ms.surfaces
        ]
        meshes = [mesh for mesh in meshes if len(mesh.faces) > 0]
        if not meshes:
            return _with_transform(Mesh(), source)
        # Surfaces are meshed one by one, so the assembled solid needs a
        # single consistent winding before it reaches an exporter.
        mesh = orient_faces_consistently(merge_meshes(meshes, weld=weld, snap=snap))
        return _with_transform(mesh, source)

    builder_ms = create_builder_multisurface(ms)
    min_mesh_angle = 20.7
    if triangle_size is None or triangle_size < 0:
        triangle_size = -1
    builder_mesh = _dtcc_builder.mesh_multisurface(
        builder_ms, triangle_size, min_mesh_angle, weld, snap, active_mesher
    )
    mesh = builder_mesh_to_mesh(builder_mesh)
    return _with_transform(orient_faces_consistently(mesh), source)


def _mesh_surface_collection(ms, triangle_size, weld, snap, clean, mesher):
    """Triangulate a Solid or semantic MultiSurface, transferring membership."""
    from ...model import exchange

    _check_surface_collection_time_series(ms)
    # A public numerical operation accepts mutable native input. Reuse canonical
    # admission for this supported subset rather than duplicating region rules.
    exchange.validate(ms)
    if any(surface.regions for surface in ms.surfaces):
        raise NotImplementedError(
            "Semantic regions must belong to the enclosing geometry, not its individual surfaces"
        )
    if clean or weld or snap != 0:
        raise NotImplementedError(
            "Meshing semantic regions with cleaning, welding or snapping needs a face mapping"
        )
    if ms.fields or ms.dataset_context is not None:
        raise NotImplementedError(
            "Meshing semantic regions cannot transfer fields or Dataset Context"
        )
    for surface in ms.surfaces:
        if surface.fields:
            raise NotImplementedError(
                "Meshing semantic regions cannot interpolate surface fields"
            )
        if not np.array_equal(
            surface.transform.affine, np.eye(4)
        ) or surface.transform.srs not in ("", ms.transform.srs):
            raise NotImplementedError(
                "Meshing semantic regions requires surfaces in their enclosing geometry frame"
            )
        for ring in (
            ([surface.vertices] + surface.holes) if surface.vertices.size else []
        ):
            local = ring - ring[0]
            area_vector = np.cross(local, np.roll(local, -1, axis=0)).sum(axis=0)
            if not np.any(area_vector):
                raise ValueError(
                    "Meshing semantic regions requires nonzero-area polygon rings"
                )
    active_mesher = resolve_2d_mesher(mesher)
    meshes, offsets = [], [0]
    for surface_index, surface in enumerate(ms.surfaces):
        # Backends may calculate/store normals. Keep the source model untouched.
        try:
            mesh = _mesh_surface_local(surface.copy(), triangle_size, active_mesher)
        except RuntimeError as exc:
            raise RuntimeError(
                f"Meshing surface {surface_index} failed: {exc}"
            ) from exc
        if surface.vertices.size and not len(mesh.faces):
            raise ValueError(
                "Meshing produced no triangles for a nonempty semantic surface"
            )
        meshes.append(mesh)
        offsets.append(offsets[-1] + len(mesh.faces))
    # Unwelded merge concatenates triangles in input order. Regions are attached
    # afterwards, so no semantic facts cross the geometry-only C++ adapter.
    result = (
        merge_meshes([mesh for mesh in meshes if len(mesh.faces)])
        if offsets[-1]
        else Mesh()
    )
    result.transform = deepcopy(ms.transform)
    result.regions = deepcopy(ms.regions)
    for region in result.regions:
        spans = [
            np.arange(offsets[i], offsets[i + 1], dtype=np.int64)
            for i in region.indices
        ]
        region.indices = np.concatenate(spans) if spans else np.empty(0, dtype=np.int64)
    return result


def mesh_surface(
    s: Surface,
    triangle_size=None,
    clean=False,
    mesher: str | None = None,
) -> Mesh:
    """
    Mesh a Surface into a triangular Mesh.

    Parameters
    ----------
    s : Surface
        Surface to mesh.
    triangle_size : float, optional
        Maximum triangle size; ``None`` leaves it unconstrained.
    clean : bool, optional
        Whether to clean the surface before meshing. Warning: meshing an
        unclean surface with a max triangle size may crash or produce
        unexpected results.
    mesher : {"auto", "dtcc_mesher", "triangle"}, optional
        Select the 2D meshing backend. ``"auto"`` prefers ``dtcc_mesher``
        when it is installed, then ``triangle``.

    Returns
    -------
    Mesh
        Triangular mesh representation of the Surface, with a copy of its
        transform and SRS, also when cleaning is requested.

    Raises
    ------
    NotImplementedError
        If the surface has attached time series or semantic regions.
    """
    if s.time_series:
        raise NotImplementedError("Triangulation cannot transfer time series")
    if s.regions:
        raise NotImplementedError(
            "Semantic regions must belong to a MultiSurface for triangulation"
        )
    # Cleaning builds a new surface without the transform, so keep the input.
    source = s
    if clean:
        s = clean_surface(s)
        if s is None:
            warning("Failed to clean surface.")
            return _with_transform(Mesh(), source)
    active_mesher = resolve_2d_mesher(mesher)
    return _with_transform(_mesh_surface_local(s, triangle_size, active_mesher), source)


def mesh_multisurfaces(
    multisurfaces: [MultiSurface],
    max_mesh_edge_size=-1,
    min_mesh_angle=20.7,
    weld=False,
    clean=False,
    mesher: str | None = None,
) -> [Mesh]:
    """
    Mesh multiple MultiSurface objects into a list of Mesh objects.

    Parameters
    ----------
    multisurfaces : list[MultiSurface]
        MultiSurface objects to mesh.
    max_mesh_edge_size : float, optional
        Maximum edge size for mesh triangles; ``-1`` means no limit.
    min_mesh_angle : float, optional
        Minimum triangle angle in degrees.
    weld : bool, optional
        Whether to weld vertices during meshing.
    clean : bool, optional
        Whether to clean MultiSurfaces before meshing.
    mesher : {"auto", "dtcc_mesher", "triangle"}, optional
        Select the 2D meshing backend. ``"auto"`` prefers ``dtcc_mesher``
        when it is installed, then ``triangle``.

    Returns
    -------
    list[Mesh]
        Meshes corresponding to each input MultiSurface, each with a copy of
        its source's transform and SRS. With ``clean=True``, inputs that fail
        cleaning are dropped.

    Notes
    -----
    Inputs with semantic regions use the same preservation rules as
    ``mesh_multisurface`` and currently require ``min_mesh_angle=20.7``.
    Triangulation requires input without attached time series.
    """

    if any(ms.regions or any(s.regions for s in ms.surfaces) for ms in multisurfaces):
        if min_mesh_angle != 20.7:
            raise NotImplementedError(
                "Batch meshing semantic regions currently requires the default minimum mesh angle"
            )
        return [
            mesh_multisurface(
                ms,
                triangle_size=max_mesh_edge_size,
                weld=weld,
                clean=clean,
                mesher=mesher,
            )
            for ms in multisurfaces
        ]
    for ms in multisurfaces:
        _check_surface_collection_time_series(ms)
    # Take each transform from the input, not from the cleaned copy.
    sources = list(multisurfaces)
    if clean:
        cleaned = [(clean_multisurface(ms), ms) for ms in sources]
        multisurfaces = [ms for ms, _ in cleaned if ms is not None]
        sources = [source for ms, source in cleaned if ms is not None]

    if len(multisurfaces) == 0:
        return []

    active_mesher = resolve_2d_mesher(mesher)
    if active_mesher == "dtcc_mesher":
        return [
            _with_transform(
                mesh_multisurface(
                    ms,
                    triangle_size=max_mesh_edge_size,
                    weld=weld,
                    clean=False,
                    mesher=active_mesher,
                ),
                source,
            )
            for ms, source in zip(multisurfaces, sources, strict=True)
        ]

    builder_multisurfaces = [create_builder_multisurface(ms) for ms in multisurfaces]
    # print(f"create builder multisurfaces took {time() - start_time} seconds")
    # start_time = time()
    meshes = _dtcc_builder.mesh_multisurfaces(
        builder_multisurfaces,
        max_mesh_edge_size,
        min_mesh_angle,
        weld,
        active_mesher,
    )
    # print(f"mesh multisurfaces took {time() - start_time} seconds")
    # start_time = time()
    meshes = [
        _with_transform(builder_mesh_to_mesh(mesh), source)
        for mesh, source in zip(meshes, sources, strict=True)
    ]
    # print(f"convert builder mesh to mesh took {time() - start_time} seconds")
    return meshes


def merge_meshes(meshes: [Mesh], weld=False, snap=0) -> Mesh:
    """
    Merge multiple meshes into a single mesh.

    Parameters
    ----------
    meshes : list[Mesh]
        Meshes to merge.
    weld : bool, optional
        Whether to weld vertices during merge.
    snap : float, optional
        Snap distance for vertex snapping.

    Returns
    -------
    Mesh
        Merged mesh containing all input meshes.

    Notes
    -----
    Inputs must share the exact same transform and SRS; neither reprojection nor
    coordinate-frame conversion is implicit. The output retains a copy of that
    frame. Face normals are retained, or recomputed when snapping changes faces.
    Fields, time series, semantic regions, Dataset Context and schema declarations
    require explicit transfer and are rejected. Snap distance uses local units.
    """
    meshes = list(meshes)
    for mesh in meshes:
        _check_mesh_metadata(mesh, allow_transform=True)
    frame = meshes[0].transform if meshes else None
    if any(
        mesh.transform.srs != frame.srs
        or not np.array_equal(mesh.transform.affine, frame.affine)
        for mesh in meshes[1:]
    ):
        raise ValueError(
            "Merging meshes requires the same transform and coordinate system"
        )
    builder_meshes = [
        _dtcc_builder.create_mesh(mesh.vertices, mesh.faces, mesh.markers, mesh.normals)
        for mesh in meshes
    ]
    merged_mesh = _dtcc_builder.merge_meshes(builder_meshes, weld, snap)
    result = builder_mesh_to_mesh(merged_mesh)
    if frame is not None:
        result.transform = deepcopy(frame)
    if any(mesh.normals.size for mesh in meshes):
        if snap > 0:
            result.normals = _face_normals(result)
        else:
            # Welding only identifies equal coordinates and retains face order.
            result.normals = np.concatenate(
                [
                    mesh.normals if mesh.normals.size else _face_normals(mesh)
                    for mesh in meshes
                ]
            )
    return result


def merge(mesh: Mesh, other: Mesh, weld=False, snap=0) -> Mesh:
    """
    Merge two meshes into a single mesh.

    Parameters
    ----------
    mesh : Mesh
        First mesh to merge.
    other : Mesh
        Second mesh to merge.
    weld : bool, optional
        Whether to weld vertices during merge.
    snap : float, optional
        Snap distance for vertex snapping.

    Returns
    -------
    Mesh
        Merged mesh containing both input meshes.

    Notes
    -----
    Inputs must share the exact same transform and SRS; neither reprojection nor
    coordinate-frame conversion is implicit. The output retains a copy of that
    frame. Face normals are retained, or recomputed when snapping changes faces.
    Fields, time series, semantic regions, Dataset Context and schema declarations
    require explicit transfer and are rejected. Snap distance uses local units.
    """
    return merge_meshes([mesh, other], weld=weld, snap=snap)


def snap_vertices(mesh: Mesh, snap_distance: float) -> Mesh:
    """
    Snap mesh vertices within a specified distance.

    Parameters
    ----------
    mesh : Mesh
        Mesh to snap vertices for.
    snap_distance : float
        Maximum distance between vertices to be snapped together.

    Returns
    -------
    Mesh
        Mesh with snapped vertices.

    Notes
    -----
    Preserves a copy of the transform/SRS; distance is measured in local units.
    Existing face normals are recomputed after snapping. Degenerate faces cannot
    receive a normal and raise ValueError. Fields, time series, semantic regions,
    Dataset Context and schema declarations require explicit transfer and are rejected.
    """
    _check_mesh_metadata(mesh, allow_transform=True)
    builder_mesh = _dtcc_builder.create_mesh(
        mesh.vertices, mesh.faces, mesh.markers, mesh.normals
    )
    result = builder_mesh_to_mesh(
        _dtcc_builder.snap_mesh_vertices(builder_mesh, snap_distance)
    )
    result.transform = deepcopy(mesh.transform)
    if mesh.normals.size:
        result.normals = _face_normals(result)
    return result


def _face_normals(mesh: Mesh) -> np.ndarray:
    """Compute local face normals after geometry changes or for missing inputs."""
    if not len(mesh.faces):
        return np.empty((0, 3))
    triangles = np.asarray(mesh.vertices, dtype=np.float64)[mesh.faces]
    normals = np.cross(
        triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0]
    )
    lengths = np.linalg.norm(normals, axis=1)
    if not np.isfinite(lengths).all() or np.any(lengths == 0):
        raise ValueError(
            "Cannot compute normals for degenerate or nonfinite mesh faces"
        )
    return normals / lengths[:, None]


def disjoint_meshes(mesh: Mesh) -> list[Mesh]:
    """
    Separate a mesh into disconnected components.

    Parameters
    ----------
    mesh : Mesh
        Mesh to separate into components.

    Returns
    -------
    list[Mesh]
        Meshes, each containing one connected component.

    Raises
    ------
    NotImplementedError
        If the mesh has attached time series.
    """
    if mesh.time_series:
        raise NotImplementedError(
            "Separating mesh components cannot transfer time series"
        )

    # Imported here rather than at module scope to keep scipy off the
    # `import dtcc_core` path. See issue #87.
    from scipy import sparse
    from scipy.sparse.csgraph import connected_components

    num_vertices = len(mesh.vertices)
    edges = np.vstack(
        [
            mesh.faces[:, [0, 1]],  # First edge of each face
            mesh.faces[:, [1, 2]],  # Second edge of each face
            mesh.faces[:, [2, 0]],  # Third edge of each face
        ]
    )
    # Create sparse adjacency matrix
    adj_matrix = sparse.coo_matrix(
        (np.ones(len(edges)), (edges[:, 0], edges[:, 1])),
        shape=(num_vertices, num_vertices),
    )

    # Make matrix symmetric (undirected graph)
    adj_matrix = adj_matrix + adj_matrix.T
    n_components, labels = connected_components(
        csgraph=adj_matrix, directed=False, return_labels=True
    )
    disjointed_meshes = []
    for component_id in range(n_components):
        # Get vertices in this component
        component_vertex_mask = labels == component_id
        component_vertex_indices = np.where(component_vertex_mask)[0]

        # Create vertex index mapping
        vertex_map = {
            old_idx: new_idx for new_idx, old_idx in enumerate(component_vertex_indices)
        }

        # Get faces that use these vertices
        face_vertex_mask = np.isin(mesh.faces, component_vertex_indices)
        valid_faces_mask = np.all(face_vertex_mask, axis=1)
        component_faces = mesh.faces[valid_faces_mask]

        # Vectorized vertex index remapping
        new_faces = np.vectorize(vertex_map.get)(component_faces)

        # Create new mesh component
        new_vertices = mesh.vertices[component_vertex_indices]

        disjointed_meshes.append(Mesh(vertices=new_vertices, faces=new_faces))

    return disjointed_meshes
