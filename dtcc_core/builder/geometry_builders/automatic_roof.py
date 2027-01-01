"""Closed building shells from the automatic roof pipeline."""

import numpy as np
import shapely
from shapely import affinity
from shapely.ops import polygonize

from ...model import MultiSurface, Surface
from ..meshing.compact_surface import CompactSurfaceOptions, compact_surface
from ..meshing.compact_triangulation import triangulate
from ..meshing.roof_coverage import local_roof_coverage
from ..meshing.roof_interfaces import node_interfaces
from ..meshing.roof_junctions import regularize_roof_junctions
from ..meshing.roof_validation import validate_partition, validate_shell
from ..roofs.automatic import fit_automatic


def _base_triangles(skin, footprint, ground):
    edges = np.sort(
        np.column_stack((skin.faces.ravel(), np.roll(skin.faces, -1, axis=1).ravel())),
        axis=1,
    )
    edges, counts = np.unique(edges, axis=0, return_counts=True)
    boundary = edges[counts == 1]
    vertices = skin.vertices
    if not len(boundary) or not np.allclose(
        vertices[boundary, 2], ground, rtol=0, atol=1e-8
    ):
        raise ValueError("Roof skin has a boundary away from the foundation")
    xy = vertices[:, :2]
    index = {tuple(xy[i]): i for i in np.unique(boundary)}
    caps = []
    for cap in polygonize(shapely.linestrings(xy[boundary])):
        if not footprint.covers(cap.representative_point()):
            continue
        rings = [
            np.asarray(ring.coords)[:-1] for ring in [cap.exterior, *cap.interiors]
        ]
        ring_ids = np.split(
            np.arange(sum(map(len, rings))),
            np.cumsum([len(ring) for ring in rings[:-1]]),
        )
        segments = np.concatenate(
            [np.column_stack((ids, np.roll(ids, -1))) for ids in ring_ids]
        )
        points = np.concatenate(rings)
        triangles, _ = triangulate(points, segments, cap)
        original = np.array([index[tuple(point)] for point in points])
        caps.append(original[triangles[:, ::-1]])
    if not caps:
        raise ValueError("Roof skin has no foundation cap")
    return np.concatenate(caps)


def _closed_shell(patches, footprint, ground):
    validate_partition(patches, footprint)
    local, _, _, _, offset = local_roof_coverage(
        patches, footprint.buffer(1).bounds, height_crossings=False
    )
    local = node_interfaces(local, canonical=True)
    local, junctions = regularize_roof_junctions(local, bases={0: ground}, detail=0.25)
    if junctions[0]["changes"]:
        local = node_interfaces(local, canonical=True)
    outline = affinity.translate(footprint, *-offset)
    validate_partition(local, outline)
    skin, _ = compact_surface(
        None,
        local,
        CompactSurfaceOptions(budgeted=False),
        allow_source_steps=True,
        base_z=ground,
    )
    base = _base_triangles(skin, outline, ground)
    skin.faces = np.concatenate((skin.faces, base))
    skin.markers = np.concatenate((skin.markers, np.full(len(base), -1)))
    audit = validate_shell(
        skin, num_patches=len(local), closure_audit=None, base_z=ground
    )
    if not audit["valid"] or not audit["closure"]["closed"]:
        raise ValueError("Roof and foundation do not form a closed oriented shell")
    skin.vertices[:, :2] += offset
    return MultiSurface(
        surfaces=[Surface(vertices=triangle) for triangle in skin.vertices[skin.faces]]
    )


def automatic_shell(building, default_ground_height, always_use_default_ground):
    """Fit and validate a closed building shell on the original footprint."""
    footprint = building.lod0
    polygon = (
        footprint.to_polygon(simplify=0)
        if isinstance(footprint, Surface)
        else shapely.Polygon()
    )
    ground = (
        default_ground_height
        if always_use_default_ground
        else building.attributes.get("ground_height", default_ground_height)
    )
    try:
        ground = float(ground)
    except (TypeError, ValueError):
        ground = np.nan
    cloud = building.point_cloud
    points = cloud.points if cloud is not None else np.empty((0, 3))
    result, shell = fit_automatic(
        polygon,
        points,
        ground,
        source_key=str(building.id),
        admit=lambda model: _closed_shell(model.patches(polygon), polygon, ground),
    )
    building.attributes["roof_reconstruction"] = dict(
        method=result.diagnostics.get("method", "auto"),
        shape=result.model.shape if result.model else None,
        diagnostics=result.diagnostics,
        outcome="accepted_fit" if result.accepted else "lod1_fallback",
    )
    return shell
