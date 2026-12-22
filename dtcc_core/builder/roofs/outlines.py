"""Continuous shared outlines for roof regions on a sampling grid."""

import numpy as np
import shapely
from shapely.geometry import LineString, box

_WEIGHTS = np.exp(-0.5 * (np.arange(-3, 4) / 2) ** 2)
_WEIGHTS /= _WEIGHTS.sum()


def _smooth_edge(edge):
    # Short edges and small closed structures already have few constraints.
    closed = edge.is_closed
    if edge.length <= (8 if closed else 3):
        return edge

    count = int(np.ceil(2 * edge.length)) + 1
    distances = np.linspace(0, edge.length, count)
    points = shapely.get_coordinates(shapely.line_interpolate_point(edge, distances))
    pad = len(_WEIGHTS) // 2
    extended = np.pad(points, ((pad, pad), (0, 0)), mode="edge")
    smoothed = np.column_stack(
        [np.convolve(column, _WEIGHTS, mode="valid") for column in extended.T]
    )
    smoothed[[0, -1]] = points[[0, -1]]
    fitted = LineString(smoothed).simplify(0.95)
    if fitted.is_empty or not fitted.is_simple or (closed and not fitted.is_ring):
        return edge

    # Keep both outlines within one grid-cell diagonal of one another.
    limit = np.sqrt(2.0)
    if edge.buffer(limit).covers(fitted) and fitted.buffer(limit).covers(edge):
        return fitted
    return edge


def _match_faces(original, refined):
    """Match faces by overlap and require each region to keep its identity."""
    if len(refined) != len(original) or not shapely.coverage_is_valid(refined):
        return None

    new, old = shapely.STRtree(original).query(refined, predicate="intersects")
    if not len(new):
        return None
    overlap = shapely.area(shapely.intersection(refined[new], original[old]))
    order = np.lexsort((old, -overlap, new))
    winners = order[np.r_[True, np.diff(new[order]) != 0]]
    matched = old[winners]
    if len(matched) != len(original) or len(np.unique(matched)) != len(original):
        return None
    largest = np.maximum(shapely.area(refined), shapely.area(original[matched]))
    if np.any(2 * overlap[winners] < largest):
        return None
    return matched


def refine_grid_outlines(domains, labels):
    """Fit each internal edge once, with its junctions and the grid border fixed."""
    # Raster vectorization can leave a junction as a vertex on only one side.
    edges = shapely.get_parts(shapely.boundary(domains))
    graph = shapely.node(shapely.multilinestrings(edges))
    original = shapely.get_parts(shapely.polygonize(shapely.get_parts(graph)))
    if len(original) != len(domains) or not shapely.coverage_is_valid(original):
        return None

    chains = shapely.get_parts(shapely.line_merge(graph))
    border = box(0, 0, *labels.shape[::-1]).boundary
    boundary = shapely.covered_by(chains, border)
    fitted = [
        edge if outer else _smooth_edge(edge)
        for edge, outer in zip(chains, boundary, strict=True)
    ]
    if np.all(shapely.equals_exact(chains, fitted, tolerance=0)):
        return None

    coverage, cuts, dangles, invalid = shapely.polygonize_full(fitted)
    if not (cuts.is_empty and dangles.is_empty and invalid.is_empty):
        return None
    faces = shapely.get_parts(coverage)
    matched = _match_faces(original, faces)
    if matched is None:
        return None

    columns, rows = (
        shapely.get_coordinates(shapely.point_on_surface(original[matched]))
        .astype(int)
        .T
    )
    return faces, labels[rows, columns]
