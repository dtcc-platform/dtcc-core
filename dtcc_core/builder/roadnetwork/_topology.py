"""Prepare road edge geometry, snap points, and split edges into directed arcs."""

from collections import defaultdict
from itertools import chain

import numpy as np


def _xy(points, name):
    coordinates = np.asarray(points, dtype=float)
    if coordinates.shape == (0,):
        return coordinates.reshape(0, 2)
    if coordinates.ndim != 2 or coordinates.shape[1] not in (2, 3):
        raise ValueError(f"{name} must have shape (n, 2) or (n, 3).")
    xy = coordinates[:, :2]
    if not np.all(np.isfinite(xy)):
        raise ValueError(f"{name} must have finite XY coordinates.")
    return xy


def _road_arrays(roads):
    vertices = _xy(roads.vertices, "RoadNetwork vertices")
    edges = np.asarray(roads.edges)
    if edges.shape == (0,):
        edges = np.empty((0, 2), dtype=np.intp)
    if edges.ndim != 2 or edges.shape[1] != 2:
        raise ValueError("RoadNetwork edges must have shape (n, 2).")
    if edges.size and (
        not np.issubdtype(edges.dtype, np.integer)
        or np.any(edges < 0)
        or np.any(edges >= len(vertices))
    ):
        raise ValueError("RoadNetwork edges must contain valid vertex indices.")
    lengths = np.asarray(roads.length, dtype=float)
    if lengths.shape not in ((0,), (len(edges),)):
        raise ValueError("RoadNetwork length must be empty or have one value per edge.")
    if not np.all(np.isfinite(lengths)) or np.any(lengths < 0):
        raise ValueError("RoadNetwork lengths must be finite and non-negative.")
    return vertices, edges.astype(np.intp, copy=False), lengths


def _edge_lines(vertices, edges, line_models):
    from shapely import LineString, linestrings

    endpoints = vertices[edges]
    if not line_models:
        return linestrings(endpoints)

    lines = []
    for line, chord in zip(line_models, endpoints, strict=True):
        xy = _xy(line.vertices, "RoadNetwork linestring vertices")
        lines.append(LineString(xy if len(xy) >= 2 else chord))
    return np.asarray(lines, dtype=object)


def _snap_points(lines, edges, xy, max_distance, junction_distance):
    """Project points onto edges and reuse nearby topological junctions."""
    from shapely import STRtree, length, line_locate_point, points

    point_geometries = points(xy)
    (point_indices, edge_indices), distances = STRtree(lines).query_nearest(
        point_geometries, return_distance=True
    )
    if max_distance is not None:
        keep = distances <= max_distance
        point_indices, edge_indices = point_indices[keep], edge_indices[keep]

    first_edges = np.full(len(xy), len(edges), dtype=np.intp)
    np.minimum.at(first_edges, point_indices, edge_indices)
    snapped_points = np.flatnonzero(first_edges < len(edges))
    snapped_edges = first_edges[snapped_points]
    peers = _coincident_edge_peers(lines, edges, np.unique(snapped_edges))
    extra_points, extra_edges = [], []
    for point, edge in zip(snapped_points, snapped_edges, strict=True):
        for peer in peers.get(edge, ()):
            extra_points.append(point)
            extra_edges.append(peer)
    point_indices = np.concatenate(
        (snapped_points, np.array(extra_points, dtype=np.intp))
    )
    edge_indices = np.concatenate((snapped_edges, np.array(extra_edges, dtype=np.intp)))

    matched = lines[edge_indices]
    # A degenerate line has a single XY position, attached to its start node.
    offsets = np.zeros(len(matched))
    spans = length(matched)
    nondegenerate = spans > 0
    fraction = line_locate_point(
        matched[nondegenerate],
        point_geometries[point_indices[nondegenerate]],
        normalized=True,
    )
    offsets[nondegenerate] = np.clip(fraction, 0.0, 1.0)
    near_start = (offsets < 0.5) & (offsets * spans <= junction_distance)
    near_end = (offsets >= 0.5) & ((1.0 - offsets) * spans <= junction_distance)
    offsets[near_start] = 0.0
    offsets[near_end] = 1.0
    return zip(point_indices, edge_indices, offsets, strict=True)


def _coincident_edge_peers(lines, edges, nearest_edges):
    from shapely import equals

    if not len(nearest_edges):
        return {}
    endpoints = np.sort(edges, axis=1)
    groups = {tuple(endpoints[edge]): [] for edge in nearest_edges}
    for edge, (start, end) in enumerate(endpoints):
        if (group := groups.get((start, end))) is not None:
            group.append(edge)

    # Equal lines can be reported at slightly different distances by the
    # spatial index. Compare their geometry independently of distance ties.
    peers = {}
    for edge in nearest_edges:
        group = groups[tuple(endpoints[edge])]
        if len(group) > 1:
            candidates = np.array(
                [peer for peer in group if peer != edge], dtype=np.intp
            )
            peers[edge] = candidates[equals(lines[candidates], lines[edge])]
    return peers


def _reversed_graph(
    vertex_count, edges, times, directions, point_count, projections, return_paths
):
    """Split weighted directed edges at the snaps and index incoming arcs."""
    predecessors = [[] for _ in range(vertex_count)]
    nodes = [[] for _ in range(point_count)]
    cuts = defaultdict(list)
    for point, edge, offset in projections:
        cuts[edge].append((offset, point))

    for edge, ((start, end), time, direction) in enumerate(
        zip(edges, times, directions, strict=True)
    ):
        last_offset, last_node = 0.0, start
        for offset, point in chain(sorted(cuts.get(edge, ())), ((1.0, None),)):
            if offset > last_offset:
                node = end if offset == 1 else len(predecessors)
                if offset < 1:
                    predecessors.append([])
                piece = (edge, last_offset, offset) if return_paths else None
                _add_predecessors(
                    predecessors,
                    last_node,
                    node,
                    (offset - last_offset) * time,
                    direction,
                    piece,
                )
                last_offset, last_node = offset, node
            if point is not None:
                nodes[point].append(last_node)
    return predecessors, nodes


def _add_predecessors(predecessors, start, end, time, direction, piece):
    if direction >= 0:
        predecessors[end].append((start, time, piece))
    if direction <= 0:
        reverse = (piece[0], piece[2], piece[1]) if piece is not None else None
        predecessors[start].append((end, time, reverse))
