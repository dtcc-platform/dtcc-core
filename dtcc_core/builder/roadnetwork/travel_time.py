"""Estimate car travel times to the fastest of a set of destinations."""

import re
from collections import defaultdict
from heapq import heapify, heappop, heappush
from itertools import chain

import numpy as np

from ...model import RoadNetwork
from ..register import register_model_method
from .modes import _ACCESS_TAGS, _edge_allowed, _tag

_SPEED = re.compile(r"([0-9]+(?:\.[0-9]+)?)\s*(mph|km/h|kmh|kph)?")
_FORWARD = {"yes", "true", "1", "1.0"}
_REVERSE = {"-1", "-1.0", "reverse"}
_BOTH = {"no", "false", "0", "0.0"}
_Path = tuple[np.ndarray, ...]


@register_model_method
def car_travel_time(
    roads: RoadNetwork,
    starts,
    destinations,
    *,
    default_speed_kmh: float = 50.0,
    max_snap_distance_m: float | None = None,
    return_paths: bool = False,
) -> tuple[np.ndarray, np.ndarray] | tuple[np.ndarray, np.ndarray, list[_Path | None]]:
    """Find the fastest reachable destination for each start in a RoadNetwork.

    Parameters
    ----------
    roads : RoadNetwork
        Road graph in a planar metre coordinate system. If it has an OSM
        ``highway`` column, the ``drive`` network filter is applied. Otherwise
        the caller supplies the driveable edges.
    starts, destinations : array-like, shape (n, 2) or (n, 3)
        Point coordinates in the same frame as the network vertices. Only XY
        is used. Each point is projected onto its nearest driveable edge,
        using the lowest edge index for unrelated spatial ties. Coincident
        edges with the same graph endpoints share a snap position. Travel time
        starts and ends at the projections.
    default_speed_kmh : float, default 50.0
        Positive fallback speed for edges without a usable ``maxspeed_kmh``
        or ``maxspeed`` value. Travel time is proportional to the part of the
        edge's length travelled and inversely proportional to its speed.
    max_snap_distance_m : float or None, default None
        Maximum distance to a driveable edge. Points farther away are excluded.
    return_paths : bool, default False
        Also return the selected road path for each start.

    Returns
    -------
    destination_indices, travel_times_s : np.ndarray
        Zero-based indices into ``destinations`` and travel times in seconds,
        both in start order. Unreachable starts have index -1 and time inf.
        Equal computed travel times use the lowest destination index.
    paths : list of tuple of np.ndarray or None
        Third result when ``return_paths=True``, in start order. Each path is
        a tuple of ``(n, 2)`` XY polylines in driving order, trimmed to the
        portions used. An empty tuple means the start and selected destination
        share a snapped node. An unreachable start has no path (``None``).

    Notes
    -----
    Direction follows ``oneway`` and roundabout tags. Normalized Overpass
    edges keep their stored orientation, including edges already reversed by
    the loader. Speeds are static and the graph models edge directions only.
    See ``docs/road-network-travel-time.md`` for the full input contract.
    """
    from shapely import length

    starts = _xy(starts, "starts")
    destinations = _xy(destinations, "destinations")
    if not np.isfinite(default_speed_kmh) or default_speed_kmh <= 0:
        raise ValueError("default_speed_kmh must be finite and positive.")
    if max_snap_distance_m is not None and (
        not np.isfinite(max_snap_distance_m) or max_snap_distance_m < 0
    ):
        raise ValueError("max_snap_distance_m must be finite and non-negative.")

    vertices, edges, lengths = _road_arrays(roads)
    selected = _drive_edges(roads, len(edges))
    if not len(selected) or not len(starts) or not len(destinations):
        results = np.full(len(starts), -1, dtype=np.intp), np.full(len(starts), np.inf)
        return (*results, [None] * len(starts)) if return_paths else results

    line_models = roads.linestrings
    if len(line_models) == len(edges):
        line_models = [line_models[i] for i in selected]
    else:
        line_models = []
    _validate_metric_frame(roads, line_models)
    edges = edges[selected]
    lines = _edge_lines(vertices, edges, line_models)
    lengths = lengths[selected] if len(lengths) else length(lines)
    speeds = np.array(
        [_edge_speed(roads.attributes, i, default_speed_kmh) for i in selected]
    )
    times = (lengths / speeds) * 3.6
    if not np.all(np.isfinite(times)):
        raise ValueError(
            "RoadNetwork lengths and speeds must yield finite travel times."
        )
    directions = [_edge_direction(roads.attributes, i) for i in selected]
    points = np.concatenate((starts, destinations))
    projections = _snap_points(lines, edges, points, max_snap_distance_m)
    predecessors, snapped_nodes = _reversed_graph(
        len(vertices), edges, times, directions, len(points), projections, return_paths
    )
    best_targets, best_times, next_steps = _fastest_destinations(
        predecessors, snapped_nodes[len(starts) :], return_paths
    )
    solutions = [
        min(
            ((best_times[node], best_targets[node], node) for node in nodes),
            default=(np.inf, -1, -1),
        )
        for nodes in snapped_nodes[: len(starts)]
    ]
    results = (
        np.array([target for _, target, _ in solutions], dtype=np.intp),
        np.array([time for time, _, _ in solutions]),
    )
    if next_steps is None:
        return results
    paths = [
        _path_coordinates(lines, next_steps, node) if target >= 0 else None
        for _, target, node in solutions
    ]
    return (*results, paths)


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


def _validate_metric_frame(roads, lines):
    from pyproj import CRS

    geometry = roads.multilinestrings
    collection = (geometry,) if geometry is not None else ()
    declarations = set()
    identity = np.eye(4)
    for model in chain((roads,), collection, lines):
        if not np.array_equal(model.transform.affine, identity):
            raise ValueError("RoadNetwork travel time requires identity transforms.")
        if model.transform.srs:
            declarations.add(model.transform.srs)
    if crs := getattr(roads, "crs", None):
        declarations.add(str(crs))
    crs_attribute = roads.attributes.get("crs")
    if isinstance(crs_attribute, str) and crs_attribute:
        declarations.add(crs_attribute)
    if not declarations and (context := getattr(roads, "dataset_context", None)):
        declarations.update(context.metadata.crs)
    if not declarations:
        return
    crs, *others = [CRS.from_user_input(value) for value in sorted(declarations)]
    if any(other != crs for other in others):
        raise ValueError("Conflicting CRS declarations on RoadNetwork or its geometry.")
    if not crs.is_projected or any(
        axis.unit_conversion_factor != 1 for axis in crs.axis_info[:2]
    ):
        raise ValueError("RoadNetwork travel time requires a projected metre CRS.")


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


def _drive_edges(roads, edge_count):
    attributes = roads.attributes
    routing_tags = (
        "maxspeed_kmh",
        "maxspeed",
        "oneway",
        "oneway_raw",
        "junction",
        "highway",
        *_ACCESS_TAGS["drive"],
    )
    for key in routing_tags:
        if key in attributes and np.shape(attributes[key]) != (edge_count,):
            raise ValueError(f"RoadNetwork {key} must have one value per edge.")
    if "highway" in attributes:
        mask = [_edge_allowed(attributes, i, "drive") for i in range(edge_count)]
        return np.flatnonzero(mask)
    return np.arange(edge_count)


def _edge_speed(attributes, index, default_speed):
    numeric = _tag(attributes, "maxspeed_kmh", index)
    try:
        speed = float(numeric) if numeric is not None else 0.0
    except ValueError:
        speed = 0.0
    if np.isfinite(speed) and speed > 0:
        return speed

    raw = _tag(attributes, "maxspeed", index)
    match = _SPEED.fullmatch(raw) if raw else None
    if match:
        speed = float(match[1]) * (1.609344 if match[2] == "mph" else 1.0)
        if np.isfinite(speed) and speed > 0:
            return speed
    return default_speed


def _edge_direction(attributes, index):
    direction = _tag(attributes, "oneway", index)
    raw = _tag(attributes, "oneway_raw", index)
    if raw in _BOTH or direction in _BOTH:
        return 0
    if direction in _REVERSE:
        return -1
    if direction in _FORWARD or raw in _FORWARD:
        return 1
    if raw in _REVERSE:
        return -1
    return int(_tag(attributes, "junction", index) == "roundabout")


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


def _snap_points(lines, edges, xy, max_distance):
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
    nondegenerate = length(matched) > 0
    fraction = line_locate_point(
        matched[nondegenerate],
        point_geometries[point_indices[nondegenerate]],
        normalized=True,
    )
    offsets[nondegenerate] = np.clip(fraction, 0.0, 1.0)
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


def _fastest_destinations(predecessors, destinations, return_paths):
    count = len(predecessors)
    travel_times = np.full(count, np.inf)
    targets = np.full(count, -1, dtype=np.intp)
    next_steps = [None] * count if return_paths else None
    queue = []
    for target, nodes in enumerate(destinations):
        for node in nodes:
            if targets[node] == -1:
                targets[node] = target
                travel_times[node] = 0.0
                queue.append((0.0, target, node))
    heapify(queue)

    # Search backwards from all destinations in one pass over the directed graph.
    while queue:
        time, target, node = heappop(queue)
        if (time, target) != (travel_times[node], targets[node]):
            continue
        for previous, cost, piece in predecessors[node]:
            total = time + cost
            if (total, target) < (travel_times[previous], targets[previous]):
                travel_times[previous], targets[previous] = total, target
                if next_steps is not None:
                    next_steps[previous] = (node, piece)
                heappush(queue, (total, target, previous))
    return targets, travel_times, next_steps


def _path_coordinates(lines, next_steps, node) -> _Path:
    from shapely.ops import substring

    coordinates = []
    while next_steps[node] is not None:
        node, (edge, start, end) = next_steps[node]
        line = lines[edge]
        if start == 0 and end == 1:
            piece = np.asarray(line.coords)
        elif start == 1 and end == 0:
            piece = np.asarray(line.coords)[::-1]
        else:
            piece = np.asarray(substring(line, start, end, normalized=True).coords)
        coordinates.append(piece)
    return tuple(coordinates)
