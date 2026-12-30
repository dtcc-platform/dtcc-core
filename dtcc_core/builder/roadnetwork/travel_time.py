"""Estimate car travel times to the fastest of a set of destinations."""

import re
from heapq import heapify, heappop, heappush
from itertools import chain

import numpy as np

from ...common.osm import implies_oneway
from ...model import RoadNetwork
from ..register import register_model_method
from ._topology import (
    _edge_lines,
    _reversed_graph,
    _road_arrays,
    _snap_points,
    _xy,
)
from .modes import _ACCESS_TAGS, _edge_allowed, _tag

_SPEED = re.compile(r"([0-9]+(?:\.[0-9]+)?)\s*(mph|km/h|kmh|kph)?")
_FORWARD = {"yes", "true", "1", "1.0"}
_REVERSE = {"-1", "-1.0", "reverse"}
_BOTH = {"no", "false", "0", "0.0"}
_JUNCTION_SNAP_DISTANCE_M = 0.01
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
        starts and ends at the projections. Projections within 1 cm along an
        edge from a junction use that junction.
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
    Direction follows ``oneway``, motorway and roundabout tags. Normalized Overpass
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
    projections = _snap_points(
        lines, edges, points, max_snap_distance_m, _JUNCTION_SNAP_DISTANCE_M
    )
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
    # A missing raw tag can accompany False in normalized Overpass data.
    if raw in _BOTH or (
        direction in _BOTH and (raw is not None or "oneway_raw" not in attributes)
    ):
        return 0
    if direction in _REVERSE:
        return -1
    if direction in _FORWARD or raw in _FORWARD:
        return 1
    if raw in _REVERSE:
        return -1
    return int(
        implies_oneway(
            _tag(attributes, "highway", index), _tag(attributes, "junction", index)
        )
    )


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
