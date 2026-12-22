"""Checks that a live dataset result still looks right, not just that it arrived.

Each ``check_*`` function takes a dataset result and the requested bbox and
returns a list of problems, each one sentence that says what changed, for
example ``"CRS is EPSG:4326, expected EPSG:3006"``. An empty list means the
result passed. The ranges are loose on purpose: they should survive normal
upstream updates, such as new buildings or another acquisition date, and
still catch a changed format, CRS or unit.

A result that records no CRS is checked by location alone: coordinates in
another CRS or unit do not overlap the requested EPSG:3006 bbox.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Mapping, Sequence
from typing import Any

import numpy as np

EXPECTED_CRS = "EPSG:3006"

# Heights in metres in the Gothenburg test bbox: ground and roofs are below
# 100 m today. Heights in feet or with a shifted datum fall outside.
GROUND_HEIGHT_RANGE = (-20.0, 130.0)
POINT_HEIGHT_RANGE = (-20.0, 200.0)

# ASPRS LAS classification codes; Lantmäteriet uses a subset.
LAS_CLASS_RANGE = (0, 63)
GROUND_CLASS = 2
NOISE_CLASSES = (7, 18)

# A DeSO code is four digits for the municipality, a letter A-C and four digits.
DESO_CODE = re.compile(r"^\d{4}[A-C]\d{4}$")

Bbox = Sequence[float]


def failure_message(problems: Sequence[str], upstream: str) -> str:
    """Join the problems into one line, problems first.

    The workflow's run summary shows only the first line of a failure,
    shortened to 200 characters, so what changed has to come first.
    """
    return f"{'; '.join(problems)} (upstream: {upstream})"


def crs_problems(found: str | None, what: str) -> list[str]:
    """Report a recorded CRS that is not EPSG:3006; an unrecorded one passes."""
    if not found:
        return []
    if str(found).strip().upper() != EXPECTED_CRS:
        return [f"{what} CRS is {found}, expected {EXPECTED_CRS}"]
    return []


def xy_bounds(bounds: Any) -> tuple[float, float, float, float] | None:
    """Return ``(xmin, ymin, xmax, ymax)`` from a Bounds or a 4/6-value tuple."""
    if bounds is None:
        return None
    if hasattr(bounds, "xmin"):
        return (bounds.xmin, bounds.ymin, bounds.xmax, bounds.ymax)
    values = [float(value) for value in bounds]
    if len(values) == 6:
        return (values[0], values[1], values[3], values[4])
    if len(values) == 4:
        return tuple(values)
    return None


def points_bounds(points: np.ndarray) -> tuple[float, float, float, float] | None:
    """Return the xy bounds of an ``(n, 2+)`` coordinate array."""
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[0] == 0 or points.shape[1] < 2:
        return None
    return (
        float(points[:, 0].min()),
        float(points[:, 1].min()),
        float(points[:, 0].max()),
        float(points[:, 1].max()),
    )


def _fmt_box(box: Sequence[float]) -> str:
    return "(" + ", ".join(f"{value:.7g}" for value in box) + ")"


def location_problems(bounds: Any, bbox: Bbox, what: str) -> list[str]:
    """Report bounds that are missing or do not overlap the requested bbox."""
    box = xy_bounds(bounds)
    if box is None or not all(np.isfinite(box)):
        return [f"{what} has no finite bounds"]
    xmin, ymin, xmax, ymax = box
    bxmin, bymin, bxmax, bymax = bbox[:4]
    if xmax < bxmin or xmin > bxmax or ymax < bymin or ymin > bymax:
        return [
            f"{what} at {_fmt_box(box)}, outside bbox {_fmt_box(bbox[:4])}: "
            "CRS or unit changed?"
        ]
    return []


def count_problems(count: int, low: int, high: int, what: str) -> list[str]:
    """Report a count outside ``[low, high]``."""
    if not low <= count <= high:
        return [f"{count} {what}, expected {low} to {high} for this bbox"]
    return []


def range_problems(
    values: Iterable[Any], low: float, high: float, what: str, unit: str = ""
) -> list[str]:
    """Report values that are all missing or fall outside ``[low, high]``."""
    array = np.asarray(
        [np.nan if value is None else value for value in values], dtype=float
    ).ravel()
    finite = array[np.isfinite(array)]
    suffix = f" {unit}" if unit else ""
    if finite.size == 0:
        return [f"no finite {what} values"]
    vmin, vmax = float(finite.min()), float(finite.max())
    if vmin < low or vmax > high:
        return [
            f"{what} range {vmin:g} to {vmax:g}{suffix} is outside the expected "
            f"{low:g} to {high:g}{suffix}"
        ]
    return []


def _has_type(value: Any, types: type | tuple[type, ...]) -> bool:
    """``isinstance``, except that a bool is not taken for a number."""
    if isinstance(value, (bool, np.bool_)):
        allowed = types if isinstance(types, tuple) else (types,)
        return bool in allowed
    return isinstance(value, types)


def field_problems(
    records: Sequence[Mapping[str, Any]],
    fields: Mapping[str, type | tuple[type, ...]],
    what: str,
    *,
    nullable: Iterable[str] = (),
) -> list[str]:
    """Report fields missing from a record or holding a value of another type."""
    nullable = set(nullable)
    problems = []
    for name, types in fields.items():
        missing = sum(1 for record in records if name not in record)
        if missing:
            problems.append(
                f"field {name!r} missing from {missing} of {len(records)} {what}"
            )
            continue
        wrong = sorted(
            {
                type(record[name]).__name__
                for record in records
                if not _has_type(record[name], types)
                and not (record[name] is None and name in nullable)
            }
        )
        if wrong:
            expected = (
                types.__name__
                if isinstance(types, type)
                else " or ".join(t.__name__ for t in types)
            )
            problems.append(
                f"field {name!r} on {what} has type {', '.join(wrong)}, "
                f"expected {expected}"
            )
    return problems


def column_problems(
    columns: Mapping[str, Any],
    fields: Mapping[str, type | tuple[type, ...]],
    length: int,
    what: str,
) -> list[str]:
    """Report per-item attribute columns that are missing, short or mistyped."""
    problems = []
    for name, types in fields.items():
        if name not in columns:
            problems.append(f"field {name!r} missing from {what}")
            continue
        column = list(columns[name])
        if len(column) != length:
            problems.append(
                f"field {name!r} has {len(column)} values for {length} {what}"
            )
            continue
        problems += field_problems(
            [{name: value} for value in column], {name: types}, what
        )
    return problems


NUMBER = (int, float, np.integer, np.floating)


# --- Per-dataset checks -----------------------------------------------------


def check_point_cloud(pc: Any, bbox: Bbox) -> list[str]:
    """LiDAR points: location, count, heights and classification codes."""
    points = np.asarray(pc.points)
    problems = crs_problems(pc.transform.srs, "point cloud")
    problems += location_problems(points_bounds(points), bbox, "points")
    problems += count_problems(len(points), 10_000, 2_000_000, "points")
    classes = np.asarray(pc.classification)
    if len(classes) != len(points):
        problems.append(f"{len(classes)} classification codes for {len(points)} points")
    else:
        # Noise returns (birds, clouds) can sit far above the ground.
        kept = ~np.isin(classes, NOISE_CLASSES)
        if kept.any():
            problems += range_problems(
                points[kept, 2], *POINT_HEIGHT_RANGE, "point height", "m"
            )
        problems += range_problems(classes, *LAS_CLASS_RANGE, "classification code")
        if GROUND_CLASS not in set(classes.tolist()):
            problems.append(f"no ground points (class {GROUND_CLASS})")
    return problems


def _footprint_area(vertices: np.ndarray) -> float:
    x, y = vertices[:, 0], vertices[:, 1]
    return 0.5 * abs(float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


def check_footprints(fc: Any, bbox: Bbox, count: tuple[int, int]) -> list[str]:
    """Footprint polygons: CRS, location, count and footprint area."""
    footprints = list(fc)
    problems = []
    for srs in sorted({fp.transform.srs for fp in footprints if fp.transform.srs}):
        problems += crs_problems(srs, "footprint")
    problems += location_problems(fc.bounds, bbox, "footprints")
    problems += count_problems(len(footprints), *count, "footprints")
    problems += range_problems(
        [_footprint_area(np.asarray(fp.vertices)) for fp in footprints],
        1.0,
        50_000.0,
        "footprint area",
        "m²",
    )
    return problems


BUILDING_FIELDS = {
    "objektidentitet": str,
    "andamal1": str,
    "ground_height": NUMBER,
    "estimated_height": NUMBER,
}


def check_building_list(buildings: Sequence[Any], bounds: Any, bbox: Bbox) -> list[str]:
    """Buildings: location, count, the Lantmäteriet fields and heights."""
    records = [building.attributes for building in buildings]
    problems = location_problems(bounds, bbox, "buildings")
    problems += count_problems(len(buildings), 3, 300, "buildings")
    problems += field_problems(records, BUILDING_FIELDS, "buildings")
    if not problems:
        problems += range_problems(
            [record["estimated_height"] for record in records],
            2.0,
            200.0,
            "building height",
            "m",
        )
        problems += range_problems(
            [record["ground_height"] for record in records],
            *GROUND_HEIGHT_RANGE,
            "building ground height",
            "m",
        )
    return problems


def check_buildings(bc: Any, bbox: Bbox) -> list[str]:
    return check_building_list(list(bc), bc.bounds, bbox)


def check_city(city: Any, bbox: Bbox) -> list[str]:
    """City: its buildings as for ``buildings``, plus a terrain."""
    problems = crs_problems(city.transform.srs, "city")
    problems += check_building_list(city.buildings, city.bounds, bbox)
    if city.terrain is None or not city.terrain.geometry:
        problems.append("city terrain has no raster or mesh")
    return problems


def check_terrain_mesh(mesh: Any, bbox: Bbox) -> list[str]:
    """Terrain mesh: location, size and ground heights."""
    vertices = np.asarray(mesh.vertices)
    problems = crs_problems(mesh.transform.srs, "terrain mesh")
    problems += location_problems(points_bounds(vertices), bbox, "terrain mesh")
    problems += count_problems(len(mesh.faces), 100, 1_000_000, "terrain faces")
    if len(vertices):
        problems += range_problems(
            vertices[:, 2], *GROUND_HEIGHT_RANGE, "terrain height", "m"
        )
    return problems


def check_trees(trees: Any, bbox: Bbox) -> list[str]:
    """Trees: location, count, tree heights and crown radii."""
    items = list(trees)
    problems = location_problems(trees.bounds, bbox, "trees")
    problems += count_problems(len(items), 20, 20_000, "trees")
    problems += range_problems(
        [tree.height for tree in items], 1.0, 80.0, "tree height", "m"
    )
    problems += range_problems(
        [tree.crown_radius for tree in items], 0.3, 30.0, "crown radius", "m"
    )
    return problems


ROAD_FIELDS = {
    "osm_way_id": NUMBER,
    "highway": str,
    "space_syntax_integration": NUMBER,
}


def check_road_network(roads: Any, bbox: Bbox) -> list[str]:
    """Road network: CRS, location, edge count, OSM and space syntax fields."""
    vertices = np.asarray(roads.vertices)
    edges = len(roads.edges)
    problems = crs_problems(roads.transform.srs, "road network")
    problems += location_problems(points_bounds(vertices), bbox, "road vertices")
    problems += count_problems(edges, 10, 5_000, "road edges")
    problems += column_problems(roads.attributes, ROAD_FIELDS, edges, "road edges")
    if not problems:
        problems += range_problems(
            roads.attributes["space_syntax_integration"],
            0.0,
            1_000_000.0,
            "space syntax integration",
        )
    return problems


DESO_FIELDS = {"desokod": str, "population_total": NUMBER}


def check_deso(deso: Any, bbox: Bbox) -> list[str]:
    """DeSO areas: CRS, location, area codes and population counts."""
    areas = deso.areas
    records = [area.attributes for area in areas]
    problems = crs_problems(deso.transform.srs, "DeSO")
    problems += location_problems(deso.bounds, bbox, "DeSO areas")
    problems += count_problems(len(areas), 1, 20, "DeSO areas")
    # SCB suppresses some values (stored as None), so one published value is
    # enough; field_problems accepts None for population_total.
    problems += field_problems(
        records, DESO_FIELDS, "DeSO areas", nullable=["population_total"]
    )
    if not problems:
        bad_codes = sorted(
            record["desokod"]
            for record in records
            if not DESO_CODE.match(record["desokod"])
        )
        if bad_codes:
            problems.append(
                f"DeSO codes {bad_codes} do not look like 1480C1234 (municipality, "
                "letter A-C, number)"
            )
        problems += range_problems(
            [record["population_total"] for record in records],
            0.0,
            20_000.0,
            "DeSO population",
            "persons",
        )
    return problems


def _raster_bounds(raster: Any) -> tuple[float, float, float, float]:
    rows, cols = raster.data.shape[:2]
    x0, y0 = raster.georef * (0, 0)
    x1, y1 = raster.georef * (cols, rows)
    return (min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1))


def check_built_up(raster: Any, bbox: Bbox) -> list[str]:
    """GHSL built-up surface: CRS, location, m² per 100 m cell."""
    problems = crs_problems(raster.crs, "built-up raster")
    problems += location_problems(_raster_bounds(raster), bbox, "built-up raster")
    problems += range_problems(
        raster.data, 0.0, 10_000.0, "built-up surface per 100 m cell", "m²"
    )
    if not problems and not np.nanmax(raster.data) > 0:
        problems.append("built-up surface is 0 everywhere in central Gothenburg")
    return problems


def check_satellite_imagery(raster: Any, bbox: Bbox) -> list[str]:
    """RGBA imagery: CRS, location, uint8 bands, and an image that is not flat."""
    data = np.asarray(raster.data)
    problems = crs_problems(raster.crs, "satellite raster")
    problems += location_problems(_raster_bounds(raster), bbox, "satellite raster")
    if data.ndim != 3 or data.shape[2] != 4:
        return [*problems, f"image has shape {data.shape}, expected (rows, cols, 4)"]
    if data.dtype != np.uint8:
        problems.append(f"image is {data.dtype}, expected uint8")
    if not (data[..., 3] > 0).any():
        problems.append("alpha band is 0 everywhere: no pixel holds imagery")
    colours = _flat_colours(data)
    if colours is not None and not _near_white(colours):
        problems.append(
            f"image has only {len(colours)} distinct colours, for example "
            f"{tuple(int(v) for v in colours[0])}: a placeholder, not imagery"
        )
    return problems


# A flat image this bright is cloud or snow; darker flat images are placeholders.
NEAR_WHITE = 200


def _flat_colours(data: np.ndarray) -> np.ndarray | None:
    """Return the colours of the visible pixels if fewer than 10, else None.

    Transparent pixels, which the mosaic fills with black, are left out.
    """
    if data.ndim != 3 or data.shape[2] < 3:
        return None
    visible = data[..., 3] > 0 if data.shape[2] > 3 else np.ones(data.shape[:2], bool)
    if not visible.any():
        return None
    colours = np.unique(data[..., :3][visible], axis=0)
    return colours if len(colours) < 10 else None


def _near_white(colours: np.ndarray) -> bool:
    return bool((colours >= NEAR_WHITE).all())


def flat_satellite_image(raster: Any) -> str | None:
    """Return why the image cannot be judged when it is almost one near-white colour.

    Cloud or snow over the small bbox gives such an image even in a mostly
    clear scene, so the live case skips with this reason instead of failing.
    A flat image of any darker colour is a placeholder, and
    ``check_satellite_imagery`` fails it.
    """
    colours = _flat_colours(np.asarray(raster.data))
    if colours is None or not _near_white(colours):
        return None
    return (
        f"image has only {len(colours)} distinct near-white colours, for example "
        f"{tuple(int(v) for v in colours[0])}: cloud or snow over the bbox"
    )


def assert_looks_right(problems: Sequence[str], upstream: str) -> None:
    """Fail with every problem on the first line of the message."""
    assert not problems, failure_message(problems, upstream)
