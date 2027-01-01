"""Offline tests for the live dataset checks in ``tests/datasets/live/live_checks``.

Each check gets a small hand-made result that looks like the live one and
must pass, then copies broken in one way that must fail with a message naming
what changed. A check that cannot fail shows up here without the network.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
import pytest
from affine import Affine

from dtcc_core.model import (
    Building,
    BuildingCollection,
    City,
    DeSO,
    FootprintCollection,
    GeometryType,
    Mesh,
    Object,
    PointCloud,
    Raster,
    RoadNetwork,
    Surface,
    Terrain,
    Tree,
    TreeCollection,
)
from dtcc_core.model.geometry.transform import Transform
from tests.datasets.live import live_checks as checks

BBOX = (319_700.0, 6_397_800.0, 319_900.0, 6_398_000.0)
X0, Y0 = 319_750.0, 6_397_850.0
LONLAT = (11.97, 57.70)


def _square(x: float, y: float, size: float = 10.0) -> np.ndarray:
    return np.array(
        [[x, y, 0.0], [x + size, y, 0.0], [x + size, y + size, 0.0], [x, y + size, 0.0]]
    )


def _point_cloud() -> PointCloud:
    rng = np.random.default_rng(0)
    xy = rng.uniform(BBOX[:2], BBOX[2:], size=(20_000, 2))
    points = np.column_stack([xy, rng.uniform(45.0, 90.0, len(xy))])
    classes = np.where(np.arange(len(points)) % 2, 1, 2).astype(np.uint8)
    return PointCloud(points=points, classification=classes)


def _footprints() -> FootprintCollection:
    return FootprintCollection(
        footprints=[
            Surface(
                vertices=_square(X0 + 20 * i, Y0), transform=Transform(srs="epsg:3006")
            )
            for i in range(6)
        ]
    )


def _building_attributes(i: int) -> dict[str, Any]:
    return {
        "objektidentitet": f"id-{i}",
        "andamal1": "Bostad; Flerfamiljshus",
        "ground_height": np.float64(48.0),
        "estimated_height": np.float64(15.0 + i),
    }


def _buildings_list() -> list[Building]:
    buildings = []
    for i in range(5):
        building = Building(attributes=_building_attributes(i))
        building.add_geometry(
            Surface(vertices=_square(X0 + 20 * i, Y0)), GeometryType.LOD0
        )
        buildings.append(building)
    return buildings


def _buildings() -> BuildingCollection:
    return BuildingCollection(buildings=_buildings_list())


def _grid_mesh(z: float = 50.0) -> Mesh:
    xs, ys = np.meshgrid(
        np.linspace(BBOX[0], BBOX[2], 11), np.linspace(BBOX[1], BBOX[3], 11)
    )
    vertices = np.column_stack([xs.ravel(), ys.ravel(), np.full(xs.size, z)])
    faces = []
    for row in range(10):
        for col in range(10):
            a = row * 11 + col
            faces += [[a, a + 1, a + 12], [a, a + 12, a + 11]]
    return Mesh(vertices=vertices, faces=np.array(faces))


def _city() -> City:
    city = City()
    city.add_buildings(_buildings_list())
    terrain = Terrain()
    terrain.add_geometry(_grid_mesh(), GeometryType.MESH)
    city.add_terrain(terrain)
    return city


def _trees() -> TreeCollection:
    return TreeCollection(
        trees=[
            Tree(
                position=np.array([X0 + 5 * i, Y0, 50.0]), height=12.0, crown_radius=3.0
            )
            for i in range(25)
        ]
    )


def _road_network() -> RoadNetwork:
    vertices = np.array([[X0 + 10 * i, Y0] for i in range(13)], dtype=float)
    edges = np.array([[i, i + 1] for i in range(12)])
    attributes = {
        "osm_way_id": [1000 + i for i in range(12)],
        "highway": ["residential"] * 12,
        "space_syntax_integration": [float(i) for i in range(12)],
    }
    return RoadNetwork(
        vertices=vertices,
        edges=edges,
        attributes=attributes,
        transform=Transform(srs="epsg:3006"),
    )


def _deso() -> DeSO:
    deso = DeSO(transform=Transform(srs="EPSG:3006"))
    for code, population in (("1480C1234", 1618.0), ("1480C1235", None)):
        area = Object(attributes={"desokod": code, "population_total": population})
        area.add_geometry(Surface(vertices=_square(X0, Y0, 300.0)), GeometryType.LOD0)
        deso.add_child(area)
    return deso


def _built_up() -> Raster:
    return Raster(
        data=np.array([[1468.1, 4144.4], [2500.0, 3000.0]], dtype=np.float32),
        georef=Affine(100.0, 0.0, BBOX[0], 0.0, -100.0, BBOX[3]),
        crs="EPSG:3006",
    )


def _satellite() -> Raster:
    rng = np.random.default_rng(1)
    data = rng.integers(0, 200, size=(20, 20, 4), dtype=np.uint8)
    data[..., 3] = 255
    return Raster(
        data=data,
        georef=Affine(10.0, 0.0, BBOX[0], 0.0, -10.0, BBOX[3]),
        crs="EPSG:3006",
    )


def _footprint_check(fc, bbox):
    return checks.check_footprints(fc, bbox, (5, 300))


GOOD: dict[str, tuple[Callable[[], Any], Callable[[Any, Any], list[str]]]] = {
    "point_cloud": (_point_cloud, checks.check_point_cloud),
    "footprints": (_footprints, _footprint_check),
    "buildings": (_buildings, checks.check_buildings),
    "city": (_city, checks.check_city),
    "terrain_mesh": (_grid_mesh, checks.check_terrain_mesh),
    "trees": (_trees, checks.check_trees),
    "road_network": (_road_network, checks.check_road_network),
    "deso": (_deso, checks.check_deso),
    "built_up": (_built_up, checks.check_built_up),
    "satellite": (_satellite, checks.check_satellite_imagery),
}


@pytest.mark.parametrize("name", GOOD)
def test_a_result_that_looks_right_passes(name):
    make, check = GOOD[name]
    assert check(make(), BBOX) == []


def _move_points_to_lonlat(pc):
    pc.points[:, :2] = LONLAT
    return pc


def _heights_in_millimetres(pc):
    pc.points[:, 2] *= 1000
    return pc


def _no_ground(pc):
    pc.classification[:] = 1
    return pc


def _short_classification(pc):
    pc.classification = pc.classification[:10]
    return pc


def _point_cloud_in_wgs84(pc):
    pc.transform = Transform(srs="EPSG:4326")
    return pc


def _footprints_in_wgs84(fc):
    for fp in fc.footprints:
        fp.transform = Transform(srs="EPSG:4326")
    return fc


def _tiny_footprints(fc):
    for fp in fc.footprints:
        fp.vertices = _square(X0, Y0, 0.01)
    return fc


def _drop_building_field(bc):
    for building in bc.buildings:
        del building.attributes["andamal1"]
    return bc


def _height_as_text(bc):
    for building in bc.buildings:
        building.attributes["estimated_height"] = "15"
    return bc


def _height_in_centimetres(bc):
    for building in bc.buildings:
        building.attributes["estimated_height"] *= 100
    return bc


def _city_without_terrain(city):
    city.terrain.geometry.clear()
    return city


def _mesh_in_millimetres(mesh):
    mesh.vertices[:, 2] *= 1000
    return mesh


def _trees_in_centimetres(trees):
    for tree in trees.trees:
        tree.height *= 100
    return trees


def _too_few_trees(trees):
    trees.trees = trees.trees[:3]
    return trees


def _drop_highway(roads):
    del roads.attributes["highway"]
    return roads


def _short_osm_ids(roads):
    roads.attributes["osm_way_id"] = roads.attributes["osm_way_id"][:5]
    return roads


def _roads_in_wgs84(roads):
    roads.transform = Transform(srs="EPSG:4326")
    return roads


def _bad_deso_code(deso):
    deso.areas[0].attributes["desokod"] = "1480X1234"
    return deso


def _no_population(deso):
    for area in deso.areas:
        area.attributes["population_total"] = None
    return deso


def _population_as_text(deso):
    deso.areas[0].attributes["population_total"] = "1618"
    return deso


def _built_up_zero(raster):
    raster.data[:] = 0
    return raster


def _built_up_in_cm2(raster):
    raster.data *= 10_000
    return raster


def _built_up_in_wgs84(raster):
    raster.crs = "EPSG:4326"
    raster.georef = Affine(0.001, 0.0, LONLAT[0], 0.0, -0.001, LONLAT[1])
    return raster


def _white_image(raster):
    raster.data[:] = 255
    return raster


def _black_image(raster):
    raster.data[..., :3] = 0
    return raster


def _heights_in_feet(pc):
    pc.points[:, 2] *= 3.28084
    return pc


def _mesh_in_feet(mesh):
    mesh.vertices[:, 2] *= 3.28084
    return mesh


def _transparent_image(raster):
    raster.data[..., 3] = 0
    return raster


def _float_image(raster):
    raster.data = raster.data.astype(np.float32)
    return raster


def _three_bands(raster):
    raster.data = raster.data[..., :3]
    return raster


WRONG = [
    (
        "point_cloud",
        _move_points_to_lonlat,
        "outside bbox (319700, 6397800, 319900, 6398000): CRS or unit changed?",
    ),
    ("point_cloud", _heights_in_millimetres, "point height range"),
    ("point_cloud", _no_ground, "no ground points (class 2)"),
    ("point_cloud", _short_classification, "10 classification codes for 20000 points"),
    ("point_cloud", _point_cloud_in_wgs84, "CRS is EPSG:4326, expected EPSG:3006"),
    ("footprints", _footprints_in_wgs84, "footprint CRS is EPSG:4326"),
    ("footprints", _tiny_footprints, "footprint area range"),
    ("buildings", _drop_building_field, "field 'andamal1' missing from 5 of 5"),
    (
        "buildings",
        _height_as_text,
        "field 'estimated_height' on buildings has type str",
    ),
    ("buildings", _height_in_centimetres, "building height range"),
    ("city", _city_without_terrain, "city terrain has no raster or mesh"),
    ("terrain_mesh", _mesh_in_millimetres, "terrain height range"),
    ("trees", _trees_in_centimetres, "tree height range"),
    ("trees", _too_few_trees, "3 trees, expected 20 to 20000"),
    ("road_network", _drop_highway, "field 'highway' missing from road edges"),
    ("road_network", _short_osm_ids, "field 'osm_way_id' has 5 values for 12"),
    ("road_network", _roads_in_wgs84, "road network CRS is EPSG:4326"),
    ("deso", _bad_deso_code, "DeSO codes ['1480X1234']"),
    ("deso", _no_population, "no finite DeSO population values"),
    (
        "deso",
        _population_as_text,
        "field 'population_total' on DeSO areas has type str",
    ),
    ("built_up", _built_up_zero, "0 everywhere"),
    ("built_up", _built_up_in_cm2, "built-up surface per 100 m cell range"),
    ("built_up", _built_up_in_wgs84, "built-up raster CRS is EPSG:4326"),
    ("satellite", _transparent_image, "alpha band is 0 everywhere"),
    ("satellite", _black_image, "only 1 distinct colours, for example (0, 0, 0)"),
    ("point_cloud", _heights_in_feet, "point height range"),
    ("terrain_mesh", _mesh_in_feet, "terrain height range"),
    ("satellite", _float_image, "image is float32, expected uint8"),
    ("satellite", _three_bands, "expected (rows, cols, 4)"),
]


@pytest.mark.parametrize(
    ("name", "break_it", "message"),
    WRONG,
    ids=[f"{name}-{fn.__name__.strip('_')}" for name, fn, _ in WRONG],
)
def test_a_result_broken_in_one_way_fails_with_a_message_naming_it(
    name, break_it, message
):
    make, check = GOOD[name]
    problems = check(break_it(make()), BBOX)
    assert any(message in problem for problem in problems), problems


def test_a_result_that_records_no_crs_is_checked_by_location():
    assert checks.crs_problems("", "points") == []
    assert checks.crs_problems(None, "points") == []
    assert checks.crs_problems("epsg:3006", "points") == []


def test_six_value_bounds_are_read_by_their_horizontal_corners():
    assert checks.xy_bounds((1, 2, 3, 4, 5, 6)) == (1, 2, 4, 5)
    assert (
        checks.location_problems(
            (319_750, 6_397_850, 0, 319_760, 6_397_860, 9), BBOX, "x"
        )
        == []
    )


def test_every_live_case_has_a_check():
    from tests.datasets.live.test_datasets_live import CASES

    assert all(callable(case.check) for case in CASES)


def test_a_flat_satellite_image_is_inconclusive_not_failed():
    assert checks.flat_satellite_image(_satellite()) is None
    white = _white_image(_satellite())
    reason = checks.flat_satellite_image(white)
    assert "only 1 distinct near-white colours, for example (255, 255, 255)" in reason
    assert checks.check_satellite_imagery(white, BBOX) == []
    assert checks.flat_satellite_image(_black_image(_satellite())) is None


def _run_satellite_case(monkeypatch, raster):
    import dtcc_core.datasets as datasets
    from tests.datasets.live import test_datasets_live as live

    (case,) = [case for case in live.CASES if case.dataset == "satellite_imagery"]
    monkeypatch.setattr(datasets, "satellite_imagery", lambda **kwargs: raster)
    live.test_dataset_live(case)


def test_the_satellite_case_skips_a_white_image(monkeypatch):
    with pytest.raises(pytest.skip.Exception, match="near-white"):
        _run_satellite_case(monkeypatch, _white_image(_satellite()))


def test_the_satellite_case_fails_a_white_image_that_is_wrong_otherwise(monkeypatch):
    white = _white_image(_satellite())
    white.crs = "EPSG:4326"
    with pytest.raises(AssertionError, match="CRS is EPSG:4326"):
        _run_satellite_case(monkeypatch, white)


def test_the_satellite_case_passes_imagery(monkeypatch):
    _run_satellite_case(monkeypatch, _satellite())


def test_transparent_edges_do_not_count_as_a_colour():
    cloud = _white_image(_satellite())
    cloud.data[:, :5] = 0
    assert "near-white" in checks.flat_satellite_image(cloud)
    assert checks.check_satellite_imagery(cloud, BBOX) == []


def test_a_noise_point_far_above_the_ground_does_not_fail_the_heights():
    pc = _point_cloud()
    pc.points[0, 2] = 2_000.0
    pc.classification[0] = 7
    assert checks.check_point_cloud(pc, BBOX) == []
    pc.classification[0] = 1
    assert any("point height range" in p for p in checks.check_point_cloud(pc, BBOX))


def test_a_number_field_that_turns_boolean_fails():
    roads = _road_network()
    roads.attributes["osm_way_id"] = [True] * 12
    problems = checks.check_road_network(roads, BBOX)
    assert any("'osm_way_id' on road edges has type bool" in p for p in problems)


def test_the_run_summary_shows_what_changed(tmp_path):
    """A failed check reaches the workflow's run summary with its problems.

    The case runs ``assert_looks_right``, the assertion the live cases use, in
    a separate pytest run that writes the JUnit report the workflow reads.
    """
    import importlib.util
    import os
    import subprocess
    import sys
    from pathlib import Path

    root = Path(__file__).resolve().parents[2]
    problems = checks.check_point_cloud(_point_cloud_in_wgs84(_point_cloud()), BBOX)
    problems += ["field 'andamal1' missing from 18 of 18 buildings"]
    case = tmp_path / "test_case.py"
    case.write_text(
        "from tests.datasets.live.live_checks import assert_looks_right\n\n\n"
        "def test_dataset_live():\n"
        f"    assert_looks_right({problems!r}, 'LM')\n",
        encoding="utf-8",
    )
    report = tmp_path / "live-results.xml"
    subprocess.run(
        [
            sys.executable,
            "-m",
            "pytest",
            "-q",
            "-p",
            "no:cacheprovider",
            str(case),
            f"--junitxml={report}",
            f"--rootdir={tmp_path}",
        ],
        cwd=tmp_path,
        env={**os.environ, "PYTHONPATH": str(root)},
        capture_output=True,
        check=False,
        timeout=120,
    )

    script = root / "scripts/summarize_live_tests.py"
    spec = importlib.util.spec_from_file_location("summarize_live_tests", script)
    summarizer = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(summarizer)
    rows = [
        line
        for line in summarizer.summarize(report).splitlines()
        if "test_dataset_live" in line
    ]
    assert len(rows) == 1 and "❌" in rows[0], rows
    row = rows[0]
    assert "point cloud CRS is EPSG:4326, expected EPSG:3006" in row
    assert "field 'andamal1' missing from 18 of 18 buildings" in row
