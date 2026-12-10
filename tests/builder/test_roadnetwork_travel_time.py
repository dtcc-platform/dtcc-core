import numpy as np
import pytest

from dtcc_core.builder.roadnetwork import car_travel_time
from dtcc_core.model import GeometryType, LineString, MultiLineString, RoadNetwork


def test_car_travel_time_prefers_faster_road_and_reports_unreachable():
    roads = RoadNetwork(
        vertices=np.array([[0, 0], [0, 300], [1000, 0], [0, 1000], [200, 1000]]),
        edges=np.array([[0, 1], [0, 2], [3, 4]]),
        length=np.array([300, 1000, 200]),
        attributes={"maxspeed_kmh": [15, 100, 50]},
    )
    destinations = [(0, 300), (1000, 0)]
    indices, seconds, paths = roads.car_travel_time(
        [(0, 5), (1000, 30), (100, 1000)], destinations, return_paths=True
    )

    np.testing.assert_array_equal(indices, [1, 1, -1])
    np.testing.assert_allclose(seconds, [37.2, 0, np.inf])
    np.testing.assert_allclose(paths[0], [[[0, 5], [0, 0]], [[0, 0], [1000, 0]]])
    assert paths[1:] == [(), None]
    near_indices, near_seconds = car_travel_time(roads, [(0, 5)], destinations[:1])
    np.testing.assert_array_equal(near_indices, [0])
    np.testing.assert_allclose(near_seconds, [70.8])
    np.testing.assert_array_equal(roads.edges, [[0, 1], [0, 2], [3, 4]])


@pytest.mark.parametrize(
    "tags, expected",
    [
        ({"oneway": [True]}, [30, np.inf]),
        ({"oneway": ["-1"]}, [np.inf, 30]),
        ({"oneway_raw": ["-1"]}, [np.inf, 30]),
        ({"oneway": [True], "oneway_raw": ["-1"]}, [30, np.inf]),
        ({"junction": ["roundabout"]}, [30, np.inf]),
        ({"highway": ["motorway"]}, [30, np.inf]),
        (
            {"highway": ["motorway"], "oneway": [False], "oneway_raw": [None]},
            [30, np.inf],
        ),
        ({"highway": ["motorway"], "oneway": [False]}, [30, 30]),
        ({"highway": ["motorway"], "oneway_raw": ["no"]}, [30, 30]),
        ({"highway": ["motorway_link"]}, [30, 30]),
        (
            {"oneway": [True], "oneway_raw": ["no"], "junction": ["roundabout"]},
            [30, 30],
        ),
        ({"oneway": [False]}, [30, 30]),
    ],
)
def test_car_travel_time_on_parts_of_one_way_edges(tags, expected):
    roads = RoadNetwork(
        vertices=np.array([[0, 0], [1000, 0]]),
        edges=np.array([[0, 1]]),
        attributes={"maxspeed_kmh": [36], **tags},
    )
    starts = [(200, 4), (800, -4)]
    indices, seconds, paths = roads.car_travel_time(
        starts, [(500, 3)], return_paths=True
    )

    np.testing.assert_array_equal(indices, np.where(np.isfinite(expected), 0, -1))
    np.testing.assert_allclose(seconds, expected)
    for (x, _), path, time in zip(starts, paths, expected, strict=True):
        if np.isfinite(time):
            np.testing.assert_allclose(path, [[[x, 0], [500, 0]]])
        else:
            assert path is None


@pytest.mark.parametrize("stored_length, expected", [(600, 22), (None, 11)])
def test_car_travel_time_uses_full_polyline_and_stored_length(stored_length, expected):
    roads = RoadNetwork(
        vertices=np.array([[0, 0], [100, 0]]),
        edges=np.array([[0, 1]]),
        length=np.array([] if stored_length is None else [stored_length]),
        attributes={"maxspeed_kmh": [36]},
    )
    line = LineString(vertices=np.array([[0, 0], [0, 100], [100, 100], [100, 0]]))
    roads.add_geometry(
        MultiLineString(linestrings=[line]), GeometryType.MULTILINESTRING
    )

    indices, seconds, paths = roads.car_travel_time(
        [(1, 30, 200), (1, 30, 0)],
        [(40, 102)],
        max_snap_distance_m=2,
        return_paths=True,
    )
    np.testing.assert_array_equal(indices, [0, 0])
    np.testing.assert_allclose(seconds, [expected, expected])
    np.testing.assert_allclose(paths, [[[[0, 30], [0, 100], [40, 100]]]] * 2)


@pytest.mark.parametrize(
    "tags, expected",
    [
        ({"maxspeed": ["10 mph"]}, 22.3693629),
        ({"maxspeed": ["36 km/h"], "maxspeed_kmh": [np.nan]}, 10),
        ({"maxspeed": ["10 mph"], "maxspeed_kmh": [72]}, 5),
        ({"maxspeed": ["signals"], "maxspeed_kmh": [None]}, 18),
        ({"maxspeed": ["-20"], "maxspeed_kmh": [0]}, 18),
        ({"maxspeed": ["0"], "maxspeed_kmh": [np.inf]}, 18),
        ({}, 18),
    ],
)
def test_car_travel_time_speed_tags_and_custom_fallback(tags, expected):
    roads = RoadNetwork(
        vertices=np.array([[0, 0], [100, 0]]), edges=np.array([[0, 1]]), attributes=tags
    )
    indices, seconds = roads.car_travel_time([(0, 0)], [(100, 0)], default_speed_kmh=20)

    np.testing.assert_array_equal(indices, [0])
    np.testing.assert_allclose(seconds, [expected], rtol=1e-7)


def test_car_travel_time_filters_osm_edges_before_snapping():
    roads = RoadNetwork(
        vertices=np.array([[0, 0], [100, 0], [0, 5], [100, 5], [0, 3], [100, 3]]),
        edges=np.array([[0, 1], [2, 3], [4, 5]]),
        attributes={
            "crs": "EPSG:3006",
            "highway": ["residential", "cycleway", "residential"],
            "vehicle": [None, None, "no"],
            "maxspeed_kmh": [36, 36, 36],
        },
    )
    indices, seconds = roads.car_travel_time(
        [(0, 4), (0, 10)], [(100, 4), (100, 7)], max_snap_distance_m=5
    )

    np.testing.assert_array_equal(indices, [0, -1])
    np.testing.assert_allclose(seconds, [10, np.inf])
    indices, seconds = roads.car_travel_time(
        [(0, 0)], [(100, 6)], max_snap_distance_m=5
    )
    np.testing.assert_array_equal(indices, [-1])
    np.testing.assert_allclose(seconds, [np.inf])


def test_car_travel_time_projects_to_unrounded_line_geometry():
    roads = RoadNetwork(vertices=np.array([[0, 0], [100, 0]]), edges=np.array([[0, 1]]))
    line = LineString(vertices=np.array([[0, 0.004], [100, 0.004]]))
    roads.add_geometry(
        MultiLineString(linestrings=[line]), GeometryType.MULTILINESTRING
    )

    indices, seconds = roads.car_travel_time(
        [(10, 0.004)], [(20, 0.004)], max_snap_distance_m=0.001
    )
    np.testing.assert_array_equal(indices, [0])
    np.testing.assert_allclose(seconds, [0.72])


def test_car_travel_time_snaps_a_rounded_start_to_the_shared_junction():
    roads = RoadNetwork(
        vertices=np.array([[0, 0], [100, 0], [0, 100]]),
        edges=np.array([[0, 1], [0, 2]]),
        attributes={"oneway": [True, False], "maxspeed_kmh": [36, 36]},
    )
    roads.add_geometry(
        MultiLineString(
            linestrings=[
                LineString(vertices=np.array([[-0.005, 0], [100, 0]])),
                LineString(vertices=np.array([[-0.005, 0], [-0.005, 100]])),
            ]
        ),
        GeometryType.MULTILINESTRING,
    )

    indices, seconds = roads.car_travel_time(
        [roads.vertices[0], [-0.005, 0], [0.015, 0]], [[-0.005, 100]]
    )
    np.testing.assert_array_equal(indices, [0, 0, -1])
    np.testing.assert_allclose(seconds, [10, 10, np.inf])


def test_car_travel_time_uses_both_coincident_directions_at_interior_points():
    roads = RoadNetwork(
        vertices=np.array([[0, 0], [100, 0]]),
        edges=np.array([[0, 1], [1, 0]]),
        attributes={"maxspeed_kmh": [72, 36], "oneway": [True, True]},
    )
    indices, seconds = roads.car_travel_time([(20, 10), (80, 10)], [(50, 0)])

    np.testing.assert_array_equal(indices, [0, 0])
    np.testing.assert_allclose(seconds, [1.5, 3])


def test_car_travel_time_uses_coincident_arcs_with_roundoff_in_snap_distance():
    roads = RoadNetwork(
        vertices=np.array([[0, 0], [100, 91]]),
        edges=np.array([[0, 1], [1, 0]]),
        attributes={"maxspeed_kmh": [36, 36], "oneway": [True, True]},
    )
    indices, seconds = roads.car_travel_time([(76.11, 78.61)], [(20, 20)])

    np.testing.assert_array_equal(indices, [0])
    np.testing.assert_allclose(seconds, [8.0946178075])


def test_car_travel_time_keeps_unconnected_crossing_edges_separate():
    roads = RoadNetwork(
        vertices=np.array([[0, 0], [100, 0], [50, -100], [50, 100]]),
        edges=np.array([[0, 1], [2, 3]]),
        attributes={"maxspeed_kmh": [36, 36]},
    )
    indices, seconds = roads.car_travel_time([(0, 0), (50, 100)], [(50, 0)])

    np.testing.assert_array_equal(indices, [0, -1])
    np.testing.assert_allclose(seconds, [5, np.inf])


def test_car_travel_time_preserves_parallel_edges_and_directed_paths():
    roads = RoadNetwork(
        vertices=np.array([[0, 0], [100, 0], [200, 0]]),
        edges=np.array([[0, 1], [0, 1], [1, 2]]),
        length=np.array([100, 100, 100]),
        attributes={"maxspeed_kmh": [18, 72, 36], "oneway": [False, True, False]},
    )
    geometries = MultiLineString(
        linestrings=[
            LineString(vertices=np.array([[0, 0], [100, 0]])),
            LineString(vertices=np.array([[0, 0], [50, 25], [100, 0]])),
            LineString(vertices=np.array([[100, 0], [200, 0]])),
        ]
    )
    roads.add_geometry(geometries, GeometryType.MULTILINESTRING)
    end, seconds, paths = roads.car_travel_time([(0, 0)], [(200, 0)], return_paths=True)
    np.testing.assert_array_equal(end, [0])
    np.testing.assert_allclose(seconds, [15])
    np.testing.assert_allclose(paths[0][0], [[0, 0], [50, 25], [100, 0]])
    np.testing.assert_allclose(paths[0][1], [[100, 0], [200, 0]])

    end, seconds, paths = roads.car_travel_time([(200, 0)], [(0, 0)], return_paths=True)
    np.testing.assert_array_equal(end, [0])
    np.testing.assert_allclose(seconds, [30])
    np.testing.assert_allclose(paths[0], [[[200, 0], [100, 0]], [[100, 0], [0, 0]]])


def test_car_travel_time_paths_follow_tie_winner_through_zero_cost_edges():
    roads = RoadNetwork(
        vertices=np.array([[0, 0], [100, 100], [200, 0]]),
        edges=np.array([[0, 1], [1, 2], [2, 0]]),
        length=np.array([0, 0, 0]),
        attributes={"oneway": [True, True, True]},
    )
    indices, seconds, paths = roads.car_travel_time(
        [(0, 0)], [(200, 0), (0, 0)], return_paths=True
    )

    np.testing.assert_array_equal(indices, [0])
    np.testing.assert_allclose(seconds, [0])
    np.testing.assert_allclose(paths[0], [[[0, 0], [100, 100]], [[100, 100], [200, 0]]])


@pytest.mark.filterwarnings("error::RuntimeWarning")
def test_car_travel_time_accepts_a_zero_length_edge():
    roads = RoadNetwork(
        vertices=np.array([[0, 0], [0, 0], [100, 0]]),
        edges=np.array([[0, 1], [1, 2]]),
    )
    indices, seconds, paths = roads.car_travel_time(
        [(0, 0), (50, 0.1)], [(100, 0)], max_snap_distance_m=0, return_paths=True
    )
    np.testing.assert_array_equal(indices, [0, -1])
    np.testing.assert_allclose(seconds, [7.2, np.inf])
    np.testing.assert_array_equal(paths[0], [[[0, 0], [0, 0]], [[0, 0], [100, 0]]])
    assert paths[1] is None


def test_car_travel_time_breaks_destination_ties_by_input_order():
    roads = RoadNetwork(
        vertices=np.array([[0, 0], [100, 0], [-100, 0]]),
        edges=np.array([[0, 1], [0, 2]]),
        attributes={"maxspeed_kmh": [36, 36]},
    )
    indices, seconds = roads.car_travel_time(
        [(0, 0), (100, 0)], [(-100, 0), (100, 0), (100, 0)]
    )

    np.testing.assert_array_equal(indices, [0, 1])
    np.testing.assert_allclose(seconds, [10, 0])


def test_car_travel_time_empty_inputs_and_no_driveable_edges():
    empty = RoadNetwork()
    roads = RoadNetwork(
        vertices=np.array([[0, 0], [100, 0]]),
        edges=np.array([[0, 1]]),
        attributes={"highway": ["footway"]},
    )
    for network in (empty, roads):
        indices, seconds = network.car_travel_time([(0, 0)], [(100, 0)])
        np.testing.assert_array_equal(indices, [-1])
        np.testing.assert_allclose(seconds, [np.inf])

    roads.attributes.clear()
    indices, seconds = roads.car_travel_time([(0, 0)], [])
    np.testing.assert_array_equal(indices, [-1])
    np.testing.assert_allclose(seconds, [np.inf])
    assert all(len(array) == 0 for array in roads.car_travel_time([], [(100, 0)]))
    assert roads.car_travel_time([], [(100, 0)], return_paths=True)[2] == []
    assert roads.car_travel_time([(0, 0)], [], return_paths=True)[2] == [None]


def test_car_travel_time_requires_a_metric_coordinate_frame():
    roads = RoadNetwork(vertices=np.array([[0, 0], [100, 0]]), edges=np.array([[0, 1]]))
    roads.transform.srs = "EPSG:3006"
    _, seconds = roads.car_travel_time([(0, 0)], [(100, 0)])
    np.testing.assert_allclose(seconds, [7.2])

    roads.transform.srs = "EPSG:4326"
    with pytest.raises(ValueError, match="projected metre CRS"):
        roads.car_travel_time([(0, 0)], [(100, 0)])


def test_car_travel_time_rejects_nonidentity_transforms():
    roads = RoadNetwork(
        vertices=np.array([[0, 6_400_000], [100, 6_400_000]]),
        edges=np.array([[0, 1]]),
    )
    roads.transform.affine[1, 1] = 1.000005
    with pytest.raises(ValueError, match="requires identity transforms"):
        roads.car_travel_time(roads.vertices[:1], roads.vertices[1:])


def test_car_travel_time_checks_crs_on_used_lines():
    roads = RoadNetwork(vertices=np.array([[0, 0], [100, 0]]), edges=np.array([[0, 1]]))
    line = LineString(vertices=roads.vertices)
    roads.add_geometry(
        MultiLineString(linestrings=[line]), GeometryType.MULTILINESTRING
    )
    line.transform.srs = "EPSG:4326"
    with pytest.raises(ValueError, match="projected metre CRS"):
        roads.car_travel_time([(0, 0)], [(100, 0)])

    roads.transform.srs = "EPSG:3006"
    line.transform.srs = "EPSG:3857"
    with pytest.raises(ValueError, match="Conflicting CRS"):
        roads.car_travel_time([(0, 0)], [(100, 0)])


def test_car_travel_time_checks_crs_stored_as_an_attribute():
    roads = RoadNetwork(
        vertices=np.array([[0, 0], [1, 0]]),
        edges=np.array([[0, 1]]),
        attributes={"crs": "EPSG:4326", "highway": ["residential"]},
    )
    with pytest.raises(ValueError, match="projected metre CRS"):
        roads.car_travel_time([(0, 0)], [(1, 0)])


@pytest.mark.parametrize(
    "options, expected",
    [
        ({"starts": [[np.nan, 0]]}, "starts must have finite XY"),
        ({"destinations": [0, 1]}, "destinations must have shape"),
        ({"default_speed_kmh": 0}, "default_speed_kmh"),
        ({"max_snap_distance_m": -1}, "max_snap_distance_m"),
    ],
)
def test_car_travel_time_validates_arguments(options, expected):
    inputs = {"starts": [[0, 0]], "destinations": [[100, 0]], **options}
    with pytest.raises(ValueError, match=expected):
        RoadNetwork().car_travel_time(**inputs)
