from pathlib import Path

import numpy as np
import pytest

from dtcc_core import io
from dtcc_core.builder.pointcloud.filter import (
    crop,
    find_points_in_polygons,
    points_in_polygons,
    remove_points_in_polygons,
    z_range_filter,
)
from dtcc_core.model import Bounds, PointCloud, Surface


@pytest.fixture
def data_dir():
    return (Path(__file__).parent / ".." / "data" / "MinimalCase").resolve()


@pytest.fixture
def las_file(data_dir):
    return str((data_dir / "pointcloud.las").resolve())


@pytest.fixture
def point_cloud(las_file):
    return io.load_pointcloud(las_file)


def test_crop_nothing(point_cloud):
    """Test that cropping with original bounds preserves all points."""
    bounds = point_cloud.bounds
    cropped_pc = point_cloud.crop(bounds)

    assert len(cropped_pc) == 8148
    assert len(cropped_pc.classification) == 8148


def test_crop_no_mut(point_cloud):
    """Test that cropping does not mutate the original point cloud."""
    bounds = Bounds(-2, -2, 0, 0)
    c = point_cloud.crop(bounds)

    assert len(point_cloud) == 8148
    assert len(point_cloud.classification) == 8148
    assert len(c) == 64


def test_crop_copy(point_cloud):
    bounds = Bounds(-2, -2, 0, 0)
    cropped_pc = crop(point_cloud, bounds)

    assert len(point_cloud) == 8148
    assert len(cropped_pc) == 64
    assert len(cropped_pc.classification) == 64


@pytest.fixture
def polygon_selection():
    pc = PointCloud(
        points=np.array(
            [
                [20, 20, 0],
                [13, 11, 5],
                [13, 11, 5],
                [12, 12, 100],
                [15, 12, -100],
                [11, 11, 0],
            ],
            dtype=float,
        ),
        classification=np.arange(6, dtype=np.uint8),
        intensity=np.arange(10, 16, dtype=np.uint16),
        return_number=np.array([1, 2, 1, 2, 1, 2], dtype=np.uint8),
        num_returns=np.full(6, 2, dtype=np.uint8),
    )
    first = Surface(
        vertices=np.array([[10, 10, 0], [14, 10, 0], [14, 14, 0], [10, 14, 0]]),
        holes=[
            np.array(
                [[10.5, 10.5, 0], [11.5, 10.5, 0], [11.5, 11.5, 0], [10.5, 11.5, 0]]
            )
        ],
    )
    second = Surface(
        vertices=np.array(
            [
                [12.5, 10, 0],
                [16, 10, 0],
                [16, 14, 0],
                [12.5, 14, 0],
            ]
        )
    )
    return pc, [first, None, second]


def test_polygon_filters_preserve_records_attributes_and_input(polygon_selection):
    pc, polygons = polygon_selection
    before = pc.copy()
    for operation, expected in (
        (find_points_in_polygons, [1, 2, 3, 4]),
        (remove_points_in_polygons, [0, 5]),
    ):
        result = operation(pc, polygons)
        for attribute in (
            "points",
            "classification",
            "intensity",
            "return_number",
            "num_returns",
        ):
            original = getattr(before, attribute)
            selected = getattr(result, attribute)
            np.testing.assert_array_equal(selected, original[expected])
            np.testing.assert_array_equal(getattr(pc, attribute), original)
            assert not np.shares_memory(selected, getattr(pc, attribute))


def test_polygon_coordinate_helper_keeps_its_coordinate_api(polygon_selection):
    pc, polygons = polygon_selection
    groups = points_in_polygons(pc, polygons, flatten=False)
    assert len(groups) == 2
    for group, expected in zip(groups, ([1, 2, 3], [1, 2, 4])):
        assert group.shape == (3, 3)
        assert sorted(map(tuple, group)) == sorted(map(tuple, pc.points[expected]))
    # Flattened coordinate output retains its existing coordinate deduplication.
    np.testing.assert_array_equal(
        points_in_polygons(pc, polygons), np.unique(pc.points[[1, 2, 3, 4]], axis=0)
    )


@pytest.mark.parametrize("selection", ["no_polygons", "no_matches", "no_points"])
def test_polygon_selection_empty_results(polygon_selection, selection):
    pc, polygons = polygon_selection
    if selection == "no_polygons":
        polygons = [None]
    elif selection == "no_matches":
        pc.points[:, :2] += 100
    else:
        pc = PointCloud()
    kept = find_points_in_polygons(pc, polygons)
    removed = remove_points_in_polygons(pc, polygons)
    assert kept.points.shape == (0, 3)
    np.testing.assert_array_equal(removed.points, pc.points)
    assert points_in_polygons(pc, polygons).shape == (0, 3)
    groups = points_in_polygons(pc, polygons, flatten=False)
    assert len(groups) == (0 if selection == "no_polygons" else 2)
    assert all(group.shape == (0, 3) for group in groups)


@pytest.mark.parametrize("points", [np.zeros((2, 2)), np.array([[0, 0, np.nan]])])
def test_native_polygon_selection_rejects_invalid_points(points):
    from dtcc_core.builder import _dtcc_builder

    with pytest.raises(ValueError, match="points"):
        _dtcc_builder.points_in_polygons(points, [])


Z_VALUES = np.array([-3.0, 0.0, 1.0, 5.0, 2.0, 7.0])


def z_cloud():
    """Six points in a line, with heights out of order and one class each."""
    n = len(Z_VALUES)
    points = np.column_stack([np.arange(n, dtype=float), np.zeros(n), Z_VALUES])
    return PointCloud(points=points, classification=np.arange(n, dtype=np.uint8))


@pytest.mark.parametrize(
    "zmin, zmax, kept",
    [
        pytest.param(0.0, 5.0, [1, 2, 3, 4], id="bounds-are-kept"),
        pytest.param(-10.0, 10.0, [0, 1, 2, 3, 4, 5], id="all-inside"),
        pytest.param(10.0, 20.0, [], id="all-outside"),
        pytest.param(2.0, None, [3, 4, 5], id="only-min"),
        pytest.param(None, 1.0, [0, 1, 2], id="only-max"),
    ],
)
def test_z_range_filter_keeps_points_in_range(zmin, zmax, kept):
    pc = z_cloud()
    expected = pc.points[kept]

    result = z_range_filter(pc, zmin, zmax)

    assert result is pc
    np.testing.assert_array_equal(result.points, expected)
    np.testing.assert_array_equal(result.classification, kept)


@pytest.mark.parametrize(
    "zmin, zmax, kept",
    [
        pytest.param(0.0, 5.0, [1, 2, 3, 4], id="some-inside"),
        pytest.param(-10.0, 10.0, [0, 1, 2, 3, 4, 5], id="all-inside"),
    ],
)
def test_z_filter_returns_new_cloud_and_leaves_input(zmin, zmax, kept):
    pc = z_cloud()
    points = pc.points.copy()
    classification = pc.classification.copy()

    result = pc.z_filter(zmin, zmax)

    assert result is not pc
    np.testing.assert_array_equal(result.points, points[kept])
    np.testing.assert_array_equal(result.classification, kept)
    np.testing.assert_array_equal(pc.points, points)
    np.testing.assert_array_equal(pc.classification, classification)


if __name__ == "__main__":
    pytest.main()
