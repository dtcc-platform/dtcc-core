"""Raster.resample keeps the covered area and scales the pixel count inversely."""

import numpy as np
import pytest
from affine import Affine

from dtcc_core.builder.raster.interpolation import resample
from dtcc_core.model import Raster


def _bounds(raster):
    b = raster.bounds
    return (b.xmin, b.ymin, b.xmax, b.ymax)


def _raster(rows=10, cols=10, bands=None, dx=1.0, dy=1.0):
    shape = (rows, cols) if bands is None else (rows, cols, bands)
    data = np.arange(np.prod(shape), dtype=float).reshape(shape)
    return Raster(data=data, georef=Affine(dx, 0, 0, 0, -dy, rows * dy))


@pytest.mark.parametrize("kwargs", [{"cell_size": 2}, {"scale": 2}])
def test_larger_cells_give_fewer_pixels_over_the_same_area(kwargs):
    r = _raster()
    out = resample(r, **kwargs)
    assert out.shape == (5, 5)
    assert out.cell_size == pytest.approx((2, -2))
    assert _bounds(out) == pytest.approx((0, 0, 10, 10))


@pytest.mark.parametrize("kwargs", [{"cell_size": 0.5}, {"scale": 0.5}])
def test_smaller_cells_give_more_pixels_over_the_same_area(kwargs):
    r = _raster()
    out = resample(r, **kwargs)
    assert out.shape == (20, 20)
    assert out.cell_size == pytest.approx((0.5, -0.5))
    assert _bounds(out) == pytest.approx((0, 0, 10, 10))


def test_model_method_matches_builder_function():
    out = _raster().resample(cell_size=2)
    assert out.shape == (5, 5)
    assert _bounds(out) == pytest.approx((0, 0, 10, 10))


def test_rows_follow_y_and_columns_follow_x():
    # 10 x 10 pixels at 1 m (x) by 2 m (y): 10 m wide, 20 m tall.
    r = _raster(dx=1, dy=2)
    out = resample(r, cell_size=2)
    assert out.shape == (10, 5)
    assert out.cell_size == pytest.approx((2, -2))
    assert _bounds(out) == pytest.approx(_bounds(r))


def test_cell_size_equal_to_x_only_still_resamples_y():
    r = _raster(dx=2, dy=1)
    out = resample(r, cell_size=2)
    assert out.shape == (5, 10)
    assert out.cell_size == pytest.approx((2, -2))


def test_scale_applies_to_each_axis_cell_size():
    r = _raster(dx=1, dy=2)
    out = resample(r, scale=2)
    assert out.shape == (5, 5)
    assert out.cell_size == pytest.approx((2, -4))
    assert _bounds(out) == pytest.approx(_bounds(r))


@pytest.mark.parametrize(
    "georef",
    [Affine(1, 0, 500, 0, -1, 6010), Affine(1, 0, 500, 0, 1, 6000)],
    ids=["north-up-offset", "south-up-offset"],
)
def test_origin_and_orientation_are_kept(georef):
    r = Raster(data=np.zeros((10, 10)), georef=georef)
    out = resample(r, cell_size=2)
    assert out.shape == (5, 5)
    assert (out.georef.c, out.georef.f) == (georef.c, georef.f)
    assert np.sign(out.georef.e) == np.sign(georef.e)
    assert _bounds(out) == pytest.approx(_bounds(r))


def test_band_count_is_unchanged():
    out = resample(_raster(bands=3), cell_size=2)
    assert out.shape == (5, 5, 3)


def test_inexact_cell_size_keeps_bounds_and_rounds_pixel_count():
    out = resample(_raster(), cell_size=3)
    assert out.shape == (3, 3)
    assert out.cell_size == pytest.approx((10 / 3, -10 / 3))
    assert _bounds(out) == pytest.approx((0, 0, 10, 10))


def test_unchanged_cell_size_returns_a_copy():
    r = _raster()
    out = resample(r, cell_size=1)
    assert out is not r
    np.testing.assert_array_equal(out.data, r.data)
    assert out.georef == r.georef


def test_linear_field_stays_linear_and_in_place():
    # z equals the ground x coordinate of each pixel centre.
    r = _raster(rows=20, cols=20)
    x_centres = np.arange(20) + 0.5
    r.data = np.tile(x_centres, (20, 1))
    out = resample(r, cell_size=2, method="bilinear")
    expected = np.arange(10) * 2 + 1.0  # centres of 2 m cells
    # Away from the edges, values match the ground position of each new pixel.
    np.testing.assert_allclose(out.data[:, 1:-1], np.tile(expected[1:-1], (10, 1)))


@pytest.mark.parametrize("kwargs", [{"cell_size": 0}, {"cell_size": -1}, {"scale": 0}])
def test_non_positive_size_is_rejected(kwargs):
    with pytest.raises(ValueError, match="must be positive"):
        resample(_raster(), **kwargs)


def test_cell_size_larger_than_raster_is_rejected():
    with pytest.raises(ValueError, match="no rows or columns"):
        resample(_raster(), cell_size=1000)
