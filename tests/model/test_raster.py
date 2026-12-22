import numpy as np
import pytest
from affine import Affine

from dtcc_core.model import Raster


def test_create_empty_raster():
    raster = Raster()
    assert raster.crs == ""
    assert raster.bounds.tuple == (0, 0, 0, 0)
    assert raster.georef.to_gdal() == (0, 1, 0, 0, 0, 1)


def test_copy_raster():
    raster = Raster()
    raster.data = np.ones((10, 10), dtype=np.uint8)
    raster.crs = "EPSG:3857"

    copy_raster = raster.copy()

    assert copy_raster.data.tolist() == raster.data.tolist()
    assert copy_raster.crs == raster.crs


def test_copy_raster_nodata():
    raster = Raster()
    raster.data = np.ones((10, 10), dtype=np.uint8)
    raster.crs = "EPSG:3857"

    copy_raster = raster.copy(no_data=True)

    assert copy_raster.data.shape == ()
    assert copy_raster.crs == raster.crs


def test_raster_protobuf_roundtrip_2d():
    raster = Raster()
    raster.data = np.arange(6, dtype=np.float32).reshape((2, 3))
    raster.nodata = -9999.0
    raster.crs = "EPSG:3006"
    raster.georef = Affine(2.0, 0.0, 10.0, 0.0, -2.0, 20.0)

    raster2 = Raster()
    raster2.from_proto(raster.to_proto())

    assert np.allclose(raster2.data, raster.data)
    assert raster2.data.dtype == raster.data.dtype
    assert raster2.nodata == raster.nodata
    assert raster2.crs == raster.crs
    assert raster2.georef == raster.georef


def test_raster_protobuf_roundtrip_3d():
    raster = Raster()
    raster.data = np.arange(12, dtype=np.uint8).reshape((2, 3, 2))
    raster.nodata = 255.0
    raster.crs = "EPSG:3857"
    raster.georef = Affine(1.0, 0.1, 5.0, 0.2, -1.0, 8.0)

    raster2 = Raster()
    raster2.from_proto(raster.to_proto().SerializeToString())

    assert np.array_equal(raster2.data, raster.data)
    assert raster2.data.dtype == raster.data.dtype
    assert raster2.nodata == raster.nodata
    assert raster2.crs == raster.crs
    assert raster2.georef == raster.georef


if __name__ == "__main__":
    pytest.main()


def _value_raster(data, **kwargs):
    """Cells of 2 m x 2 m with the lower left corner at (100, 200)."""
    return Raster(
        data=data, georef=Affine(2, 0, 100, 0, -2, 200 + 2 * len(data)), **kwargs
    )


@pytest.mark.parametrize(
    "x, y",
    [(99.5, 203), (105, 206.5), (108.5, 203), (105, 199.5), (90, 203), (np.nan, 203)],
    ids=["left", "top", "right", "bottom", "far-left", "nan"],
)
def test_get_value_is_nan_outside(x, y):
    raster = _value_raster(np.arange(12.0).reshape(3, 4))
    assert np.isnan(raster.get_value(x, y))
    bands = _value_raster(np.ones((3, 4, 2), dtype=np.uint8))
    outside = bands.get_value(x, y)
    assert outside.shape == (2,) and np.isnan(outside).all()


def test_get_value_inside_and_on_the_edges():
    raster = _value_raster(np.arange(12).reshape(3, 4))
    assert raster.get_value(101, 205) == 0
    assert raster.get_value(105, 203) == 6
    corners = [(100, 206), (108, 206), (100, 200), (108, 200)]
    assert [raster.get_value(x, y) for x, y in corners] == [0, 3, 8, 11]
    assert raster.get_value(105, 203).dtype == raster.data.dtype


def test_get_value_on_edge_of_large_coordinates():
    data = np.ones((3, 3))
    for left in np.arange(674572.1, 674573, 0.1):
        raster = Raster(data=data, georef=Affine(0.1, 0, left, 0, -0.1, 6580743.3))
        assert raster.get_value(left, 6580743.3) == 1


@pytest.mark.parametrize("dtype", [np.float32, np.int16])
def test_get_value_is_nan_on_nodata(dtype):
    data = np.arange(12, dtype=dtype).reshape(3, 4)
    data[0, 0] = -9999
    raster = _value_raster(data, nodata=-9999)
    assert np.isnan(raster.get_value(101, 205))
    assert raster.get_value(103, 205) == 1


def test_get_value_is_nan_only_in_bands_without_data():
    data = np.arange(24, dtype=np.int16).reshape(3, 4, 2)
    data[0, 0, 1] = -1
    raster = _value_raster(data, nodata=-1)
    np.testing.assert_array_equal(raster.get_value(101, 205), [0, np.nan])
    np.testing.assert_array_equal(raster.get_value(103, 205), [2, 3])


def test_get_value_without_nodata_or_data():
    assert _value_raster(np.ones((3, 4)), nodata=None).get_value(101, 205) == 1
    assert np.isnan(Raster().get_value(0, 0))
