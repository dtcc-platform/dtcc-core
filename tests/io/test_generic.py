import shutil
from pathlib import Path

import numpy as np
import pytest
from affine import Affine

from dtcc_core import io
from dtcc_core.io import generic
from dtcc_core.io.info import info_pointcloud
from dtcc_core.model import Mesh, Raster

DATA = (Path(__file__).parent / ".." / "data").resolve()


class Thing:
    pass


def handlers():
    calls = []
    formats = {
        Thing: {
            ".tif": lambda *args: calls.append(".tif"),
            ".cog.tif": lambda *args: calls.append(".cog.tif"),
            ".json.zip": lambda *args: calls.append(".json.zip"),
        }
    }
    return formats, calls


@pytest.mark.parametrize(
    "name, expected",
    [
        ("a.tif", ".tif"),
        ("a.TIF", ".tif"),
        ("a.Tif", ".tif"),
        ("a.cog.tif", ".cog.tif"),
        ("a.COG.TIF", ".cog.tif"),
        ("a.b.Cog.tif", ".cog.tif"),
        ("a.JSON.ZIP", ".json.zip"),
    ],
)
def test_save_and_load_match_extensions_whatever_their_case(tmp_path, name, expected):
    formats, calls = handlers()
    generic.save(Thing(), tmp_path / name, "thing", formats)
    generic.load(tmp_path / name, "thing", Thing, formats)
    generic.load([tmp_path / name], "thing", Thing, formats)
    assert calls == [expected] * 3


@pytest.mark.parametrize("format", ["TIF", ".COG.TIF", "json.zip"])
def test_forced_format_matches_whatever_its_case(tmp_path, format):
    formats, calls = handlers()
    generic.save(Thing(), tmp_path / "a.dat", "thing", formats, format=format)
    assert calls == ["." + format.lstrip(".").lower()]


def test_unknown_extensions_are_still_refused(tmp_path):
    formats, calls = handlers()
    with pytest.raises(RuntimeError, match="not supported"):
        generic.save(Thing(), tmp_path / "a.TIFF", "thing", formats)
    with pytest.raises(RuntimeError, match="not supported"):
        generic.load(tmp_path / "a.ZIP", "thing", Thing, formats)
    assert calls == []


def test_uppercase_raster_extension_round_trips(tmp_path):
    data = np.arange(35, dtype=np.float32).reshape(5, 7)
    raster = Raster(data=data, georef=Affine(0.5, 0.0, 672500.0, 0.0, -0.5, 6577500.0))
    raster.save(tmp_path / "out.TIF")
    np.testing.assert_array_equal(io.load_raster(tmp_path / "out.TIF").data, data)


def test_uppercase_stl_is_written_binary(tmp_path):
    mesh = Mesh(
        vertices=np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], dtype=np.float64),
        faces=np.array([[0, 1, 2]]),
    )
    paths = [tmp_path / "lower.stl", tmp_path / "upper.STL"]
    for path in paths:
        mesh.save(path)
    lower, upper = (path.read_bytes() for path in paths)
    # Binary STL: an 80-byte header, a triangle count, 50 bytes per triangle.
    assert len(upper) == 84 + 50
    assert upper[80:] == lower[80:]


def test_uppercase_zipped_cityjson_loads_from_the_archive(tmp_path):
    source = DATA / "cityjson" / "DenHaag_01.city.json.zip"
    upper = tmp_path / "DENHAAG.CITY.JSON.ZIP"
    shutil.copy(source, upper)
    expected = io.load_city(source)
    city = io.load_city(upper)
    assert len(city.buildings) == len(expected.buildings) > 0


def test_uppercase_las_extension_gives_pointcloud_info(tmp_path):
    source = DATA / "MinimalCase" / "pointcloud.las"
    upper = tmp_path / "POINTCLOUD.LAS"
    shutil.copy(source, upper)
    info, expected = info_pointcloud(upper), info_pointcloud(source)
    assert info.pop("path") == str(upper)
    expected.pop("path")
    assert info == expected
