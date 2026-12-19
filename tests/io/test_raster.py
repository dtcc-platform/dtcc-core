import os
import tempfile
from pathlib import Path

import numpy as np
import pytest

from dtcc_core import io


@pytest.fixture
def data_dir():
    return (Path(__file__).parent / ".." / "data" / "rasters").resolve()


@pytest.fixture
def dem_raster_path(data_dir):
    return data_dir / "test_dem.tif"


@pytest.fixture
def rgb_image_path(data_dir):
    return data_dir / "14040.png"


@pytest.fixture
def dem_raster(dem_raster_path):
    return io.load_raster(dem_raster_path)


@pytest.fixture
def rgb_image(rgb_image_path):
    return io.load_raster(rgb_image_path)


@pytest.fixture
def test_raster_paths(data_dir):
    return [
        data_dir / "testraster_0_0.tif",
        data_dir / "testraster_0_1.tif",
        data_dir / "testraster_1_0.tif",
        data_dir / "testraster_1_1.tif",
    ]


def test_load_dem_dimensions(dem_raster):
    assert dem_raster.width == 20
    assert dem_raster.height == 40
    assert dem_raster.channels == 1


def test_load_image_dimensions(rgb_image):
    assert rgb_image.width == 228
    assert rgb_image.height == 230
    assert rgb_image.channels == 3


@pytest.mark.parametrize(
    "raster, expected_cell_size",
    [("dem_raster", (2.0, -2.0)), ("rgb_image", (0.08, -0.08))],
)
def test_get_cell_size(request, raster, expected_cell_size):
    raster_obj = request.getfixturevalue(raster)
    assert raster_obj.cell_size == expected_cell_size


def test_write_elevation_model(dem_raster):
    with tempfile.NamedTemporaryFile(suffix=".tif", delete=False) as tmp_file:
        outfile = tmp_file.name

    try:
        dem_raster.save(outfile)
        loaded_em = io.load_raster(outfile)

        assert loaded_em.height == 40
        assert loaded_em.width == 20
        assert loaded_em.cell_size == (2.0, -2.0)
    finally:
        os.unlink(outfile)


def test_load_multiple(data_dir, test_raster_paths):
    # Load and check multiple rasters
    combined_raster = io.load_raster(test_raster_paths)
    assert combined_raster.width == 50
    assert combined_raster.height == 50
    assert combined_raster.cell_size == (0.5, -0.5)

    # Compare with reference raster
    reference_raster = io.load_raster(data_dir / "testraster.tif")
    assert np.all(combined_raster.data == reference_raster.data)


# GeoTIFF writer

import subprocess
import sys
import tracemalloc

import rasterio
from affine import Affine
from rasterio.enums import ColorInterp, MaskFlags
from rasterio.env import get_gdal_config

from dtcc_core.io import raster as raster_io
from dtcc_core.model import Raster


def samples(shape, seed=0):
    return np.random.default_rng(seed).integers(1, 255, shape, dtype=np.uint8)


def georeferenced(data, **kwargs):
    kwargs.setdefault("georef", Affine(0.5, 0.0, 672500.0, 0.0, -0.5, 6577500.0))
    return Raster(data=data, **kwargs)


@pytest.mark.parametrize("channels", [3, 4])
def test_multiband_raster_is_written_band_first(tmp_path, channels):
    data = samples((5, 7, channels))
    path = tmp_path / "out.tif"
    georeferenced(data).save(path)
    with rasterio.open(path) as src:
        assert (src.count, src.height, src.width) == (channels, 5, 7)
        np.testing.assert_array_equal(src.read(), data.transpose(2, 0, 1))
        assert src.transform == Affine(0.5, 0.0, 672500.0, 0.0, -0.5, 6577500.0)
    np.testing.assert_array_equal(io.load_raster(path).data, data)


@pytest.mark.parametrize("shape", [(5, 7), (5, 7, 3)])
def test_crs_and_nodata_are_written(tmp_path, shape):
    path = tmp_path / "out.tif"
    georeferenced(samples(shape), crs="EPSG:3006", nodata=0.0).save(path)
    with rasterio.open(path) as src:
        assert src.crs.to_epsg() == 3006
        assert set(src.nodatavals) == {0.0}


def test_nan_nodata_and_empty_crs_are_not_written(tmp_path):
    path = tmp_path / "out.tif"
    georeferenced(samples((5, 7, 3))).save(path)
    with rasterio.open(path) as src:
        assert src.crs is None
        assert set(src.nodatavals) == {None}


@pytest.mark.parametrize("channels", [2, 4])
def test_alpha_is_written_only_when_requested(tmp_path, channels):
    data = samples((5, 7, channels))
    with_alpha, without = tmp_path / "alpha.tif", tmp_path / "plain.tif"
    georeferenced(data).save(with_alpha, alpha=True)
    georeferenced(data).save(without)
    with rasterio.open(with_alpha) as src:
        assert src.colorinterp[-1] == ColorInterp.alpha
        assert ColorInterp.alpha not in src.colorinterp[:-1]
        np.testing.assert_array_equal(src.read(), data.transpose(2, 0, 1))
    with rasterio.open(without) as src:
        assert ColorInterp.alpha not in src.colorinterp
        assert all(flags == [MaskFlags.all_valid] for flags in src.mask_flag_enums)


@pytest.mark.parametrize("channels", [1, 3, 5])
def test_alpha_needs_two_or_four_bands(tmp_path, channels):
    shape = (5, 7) if channels == 1 else (5, 7, channels)
    path = tmp_path / "out.tif"
    with pytest.raises(ValueError, match="alpha"):
        georeferenced(samples(shape)).save(path, alpha=True)
    assert not path.exists()


def test_none_crs_text_is_not_written(tmp_path):
    path = tmp_path / "out.tif"
    georeferenced(samples((5, 7)), crs="None").save(path)
    with rasterio.open(path) as src:
        assert src.crs is None


@pytest.fixture
def written(monkeypatch):
    """Record the size of every array handed to a GeoTIFF write."""
    sizes = []
    real_write = rasterio.io.DatasetWriter.write

    def recording_write(self, arr, *args, **kwargs):
        sizes.append(np.asarray(arr).nbytes)
        return real_write(self, arr, *args, **kwargs)

    monkeypatch.setattr(rasterio.io.DatasetWriter, "write", recording_write)
    return sizes


def test_strips_respect_the_cap_even_for_wide_rows(tmp_path, monkeypatch, written):
    data = samples((6, 20, 4))
    whole, split = tmp_path / "whole.tif", tmp_path / "split.tif"
    georeferenced(data).save(whole, alpha=True)
    written.clear()
    # Smaller than one 20-pixel row of one band.
    monkeypatch.setattr(raster_io, "WRITE_STRIP_BYTES", 7)
    georeferenced(data).save(split, alpha=True)
    assert written and max(written) <= 7
    with rasterio.open(whole) as a, rasterio.open(split) as b:
        np.testing.assert_array_equal(a.read(), b.read())
        assert a.colorinterp == b.colorinterp


@pytest.mark.parametrize("cap", [None, 4 * 20])
def test_each_window_writes_every_band_once(tmp_path, monkeypatch, cap):
    indexes = []
    real_write = rasterio.io.DatasetWriter.write

    def recording_write(self, arr, *args, **kwargs):
        indexes.append(list(args[0] if args else kwargs["indexes"]))
        return real_write(self, arr, *args, **kwargs)

    monkeypatch.setattr(rasterio.io.DatasetWriter, "write", recording_write)
    if cap is not None:
        # One 20-pixel row of all four bands per window.
        monkeypatch.setattr(raster_io, "WRITE_STRIP_BYTES", cap)
    georeferenced(samples((6, 20, 4))).save(tmp_path / "out.tif", alpha=True)
    assert indexes == [[1, 2, 3, 4]] * (1 if cap is None else 6)


def test_small_gdal_cache_does_not_inflate_the_file(tmp_path):
    raster = georeferenced(samples((256, 256, 4)), crs="EPSG:3006")
    small, large = tmp_path / "small.tif", tmp_path / "large.tif"
    # GDAL reads cache sizes below 100000 as megabytes.
    with rasterio.Env(GDAL_CACHEMAX=200_000):
        raster.save(small, alpha=True)
    with rasterio.Env(GDAL_CACHEMAX=512 * 1024**2):
        raster.save(large, alpha=True)
    # Strips rewritten once per band would make the file about twice as large.
    assert small.stat().st_size <= large.stat().st_size * 1.01
    with rasterio.open(small) as a, rasterio.open(large) as b:
        np.testing.assert_array_equal(a.read(), b.read())


def test_writing_allocates_at_most_one_strip(tmp_path, monkeypatch):
    data = samples((1024, 1024, 4))
    cap = 1024**2
    monkeypatch.setattr(raster_io, "WRITE_STRIP_BYTES", cap)
    raster = georeferenced(data, crs="EPSG:3006")
    tracemalloc.start()
    try:
        tracemalloc.reset_peak()
        raster.save(tmp_path / "out.tif", alpha=True)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    # A second strip alive at the same time would exceed the small allowance.
    assert peak <= cap + 128 * 1024


def test_loader_reads_missing_crs_as_empty(tmp_path):
    path = tmp_path / "no_crs.tif"
    georeferenced(samples((5, 7))).save(path)
    assert io.load_raster(path).crs == ""


# GeoTIFF nodata on load


def write_dem(path, data, nodata=None, x0=319000.0):
    profile = dict(
        driver="GTiff",
        height=data.shape[0],
        width=data.shape[1],
        count=1,
        dtype=data.dtype,
        crs="EPSG:3006",
        transform=Affine(10.0, 0.0, x0, 0.0, -10.0, 6399040.0),
    )
    if nodata is not None:
        profile["nodata"] = nodata
    with rasterio.open(path, "w", **profile) as dst:
        dst.write(data, 1)
    return path


def dem_with_hole():
    data = np.full((4, 4), 20.0, dtype=np.float32) + np.arange(4, dtype=np.float32)
    data[:2, :2] = -9999.0
    return data


def test_loader_reads_the_file_nodata(tmp_path):
    raster = io.load_raster(
        write_dem(tmp_path / "dem.tif", dem_with_hole(), nodata=-9999.0)
    )
    assert raster.nodata == -9999.0
    valid = raster_io.valid_pixels(raster.data, raster.nodata)
    assert valid.sum() == 12
    assert raster.data[valid].mean() == pytest.approx(21.8333, abs=1e-3)


def test_loader_keeps_nan_nodata_when_the_file_has_none(tmp_path):
    raster = io.load_raster(write_dem(tmp_path / "dem.tif", dem_with_hole()))
    assert np.isnan(raster.nodata)


def test_nodata_survives_a_geotiff_round_trip(tmp_path):
    path = tmp_path / "out.tif"
    georeferenced(dem_with_hole(), crs="EPSG:3006", nodata=-9999.0).save(path)
    loaded = io.load_raster(path)
    assert loaded.nodata == -9999.0
    np.testing.assert_array_equal(loaded.data, dem_with_hole())


def test_merged_tiles_keep_nodata_and_fill_gaps_with_it(tmp_path):
    # Two 4x2 tiles 10 m apart: the merged 4x5 raster has an empty middle column.
    tile = np.full((4, 2), 20.0, dtype=np.float32)
    paths = [
        write_dem(tmp_path / "a.tif", tile, nodata=-9999.0, x0=319000.0),
        write_dem(tmp_path / "b.tif", tile, nodata=-9999.0, x0=319030.0),
    ]
    merged = io.load_raster(paths)
    assert merged.data.shape == (4, 5)
    assert merged.nodata == -9999.0
    np.testing.assert_array_equal(merged.data[:, 2], -9999.0)
    assert raster_io.valid_pixels(merged.data, merged.nodata).sum() == 16


def test_merging_tiles_with_different_nodata_warns(tmp_path, caplog):
    tile = np.full((4, 2), 20.0, dtype=np.float32)
    paths = [
        write_dem(tmp_path / "a.tif", tile, nodata=-9999.0, x0=319000.0),
        write_dem(tmp_path / "b.tif", tile, nodata=-1.0, x0=319020.0),
    ]
    merged = io.load_raster(paths)
    assert merged.nodata == -9999.0
    assert "nodata" in caplog.text and "b.tif" in caplog.text


# Cloud-optimized GeoTIFF writer


def assert_valid_cog(path):
    from rio_cogeo.cogeo import cog_validate

    is_valid, errors, _ = cog_validate(path, quiet=True)
    assert is_valid, errors


def sweref(data, **kwargs):
    return georeferenced(data, crs="EPSG:3006", **kwargs)


def dem(shape=(64, 48)):
    return np.linspace(0.0, 300.0, np.prod(shape), dtype=np.float32).reshape(shape)


def test_cog_keeps_dem_values_grid_and_nodata(tmp_path):
    data = dem()
    data[:8, :8] = -9999.0
    path = tmp_path / "dem.cog.tif"
    sweref(data, nodata=-9999.0).save(path, web_optimized=False)
    assert_valid_cog(path)
    with rasterio.open(path) as src:
        assert src.crs.to_epsg() == 3006
        assert src.transform == Affine(0.5, 0.0, 672500.0, 0.0, -0.5, 6577500.0)
        assert src.mask_flag_enums == ([MaskFlags.nodata],)
    loaded = io.load_raster(path)
    np.testing.assert_array_equal(loaded.data, data)
    assert loaded.nodata == -9999.0


@pytest.mark.parametrize("shape", [(64, 48), (64, 48, 3)])
def test_cog_round_trips_band_layout(tmp_path, shape):
    data = samples(shape)
    path = tmp_path / "out.cog.tif"
    sweref(data).save(path, web_optimized=False)
    assert_valid_cog(path)
    np.testing.assert_array_equal(io.load_raster(path).data, data)


def test_cog_keeps_the_alpha_band(tmp_path):
    data = samples((64, 48, 4))
    path = tmp_path / "rgba.cog.tif"
    sweref(data).save(path, alpha=True, web_optimized=False)
    assert_valid_cog(path)
    with rasterio.open(path) as src:
        assert src.count == 4
        assert src.colorinterp[-1] == ColorInterp.alpha
        np.testing.assert_array_equal(src.read(4), data[..., 3])


@pytest.mark.filterwarnings("error:'web_optomized' option is deprecated")
def test_web_optimized_cog_is_masked_web_mercator(tmp_path):
    path = tmp_path / "web.cog.tif"
    sweref(samples((64, 48, 3))).save(path)
    assert_valid_cog(path)
    with rasterio.open(path) as src:
        assert src.crs.to_epsg() == 3857
        assert src.count == 3
        assert src.mask_flag_enums[0] == [MaskFlags.per_dataset]
        mask = src.dataset_mask() > 0
        assert mask.any() and not mask.all()
        assert not (src.read() == 0).all(axis=0)[mask].any()


def test_web_optimized_cog_refuses_non_uint8_data(tmp_path):
    path = tmp_path / "dem.cog.tif"
    with pytest.raises(RuntimeError, match="uint8"):
        sweref(dem()).save(path)
    assert not path.exists()


@pytest.mark.parametrize(
    "bands, alpha, hint",
    [
        (2, False, "web_optimized=False"),
        (2, True, "web_optimized=False"),
        (4, False, "alpha=True"),
    ],
    ids=["gray_alpha_unlabelled", "gray_alpha", "rgba_unlabelled"],
)
def test_web_optimized_cog_refuses_band_counts_its_codec_cannot_take(
    tmp_path, bands, alpha, hint
):
    with pytest.raises(ValueError, match=f"not {bands}.*{hint}"):
        sweref(samples((64, 48, bands))).save(tmp_path / "out.cog.tif", alpha=alpha)
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("crs", ["", "None"])
def test_web_optimized_cog_refuses_a_raster_without_crs(tmp_path, crs):
    path = tmp_path / "out.cog.tif"
    with pytest.raises(RuntimeError, match="CRS"):
        georeferenced(samples((64, 48, 3)), crs=crs).save(path)
    assert not path.exists()


def test_cog_without_crs_keeps_its_grid(tmp_path):
    data = dem()
    path = tmp_path / "dem.cog.tif"
    georeferenced(data).save(path, web_optimized=False)
    assert_valid_cog(path)
    with rasterio.open(path) as src:
        assert src.crs is None
        assert src.transform == Affine(0.5, 0.0, 672500.0, 0.0, -0.5, 6577500.0)
    np.testing.assert_array_equal(io.load_raster(path).data, data)


@pytest.mark.parametrize("name", ["out.COG.TIF", "out.Cog.tif", "out.cog.TIF"])
def test_cog_suffix_matches_whatever_its_case(tmp_path, name):
    path = tmp_path / name
    sweref(samples((64, 48, 3))).save(path)
    assert_valid_cog(path)
    with rasterio.open(path) as src:
        assert src.crs.to_epsg() == 3857


@pytest.mark.parametrize(
    "data, options",
    [(samples((64, 48, 3)), {}), (dem(), {"web_optimized": False})],
    ids=["web_rgb", "dem"],
)
def test_cog_flag_on_tif_path_writes_the_same_cog(tmp_path, data, options):
    raster = sweref(data)
    flagged, suffixed = tmp_path / "flag.tif", tmp_path / "suffix.cog.tif"
    raster.save(flagged, cog=True, **options)
    raster.save(suffixed, **options)
    assert_valid_cog(flagged)
    with rasterio.open(flagged) as a, rasterio.open(suffixed) as b:
        assert a.profile == b.profile
        np.testing.assert_array_equal(a.read(), b.read())


@pytest.mark.parametrize(
    "name, options",
    [("out.cog.tif", {}), ("out.bin", {"format": "cog.tif"})],
    ids=["suffix", "format"],
)
def test_cog_writer_accepts_the_cog_flag(tmp_path, name, options):
    path = tmp_path / name
    sweref(dem()).save(path, cog=True, web_optimized=False, **options)
    assert_valid_cog(path)


def test_cog_writer_refuses_cog_false(tmp_path):
    with pytest.raises(ValueError, match="cog=False"):
        sweref(dem()).save(tmp_path / "out.cog.tif", cog=False, web_optimized=False)
    assert list(tmp_path.iterdir()) == []


def test_cog_writes_a_single_band_without_copying_it(tmp_path, monkeypatch):
    data = dem((1024, 1024))  # 4 MiB of float32
    monkeypatch.setattr(raster_io, "WRITE_STRIP_BYTES", 256 * 1024)
    raster = sweref(data)
    tracemalloc.start()
    try:
        tracemalloc.reset_peak()
        raster.save(tmp_path / "out.cog.tif", web_optimized=False)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    # A whole-band copy alone is data.nbytes.
    assert peak < data.nbytes
    assert_valid_cog(tmp_path / "out.cog.tif")


# Exports a 6000 x 6000 raster in a fresh process and prints how far the save
# raised the peak resident memory, in MiB. "rgb" is a web-optimized uint8 RGB
# raster (103 MiB), "dem" a float32 DEM with nodata kept on its grid
# (137 MiB). A small save first keeps one-time setup (imports, GDAL and PROJ
# initialisation, about 90 MiB) out of the measurement.
CHILD_EXPORT = """
import resource, sys
import numpy as np
import morecantile, rio_cogeo.cogeo, rio_cogeo.profiles
from affine import Affine
from dtcc_core.model import Raster

kind, path = sys.argv[1:3]
n = 6000
rng = np.random.default_rng(0)
data = np.empty((n, n, 3) if kind == "rgb" else (n, n), np.uint8 if kind == "rgb" else np.float32)
for r in range(0, n, 250):
    y, x = np.mgrid[r : r + 250, 0:n].astype(np.float32)
    if kind == "rgb":
        base = (np.sin(x / 300) + np.cos(y / 200)) * 60 + 128
        for b in range(3):
            data[r : r + 250, :, b] = np.clip(base + b * 10 + rng.normal(0, 8, x.shape), 0, 255)
    else:
        data[r : r + 250] = np.sin(x / 500) * 20 + y / 100 + rng.normal(0, 0.2, x.shape)
options = {}
if kind == "dem":
    data[:100, :100] = -9999
    options = {"nodata": -9999.0}
raster = Raster(
    data=data,
    georef=Affine(0.5, 0.0, 672500.0, 0.0, -0.5, 6577500.0),
    crs="EPSG:3006",
    **options,
)
georef = Affine(0.5, 0.0, 672500.0, 0.0, -0.5, 6577500.0)
warm_up = Raster(data=data[:64, :64].copy(), georef=georef, crs="EPSG:3006", **options)
warm_up.save(path + ".warm.cog.tif", web_optimized=kind == "rgb")
scale = 2**20 if sys.platform == "darwin" else 2**10
before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
raster.save(path, web_optimized=kind == "rgb")
after = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
print((after - before) / scale)
"""


def run_cog_export_in_child(tmp_path, kind):
    # Without coverage tracing the child, and with a GDAL cache limit as large
    # as a big machine's default (5% of RAM).
    env = {
        key: value
        for key, value in os.environ.items()
        if not key.startswith(("COV_CORE_", "COVERAGE_"))
    }
    env["GDAL_CACHEMAX"] = "1024"
    result = subprocess.run(
        [sys.executable, "-c", CHILD_EXPORT, kind, str(tmp_path / "out.cog.tif")],
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    return float(result.stdout.strip().splitlines()[-1])


@pytest.mark.skipif(sys.platform == "win32", reason="no resource module")
@pytest.mark.parametrize("kind", ["rgb", "dem"])
def test_cog_export_memory_is_bounded(tmp_path, kind):
    # With its copies in memory and GDAL's cache uncapped the export added
    # 521-801 MiB here; with them on disk and the cache capped, 92-210 MiB.
    extra_mib = run_cog_export_in_child(tmp_path, kind)
    assert extra_mib < 350


def sweref_rgb():
    return samples((64, 48, 3))


@pytest.mark.parametrize(
    "data, options",
    [(sweref_rgb, {}), (dem, {"web_optimized": False})],
    ids=["web_rgb_with_mask", "dem"],
)
def test_cog_leaves_only_the_output_file(tmp_path, data, options):
    sweref(data()).save(tmp_path / "out.cog.tif", **options)
    assert [p.name for p in tmp_path.iterdir()] == ["out.cog.tif"]


def test_cog_removes_its_temporary_file_when_translation_fails(tmp_path, monkeypatch):
    def fail(*args, **kwargs):
        raise RuntimeError("translate failed")

    monkeypatch.setattr("rio_cogeo.cogeo.cog_translate", fail)
    with pytest.raises(RuntimeError, match="translate failed"):
        sweref(dem()).save(tmp_path / "out.cog.tif", web_optimized=False)
    assert list(tmp_path.iterdir()) == []


def test_cog_relative_path_writes_in_the_working_directory(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    sweref(dem()).save("out.cog.tif", web_optimized=False)
    assert [p.name for p in tmp_path.iterdir()] == ["out.cog.tif"]
    assert_valid_cog(tmp_path / "out.cog.tif")


@pytest.mark.parametrize(
    "env_options", [{}, {"GDAL_CACHEMAX": 300 * 1024**2}], ids=["inherited", "set"]
)
def test_cog_export_keeps_the_callers_gdal_cache_limit(tmp_path, env_options):
    with rasterio.Env(**env_options):
        limit = get_gdal_config("GDAL_CACHEMAX")
        sweref(dem()).save(tmp_path / "out.cog.tif", web_optimized=False)
        assert get_gdal_config("GDAL_CACHEMAX") == limit


def test_cog_leaves_no_mask_file_when_gdal_writes_external_masks(tmp_path):
    # GDAL before 3.9 writes masks to .msk files by default.
    with rasterio.Env(GDAL_TIFF_INTERNAL_MASK=False):
        sweref(sweref_rgb()).save(tmp_path / "out.cog.tif")
    assert [p.name for p in tmp_path.iterdir()] == ["out.cog.tif"]
    with rasterio.open(tmp_path / "out.cog.tif") as src:
        assert src.mask_flag_enums[0] == [MaskFlags.per_dataset]


def sweref_rgba():
    return samples((64, 48, 4))


IN_MEMORY_CASES = pytest.mark.parametrize(
    "data, options",
    [
        (sweref_rgb, {}),
        (sweref_rgba, {"alpha": True}),
        (dem, {"web_optimized": False}),
    ],
    ids=["web_rgb_with_mask", "web_rgba", "dem"],
)


@IN_MEMORY_CASES
def test_cog_in_memory_writes_no_temporary_file(tmp_path, data, options, monkeypatch):
    import rio_cogeo.cogeo

    translate = rio_cogeo.cogeo.cog_translate
    calls = []

    def watched(*args, **kwargs):
        calls.append(([p.name for p in tmp_path.iterdir()], kwargs["in_memory"]))
        return translate(*args, **kwargs)

    monkeypatch.setattr(rio_cogeo.cogeo, "cog_translate", watched)
    sweref(data()).save(tmp_path / "out.cog.tif", in_memory=True, **options)
    assert calls == [([], True)]
    assert [p.name for p in tmp_path.iterdir()] == ["out.cog.tif"]


@IN_MEMORY_CASES
def test_cog_in_memory_writes_the_same_cog_as_on_disk(tmp_path, data, options):
    raster = sweref(data())
    memory, disk = tmp_path / "memory.cog.tif", tmp_path / "disk.cog.tif"
    raster.save(memory, in_memory=True, **options)
    raster.save(disk, **options)
    assert_valid_cog(memory)
    with rasterio.open(memory) as a, rasterio.open(disk) as b:
        assert a.profile == b.profile
        assert a.mask_flag_enums == b.mask_flag_enums
        np.testing.assert_array_equal(a.read(), b.read())
        np.testing.assert_array_equal(a.dataset_mask(), b.dataset_mask())


def test_cog_flag_on_tif_path_passes_in_memory_on(tmp_path):
    raster = sweref(dem())
    raster.save(tmp_path / "flag.tif", cog=True, web_optimized=False, in_memory=True)
    assert_valid_cog(tmp_path / "flag.tif")
    assert [p.name for p in tmp_path.iterdir()] == ["flag.tif"]


def test_cog_export_prints_no_progress(tmp_path, capfd):
    sweref(sweref_rgb()).save(tmp_path / "out.cog.tif")
    err = capfd.readouterr().err
    assert "Reading input" not in err
    assert "Writing output" not in err


def test_cog_source_file_is_named_after_the_output(tmp_path, monkeypatch):
    import rio_cogeo.cogeo

    translate = rio_cogeo.cogeo.cog_translate
    names = []

    def watched(src, *args, **kwargs):
        names.append(Path(src.name).name)
        return translate(src, *args, **kwargs)

    monkeypatch.setattr(rio_cogeo.cogeo, "cog_translate", watched)
    sweref(dem()).save(tmp_path / "out.cog.tif", web_optimized=False)
    [name] = names
    assert name.startswith("out.cog.tif.") and name.endswith(".tmp.tif")
