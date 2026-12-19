import os
import tempfile
import warnings
from contextlib import contextmanager
from functools import cache, partial
from pathlib import Path

import numpy as np
import rasterio
import rasterio.merge
from PIL import Image
from rasterio.env import get_gdal_config, set_gdal_config
from rasterio.io import MemoryFile

from ..model import Raster
from . import generic
from .logging import error, warning
from .model import load_model, save_model


def _same_nodata(a, b):
    if a is None or b is None:
        return a is b
    return a == b or (np.isnan(a) and np.isnan(b))


def _load_rasterio(path: Path | list, **kwargs):
    """Load one GeoTIFF, or merge a list of them, into a `Raster`.

    The raster's nodata is the file's nodata value, or that of the first file
    of a list, which also fills the gaps between merged tiles; a list whose
    files disagree on nodata logs a warning. A file without a nodata value,
    including one that marks missing pixels with a mask, keeps the NaN default.
    """
    raster = Raster()
    if not isinstance(path, list):
        path = Path(path)
        if not path.is_file():
            error(f"File {path} does not exist or is not a file.")
            return raster
        with rasterio.open(path) as src:
            data = src.read()
            data = data.squeeze()
            if data.ndim == 3:
                # rasterio returns (channels, height, width)
                # we want (width, heigh, channels)
                data = np.moveaxis(data, 0, -1)

            raster.data = np.squeeze(data)
            raster.georef = src.transform
            raster.crs = str(src.crs) if src.crs else ""
            if src.nodata is not None:
                raster.nodata = float(src.nodata)
    else:
        if "merge_method" in kwargs:
            merge_method = kwargs["merge_method"]
            if merge_method not in ["first", "last", "min", "max"]:
                warning(f"Invalid merge method: {merge_method}. Using 'first' instead.")
                merge_method = "first"
        else:
            merge_method = "first"
        with rasterio.open(path[0]) as src:
            raster.crs = str(src.crs) if src.crs else ""
            nodata = src.nodata
        for other in path[1:]:
            with rasterio.open(other) as src:
                if not _same_nodata(src.nodata, nodata):
                    warning(
                        f"{other} has nodata {src.nodata}, but {path[0]} has "
                        f"{nodata}; the merged raster uses {nodata}."
                    )
        data, transform = rasterio.merge.merge(path, method=merge_method, nodata=nodata)
        raster.data = data.squeeze()
        raster.georef = transform
        if nodata is not None:
            raster.nodata = float(nodata)

    return raster


def _load_csv(path, delimiter=",", **kwargs):
    raster = Raster()
    data = np.loadtxt(path, delimiter=delimiter)
    raster.data = data
    return raster


def load(path, delimiter=",", *, validate_schema=True) -> Raster:
    """
    Load a raster file as a `Raster` object.

    A GeoTIFF's nodata value becomes the raster's ``nodata``; a list of
    GeoTIFFs is merged with the first file's nodata, and a warning is logged
    if the files disagree.

    Parameters
    ----------
    path : str
        The path to the raster file.
    delimiter : str
        The delimiter used in case of a CSV file (default ",").

    Returns
    -------
    Raster
        A `Raster` object representing the raster file loaded.
    """

    if isinstance(path, (str, Path)) and Path(path).suffix.lower() == ".dtcc":
        return load_model(path, expected_type=Raster, validate_schema=validate_schema)
    if validate_schema is not True:
        raise ValueError("validate_schema applies to .dtcc input")
    return generic.load(path, "raster", Raster, _load_formats, delimiter=delimiter)


def _save_json_raster(raster, path):
    path.write_text(raster.to_json())


# Largest array copied at once when writing (height, width, channels) data.
WRITE_STRIP_BYTES = 8 * 1024**2
# GDAL block cache limit while a COG is exported.
COG_GDAL_CACHE_BYTES = 64 * 1024**2


def _save_geotif(
    raster, path, alpha=False, cog=False, web_optimized=True, in_memory=False
):
    """Write a GeoTIFF with the raster's CRS and nodata, if set.

    (height, width, channels) data is written in windows of at most
    WRITE_STRIP_BYTES, all bands of a window at once, so no band-first copy of
    the whole array is made and each compressed strip is written once.
    With ``alpha=True`` the last band is labelled alpha, which GeoTIFF supports
    for two bands (gray, alpha) or four (red, green, blue, alpha); otherwise no
    band is, whatever the band count. A CRS of "" or "None" (how the loader
    records a file without one) is not written. With ``cog=True`` the raster
    is written by ``_save_cog`` instead, with ``alpha``, ``web_optimized`` and
    ``in_memory``; ``web_optimized`` and ``in_memory`` are ignored otherwise.
    """
    if cog:
        return _save_cog(
            raster,
            path,
            alpha=alpha,
            web_optimized=web_optimized,
            in_memory=in_memory,
        )
    if alpha and raster.channels not in (2, 4):
        raise ValueError(
            f"alpha needs a raster with 2 or 4 bands, not {raster.channels}"
        )
    data = raster.data
    profile = dict(
        driver="GTiff",
        height=raster.height,
        width=raster.width,
        count=raster.channels,
        dtype=data.dtype,
        transform=raster.georef,
        compress="DEFLATE",
    )
    if raster.crs and raster.crs != "None":
        profile["crs"] = raster.crs
    if not np.isnan(raster.nodata):
        profile["nodata"] = raster.nodata
    if raster.channels > 1:
        profile["alpha"] = "YES" if alpha else "UNSPECIFIED"
    with rasterio.open(path, "w", **profile) as dst:
        if raster.channels == 1:
            dst.write(data, 1)
        else:
            _write_bands_in_windows(dst, data)
    return True


def _save_cog(
    raster: Raster,
    path: str | Path,
    alpha=False,
    web_optimized=True,
    in_memory=False,
    cog=True,
):
    """Write a cloud-optimized GeoTIFF with the raster's CRS and nodata, if set.

    With ``web_optimized=True`` the raster is reprojected to EPSG:3857 web
    mercator tiles and compressed with JPEG, or WebP when ``alpha=True``; only
    uint8 data with a CRS is accepted, with 1 or 3 bands for JPEG and 4 (red,
    green, blue, alpha) for WebP. Pixels the reprojection leaves
    uncovered are masked when the raster has no nodata value or alpha band.
    Otherwise the raster keeps its grid and is compressed with DEFLATE.
    ``alpha`` labels the last band alpha, as for ``_save_geotif``. ``cog=True``
    is accepted, as ``_save_geotif`` takes it, and ``cog=False`` is refused:
    this writer always writes a COG.

    The raster is first written to an uncompressed, tiled source file, named
    after the output so that one left by a killed process can be traced.
    rio-cogeo copies that to an uncompressed intermediate file on the output's
    grid, builds overviews in it, and compresses it into the output. With
    ``in_memory=False`` the source and intermediate are temporary files in the
    output's folder, together about twice the raster's size; with
    ``in_memory=True`` they are held in GDAL's in-memory file system instead,
    and only the output is written to disk. Both are removed when the export
    ends, whether or not it succeeds. GDAL's block cache is limited to
    COG_GDAL_CACHE_BYTES during the export, and the caller's limit is restored
    after it.
    """
    import morecantile
    from rio_cogeo.cogeo import cog_translate
    from rio_cogeo.profiles import cog_profiles

    if not cog:
        raise ValueError(
            f"{Path(path).name} is written as a COG; cog=False needs a .tif path."
        )
    if alpha and raster.channels not in (2, 4):
        raise ValueError(
            f"alpha needs a raster with 2 or 4 bands, not {raster.channels}"
        )
    has_crs = bool(raster.crs) and raster.crs != "None"
    data = raster.data
    profile = dict(
        driver="GTiff",
        height=raster.height,
        width=raster.width,
        count=raster.channels,
        dtype=data.dtype,
        transform=raster.georef,
        tiled=True,
    )
    if has_crs:
        profile["crs"] = raster.crs
    if not np.isnan(raster.nodata):
        profile["nodata"] = raster.nodata
    if raster.channels > 1:
        profile["alpha"] = "YES" if alpha else "UNSPECIFIED"

    if web_optimized:
        if data.dtype != np.uint8:
            error("Web optimized COG requires uint8 data. Convert before exporting.")
        if not has_crs:
            error("Web optimized COG requires a CRS to reproject from.")
        _check_web_cog_bands(raster.channels, alpha)
        if alpha:
            cog_profile = cog_profiles.get("webp")
        else:
            cog_profile = cog_profiles.get("jpeg")
    else:
        cog_profile = cog_profiles.get("deflate")

    # A nodata value or alpha band marks missing pixels in the output itself,
    # as the loader reads them; an internal mask would replace either. The
    # mask is added only where neither exists and web optimization leaves
    # uncovered pixels. JPEG cannot keep either, so rio-cogeo masks them.
    add_mask = web_optimized and np.isnan(raster.nodata) and not alpha

    # GDAL's cache limit is restored by hand: a rasterio.Env nested in a
    # caller's Env leaves its own limit in place when it exits.
    # Internal masks keep .msk files of the temporary files from being left
    # behind where GDAL (before 3.9) writes masks externally by default.
    cache_limit = get_gdal_config("GDAL_CACHEMAX")
    try:
        with (
            rasterio.Env(GDAL_TIFF_INTERNAL_MASK=True),
            _cog_source(Path(path), in_memory) as source,
        ):
            set_gdal_config("GDAL_CACHEMAX", COG_GDAL_CACHE_BYTES)
            with rasterio.open(source, "w", **profile) as tmp:
                _write_bands_in_windows(tmp, data)
                if add_mask:
                    # rio-cogeo tracks which reprojected pixels the source
                    # covers only for a source with a mask or alpha band.
                    tmp.write_mask(True)
            with rasterio.open(source) as tmp:
                cog_translate(
                    tmp,
                    path,
                    cog_profile,
                    tms=(
                        morecantile.tms.get("WebMercatorQuad")
                        if web_optimized
                        else None
                    ),
                    add_mask=add_mask,
                    in_memory=in_memory,
                    quiet=True,
                )
    finally:
        set_gdal_config("GDAL_CACHEMAX", cache_limit)

    return True


def _check_web_cog_bands(bands, alpha):
    """Raise ValueError if a web optimized COG's codec cannot take ``bands``.

    JPEG, used without alpha, takes 1 or 3 bands; WebP, used with alpha, is
    given 4 (red, green, blue, alpha), as alpha allows 2 or 4 bands and WebP
    takes 3 or 4.
    """
    if alpha and bands != 4:
        raise ValueError(
            "A web optimized COG with alpha is compressed with WebP, which "
            f"takes 4 bands (red, green, blue, alpha), not {bands}; use "
            "web_optimized=False to keep the raster's grid and bands."
        )
    if not alpha and bands not in (1, 3):
        hint = (
            "alpha=True if the last band is alpha"
            if bands == 4
            else "web_optimized=False to keep the raster's grid and bands"
        )
        raise ValueError(
            "A web optimized COG is compressed with JPEG, which takes 1 or 3 "
            f"bands, not {bands}; use {hint}."
        )


@contextmanager
def _cog_source(path, in_memory):
    """Yield the path of a COG export's source file and remove the file after.

    The file is a temporary file next to ``path``, named after it, or one in
    GDAL's in-memory file system when ``in_memory=True``.
    """
    if in_memory:
        with MemoryFile(ext=".tif") as memfile:
            yield memfile.name
        return
    fd, source = tempfile.mkstemp(
        prefix=f"{path.name}.", suffix=".tmp.tif", dir=path.parent
    )
    os.close(fd)
    try:
        yield source
    finally:
        os.remove(source)


def _write_bands_in_windows(dst, data):
    # (height, width) data is one band.
    if data.ndim == 2:
        data = data[..., np.newaxis]
    height, width, channels = data.shape
    pixel_bytes = channels * data.dtype.itemsize
    cols = max(1, min(width, WRITE_STRIP_BYTES // pixel_bytes))
    rows = max(1, min(height, WRITE_STRIP_BYTES // (cols * pixel_bytes)))
    # One buffer for every window; each window uses a contiguous prefix of it.
    # Rasterio writes a C-contiguous (bands, rows, cols) array with a list of
    # band indexes without copying it. Writing all bands of a window together
    # keeps GDAL from rewriting a pixel-interleaved strip once per band when its
    # block cache cannot hold the image.
    buffer = np.empty(channels * rows * cols, dtype=data.dtype)
    indexes = list(range(1, channels + 1))
    for row in range(0, height, rows):
        for col in range(0, width, cols):
            source = data[row : row + rows, col : col + cols]
            block = buffer[: source.size].reshape((channels, *source.shape[:2]))
            np.copyto(block, np.moveaxis(source, -1, 0))
            dst.write(
                block,
                indexes,
                window=rasterio.windows.Window(
                    col, row, source.shape[1], source.shape[0]
                ),
            )


def _save_image(raster, path):
    suffix = path.suffix.lower()
    wld_suffix = f"{suffix[0]}{suffix[-1]}w"
    wld_path = path.with_suffix(wld_suffix)
    data = raster.data
    if raster.channels == 1:
        data = np.repeat(data[:, :, np.newaxis], 3, axis=2)
    with open(wld_path, "w") as f:
        f.write(
            f"{raster.georef.a}\n{raster.georef.b}\n{raster.georef.d}\n{raster.georef.e}\n{raster.georef.xoff}\n{raster.georef.yoff}"
        )
    im = Image.fromarray(data)
    im.save(path)
    return True


def valid_pixels(data, nodata):
    """Mask of (height, width) pixels that hold data.

    A pixel is invalid when it is NaN or equals a finite ``nodata``; a pixel
    of a multi-band array is invalid when every band is. Integer data is
    compared exactly, so only an integer-valued ``nodata`` within the dtype's
    range matches any pixel.
    """
    invalid = np.isnan(data) if data.dtype.kind == "f" else np.zeros(data.shape, bool)
    if data.dtype.kind in "iu":
        if np.isfinite(nodata) and float(nodata).is_integer():
            value = int(nodata)
            info = np.iinfo(data.dtype)
            if info.min <= value <= info.max:
                invalid |= data == value
    elif not np.isnan(nodata):
        invalid |= data == nodata
    return ~invalid.all(axis=-1) if data.ndim == 3 else ~invalid


def _placement(crs, transform, width, height, nodata):
    from rasterio.warp import transform_bounds

    corners = [
        transform * c for c in ((0, 0), (width, 0), (0, height), (width, height))
    ]
    xs, ys = zip(*corners, strict=True)
    bounds = [min(xs), min(ys), max(xs), max(ys)]
    return {
        "crs": crs,
        "transform": [float(value) for value in list(transform)[:6]],
        "width": int(width),
        "height": int(height),
        "bounds": [float(value) for value in bounds],
        "bounds_wgs84": list(transform_bounds(crs, "EPSG:4326", *bounds)),
        "nodata": "NaN" if np.isnan(nodata) else float(nodata),
    }


@cache
def _warn_approximate_placement():
    """Warn, once per process, that PNG placement is approximate."""
    warnings.warn(
        f"rasterio {rasterio.__version__} cannot place PNG pixels exactly; "
        "placement is approximate to within 1/8 source pixel. Python 3.12+ with "
        "rasterio 1.5.1+ places exactly.",
        UserWarning,
        stacklevel=3,
    )


def write_placed_png(raster, path, *, band=None, value_range=None, colormap=None):
    """Write a north-up EPSG:3857 RGBA PNG of ``raster`` and return its placement.

    The grid comes from ``rasterio.warp.calculate_default_transform``. With
    ``band=None`` the uint8 RGB(A) bands are written as they are; otherwise
    that band is mapped through the named matplotlib ``colormap`` over
    ``value_range``, with values at or below the low end in the low colour.
    Integer data is resampled nearest and floating data bilinear; the
    validity mask is resampled nearest and becomes alpha (existing alpha is
    kept), and invalid or uncovered pixels are fully transparent black.
    """
    from inspect import signature

    import matplotlib
    from rasterio.control import GroundControlPoint
    from rasterio.warp import Resampling, calculate_default_transform, reproject

    # Exact transformation: the approximate default moves pixel picks. Older
    # rasterio lacks the parameter and would pass it on to GDAL unchecked.
    exact = {"tolerance": 0} if "tolerance" in signature(reproject).parameters else {}
    if not exact:
        _warn_approximate_placement()
    width, height = raster.width, raster.height
    corners = ((0, 0), (width, 0), (0, height), (width, height))
    gcps = [
        GroundControlPoint(row, col, *(raster.georef * (col, row)), z=0.0)
        for col, row in corners
    ]
    transform, dst_width, dst_height = calculate_default_transform(
        raster.crs, "EPSG:3857", width, height, gcps=gcps
    )

    def warp(source, resampling, nodata=None):
        fill = np.nan if source.dtype.kind == "f" else 0
        destination = np.full((dst_height, dst_width), fill, dtype=source.dtype)
        reproject(
            source,
            destination,
            src_transform=raster.georef,
            src_crs=raster.crs,
            src_nodata=nodata,
            dst_transform=transform,
            dst_crs="EPSG:3857",
            dst_nodata=nodata,
            resampling=resampling,
            **exact,
        )
        return destination

    rgb = band is None
    data = raster.data if rgb or raster.data.ndim == 2 else raster.data[..., band]
    valid = valid_pixels(data, raster.nodata)
    mask = warp(valid.astype(np.uint8), Resampling.nearest) == 1
    if rgb:
        bands = [warp(data[..., i], Resampling.nearest) for i in range(data.shape[2])]
        if len(bands) == 3:
            bands.append(np.full_like(bands[0], 255))
        rgba = np.stack(bands, axis=-1)
    else:
        source = np.where(valid, data, np.nan).astype(np.float64)
        resampling = (
            Resampling.nearest if data.dtype.kind in "iu" else Resampling.bilinear
        )
        values = warp(source, resampling, nodata=np.nan)
        low, high = value_range
        if high > low:
            values = np.clip((values - low) / (high - low), 0.0, 1.0)
        else:
            values = np.zeros_like(values)
        rgba = matplotlib.colormaps[colormap](values, bytes=True)
    rgba[~mask] = 0
    Image.fromarray(rgba).save(path, format="PNG")
    return _placement("EPSG:3857", transform, dst_width, dst_height, raster.nodata)


def write_georeferenced_tif(raster, path, *, unit=None, description=None):
    """Write ``raster`` on its own grid as a GeoTIFF and return its placement.

    The file carries the CRS, geotransform, every band and the nodata value
    (NaN only for floating data); ``unit`` and ``description`` are set on every
    band when given. Band 4 of a uint8 four-band raster is labelled alpha, as
    the PNG artifact reads it as RGBA; no band of any other raster is.
    """
    nodata = raster.nodata
    profile = dict(
        driver="GTiff",
        height=raster.height,
        width=raster.width,
        count=raster.channels,
        dtype=raster.data.dtype,
        crs=raster.crs,
        transform=raster.georef,
        compress="DEFLATE",
    )
    if not np.isnan(nodata) or raster.data.dtype.kind == "f":
        profile["nodata"] = nodata
    if raster.channels > 1:
        rgba = raster.data.dtype == np.uint8 and raster.channels == 4
        profile["alpha"] = "YES" if rgba else "UNSPECIFIED"
    with rasterio.open(path, "w", **profile) as dst:
        if raster.channels == 1:
            dst.write(raster.data.reshape(raster.height, raster.width), 1)
        else:
            _write_bands_in_windows(dst, raster.data)
        for index in range(1, raster.channels + 1):
            if unit is not None:
                dst.set_band_unit(index, unit)
            if description is not None:
                dst.set_band_description(index, description)
    return _placement(raster.crs, raster.georef, raster.width, raster.height, nodata)


def _save_csv(raster, path):
    np.savetxt(path, raster.data, delimiter=",")
    return True


def save(raster: Raster, path, **kwargs):
    """
    Save a `Raster` object to a file.

    The format follows the path's extension, whatever its case: ``.tif``
    (GeoTIFF), ``.cog.tif`` (cloud-optimized GeoTIFF), ``.png`` or ``.jpg``
    (with a world file beside it), ``.csv``, ``.json`` or ``.dtcc``. The
    options below apply only to the formats named; the others do not take
    them.

    Parameters
    ----------
    raster : Raster
        The `Raster` object to save.
    path : str or pathlib.Path
        The path to the output file. Missing folders are created.
    format : str, optional
        Write this format, an extension such as ``"tif"`` or ``"cog.tif"``,
        whatever the path's extension.
    alpha : bool, optional
        ``.tif`` and ``.cog.tif``. Label the last band alpha, for a raster with
        2 bands (gray, alpha) or 4 (red, green, blue, alpha). A web optimized
        COG with alpha needs 4 bands and is compressed with WebP, which keeps
        the alpha band, instead of JPEG. Default False.
    cog : bool, optional
        ``.tif``. Write a cloud-optimized GeoTIFF, as ``.cog.tif`` does.
        Default False. ``.cog.tif`` always writes one: it accepts True and
        refuses False.
    web_optimized : bool, optional
        Cloud-optimized GeoTIFFs (``.cog.tif``, or ``.tif`` with ``cog=True``).
        True reprojects to EPSG:3857 web mercator tiles compressed with JPEG,
        or WebP with ``alpha=True``, for imagery shown on web maps; it needs
        uint8 data, a CRS, and 1 or 3 bands, or 4 with ``alpha=True``. False
        keeps the raster's grid, data type and values and compresses with
        DEFLATE, as elevation and other measured data need. Default True.
    in_memory : bool, optional
        Cloud-optimized GeoTIFFs. The export makes two uncompressed temporary
        copies of the raster, together about twice its size. False writes them
        as temporary files in the output's folder; True holds them in memory,
        for when that folder cannot take them and memory is plentiful.
        Default False.
    validate_schema : bool, optional
        ``.dtcc``. Check the model against its schema before saving.
        Default True.
    """

    path = Path(path)
    return generic.save(raster, path, "raster", _save_formats, **kwargs)


_load_formats = {
    Raster: {
        ".dtcc": partial(load_model, expected_type=Raster),
        ".tif": _load_rasterio,
        ".geotif": _load_rasterio,
        ".png": _load_rasterio,
        ".asc": _load_rasterio,
        ".csv": _load_csv,
        ".txt": _load_csv,
    }
}

_save_formats = {
    Raster: {
        ".dtcc": save_model,
        ".json": _save_json_raster,
        ".tif": _save_geotif,
        ".cog.tif": _save_cog,
        ".png": _save_image,
        ".jpg": _save_image,
        ".csv": _save_csv,
    }
}
