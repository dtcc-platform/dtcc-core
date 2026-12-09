from logging import info

import numpy as np
from affine import Affine

from ...model import Raster
from ..register import register_model_method


@register_model_method
def fill_holes(raster: Raster) -> Raster:
    """
    Fill nodata holes in a raster using nearest-neighbor values.

    Parameters
    ----------
    raster : Raster
        Raster with nodata holes to fill.

    Returns
    -------
    Raster
        Copy of the raster with nodata pixels filled.
    """
    # Imported here rather than at module scope to keep scipy off the
    # `import dtcc_core` path. See issue #87.
    import scipy.ndimage

    filled_raster = raster.copy()
    data = filled_raster.data
    nodata = filled_raster.nodata
    mask = np.isnan(data) if np.isnan(nodata) else data == nodata
    if np.all(mask):
        raise ValueError("Cannot fill a raster without any valid values")
    if np.any(mask):
        info(f"filling {mask.sum()} holes in raster")
        ind = scipy.ndimage.distance_transform_edt(
            mask, return_distances=False, return_indices=True
        )
        data = data[tuple(ind)]
    filled_raster.data = data
    return filled_raster


@register_model_method
def fill_small_holes(raster: Raster, hole_size=1, nodata=None) -> Raster:
    """
    Fill small holes in a raster using nearest-neighbor interpolation.

    Parameters
    ----------
    raster : Raster
        Raster with nodata holes to fill.
    hole_size : int, optional
        Largest hole area to fill; non-positive values skip filling. Default is 1.
    nodata : float, optional
        Value treated as nodata. If ``None``, uses the raster nodata value.

    Returns
    -------
    Raster
        Raster with small holes filled.

    Raises
    ------
    ValueError
        If no nodata value is provided and the raster has no nodata.
    """
    if hole_size <= 0:
        return raster

    if nodata is None:
        nodata = raster.nodata
    if nodata is None:
        raise ValueError("No nodata value provided and raster has no nodata value.")
    # Imported here rather than at module scope to keep skimage off the
    # `import dtcc_core` path. See issue #87.
    import skimage as ski

    mask_data = raster.data != nodata

    # convert hole_size from area to pixel count
    hole_size = abs(hole_size / (raster.cell_size[0] * raster.cell_size[1]))

    filled_mask_data = ski.morphology.remove_small_holes(
        mask_data, area_threshold=hole_size, out=mask_data
    )

    filled_raster = fill_holes(raster)
    # filled_holes_mask = np.logical_xor(mask_data, filled_mask_data)

    filled_raster.data *= filled_mask_data

    return filled_raster


@register_model_method
def resample(raster: Raster, cell_size=None, scale=None, method="bilinear"):
    """
    Resample a raster to a new cell size or by a scale factor.

    The resampled raster covers the same area as the input. Larger cells give
    fewer pixels: doubling the cell size halves the number of rows and
    columns. Rows follow the y cell size, columns the x cell size, and the
    band axis of a multi-band raster is left unchanged.

    The pixel count along each axis is rounded to a whole number, and the
    bounds are kept exact. When the extent is not a multiple of the requested
    cell size, the cell size of the result is therefore slightly different
    from the one requested: a 10 m wide raster resampled to 3 m cells gets
    3 columns of 10/3 m.

    Parameters
    ----------
    raster : Raster
        Raster to resample.
    cell_size : float, optional
        New cell size in meters, used for both x and y; overrides ``scale``
        if provided.
    scale : float, optional
        Multiplicative factor for the cell size along each axis; required if
        ``cell_size`` is None. ``scale=2`` doubles the cell size.
    method : {"bilinear", "nearest", "cubic"}, optional
        Resampling method; default is "bilinear".

    Returns
    -------
    Raster
        Resampled raster.

    Raises
    ------
    ValueError
        If neither ``cell_size`` nor ``scale`` is provided, if the one used is
        not positive, if ``method`` is invalid, or if the result would have no
        rows or columns.
    """
    sample_methods = {
        "bilinear": 1,
        "nearest": 0,
        "cubic": 3,
    }
    if cell_size is None and scale is None:
        raise ValueError("Either cell_size or scale must be specified")
    if method not in sample_methods:
        raise ValueError(
            f"Invalid resampling method, use one of {list(sample_methods.keys())}"
        )
    # Imported here rather than at module scope to keep scipy off the
    # `import dtcc_core` path. See issue #87.
    import scipy.ndimage

    old_x, old_y = abs(raster.cell_size[0]), abs(raster.cell_size[1])
    if cell_size is not None:
        if not cell_size > 0:
            raise ValueError(f"cell_size must be positive, got {cell_size}")
        new_x = new_y = cell_size
    else:
        if not scale > 0:
            raise ValueError(f"scale must be positive, got {scale}")
        new_x, new_y = old_x * scale, old_y * scale

    # Over a fixed area the pixel count goes as old cell size / new cell size.
    # Rows follow y, columns follow x; any band axis keeps its length.
    zoom = (old_y / new_y, old_x / new_x) + (1,) * (raster.data.ndim - 2)

    _raster = raster.copy()
    if all(z == 1 for z in zoom):
        return _raster
    _raster.data = scipy.ndimage.zoom(
        raster.data,
        zoom,
        order=sample_methods[method],
        mode="nearest",
        grid_mode=True,
    )
    if _raster.height == 0 or _raster.width == 0:
        raise ValueError(
            f"Resampling {raster.height} rows x {raster.width} columns to "
            f"cells of {new_x} (x) by {new_y} (y) leaves no rows or columns"
        )
    # Keep the origin and the extent; the cell size follows from the
    # rounded pixel count.
    _raster.georef = raster.georef @ Affine.scale(
        raster.width / _raster.width, raster.height / _raster.height
    )

    return _raster
