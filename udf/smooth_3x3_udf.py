"""
3x3 masked VH smoothing filter UDF for openEO/CDSE.

Inputs:
    - Datacube containing VH and validity mask bands

Output: same bands and dimensions, with smoothed VH
values converted to dB and unchanged validity mask.
"""
import openeo
import numpy as np
from scipy.ndimage import convolve
from openeo.udf import XarrayDataCube


def apply_datacube(cube: XarrayDataCube, context: dict) -> XarrayDataCube:

    arr = cube.get_array()

    vh_da = arr.sel(bands="VH")
    mask_da = arr.sel(bands="valid_mask")

    vh = vh_da.values.astype(np.float64)
    mask = mask_da.values.astype(np.float64)

    valid = (
        np.isfinite(vh)
        & (vh > 0)
        & np.isfinite(mask)
        & (mask == 1)
    )

    kernel = np.ones(
        (1,) * (vh.ndim - 2) + (3, 3),
        dtype=np.float64
    )

    numerator = convolve(
        np.where(valid, vh, 0.0),
        kernel,
        mode="constant",
        cval=0.0
    )

    denominator = convolve(
        valid.astype(np.float64),
        kernel,
        mode="constant",
        cval=0.0
    )

    smooth = np.full(vh.shape, np.nan, dtype=np.float64)

    np.divide(
        numerator,
        denominator,
        out=smooth,
        where=denominator > 0
    )

    smooth[~valid] = np.nan

    with np.errstate(divide="ignore", invalid="ignore"):
        smooth_db = np.where(
            np.isfinite(smooth) & (smooth > 0),
            10.0 * np.log10(np.maximum(smooth, 1e-6)),
            np.nan
        )

    smooth_db = np.where(
        valid,
        smooth_db,
        np.nan
    )

    # Keep original bands and dimensions
    result = arr.copy(deep=True)
    result.loc[{"bands": "VH"}] = smooth_db.astype(np.float32)

    return XarrayDataCube(result)
