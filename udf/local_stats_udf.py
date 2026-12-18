"""
Local VH statistics moving-window UDF for openEO/CDSE.

Inputs:
    - Datacube containing the VH band
    - Window size
    - Output statistic (mean or standard deviation)

Output: single-band datacube containing the requested
statistic.
"""
import openeo
import numpy as np
import xarray as xr

from scipy.ndimage import uniform_filter
from openeo.udf import XarrayDataCube


def apply_datacube(
    cube: XarrayDataCube,
    context: dict
) -> XarrayDataCube:

    arr = cube.get_array()

    size = int(context["size"])
    output = context["output"]

    data = arr.sel(bands="VH")

    img = data.values

    arr_clean = np.where(np.isnan(img), 0, img)
    
    # --------------------------------------------------
    # Filter only spatial dimensions x and y
    # --------------------------------------------------
    
    spatial_size = tuple(
        size if dim in ("x", "y") else 1
        for dim in data.dims
    )

    local_mean = uniform_filter(
        arr_clean,
        size=spatial_size,
        mode="reflect"
    )

    local_sq_mean = uniform_filter(
        arr_clean**2,
        size=spatial_size,
        mode="reflect"
    )

    local_var = np.clip(
        local_sq_mean - local_mean**2,
        0,
        None
    )

    local_std = np.sqrt(local_var)

    if output == "mean":
        result = local_mean
    elif output == "std":
        result = local_std
    else:
        raise ValueError("Invalid output type")

    result_da = xr.DataArray(
        result,
        dims=data.dims,
        coords=data.coords
    )

    result_da = result_da.expand_dims(
        bands=["VH"]
    )

    return XarrayDataCube(result_da)
