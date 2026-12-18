"""
3x3 spatial median filtering UDF for openEO/CDSE.

Inputs:
    - Datacube containing the data to filter

Output: median-filtered datacube with unchanged
dimensions and coordinates.
"""
import openeo
import xarray as xr
from scipy.ndimage import median_filter
from openeo.udf import XarrayDataCube

def apply_datacube(
    cube: XarrayDataCube, 
    context: dict
) -> XarrayDataCube:

    arr = cube.get_array()

    kernel = tuple(
        3 if dim in ("x", "y") else 1
        for dim in arr.dims
    )

    filtered = median_filter(
        arr.values,
        size=kernel,
        mode="reflect"
    )

    return XarrayDataCube(
        xr.DataArray(
            filtered,
            dims=arr.dims,
            coords=arr.coords,
            attrs=arr.attrs
        )
    )
