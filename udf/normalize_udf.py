"""
Percentile-based CV normalization UDF for openEO/CDSE.

Inputs:
    - Datacube containing CV, P10 and P90 bands

Output: single-band datacube containing the normalized
CV values in the range [0, 1].
"""
import openeo
import numpy as np
import xarray as xr
from openeo.udf import XarrayDataCube

def apply_datacube(
    cube: XarrayDataCube,
    context: dict
) -> XarrayDataCube:

    arr = cube.get_array()

    cv = arr.sel(bands="CV")
    p10 = arr.sel(bands="P10")
    p90 = arr.sel(bands="P90")
    
    # --------------------------------------------------
    # Percentiles are constant across the AOI
    # Keep spatial dimensions for broadcasting
    # --------------------------------------------------
    
    valid = (
        np.isfinite(p10)
        & np.isfinite(p90)
        & (p90 != p10)
    )

    safe_min = xr.where(valid, p10, 0)
    safe_delta = xr.where(valid, p90 - p10, 1)

    normalized = (cv - safe_min) / safe_delta
    
    # --------------------------------------------------
    # Explicitly force invalid results to zero
    # --------------------------------------------------
    
    result = xr.where(
        valid,
        normalized.clip(min=0, max=1),
        0.0
    )

    result = result.expand_dims(
        bands=["VH"]
    )

    return XarrayDataCube(result)
