"""
Multidimensional RaoQ UDF for openEO/CDSE.

Input: 
    - a datacube containing either three or four
      normalized trait bands

Output: same bands and spatial coordinates; Rao's Q
is stored in the FIRST input band, other bands are 
NaN placeholders.
"""
import numpy as np
import xarray as xr
from numpy.lib.stride_tricks import sliding_window_view

WINDOW_SIZE = 5


def apply_datacube(
    cube: xr.DataArray, 
    context: dict
) -> xr.DataArray:
    
    if "t" in cube.dims:
        raise ValueError("The RaoQ stack must not have dimension t")
    
    if not all(d in cube.dims for d in ("bands", "y", "x")):
        raise ValueError("RaoQ requires exactly bands, y, x dimensions")
    
    data = cube.transpose("bands", "y", "x")
    values = np.asarray(data.values, dtype=np.float64)
    n_traits, height, width = values.shape
    
    if n_traits not in (3, 4):
        raise ValueError("Expected either three or four normalized trait bands")

    
    radius = WINDOW_SIZE // 2
    padded = np.pad(values, ((0, 0), (radius, radius), (radius, radius)),
                    mode="constant", constant_values=np.nan)
    
    windows = sliding_window_view(padded, (WINDOW_SIZE, WINDOW_SIZE), axis=(1, 2))
    vectors = windows.transpose(1, 2, 3, 4, 0).reshape(
        height * width, WINDOW_SIZE * WINDOW_SIZE, n_traits)

    # spectralrao: 2 * sum_{i<j} d(i,j) / window**4.
    result = np.zeros(height * width, dtype=np.float64)
    batch_size = 64
    n = WINDOW_SIZE * WINDOW_SIZE
    for start in range(0, height * width, batch_size):
        end = min(start + batch_size, height * width)
        v = vectors[start:end]
        valid = np.all(np.isfinite(v), axis=2)
        safe = np.where(valid[..., None], v, 0.0)
        diffs = safe[:, :, None, :] - safe[:, None, :, :]
        distances = np.sqrt(np.sum(diffs * diffs, axis=-1))
        pair_valid = valid[:, :, None] & valid[:, None, :]
        
        result[start:end] = np.sum(
            np.where(pair_valid, distances, 0.0), axis=(1, 2)
        ) / (n * n)

    valid_center = np.all(np.isfinite(values), axis=0)

    output = np.full(values.shape, np.nan, dtype=np.float32)
    output[0] = np.where(
        valid_center,
        result.reshape(height, width),
        np.nan
    ).astype(np.float32)
    
    return xr.DataArray(
        output,
        dims=("bands", "y", "x"),
        coords={"bands": data.coords["bands"],
                "y": data.coords["y"], "x": data.coords["x"]},
    ).transpose(*cube.dims)
