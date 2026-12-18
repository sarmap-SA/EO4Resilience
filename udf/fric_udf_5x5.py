"""
FRic moving-window UDF for openEO/CDSE.

Input: 
    - a datacube containing either three or four 
      normalized trait bands

Output: same bands and spatial coordinates; FRic is 
stored in the FIRST input band, other bands are NaN 
placeholders.
"""
import numpy as np
import xarray as xr
from scipy.spatial import ConvexHull, QhullError
from numpy.lib.stride_tricks import sliding_window_view

WINDOW_SIZE = 5


def apply_datacube(
    cube: xr.DataArray, 
    context: dict
) -> xr.DataArray:
    
    if "t" in cube.dims:
        raise ValueError("The FRic stack must not have dimension t")
    
    if not all(d in cube.dims for d in ("bands", "y", "x")):
        raise ValueError("FRic requires exactly bands, y, x dimensions (no t)")
    
    data = cube.transpose("bands", "y", "x")
    values = np.asarray(data.values, dtype=np.float64)
    n_traits, height, width = values.shape
    
    if n_traits not in (3, 4):
        raise ValueError("Expected either three or four normalized trait bands")

    radius = WINDOW_SIZE // 2
    padded = np.pad(values, ((0, 0), (radius, radius), (radius, radius)),
                    mode="constant", constant_values=np.nan)
    
    windows = sliding_window_view(padded, (WINDOW_SIZE, WINDOW_SIZE), axis=(1, 2))
    
    # View, not an eager copy of the full window tensor.
    vectors = windows.transpose(1, 2, 3, 4, 0)
    fric = np.full((height, width), np.nan, dtype=np.float32)
    
    valid_center = np.all(np.isfinite(values), axis=0)

    for row in range(height):
        for col in range(width):
            if not valid_center[row, col]:
                continue

            traits = vectors[row, col].reshape(-1, n_traits)
            traits = traits[np.all(np.isfinite(traits), axis=1)]

            if traits.shape[0] < n_traits + 1:
                continue

            try:
                fric[row, col] = ConvexHull(traits).volume
            except (QhullError, ValueError):
                pass

    output = np.full(values.shape, np.nan, dtype=np.float32)
    output[0] = fric
    
    return xr.DataArray(
        output,
        dims=("bands", "y", "x"),
        coords={"bands": data.coords["bands"],
                "y": data.coords["y"], "x": data.coords["x"]},
        attrs=data.attrs,
    ).transpose(*cube.dims)
