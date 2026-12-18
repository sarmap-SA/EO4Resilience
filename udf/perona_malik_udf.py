"""
Perona-Malik despeckling filter UDF for openEO/CDSE.

Inputs:
    - Single-band datacube containing the data to filter
    - Conductance parameter (k)
    - Diffusion rate (g)
    - Number of iterations (iters)
    - Optional clipping to [0, 1]

Output: single-band datacube containing the filtered
values.
"""
import openeo
from openeo.udf import XarrayDataCube
import numpy as np


def apply_pm_filter(img, iters=10, k=0.10, g=0.10):
    mask_nan = np.isnan(img)
    im = np.where(mask_nan, 0, img).astype(np.float32)

    for _ in range(iters):
        n = np.roll(im, -1, axis=0) - im
        s = np.roll(im,  1, axis=0) - im
        e = np.roll(im, -1, axis=1) - im
        w = np.roll(im,  1, axis=1) - im

        im += g * (
            np.exp(-(n / k) ** 2) * n +
            np.exp(-(s / k) ** 2) * s +
            np.exp(-(e / k) ** 2) * e +
            np.exp(-(w / k) ** 2) * w
        )

    im[mask_nan] = np.nan
    return im


def apply_datacube(cube: XarrayDataCube, context: dict) -> XarrayDataCube:
    data = cube.get_array()

    iters = context.get("iters", 10)
    k = context.get("k", 0.10)
    g = context.get("g", 0.10)
    apply_clipping = context.get("apply_clipping", False)

    result = data.copy()

    if "t" in data.dims:
        for i in range(data.sizes["t"]):
            slice_da = data.isel(t=i)
            img = np.squeeze(slice_da.values)

            smoothed = apply_pm_filter(
                img,
                iters=iters,
                k=k,
                g=g
            )
            
            if apply_clipping:
                smoothed = np.clip(smoothed, 0.0, 1.0)

            result[{"t": i}] = (
                slice_da.copy(data=smoothed.reshape(slice_da.shape))
            )
    else:
        img = np.squeeze(data.values)

        smoothed = apply_pm_filter(
            img,
            iters=iters,
            k=k,
            g=g
        )
        if apply_clipping:
            smoothed = np.clip(smoothed, 0.0, 1.0)
        result.values[...] = smoothed.reshape(data.shape)

    return XarrayDataCube(result)
