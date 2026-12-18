"""
SAR VH calibration based on LIA classes for openEO/CDSE.

Inputs:
    - Datacube containing VH and LIA bands
    - Mean LIA values for flat, low and high LIA classes
    - Mean VH values for flat, low and high LIA classes
    - Correction attenuation factor

Output: single-band datacube containing the calibrated VH.
"""
import openeo
import numpy as np
import xarray as xr
from openeo.udf import XarrayDataCube


def apply_datacube(cube: XarrayDataCube, context: dict) -> XarrayDataCube:
    arr = cube.get_array()

    attenuation = float(context.get("attenuation", 1.0))

    def band(name):
        return np.asarray(
            arr.sel(bands=name).values,
            dtype=np.float64
        )

    vh = band("VH")
    lia = band("LIA")

    flat_lia = band("flat_lia_mean")
    low_lia = band("low_lia_mean")
    high_lia = band("high_lia_mean")

    flat_vh = band("flat_vh_mean")
    low_vh = band("low_vh_mean")
    high_vh = band("high_vh_mean")

    valid_vh = np.isfinite(vh) & (vh > 0)
    valid_lia = np.isfinite(lia) & (lia >= 0)
    
    # --------------------------------------------------
    # Valid global statistics
    # --------------------------------------------------
    
    valid_stats = (
        np.isfinite(flat_lia) &
        np.isfinite(low_lia) &
        np.isfinite(high_lia) &
        np.isfinite(flat_vh) &
        np.isfinite(low_vh) &
        np.isfinite(high_vh) &
        (flat_vh > 0) &
        (low_vh > 0) &
        (high_vh > 0)
    )

    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        vh_ref_db = 10.0 * np.log10(flat_vh)
        vh_low_db = 10.0 * np.log10(low_vh)
        vh_high_db = 10.0 * np.log10(high_vh)

        corr_low = -(vh_low_db - vh_ref_db) * attenuation
        corr_high = -(vh_high_db - vh_ref_db) * attenuation

        d1 = low_lia - flat_lia
        d2 = high_lia - flat_lia

        det = d1 * d1 * d2 - d2 * d2 * d1

        valid_stats &= np.isfinite(det) & (np.abs(det) > 1e-12)

        a = (corr_low * d2 - corr_high * d1) / det
        b = (corr_high * d1 * d1 - corr_low * d2 * d2) / det
        
        # --------------------------------------------------
        # Bilateral quadratic correction
        # --------------------------------------------------
        
        delta = np.abs(lia) - flat_lia
        correction_db = a * delta**2 + b * delta
        
        # --------------------------------------------------
        # Invalid LIA: no correction
        # --------------------------------------------------
        
        correction_db = np.where(
            valid_lia,
            correction_db,
            0.0
        )
        
        # --------------------------------------------------
        # Invalid global statistics: no correction
        # --------------------------------------------------
        
        correction_db = np.where(
            valid_stats & np.isfinite(correction_db),
            correction_db,
            0.0
        )

        corrected = vh * np.power(
            10.0,
            correction_db / 10.0
        )
    
    # --------------------------------------------------
    # Restore nodata
    # --------------------------------------------------
    
    corrected = np.where(
        valid_vh & np.isfinite(corrected),
        corrected,
        np.nan
    ).astype(np.float32)

    template = arr.sel(bands="VH", drop=True)

    result = xr.DataArray(
        corrected[np.newaxis, ...],
        dims=("bands",) + template.dims,
        coords={
            "bands": ["VH_corrected"],
            **{
                d: template.coords[d]
                for d in template.dims
                if d in template.coords
            }
        }
    )

    return XarrayDataCube(result)
