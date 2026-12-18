"""
Water Cloud Model UDF for openEO/CDSE.

Inputs:
    - Datacube containing VH in dB and CHM
    - WCM coefficients
    - CHM correction coefficients
    - Optional CHM URL

Output: same bands and dimensions, with AGB values
stored in the VH_dB band.
"""
import numpy as np
from openeo.udf import XarrayDataCube


def apply_datacube(
    cube: XarrayDataCube,
    context: dict
) -> XarrayDataCube:

    arr = cube.get_array()

    bet_a = float(context["bet_a"])
    bet_b = float(context["bet_b"])
    sigmaveg = float(context["sigmaveg"])
    sigmagr = float(context["sigmagr"])

    sigma_db = arr.sel(bands="VH_dB").values.astype(np.float64)

    # --------------------------------------------------
    # Original WCM inversion
    # --------------------------------------------------

    bet = bet_a * sigma_db + bet_b
    ratio = (sigmaveg - sigma_db) / (sigmaveg - sigmagr)

    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        agb = np.where(
            (ratio > 0) & (bet != 0),
            (-1.0 / bet) * np.log(ratio),
            np.nan
        )

    agb = np.where(
        np.isfinite(agb),
        agb,
        np.nan
    ).astype(np.float32)

    # --------------------------------------------------
    # Optional CHM correction
    # --------------------------------------------------

    if context.get("chm_url") is not None:

        ah_param = float(context["ah_param"])
        bh_param = float(context["bh_param"])

        chm = arr.sel(bands="CHM").values.astype(np.float64)

        chm_idl = np.where(
            (chm <= 0) | np.isnan(chm),
            1.0,
            chm
        )

        mask_correction = (
            (chm_idl < 18.0)
            & (sigma_db > -14.0)
            & (sigma_db < -11.0)
            & (~np.isnan(sigma_db))
        )

        if np.any(mask_correction):

            sh = (
                ah_param * chm_idl[mask_correction]
                + bh_param
            )

            bt = bet_a * sh + bet_b

            ratio_h = (
                (sigmaveg - sh)
                / (sigmaveg - sigmagr)
            )

            with np.errstate(
                divide="ignore",
                invalid="ignore",
                over="ignore"
            ):
                agb[mask_correction] = np.where(
                    (ratio_h > 0) & (bt != 0),
                    (-1.0 / bt) * np.log(ratio_h),
                    np.nan
                )

        agb[(chm < 1.0) | np.isnan(chm)] = 0.0

    # --------------------------------------------------
    # Preserve bands and dimensions
    # --------------------------------------------------

    result = arr.astype(np.float32).copy(deep=True)
    result.loc[{"bands": "VH_dB"}] = agb

    return XarrayDataCube(result)