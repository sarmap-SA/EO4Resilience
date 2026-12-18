# Above-Ground Biomass (AGB) – Extended Water Cloud Model

**UDP identifier:** `eo4resilience_agb`  
**Processing environment:** openEO / Copernicus Data Space Ecosystem (CDSE)

## Overview

This datacube estimates above-ground biomass from ROSE-L-like L-band VH SAR backscatter using an empirical Water Cloud Model (WCM) inversion. Local Incidence Angle (LIA) calibration and masking are optional, as is a correction based on an external Canopy Height Model (CHM).

## Input data

- Linear VH backscatter from SAOCOM-1, loaded from the [EO4Resilience PRR STAC collection](https://eoresults.esa.int/stac/collections/eo4resilience_01) with instrument `SAR`.
- Copernicus DEM (`COPERNICUS_30`) and EGM2008 geoid ([STAC descriptor](../stac/egm2008.json)) to derive ellipsoidal heights and approximate LIA.
- Optional CHM in metres, accessible through a user-provided STAC URL with band `h`.

## Input parameters

| Parameter | Type | Default | Description |
| --- | --- | --- | --- |
| `spatial_extent` | GeoJSON Polygon | Required | Area of interest (AOI) in EPSG:4326. |
| `temporal_extent` | Array of two dates | Required | SAR observation period `[start_date, end_date]`. |
| `chm_url` | String or null | `None` | STAC URL of the optional CHM. |
| `incidence_angle` | Number | Required | SAR incidence angle in degrees. |
| `los_azimuth` | Number | Required | SAR look azimuth in degrees. |
| `dem_crs` | String | Required | CRS of the SAR VH data, to which the DEM is reprojected and spatially aligned, e.g. `EPSG:32632`. |
| `apply_lia_mask` | Boolean | `False` | Mask extreme LIA values when calibration is disabled. |
| `apply_lia_calibration` | Boolean | `True` | Apply LIA-dependent radiometric calibration. |

Use geometry parameters from the selected SAR acquisition(s). If multiple scenes are used, they should have compatible observation geometry.

## Methodology

### Local Incidence Angle calibration

The mean linear VH backscatter over the selected dates is used for biomass retrieval. Ellipsoidal DEM heights are calculated by adding geoid undulation to the DEM. After spatial alignment to the VH grid, approximate LIA is calculated and smoothed using a validity-weighted 5 × 5 window.

Mean LIA and linear VH values are calculated over the AOI for three LIA classes:

| Class | LIA range |
| --- | --- |
| Low | 10–25° |
| Reference (flat) | 30–40° |
| High | 55–70° |

A quadratic correction in dB is fitted to the low and high class backscatter differences relative to the reference class. The correction is attenuated by a factor of 0.5 and converted back to linear intensity. If class statistics are missing or the quadratic fit is invalid, the correction is set to zero (original VH is retained). This is particularly relevant for small AOIs that may not include all three classes.

Calibration has priority over masking. If calibration is disabled and masking is enabled, the permitted LIA interval is 20–70°.

### Water Cloud Model inversion

The WCM represents forest backscatter as the combination of attenuated ground scattering and vegetation scattering [1]. The implemented empirical inversion uses the smoothed VH backscatter in dB, denoted by $s$:

$$
\beta = -0.001214s - 0.007929
$$

$$
r = \frac{-9-s}{-9-(-23)},\qquad AGB=-\frac{\ln(r)}{\beta}
$$

The inversion requires a positive ratio and a non-zero attenuation coefficient.

### Optional canopy height correction

If a CHM is provided, it is aligned to the AGB grid by bilinear resampling. For pixels with canopy height below 18 m and smoothed VH between −14 and −11 dB (exclusive), the inversion uses the height-dependent term $s_h = 0.545454H - 23$, where $H$ is the canopy height. Non-positive or missing heights are replaced by 1 m for this calculation. The corrected AGB is subsequently set to zero wherever the original CHM is below 1 m or missing.

## Processing workflow

1. Load VH backscatter and calculate its temporal mean and validity mask.
2. Derive ellipsoidal heights and LIA; restrict LIA to the valid VH footprint.
3. Apply the selected LIA calibration or masking option.
4. Smooth linear VH with a validity-weighted 3 × 3 mean filter and convert to dB.
5. Apply the WCM inversion.
6. If supplied, load the CHM, select its first temporal slice and apply the height-based correction.
7. Replace invalid inversion values with zero, clip AGB to [0, 600] and apply a 5 × 5 uniform filter with zero border padding.
8. Restore the original VH validity mask on the final output.

## User-defined functions

| UDF | Description |
| --- | --- |
| [approximate_lia_udf.py](../udf/approximate_lia_udf.py) | Approximate LIA from ellipsoidal DEM and SAR geometry. |
| [calibration_udf.py](../udf/calibration_udf.py) | Quadratic VH calibration based on LIA class statistics. |
| [smooth_3x3_udf.py](../udf/smooth_3x3_udf.py) | Validity-weighted spatial smoothing and conversion to dB. |
| [wcm_udf.py](../udf/wcm_udf.py) | Empirical WCM inversion. |

## Output

| Band | Description | Unit |
| --- | --- | --- |
| AGB | Estimated above-ground biomass | Mg/ha |

The output is a single-band spatial datacube on the SAR grid (nominally 10 m), without a temporal dimension. Values are floating-point estimates clipped to [0, 600] before smoothing, not scaled integer values.

The final VH mask preserves NoData outside the SAR footprint. Within that footprint, the zero-filling, optional CHM correction and final smoothing affect the interpretation of zero values; zero does not necessarily indicate a measured absence of biomass. Estimates depend on the AOI-specific calibration statistics and the selected acquisition(s).

## Usage example

```python
from EO4Resilience_AGB import AGBDatacube

spatial_extent = {
    "type": "Polygon",
    "coordinates": [[
        [8.7476, 45.6818],
        [8.7566, 45.6818],
        [8.7566, 45.6890],
        [8.7476, 45.6890],
        [8.7476, 45.6818]
    ]]
}

datacube = AGBDatacube(
    spatial_extent=spatial_extent,
    temporal_extent=["2025-10-15", "2025-10-16"],
    incidence_angle=36.145198865,
    los_azimuth=79.9203133925,
    dem_crs="EPSG:32632",
    chm_url=None,
    apply_lia_mask=False,
    apply_lia_calibration=True
)

datacube.generate_udp(udp_id="eo4resilience_agb")
# datacube.register_udp(udp_id="eo4resilience_agb")
# datacube.execute(outputfile="agb.tif")
```

The AOI, dates and angles are illustrative; verify the corresponding STAC acquisitions and geometry before execution. The generated definition is [eo4resilience_agb.json](../udp/eo4resilience_agb.json).

## References

[1] Askne, J. I. H., et al. (1997). C-band repeat-pass interferometric SAR observations of the forest. *IEEE Transactions on Geoscience and Remote Sensing*, 35(1), 25–35.

[2] EO4Resilience Consortium (sarmap, UNIMIB, UZH). (2026). *EO4Resilience: Technical Overview of Algorithms and Products*. ESA Contract No. 4000146103/24/I-DT-bgh, 17 December 2026.
