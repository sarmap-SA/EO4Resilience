# Forest Water Stress (FWS)

**UDP identifier:** `eo4resilience_fws`  
**Processing environment:** openEO / Copernicus Data Space Ecosystem (CDSE)

## Overview

This datacube estimates relative forest water saturation from ROSE-L-like L-band VH SAR time series. Backscatter is normalized between dry and wet reference bounds derived from the selected acquisitions and AOI. Edge-preserving filtering reduces speckle, with optional Local Incidence Angle (LIA) masking.

## Input data

- Linear VH backscatter time series from SAOCOM-1, loaded from the [EO4Resilience PRR STAC collection](https://eoresults.esa.int/stac/collections/eo4resilience_01) with instrument `SAR`.
- Copernicus DEM (`COPERNICUS_30`) and EGM2008 geoid ([STAC descriptor](../stac/egm2008.json)) for approximate LIA.

The original research workflow used multi-annual summer acquisitions (June–August, 2022–2026). The UDP uses the temporal interval supplied by the user; it does not select dates automatically.

## Input parameters

| Parameter | Type | Default | Description |
| --- | --- | --- | --- |
| `spatial_extent` | GeoJSON Polygon | Required | AOI in EPSG:4326, also used for the dry/wet reference statistics. |
| `temporal_extent` | Array of two dates | Required | SAR observation period `[start_date, end_date]`. |
| `apply_lia_mask` | Boolean | `False` | Apply LIA masking to the reference statistics and FWS estimates. |
| `incidence_angle` | Number | Required | SAR incidence angle in degrees. |
| `los_azimuth` | Number | Required | SAR look azimuth in degrees. |
| `dem_crs` | String | Required | CRS of the SAR VH data, to which the DEM is reprojected and spatially aligned, e.g. `EPSG:32632`. |

Select multiple acquisitions with compatible SAR geometry, covering a representative range of moisture conditions. The LIA used in masking is constant across the selected time series.

## Methodology

### Dry and wet reference bounds

The temporal minimum and maximum linear VH backscatter are calculated for every pixel. The dry reference is the 5th percentile of the temporal minimum image over the AOI, while the wet reference is the 95th percentile of the temporal maximum image. Both are converted to dB.

When LIA masking is enabled, only pixels with LIA strictly between 25° and 75° contribute to the reference statistics.

### Normalization

The backscatter at each acquisition time is converted to dB. Denoting it by $s_t$, the relative saturation index is:

$$
FWS_t=\operatorname{clip}\left(\frac{s_t-DRY_{dB}}{WET_{dB}-DRY_{dB}},0,1\right)
$$

Here $DRY_{dB}$ and $WET_{dB}$ are the reference bounds described above. A meaningful index requires distinct dry and wet reference values.

### Edge-preserving filtering

The normalized FWS maps are smoothed using Perona–Malik anisotropic nonlinear diffusion (10 iterations, $k=0.10$, $g=0.10$), with clipping to [0, 1].

## Processing workflow

1. Load the VH time series and derive the valid positive VH mask.
2. Derive approximate LIA from ellipsoidal DEM heights aligned to the SAR grid; restrict LIA to the spatial footprint of the time series.
3. Calculate temporal minimum and maximum VH and optionally apply the LIA mask.
4. Calculate the AOI-wide P5 dry and P95 wet bounds and convert to dB.
5. Convert each VH acquisition to dB and normalize between the reference bounds.
6. Apply the optional LIA mask, retain valid VH pixels and run Perona–Malik filtering.
7. Clip the result to [0, 1], restore the VH validity mask and rename the output band to `FWS`.

## User-defined functions

| UDF | Description |
| --- | --- |
| [approximate_lia_udf.py](../udf/approximate_lia_udf.py) | Approximate LIA from ellipsoidal DEM and SAR geometry. |
| [perona_malik_udf.py](../udf/perona_malik_udf.py) | Edge-preserving spatial filtering of the FWS maps. |

## Output

| Band | Description | Unit / range |
| --- | --- | --- |
| FWS | Relative forest water saturation index | Dimensionless, [0, 1] |

The output retains the temporal dimension and the SAR grid (nominally 10 m). A value near zero indicates backscatter close to the dry reference, while a value near one indicates backscatter close to the wet reference. These are relative saturation estimates rather than absolute vegetation water content or a direct measurement of physiological stress.

NoData and non-positive VH pixels are masked in the output. The index is specific to the requested AOI and temporal reference interval; a single acquisition or an interval with insufficient variability may yield unrepresentative bounds.

## Usage example

```python
from EO4Resilience_fws import FWSDatacube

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

datacube = FWSDatacube(
    spatial_extent=spatial_extent,
    temporal_extent=["2025-06-01", "2025-09-01"],
    incidence_angle=36.145198865,
    los_azimuth=79.9203133925,
    dem_crs="EPSG:32632",
    apply_lia_mask=False
)

datacube.generate_udp(udp_id="eo4resilience_fws")
# datacube.register_udp(udp_id="eo4resilience_fws")
# datacube.execute(download_dir="fws_results")
```

The AOI, interval and angles are illustrative; select actual compatible acquisitions before execution. The execution method downloads all result files rather than assuming a single GeoTIFF. The generated definition is [eo4resilience_fws.json](../udp/eo4resilience_fws.json).

## References

[1] EO4Resilience Consortium (sarmap, UNIMIB, UZH). (2026). *EO4Resilience: Technical Overview of Algorithms and Products*. ESA Contract No. 4000146103/24/I-DT-bgh, 17 December 2026.
