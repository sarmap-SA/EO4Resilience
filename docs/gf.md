# Gap Fraction (GF)

**UDP identifier:** `eo4resilience_gf`  
**Processing environment:** openEO / Copernicus Data Space Ecosystem (CDSE)

## Overview

This datacube estimates canopy gap fraction by combining radiometric and multi-scale spatial texture indicators derived from ROSE-L-like L-band SAR VH backscatter. Optional interferometric coherence reinforces canopy openings; optional Local Incidence Angle (LIA) masking excludes extreme terrain geometry.

## Input data

- Linear VH backscatter from SAOCOM-1, loaded from the [EO4Resilience PRR STAC collection](https://eoresults.esa.int/stac/collections/eo4resilience_01) with instrument `SAR`.
- Copernicus DEM (`COPERNICUS_30`) and EGM2008 geoid ([STAC descriptor](../stac/egm2008.json)) for approximate LIA.
- Optional repeat-pass interferometric coherence, supplied as a STAC product containing band `coherence`. Coherence must be spatially and temporally compatible with the selected VH data.

## Input parameters

| Parameter | Type | Default | Description |
| --- | --- | --- | --- |
| `spatial_extent` | GeoJSON Polygon | Required | AOI in EPSG:4326. |
| `temporal_extent` | Array of two dates | Required | SAR observation period `[start_date, end_date]`. |
| `input_COH_url` | String or null | `None` | STAC URL of the optional coherence product. |
| `apply_lia_mask` | Boolean | `False` | Apply masking based on LIA. |
| `incidence_angle` | Number | Required | SAR incidence angle in degrees. |
| `los_azimuth` | Number | Required | SAR look azimuth in degrees. |
| `dem_crs` | String | Required | CRS of the SAR VH data, to which the DEM is reprojected and spatially aligned, e.g. `EPSG:32632`. |

Use SAR geometry parameters appropriate for the selected acquisitions.

## Methodology

### Radiometric scaling

Linear VH backscatter is converted to dB and filtered using Perona–Malik anisotropic nonlinear diffusion (12 iterations, $k=1.8$, $g=0.10$). The filtered signal $s$ is scaled between radiometric anchors representing closed canopy (−14 dB) and open clearings (−18 dB):

$$
GF_{rad} = \operatorname{clip}\left(\frac{-14-s}{4},0,1\right)
$$

### Multi-scale spatial texture

The local coefficient of variation is calculated in 3 × 3, 5 × 5 and 7 × 7 pixel moving windows:

$$
CV_w=\frac{\sigma_w}{|\mu_w|+\varepsilon},\qquad \varepsilon=10^{-6}
$$

Here $\mu_w$ and $\sigma_w$ are the local mean and standard deviation of the filtered dB signal. Each CV is normalized between the 10th and 90th percentiles calculated within the AOI, and clipped to [0, 1]. Invalid or equal percentile bounds result in a zero texture contribution from that scale.

The normalized textures $T_w$ are combined as:

$$
T_{ms}=0.40T_{3\times3}+0.40T_{5\times5}+0.20T_{7\times7}
$$

$$
GF_{amp}=0.70GF_{rad}+0.30T_{ms}
$$

### Optional coherence fusion

If coherence $\gamma$ is supplied, it is resampled to the VH grid, clipped to [0, 1] and combined with the amplitude-based estimate:

$$
GF_{raw}=0.85GF_{amp}+0.15\gamma^3
$$

Otherwise, $GF_{raw}=GF_{amp}$. The resulting map is median-filtered using a 3 × 3 window. If LIA masking is enabled, values below 25° or above 75°, as well as missing LIA values, are masked.

## Processing workflow

1. Load VH backscatter for the requested AOI and dates; derive the input NoData mask.
2. Derive approximate LIA from ellipsoidal DEM heights aligned to the VH grid.
3. Convert VH to dB and apply Perona–Malik filtering without [0, 1] clipping.
4. Calculate the local CV at three scales, normalize using AOI-wide P10/P90 statistics and combine the texture and radiometric indicators.
5. Optionally load and bilinearly resample VV coherence and fuse it with the amplitude-based estimate.
6. Apply the 3 × 3 median filter and optional LIA mask.
7. Restore the VH NoData mask and rename the output band to `GF`.

## User-defined functions

| UDF | Description |
| --- | --- |
| [approximate_lia_udf.py](../udf/approximate_lia_udf.py) | Approximate LIA from DEM and SAR geometry. |
| [perona_malik_udf.py](../udf/perona_malik_udf.py) | Edge-preserving despeckling. |
| [local_stats_udf.py](../udf/local_stats_udf.py) | Local mean and standard deviation. |
| [normalize_udf.py](../udf/normalize_udf.py) | Percentile-based CV normalization. |
| [median_udf.py](../udf/median_udf.py) | 3 × 3 median filtering. |

## Output

| Band | Description | Unit / range |
| --- | --- | --- |
| GF | Estimated canopy gap fraction | Dimensionless, [0, 1] |

The output retains the SAR spatial grid (nominally 10 m) and temporal dimension. Lower values represent more closed canopy and higher values more open conditions. The estimate is an empirical proxy, not a direct geometric measurement of gaps.

The input VH NoData footprint is restored after filtering. With LIA masking enabled, pixels outside the permitted geometry are also excluded. Local statistics and filtering near missing-data boundaries may affect neighbouring valid pixels. Texture normalization depends on the requested AOI.

## Usage example

```python
from EO4Resilience_gf import GFDatacube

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

datacube = GFDatacube(
    spatial_extent=spatial_extent,
    temporal_extent=["2025-10-15", "2025-10-16"],
    incidence_angle=36.145198865,
    los_azimuth=79.9203133925,
    dem_crs="EPSG:32632",
    input_COH_url=None,
    apply_lia_mask=False
)

datacube.generate_udp(udp_id="eo4resilience_gf")
# datacube.register_udp(udp_id="eo4resilience_gf")

# Execute and download all GeoTIFF results.
# job = datacube.process().create_job(out_format="GTiff",
#                                    job_options=datacube.job_options)
# job.start_and_wait()
# job.get_results().download_files("gf_results")
```

The AOI, dates and angles are illustrative; verify the corresponding STAC acquisitions and geometry before execution. The generated definition is [eo4resilience_gf.json](../udp/eo4resilience_gf.json).

## References

[1] EO4Resilience Consortium (sarmap, UNIMIB, UZH). (2026). *EO4Resilience: Technical Overview of Algorithms and Products*. ESA Contract No. 4000146103/24/I-DT-bgh, 17 December 2026.
