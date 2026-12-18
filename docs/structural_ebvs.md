# Local Functional Diversity – Structural EBVs

**UDP identifier:** `eo4resilience_structural_ebvs`  
**Processing environment:** openEO / Copernicus Data Space Ecosystem (CDSE)


## Overview

This datacube computes local functional diversity within the canopy-structural trait domain using Leaf Area Index (LAI), Above-Ground Biomass (AGB) and Gap Fraction (GF). Hyperspectral and SAR-derived traits are harmonized to the hyperspectral spatial grid before calculating Functional Richness (FRic) and Rao's Q in a 5 × 5 pixel moving window.

## Input data

The normalized trait stack is derived from three EO4Resilience UDPs:

| UDP | Source data | Selected band |
| --- | --- | --- |
| [`eo4resilience_ebvs`](vegetation_traits.md) | CHIME-like hyperspectral reflectance | LAI |
| [`eo4resilience_agb`](agb.md) | ROSE-L-like VH SAR backscatter | AGB |
| [`eo4resilience_gf`](gf.md) | ROSE-L-like VH SAR backscatter | GF |

Auxiliary inputs (Copernicus DEM, [EGM2008 geoid STAC descriptor](../stac/egm2008.json), optional CHM and coherence) are handled by the AGB and GF UDPs.

All three UDPs must be registered on the same backend under the specified identifiers before running the structural diversity workflow. The selected optical and SAR observations should describe comparable vegetation conditions and have overlapping spatial coverage.

## Input parameters

| Parameter | Type | Default | Description |
| --- | --- | --- | --- |
| `spatial_extent` | GeoJSON Polygon | Required | AOI in EPSG:4326. |
| `temporal_extent` | Array of two dates | Required | Hyperspectral observation period `[start_date, end_date]`. |
| `temporal_extent_sar` | Array of two dates | Required | SAR observation period `[start_date, end_date]`. |
| `input_COH_url` | String or null | `None` | Optional coherence STAC URL passed to GF. |
| `chm_url` | String or null | `None` | Optional CHM STAC URL passed to AGB. |
| `apply_lia_mask` | Boolean | `False` | LIA masking option passed to GF and AGB. |
| `apply_lia_calibration` | Boolean | `True` | LIA calibration option passed to AGB. |
| `incidence_angle` | Number | Required | SAR incidence angle in degrees. |
| `los_azimuth` | Number | Required | SAR look azimuth in degrees. |
| `dem_crs` | String | Required | CRS of the SAR VH data, to which the DEM is reprojected and spatially aligned, e.g. `EPSG:32632`. |

The AGB calibration option takes priority over AGB masking, as described in [the AGB documentation](agb.md). Geometry parameters must correspond to the SAR data selected by `temporal_extent_sar`.

## Methodology

### Trait normalization

Each input trait is normalized independently using fixed trait-specific bounds and clipped to [0, 1]:

$$
z=\operatorname{clip}\left(\frac{x-x_{min}}{x_{max}-x_{min}},0,1\right)
$$

| Trait | Minimum | Maximum |
| --- | ---: | ---: |
| LAI | 1.080042777 | 3.39666995 |
| AGB | 29.293579521 | 369.36839844 |
| GF | 0.004352932 | 0.59717014 |

The normalization bounds are fixed processing constants, not statistics recalculated for each AOI. The normalization callback uses numerical band indices; the band order must match the order in the table.

### Rao's Q

Let $\mathbf{z}_i$ be the normalized trait vector at window position $i$, and $n=25$ the total number of positions in the 5 × 5 window. The implementation uses Euclidean distances and equal weights:

$$
Q=\frac{2}{n^2}\sum_{i<j}\lVert\mathbf{z}_i-\mathbf{z}_j\rVert_2
$$

Pairs containing a missing or non-finite trait are excluded from the sum. The denominator remains $n^2$, including at raster boundaries or partially missing windows. This is the fixed-window weighting used by the multidimensional Rao's Q implementation; it is not a renormalization by the number of valid neighbours.

### Functional Richness (FRic)

FRic is the volume of the convex hull of complete normalized trait vectors within the window. It measures the extent of occupied trait space rather than the evenness or distribution of points inside it.

For the structural trait domain, at least 4 complete trait vectors are required to construct a convex hull in 3 dimensions. If the hull cannot be calculated (for example, because the points lie in a lower-dimensional subspace), FRic is returned as NaN.

## Processing workflow

1. Call the hyperspectral vegetation traits, GF and AGB UDPs with their respective observation intervals and auxiliary parameters.
2. Resample GF and AGB to the hyperspectral grid using bilinear interpolation.
3. Reduce the hyperspectral and GF temporal dimensions using `first`; AGB is already a two-dimensional map derived from temporal mean VH.
4. Merge the cubes, select LAI, AGB and GF and normalize them using `apply_dimension` along the bands dimension.
5. Calculate Rao's Q and FRic separately using `apply_neighborhood` with 128 × 128 pixel tiles and two pixels of overlap in both spatial dimensions.
6. Select the first band of each result, rename it and merge the two metric bands.

The dates of the selected optical and SAR slices are not automatically matched. Use narrow date intervals appropriate for the intended comparison.

## User-defined functions

| UDF | Description |
| --- | --- |
| [rao_q_udf_5x5.py](../udf/rao_q_udf_5x5.py) | Multidimensional Rao's Q based on Euclidean distances. |
| [fric_udf_5x5.py](../udf/fric_udf_5x5.py) | Convex hull volume using `scipy.spatial.ConvexHull`. |

The UDFs preserve the input band dimension and spatial coordinates, writing the calculated metric into the first band and filling the remaining bands with NaN placeholders. The process graph selects and renames the metric band.

## Output

| Band | Description | Unit |
| --- | --- | --- |
| Structural_RaoQ_5x5 | Local trait dispersion (Rao's Q) | Dimensionless |
| Structural_FRic_5x5 | Local convex hull volume (FRic) | Dimensionless |

The output is a two-band spatial datacube without a temporal dimension. The nominal pixel size is 30 m and the 5 × 5 moving window covers approximately 150 × 150 m. FRic is calculated as the actual hull volume in normalized trait space, without an additional scaling step.

Both metrics require a complete, finite trait vector at the central pixel. Missing neighbour vectors are excluded according to the rules described above. Consequently, the valid output footprint is restricted to the area of common valid trait coverage after spatial harmonization. This relies on the input UDPs preserving their NoData footprints, particularly the final AGB validity mask. A zero biomass estimate within the valid SAR footprint is not considered NoData.

## Usage example

```python
from EO4Resilience_structural_EBVs import StructEBVsDatacube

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

datacube = StructEBVsDatacube(
    spatial_extent=spatial_extent,
    temporal_extent=["2025-07-17", "2025-07-18"],
    temporal_extent_sar=["2025-10-15", "2025-10-16"],
    incidence_angle=36.145198865,
    los_azimuth=79.9203133925,
    dem_crs="EPSG:32632",
    input_COH_url=None,
    chm_url=None,
    apply_lia_mask=False,
    apply_lia_calibration=True
)

datacube.generate_udp(udp_id="eo4resilience_structural_ebvs")
# datacube.register_udp(udp_id="eo4resilience_structural_ebvs")
# datacube.execute(outputfile="structural_ebvs.tif")
```

The example AOI and dates and SAR geometry are illustrative; verify data availability before execution. The upstream UDPs must be registered before executing this workflow. The generated definition is [eo4resilience_structural_ebvs.json](../udp/eo4resilience_structural_ebvs.json).

## References

[1] EO4Resilience Consortium (sarmap, UNIMIB, UZH). (2026). *EO4Resilience: Technical Overview of Algorithms and Products*. ESA Contract No. 4000146103/24/I-DT-bgh, 17 December 2026.

The local metrics follow the project's R research workflow using multidimensional `spectralrao` (Euclidean distance) and `fundiversity::fd_fric`, implemented here as Python UDFs. Landscape beta-diversity and clustering are not part of this UDP.
