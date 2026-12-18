# Local Functional Diversity – Functional EBVs

**UDP identifier:** `eo4resilience_functional_ebvs`  
**Processing environment:** openEO / Copernicus Data Space Ecosystem (CDSE)


## Overview

This datacube computes local functional diversity within the leaf-functional trait domain using Leaf Chlorophyll Content (LCC), Leaf Mass per Area (LMA), Leaf Nitrogen Content (LNC) and Leaf Water Content (LWC). Functional Richness (FRic) and Rao's Q are calculated from the normalized traits in a 5 × 5 pixel moving window.

## Input data

The input trait maps are produced by the [`eo4resilience_ebvs` UDP](vegetation_traits.md), which retrieves vegetation traits from CHIME-like hyperspectral reflectance at a nominal resolution of 30 m.

The vegetation traits UDP must be registered on the same backend under that identifier before running the functional diversity workflow. LAI is excluded from this trait domain.

## Input parameters

| Parameter | Type | Default | Description |
| --- | --- | --- | --- |
| `spatial_extent` | GeoJSON Polygon | Required | AOI in EPSG:4326. |
| `temporal_extent` | Array of two dates | Required | Hyperspectral observation period `[start_date, end_date]`. |

Both parameters are required when invoking the UDP.

## Methodology

### Trait normalization

Each input trait is normalized independently using fixed trait-specific bounds and clipped to [0, 1]:

$$
z=\operatorname{clip}\left(\frac{x-x_{min}}{x_{max}-x_{min}},0,1\right)
$$

| Trait | Minimum | Maximum |
| --- | ---: | ---: |
| LCC | 35.181045532 | 107.07739548 |
| LMA | 0.0001000000 | 0.02292417 |
| LNC | 0.134512563 | 0.28763186 |
| LWC | 0.001107278 | 0.02249290 |

The normalization bounds are fixed processing constants, not statistics recalculated for each AOI. The normalization callback uses numerical band indices; the band order must match the order in the table.

### Rao's Q

Let $\mathbf{z}_i$ be the normalized trait vector at window position $i$, and $n=25$ the total number of positions in the 5 × 5 window. The implementation uses Euclidean distances and equal weights:

$$
Q=\frac{2}{n^2}\sum_{i<j}\lVert\mathbf{z}_i-\mathbf{z}_j\rVert_2
$$

Pairs containing a missing or non-finite trait are excluded from the sum. The denominator remains $n^2$, including at raster boundaries or partially missing windows. This is the fixed-window weighting used by the multidimensional Rao's Q implementation; it is not a renormalization by the number of valid neighbours.

### Functional Richness (FRic)

FRic is the volume of the convex hull of complete normalized trait vectors within the window. It measures the extent of occupied trait space rather than the evenness or distribution of points inside it.

For the functional trait domain, at least 5 complete trait vectors are required to construct a convex hull in 4 dimensions. If the hull cannot be calculated (for example, because the points lie in a lower-dimensional subspace), FRic is returned as NaN.

## Processing workflow

1. Call the hyperspectral vegetation traits UDP for the requested AOI and dates.
2. Reduce the temporal dimension using `first`.
3. Select LCC, LMA, LNC and LWC and normalize them using `apply_dimension` along the bands dimension.
4. Calculate Rao's Q and FRic separately using `apply_neighborhood` with 128 × 128 pixel tiles and two pixels of overlap in both spatial dimensions.
5. Select the first band of each result, rename it and merge the two metric bands.

Use an interval containing the intended hyperspectral observation. No temporal averaging is performed.

## User-defined functions

| UDF | Description |
| --- | --- |
| [rao_q_udf_5x5.py](../udf/rao_q_udf_5x5.py) | Multidimensional Rao's Q based on Euclidean distances. |
| [fric_udf_5x5.py](../udf/fric_udf_5x5.py) | Convex hull volume using `scipy.spatial.ConvexHull`. |

The UDFs preserve the input band dimension and spatial coordinates, writing the calculated metric into the first band and filling the remaining bands with NaN placeholders. The process graph selects and renames the metric band.

## Output

| Band | Description | Unit |
| --- | --- | --- |
| Functional_RaoQ_5x5 | Local trait dispersion (Rao's Q) | Dimensionless |
| Functional_FRic_5x5 | Local convex hull volume (FRic) | Dimensionless |

The output is a two-band spatial datacube without a temporal dimension. The nominal pixel size is 30 m and the 5 × 5 moving window covers approximately 150 × 150 m. FRic is calculated as the actual hull volume in normalized trait space, without an additional scaling step.

Both metrics require a complete, finite trait vector at the central pixel. Missing neighbour vectors are excluded according to the rules described above. FRic may be undefined even where all central traits are valid, if there are not enough complete neighbouring vectors or the convex hull is degenerate.

## Usage example

```python
from EO4Resilience_functional_EBVs import FuncEBVsDatacube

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

datacube = FuncEBVsDatacube(
    spatial_extent=spatial_extent,
    temporal_extent=["2025-07-17", "2025-07-18"]
)

datacube.generate_udp(udp_id="eo4resilience_functional_ebvs")
# datacube.register_udp(udp_id="eo4resilience_functional_ebvs")
# datacube.execute(outputfile="functional_ebvs.tif")
```

The example AOI and dates are illustrative; verify data availability before execution. The upstream UDP must be registered before executing this workflow. The generated definition is [eo4resilience_functional_ebvs.json](../udp/eo4resilience_functional_ebvs.json).

## References

[1] EO4Resilience Consortium (sarmap, UNIMIB, UZH). (2026). *EO4Resilience: Technical Overview of Algorithms and Products*. ESA Contract No. 4000146103/24/I-DT-bgh, 17 December 2026.

The local metrics follow the project's R research workflow using multidimensional `spectralrao` (Euclidean distance) and `fundiversity::fd_fric`, implemented here as Python UDFs. Landscape beta-diversity and clustering are not part of this UDP.
