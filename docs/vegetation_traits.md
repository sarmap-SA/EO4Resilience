# Hyperspectral Leaf-Functional and Canopy Traits

**UDP identifier:** `eo4resilience_ebvs`  
**Processing environment:** openEO / Copernicus Data Space Ecosystem (CDSE)

## Overview

This datacube retrieves five vegetation traits from CHIME-like hyperspectral surface reflectance using pre-trained kernel-based regression models. The products describe leaf biochemical and biophysical properties and canopy structure, supporting the estimation of Essential Biodiversity Variables (EBVs) within EO4Resilience.

## Input data

Hyperspectral surface reflectance is loaded from the [EO4Resilience PRR STAC collection](https://eoresults.esa.int/stac/collections/eo4resilience_01), selecting acquisitions with the instrument `hyperspectral_imager`.

The CHIME-like source products simulate observations in the 400–2500 nm spectral range at 30 m spatial resolution, based on AVIRIS-4, PRISMA and EnMAP acquisitions. The original product specification describes 256 bands; the implemented inference models require 239 input bands, corresponding to Band 2 through Band 240 in numerical order.

## Input parameters

| Parameter | Type | Description |
| --- | --- | --- |
| `spatial_extent` | GeoJSON Polygon | Area of interest in EPSG:4326. |
| `temporal_extent` | Array of two dates | Hyperspectral observation period `[start_date, end_date]`, in YYYY-MM-DD format. |

Both parameters are required when invoking the UDP.

The five traits and model inference settings are fixed by the implementation, not exposed as public UDP parameters.

## Methodology

The retrieval follows a hybrid inversion approach combining physical Radiative Transfer Models (RTMs) and non-parametric Machine Learning Regression Algorithms (MLRAs).

1. **Forward simulation:** PROSPECT-PRO [1] and INFORM [2] are coupled to generate a synthetic look-up table of 2,000 canopy reflectance spectra.
2. **Active learning:** In-situ measurements guide the selection of informative training spectra, resulting in 204–466 samples per trait.
3. **Model training:** Gaussian Process Regression (GPR) and Kernel Ridge Regression (KRR) models are trained using the selected spectra.
4. **Inference:** The pre-trained models are applied to each valid hyperspectral pixel. No model training is performed by the UDP.

For each trait, the input spectrum is standardized using model-specific means and standard deviations and projected onto the stored spectral basis before kernel regression. The LMA model uses KRR; LAI, LCC, LNC and LWC use GPR.

## Processing workflow

1. Load the hyperspectral datacube for the specified spatial and temporal extents using `load_stac`.
2. Retain NoData tiles using the CDSE loading feature flag.
3. Apply the multi-trait inference UDF along the spectral dimension using `apply_dimension`.
4. Within the UDF, restore numerical spectral order from the assumed lexicographic input band order, estimate the five traits in batches.
5. Rename the output bands according to the fixed trait list using `rename_labels`.

The band-reordering step assumes lexicographic ordering of the input bands by `load_stac`. It must be reviewed if the backend changes its band-ordering behaviour.

## User-defined functions

| UDF | Description |
| --- | --- |
| [five_traits_udf.py](../udf/five_traits_udf.py) | Contains the pre-trained model parameters, spectral transformations and GPR/KRR inference functions. |

The UDF source is embedded in the generated process graph.

## Output

A multiband datacube containing the five vegetation traits, with the spatial and temporal dimensions retained from the input datacube. The output contains the following five bands:

| Band | Vegetation trait | Unit | Model |
| --- | --- | --- | --- |
| LAI | Leaf Area Index | m²/m² | GPR |
| LCC | Leaf Chlorophyll Content | µg/cm² | GPR |
| LNC | Leaf Nitrogen Content | mg/cm² | GPR |
| LWC | Leaf Water Content | g/cm² | GPR |
| LMA | Leaf Mass per Area | g/cm² | KRR |

The nominal spatial resolution is 30 m, inherited from the hyperspectral source products. No spatial resampling or temporal aggregation is performed by this UDP.

Spectra containing non-finite values are excluded from inference and produce NaN outputs.

## Usage example

The following example assumes the repository root is on the Python import path and uses the repository module `EO4Resilience_EBVs.py`.

```python
from EO4Resilience_EBVs import CHIMETraitsDatacube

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

temporal_extent = ["2025-07-17", "2025-07-18"]

datacube = CHIMETraitsDatacube(
    spatial_extent=spatial_extent,
    temporal_extent=temporal_extent
)

# Generate the UDP definition in udp/.
datacube.generate_udp()

# Register the UDP on CDSE (also generates the JSON definition).
# datacube.register_udp()

# Execute a batch job and download the GeoTIFF result.
# datacube.execute(outputfile="vegetation_traits.tif")
```

The example extent and dates are illustrative; matching hyperspectral acquisitions must be available in the collection before execution. Registration is required when invoking the UDP by its identifier, but not when executing the process graph directly through the Python class.

The generated definition is [eo4resilience_ebvs.json](../udp/eo4resilience_ebvs.json).

## References

[1] Féret, J.-B., et al. (2021). PROSPECT-PRO for estimating content of nitrogen-containing leaf proteins and other carbon-based constituents. *Remote Sensing of Environment*, 252, 112173.

[2] Schlerf, M., & Atzberger, C. (2006). Inversion of a forest reflectance model to estimate structural canopy variables from hyperspectral remote sensing data. *Remote Sensing of Environment*, 100(3), 281–294.

[3] EO4Resilience Consortium (sarmap, UNIMIB, UZH). (2026). *EO4Resilience: Technical Overview of Algorithms and Products*. ESA Contract No. 4000146103/24/I-DT-bgh (SUP-1 Initiative), 17 December 2026.
