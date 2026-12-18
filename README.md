# EO4Resilience – EO-based biodiversity indicators assessing forest resilience

<p align="center">
  <img src="docs/images/EO4Resilience.png" style="max-width:600px;width:100%"/>
</p>

## Project Information

- **Project name:** EO4Resilience - EO-based biodiversity indicators assessing forest resilience
- **Customer:** European Space Agency (ESA)
- **ESA Contract:** 4000146103/24/I-DT-bgh
- **ESA Subject:** CfP/5-50046/24/I-DT-bgh
- **Programme:** Sentinel Users Preparation (SUP) initiative
- **Budget Line:** E/E115-F2 - FutureEO-1 Segment 2 - Block 4 - Earth Science for Society
- **Procurement category:** Call for proposals

## Project Overview

EO4Resilience is an Earth Observation (EO) project developed for the European Space Agency (ESA) aimed at creating representative datasets and developing EO-based biodiversity indicators that integrate hyperspectral and Synthetic Aperture Radar (SAR) Essential Biodiversity Variables (EBVs) to assess forest drought resilience.

## Repository Scope

This repository contains the **openEO processing workflows** developed for the EO4Resilience software delivery. It includes six specialized User-Defined Processes (UDPs), their Python datacube implementations, associated User-Defined Functions (UDFs), and JSON process graph definitions. The workflows retrieve vegetation traits, forest structural and moisture indicators, and local functional diversity metrics. Research products developed outside the openEO delivery are not included. The repository also includes STAC definitions for auxiliary datasets required by the processing workflows.

## Key Features

- **openEO compatibility**: Workflows designed for the Copernicus Data Space Ecosystem (CDSE) openEO backend.
- **Cloud-based processing**: Datacube processing using native openEO processes and Python UDFs.
- **Multi-sensor support**: Integration of CHIME-like hyperspectral and ROSE-L-like L-band SAR data.
- **Forest monitoring**: Retrieval of vegetation traits, biomass, canopy gap fraction and relative water saturation.
- **Biodiversity assessment**: Local functional diversity metrics for leaf-functional and canopy-structural traits.
- **Reusable workflows**: JSON UDP definitions and Python classes for generation, registration and execution.

## User Requirements

- **CDSE Login Credentials**: For authentication, UDP registration and execution.

## System Requirements

- **Python 3.11+**: For local datacube construction and UDP registration.
- **openEO Python client**: For communication with the CDSE backend.
- **Jupyter** (optional): For running the example notebooks.

The computational workflows and UDFs are executed on the CDSE backend.

## User-Defined Processes

#### [EO4Resilience_AGB](docs/agb.md)
**Above-Ground Biomass (AGB) – Extended Water Cloud Model**

Estimates above-ground biomass from L-band VH backscatter through Water Cloud Model inversion, with optional Local Incidence Angle (LIA) calibration and masking, and optional correction using a user-provided Canopy Height Model (CHM).

- **Input**: ROSE-L-like VH SAR data, DEM and SAR geometry parameters, optional user-provided CHM
- **Output**: AGB raster
- **Identifier**: eo4resilience_agb

#### [EO4Resilience_EBVs](docs/vegetation_traits.md)
**Hyperspectral Leaf-Functional and Canopy Traits**

Retrieves leaf-functional and canopy traits using a hybrid inversion framework combining physical Radiative Transfer Models (RTMs) with pre-trained Gaussian Process Regression (GPR) and Kernel Ridge Regression (KRR) models.

- **Input**: CHIME-like hyperspectral data
- **Output**: Leaf Chlorophyll Content (LCC), Leaf Nitrogen Content (LNC), Leaf Water Content (LWC), Leaf Mass per Area (LMA) and Leaf Area Index (LAI)
- **Identifier**: eo4resilience_ebvs

#### [EO4Resilience_FWS](docs/fws.md)
**Forest Water Stress (FWS)**

The FWS index exploits L-band SAR sensitivity to vegetation dielectric properties to estimate relative water saturation. VH backscatter is normalized between dry and wet reference bounds derived from the time series, followed by edge-preserving Perona–Malik filtering. Optional LIA masking is supported.

- **Input**: ROSE-L-like VH SAR time series, DEM and SAR geometry parameters
- **Output**: FWS raster time series (normalized values between 0 and 1)
- **Identifier**: eo4resilience_fws

#### [EO4Resilience_GF](docs/gf.md)
**Gap Fraction (GF)**

Estimates canopy gap fraction by combining radiometric scaling and multi-scale spatial texture derived from L-band VH backscatter. Optional VV interferometric coherence reinforces canopy openings. Median filtering and optional LIA masking are applied.

- **Input**: ROSE-L-like VH SAR data, DEM and SAR geometry parameters, optional VV interferometric coherence
- **Output**: GF raster
- **Identifier**: eo4resilience_gf

#### [EO4Resilience_functional_EBVs](docs/functional_ebvs.md)
**Local Functional Diversity (FD)**

Computes local functional diversity from normalized leaf-functional traits (LCC, LNC, LWC and LMA) using a 5 × 5 pixel moving window.

- **Input**: CHIME-like hyperspectral data
- **Output**: Functional Richness (FRic) and Rao’s Q
- **Identifier**: eo4resilience_functional_ebvs

#### [EO4Resilience_structural_EBVs](docs/structural_ebvs.md)
**Local Functional Diversity (FD)**

Computes local functional diversity from normalized canopy-structural traits (LAI, AGB and GF), spatially harmonized to the hyperspectral grid, using a 5 × 5 pixel moving window.

- **Input**: CHIME-like hyperspectral and ROSE-L-like SAR data, with auxiliary inputs required by AGB and GF
- **Output**: Functional Richness (FRic) and Rao’s Q
- **Identifier**: eo4resilience_structural_ebvs

## Processing Dependencies

```mermaid
flowchart TD
    HS[CHIME-like data] --> VT[Vegetation traits]
    SAR[ROSE-L-like data] --> AGB[AGB]
    SAR --> GF[GF]
    SAR --> FWS[FWS]
    VT --> FUN[Functional EBVs]
    VT --> STR[Structural EBVs]
    AGB --> STR
    GF --> STR
```

Register the vegetation traits, AGB and GF UDPs before registering the dependent diversity workflows. FWS is independent of the other UDPs.

## Quick Start

### Basic Workflow

1. **Clone the repository**:
   ```bash
   git clone https://github.com/sarmap-SA/EO4Resilience.git
   cd EO4Resilience
   ```

2. **Install the Python client**:
   ```bash
   python -m pip install openeo
   ```

3. **Build and register the UDPs**: Navigate to the project directory and run:
   ```bash
   python build_and_register_UDPs.py
   ```
   Login with your CDSE credentials when prompted.

4. **Choose input data and spatial and temporal extents**: The processors are connected to ESA's Project Result Repository (PRR) of the [EO4Resilience project](https://eoresults.esa.int/browser/#/external/eoresults.esa.int/stac/collections/eo4resilience_01?.language=it), the primary imagery is loaded from that repository. Some workflows also use auxiliary elevation data or optional user-provided STAC inputs.

5. **Run a processor**: Run any of the processors in python or in a jupyter notebook. See the available [notebooks](notebooks/) for examples.

## Documentation

Each processor is accompanied by a dedicated Markdown document describing:

- Scientific background and methodology
- Input data and UDP parameters
- Processing workflow and associated UDFs
- Output bands, units and NoData handling
- Usage examples and references

Refer to the individual documents in [docs/](docs/) for details.

### Output Formats

- GeoTIFF (GTiff) for raster results

## Directory Structure

```
EO4Resilience/
├── README.md                           # This file
├── LICENSE                             # Apache 2.0 License
├── docs/                               # Individual UDP documentation
│   └── images/                         # Documentation images
├── udf/                                # User-Defined Functions
├── udp/                                # UDP definitions in JSON format
├── stac/                               # STAC definitions for auxiliary datasets
├── notebooks/                          # Usage examples
├── EO4Resilience_AGB.py                # AGB datacube
├── EO4Resilience_EBVs.py               # Vegetation traits datacube
├── EO4Resilience_functional_EBVs.py    # Functional diversity datacube
├── EO4Resilience_fws.py                # FWS datacube
├── EO4Resilience_gf.py                 # GF datacube
├── EO4Resilience_structural_EBVs.py    # Structural diversity datacube
└── build_and_register_UDPs.py          # UDP generation and registration
```

## License

This project is licensed under the Apache License 2.0 - see the [LICENSE](LICENSE) file for details.

## Contact

**SARMAP SA**  
Email: admin@sarmap.ch  
Website: https://www.sarmap.ch

## Acknowledgements

The EO4Resilience processors build upon the following software packages:

- **Python** – Main programming language and execution environment
- **openeo** – Python client for openEO
- **json** – Python standard library module for serializing and deserializing JSON data (used for openEO process graphs and metadata handling).
- **pathlib** – Python standard library module providing object-oriented filesystem path manipulation.
- **numpy** – Core scientific computing library for multi-dimensional array operations and numerical calculations inside openEO UDFs.
- **xarray** – Library for labelled multi-dimensional arrays and Earth Observation data cube manipulation within openEO UDFs.
- **pyproj** – Python interface to PROJ for cartographic projections and Coordinate Reference System (CRS) transformations.
- **scipy** – Scientific computing library providing filtering, spatial/statistical analysis, and interpolation routines for EBV and Functional Diversity computation.



## References

For more information about the algorithms and methods used in EO4Resilience processors, please refer to:
- Individual processor Markdown documents in [docs/](docs/)
- [D4.2 Open Software Associated Documentation (PDF)](./docs/D4.2%20Open%20Software%20Associated%20Documentation.pdf)

## Disclaimer

This repository contains work performed under ESA contract 4000146103/24/I-DT-bgh (CfP/5-50046/24/I-DT-bgh).
The views expressed herein are those of the authors and do not necessarily
reflect the official position of the European Space Agency.

---

**Version**: 1.0  
**Last Updated**: December 2026
