# Below-Canopy PAR Recalibration of Harmonized Landsat Sentinel-2 (HLS) Land Surface Phenology

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![DOI](https://zenodo.org/badge/1353529357.svg)](https://doi.org/10.5281/zenodo.22230942)

This repository contains the complete, reproducible analytical codebase accompanying the manuscript:

> **Below-Canopy Photosynthetically Active Radiation (PAR) as a Ground Structural Reference for Recalibrating Satellite Land Surface Phenology in Temperate Deciduous Forests**  
> *(Authors: [Marian Švik])*

---

## Overview & Workflow

Satellite vegetation indices (such as HLS EVI) capture optical canopy greenness, which can decouple from structural canopy development. This codebase provides the complete methodological framework to:
1. **Process Below-Canopy PAR**: Ingest half-hourly logger PPFD, compute daily light integrals (DLI), normalize against open-sky CAMS solar irradiation, and extract inverted double-logistic structural phenodates with quality assurance (QA).
2. **Reconstruct Satellite EVI (Whittaker)**: Apply climatological bounding envelopes, multi-stage spike/Hampel filtering, and weighted Whittaker smoothing to extract baseline 50% amplitude phenodates.
3. **Calibrate Mixed-Effects Models**: Fit and evaluate mixed-effects models relating satellite greenness to below-canopy PAR structure across European beech (*Fagus sylvatica*) and oak (*Quercus petraea/robur*), using parallel nested Leave-One-Site-Out Cross-Validation (LOSO-CV).
4. **Independent Ground Validation**: Validate calibrated models against independent ground observations (PEP725 / CHMI ground phenology network, 2017–2024), comparing against Copernicus HR-VPP and raw satellite baselines across temporal transfer and leaf-fall interval benchmarks.

```
                      +----------------------------------------------------+
                      | 00_data_downloading (GEE / CDS / openEO APIs)      |
                      |  - HLS EVI (Cal & Val), CAMS GHI, Copernicus HR-VPP|
                      +-------------------------+--------------------------+
                                                |
            +-----------------------------------+-----------------------------------+
            |                                                                       |
            v                                                                       v
+-----------------------+                                               +-----------------------+
|  01_par_processing    |                                               |  02_evi_processing    |
|   - Half-hourly PPFD  |                                               |   - 2017:2022 Envelop |
|   - DLI Integration   |                                               |   - Hampel / Spike QC |
|   - CAMS Norm.        |                                               |   - Whittaker Smooth  |
|   - Double-Logistic   |                                               |   - 50% Thresholds    |
|   - QA (QA0/QA1/QA2)  |                                               |   - Point & Curve QA  |
+-----------+-----------+                                               +-----------+-----------+
            |                                                                       |
            +-----------------------------------+-----------------------------------+
                                                |
                                                v
                               +---------------------------------+
                               | 03_calibration                  |
                               |  - Candidate Models (M0 to M8)  |
                               |  - Parallel Nested LOSO-CV      |
                               |  - Out-of-Site Transferability  |
                               |  - Production Models (M1, M6)   |
                               +----------------+----------------+
                                                |
                                                v
                               +---------------------------------+
                               | 04_validation                   |
                               |  - CHMI Ground (PL50, OL50)     |
                               |  - Copernicus HR-VPP Benchmark  |
                               |  - Pre-calib Temporal Transfer  |
                               |  - Direct OL10-OL100 Intervals  |
                               +----------------+----------------+
```

---

## Repository Structure

```text
.
├── .gitignore                          # Prevents committing large data, logs, and system files
├── LICENSE                             # MIT Open Source License
├── README.md                           # Documentation and quickstart guide
├── requirements.txt                    # Python dependencies (for GEE downloaders)
├── HLS_PAR_Phenology.Rproj             # RStudio project file
├── run_demo.R                          # Quickstart runner using included demo dataset
├── run_pipeline.R                      # One-click master execution script for full analysis
│
├── demo_data/                          # Minimal sample dataset (tracked in Git)
│   └── raw_inputs/                     # Exemplar calibration and validation sites
│
├── scripts/
│   ├── 00_data_downloading/            # Automated downloaders (GEE, CAMS CDS, openEO)
│   │   ├── 01_download_evi_calibration.py
│   │   ├── 02_download_evi_validation.py
│   │   ├── 03_download_cams_irradiation.py
│   │   └── 04_download_hrvpp_openeo.R
│   ├── 01_par_processing/              # Below-canopy PAR processing (Steps 00-04)
│   ├── 02_evi_processing/              # Satellite Whittaker EVI processing (Steps 00-05)
│   ├── 03_calibration/                 # Statistical calibration & nested LOSO-CV (Steps 01-04)
│   ├── 04_validation/                  # Independent ground validation & benchmarks (Steps 01-04)
│   └── utils/
│       └── extract_hrvpp_to_csv.R       # Copernicus HR-VPP raster extractor utility
│
└── data/                               # Data directory (populated from Zenodo / institution request)
    ├── README.md                       # Detailed data guide and directory schema
    ├── raw_inputs/                     # Input plot metadata, logger CSVs, ground data
    ├── PAR/                            # Intermediate and final PAR outputs
    ├── EVI/                            # Intermediate and final EVI outputs
    ├── calibration/                    # Fitted models and LOSO predictions
    └── validation/                     # Ground validation metrics and bootstrap results
```

---

## Prerequisites & Installation

### R Environment
This analysis was developed using **R (>= 4.3.0)**. The required R packages can be installed with:

```r
install.packages(c(
  "tidyverse", "data.table", "lme4", "lmerTest", "MuMIn",
  "broom.mixed", "minpack.lm", "ptw", "pracma", "zoo",
  "lubridate", "DescTools", "hydroGOF", "sf", "terra",
  "showtext", "ragg", "shadowtext", "purrr"
))
```

### Python Environment (Optional, for Earth Engine downloads)
```bash
pip install -r requirements.txt
earthengine authenticate
```

---

## Quickstart: Running with Included Demo Data

A lightweight, functional demo dataset is included directly in [`demo_data/`](demo_data/) containing exemplar Beech and Oak calibration plots and validation stations.

To test the entire processing pipeline and verify the algorithms out-of-the-box, simply run:

```r
source("run_demo.R")
```

This sets up the demo input files in `data/raw_inputs/` and runs Stages 1 through 5 sequentially.

---

## Full Data Access & Execution

### 1. Full Data Acquisition
The complete dataset comprises continuous sensor logger measurements and ground phenology observations:
- **Satellite Data (HLS v2.0)**: Freely available from NASA Earthdata / Google Earth Engine.
- **Surface Solar Irradiation**: Open access from the Copernicus Atmosphere Monitoring Service (CAMS).
- **Copernicus HR-VPP**: Open access from the Copernicus Land Monitoring Service (CLMS).
- **DendroNetwork PAR Loggers**: Managed by CzechGlobe and available upon request from the corresponding author.
- **CHMI Ground Phenology**: Available via the Pan European Phenology database (PEP725; http://www.pep725.eu/) or by request from the Czech Hydrometeorological Institute (https://www.chmi.cz).

When obtained, place the raw files into [`data/raw_inputs/`](data/raw_inputs/) as described in [`data/README.md`](data/README.md).

### 2. Running Full Analysis
Run the master script from the repository root:

```r
source("run_pipeline.R")
```

---

## Data & Code Availability Statement

To cite this repository in your manuscript:

> *All analytical scripts, statistical models, and a minimal reproducible demo dataset are available in a public GitHub repository ([https://github.com/Airenek/HLS_PAR_Phenology_Calibration](https://github.com/Airenek/HLS_PAR_Phenology_Calibration)) and archived on Zenodo ([https://doi.org/10.5281/zenodo.XXXXXXX](https://doi.org/10.5281/zenodo.XXXXXXX)).  
> Satellite Harmonized Landsat Sentinel-2 (HLS v2.0) surface reflectances were obtained via NASA Earthdata and Google Earth Engine. Surface solar irradiation was retrieved from the Copernicus Atmosphere Monitoring Service (CAMS). Copernicus High-Resolution Vegetation Phenology and Productivity (HR-VPP) data are available via the Copernicus Land Monitoring Service.  
> Below-canopy PAR logger time series from the DendroNetwork are managed by the Global Change Research Institute of the Czech Academy of Sciences (CzechGlobe) and are available upon reasonable request. Ground phenological observations are property of the Czech Hydrometeorological Institute (CHMI) and can be accessed via PEP725 (http://www.pep725.eu/) or requested directly from CHMI (https://www.chmi.cz).*

---

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.
