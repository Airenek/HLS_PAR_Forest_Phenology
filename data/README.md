# Data Directory Guide — HLS_PAR_Forest_Phenology

This directory (`data/`) is reserved for user-provided raw inputs or local pipeline outputs and is excluded from Git tracking (`.gitignore`), except for this documentation file and `.gitkeep` placeholders.

## Three Data Paths

### 1. Six-Site Demonstration (`run_demo.R`)
Do **not** copy demo files manually into `data/`. Running:
```bash
Rscript run_demo.R
```
copies `demo_data/raw_inputs/` (6 DendroNetwork sites: `020`, `023`, `025`, `062`, `063`, `067`; 2023–2025 PAR, CAMS irradiation, and 2017–2026 HLS EVI) into a **persistent isolated output directory** (`demo_output/demo_<timestamp>/` by default, or a new/empty `--outdir`) and executes full PAR50 and EVI V3 signal extraction without touching `data/`.

### 2. Published Derived Data Reproduction (`run_published_analysis.R`)
Download the public **Zenodo v2** dataset (version `v2` DOI: `10.5281/zenodo.24975430`; all-versions concept DOI: `10.5281/zenodo.22297400`) and run:
```bash
Rscript run_published_analysis.R --zenodo-dir /path/to/zenodo_v2
```
`run_published_analysis.R` automatically unpacks `reproduction_bundle.zip` (when present) and stages the Zenodo v2 tables (`site_metadata.csv`, `EVI_phenodates.csv`, `PAR_phenodates.csv`, `derived_evi_intermediates.zip`, `model_evaluation/`, `sensitivity_analysis/`, and aggregate `figure_data/`) into a persistent output directory (`published_run/run_<timestamp>/` by default, or a new/empty `--outdir`).

### 3. Full Raw-Data Reproduction (`run_pipeline.R`)
To rerun every extraction, sensitivity, and ground ecological step from scratch, obtain the following raw inputs and place them in `data/raw_inputs/`:

```text
data/raw_inputs/
├── DendroNetwork_plot_list.csv          # 33-plot metadata (; separated)
├── HLS_EVI_sites_all.csv                # NASA HLS v2.0 EVI (scripts/00_data_downloading/01_download_evi_calibration.py)
├── HLS_EVI_validation.csv               # NASA HLS v2.0 EVI at CHMI localities (02_download_evi_validation.py)
├── irradiation/<plot_name>.csv          # Daily CAMS GHI & Clear-sky GHI (03_download_cams_irradiation.py)
├── PAR/<plot_name>/<year>.csv           # 30-min DendroNetwork PPFD (restricted; request from CzechGlobe / author)
├── coords.csv                           # Restricted CHMI phenological locality coordinates
├── from_chmu/
│   ├── Buk_lesni.csv                    # Restricted CHMI European beech visual phenology (2017-2025)
│   └── Dub_letni.csv                    # Restricted CHMI pedunculate oak visual phenology (2017-2025)
└── gis/
    └── AdministrativniCleneni_v13.gdb/  # Optional CUZK administrative boundaries for Figure 1A regional borders
```

### Data Custodians, Licensing & Access
- **Demo Data Licensing (`demo_data/`):** The repository MIT license applies to code and documentation only and does not automatically grant redistribution rights for institutional or third-party demonstration inputs in `demo_data/` (6 previously released DendroNetwork plots, CAMS GHI, and NASA HLS v2.0 EVI), which remain governed by their respective provider/custodian terms.
- **HLS v2.0 (`HLSS30`, `HLSL30`):** Publicly accessible via NASA Earthdata / Google Earth Engine (`NASA/HLS/HLSS30/v002`, `NASA/HLS/HLSL30/v002`).
- **CAMS Solar Radiation:** Publicly accessible via Copernicus Atmosphere Data Store (`cams-solar-radiation-timeseries`).
- **DendroNetwork PAR Time Series:** Managed by CzechGlobe (Global Change Research Institute of the Czech Academy of Sciences); available upon reasonable request to the corresponding author (`svik.m@czechglobe.cz`).
- **Visual Forest Phenology (`Buk_lesni.csv`, `Dub_letni.csv`, `coords.csv`):** Approximate locations of ground phenology stations were initially obtained through PEP725. Precise station coordinates and the detailed visual phenology records used in the final analysis were subsequently provided by the Czech Hydrometeorological Institute (CHMI). Individual observations and precise station coordinates are not redistributed in this release (excluded from `v2.0.0` while preserving prior `v1.0.0` repository history). Access to the underlying records should be requested directly from CHMI (`https://www.chmi.cz/`).
