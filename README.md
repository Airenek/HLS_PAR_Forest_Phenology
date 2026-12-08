# HLS–PAR Forest Phenology: A multidimensional analysis of satellite greenness and below-canopy light transmission

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Concept DOI](https://img.shields.io/badge/Concept%20DOI-10.5281/zenodo.22230942-blue.svg)](https://doi.org/10.5281/zenodo.22230942)

Analytical codebase (release **v2.0.0**) accompanying the manuscript:

> **Beyond timing agreement: A multidimensional assessment of forest phenology from satellite greenness and below-canopy light transmission**  
> Marian Švik, Jan Krejza, Lenka Hájková, Růžena Janoutová *(manuscript in preparation / under peer review)*

---

## 1. Study Overview & Scientific Scope

Discrepancies in mean transition dates between satellite land surface phenology and ground measurements do not necessarily imply failure to track interannual or spatial phenological variability. Across **30** temperate deciduous forest stands in Czechia (**2023–2025**; 16 European beech, *Fagus sylvatica*; 14 oak, *Quercus robur* / *Quercus petraea*), this codebase implements a four-part multidimensional evaluation comparing 30-m Harmonized Landsat Sentinel-2 Enhanced Vegetation Index (**HLS EVI**) and below-canopy light transmission from photosynthetically active radiation (**PAR**):

1. **Absolute timing differences and site-independent temporal adjustment:** Quantifies seasonal `PAR − EVI` timing offsets (`+0.10 d` in spring, `+16.83 d` in autumn) and evaluates Raw EVI50, Global Offset (`GTO`), Species Offset, Nested Leave-One-Site-Out (`LOSO`) cross-validation, and fixed-structure `M3` out-of-site transfer (supporting benchmark, not an operational calibration product).
2. **Spatial, interannual, and year-controlled correspondence:** Separates pooled, between-site, and within-site correspondence via whole-site cluster bootstrap (`B = 10,000`), exact sum-of-squares variance partitioning, site-and-year fixed-effect partial correspondence, and within–between linear mixed-effects models (`lmerTest` Satterthwaite inference).
3. **Ecological positioning against independent ground phenology:** Positions unadjusted `EVI50` transitions (`2017–2025`, `EVI QA >= 1`) relative to visual Czech Hydrometeorological Institute (CHMI) leaf unfolding, leaf coloration, and leaf-fall observations.
4. **Methodological sensitivity:** Tests sensitivity to fixed vs annual references, the 2017–2022 climatological baseline, EVI amplitude definitions (`V0`–`V5`), derivative/inflection transition extractions (`pracma::gradient` vs double-logistic `t1`/`t2`), alternative PAR signal transformations (`-ln(T_PAR)` and exploratory SZA-adjusted `-cos(theta_eff) ln(T_PAR)` under `k2 >= 0.05` vs `k2 >= 0.025`), and QA tiers.

### Key Methodological Distinctions
- **2017–2022 climatological EVI reference vs annual V3 common spring amplitude:** Multiyear `2017–2022` EVI curves (`longterm_reference.csv`) define an elliptical Minkowski outlier-screening envelope (and an archived comparative baseline), whereas primary `EVI50` phenodates use each target year's **V3 Common Spring Amplitude** (`b_spring` and `p_spring` applied identically to spring and autumn).
- **Numerical PAR half-amplitude (`PAR50`) vs logistic inflection points (`t1`, `t2`):** Primary PAR metrics are numerical 50% crossings of the season-specific fitted inverted transmission trajectory (`1 - T_PAR`), distinct from inflection points (`t1`, `t2`).
- **Primary inverted transmission vs exploratory optical-depth alternatives:** `-ln(T_PAR)` and daily SZA-adjusted optical depth are treated strictly as exploratory sensitivity diagnostics because sky-condition mixing and radiative-transfer confounding prevent validation as canopy-closure corrections.
- **Independent ecological positioning:** CHMI visual records (`2017–2025`) are not colocated with PAR loggers and evaluate unadjusted satellite EVI phenodates rather than validating PAR or adjusted dates.

---

## 2. Analytical Workflow

```text
  Google Earth Engine (HLS v2.0)         DendroNetwork 30-min PAR & CAMS GHI
                |                                         |
                v                                         v
  scripts/extraction/02_EVI_processing/   scripts/extraction/01_PAR_processing/
   - 2017-2022 Minkowski envelope          - DLI integration & CAMS normalization
   - Hampel (pracma) & local spike QC      - 5-day rolling median (CSI >= 0.20)
   - Whittaker fit (ptw::whit2)            - Double-logistic fit (minpack.lm)
   - Annual V3 common spring EVI50 & QA    - Numerical PAR50 crossings & QA
                \                                         /
                 +-------------------+-------------------+
                                     |
                                     v
           Paired Joint-QA2 Analytics (76 SOS, 66 EOS; 30 BE/OK sites)
            - analysis.R & year_controlled.R (correspondence, LMMs, EVI sens.)
            - benchmark/01..03 (nested LOSO & fixed-M3 transfer benchmark)
            - figure_7.R & diagnostics/evi_amplitude_reference_assessment/
            - manuscript_figures/main/ & scripts/supplementary/ (Tables & Figs)
```

---

## 3. Repository Structure

```text
HLS_PAR_Forest_Phenology/
├── README.md                        # Study overview, reproducibility tiers, and quickstart
├── LICENSE                          # MIT software license
├── CITATION.cff                     # Machine-readable software & dataset citation metadata
├── .zenodo.json                     # Zenodo GitHub-release integration metadata
├── CHANGELOG.md                     # Detailed changes from v1.0.0 to v2.0.0
├── requirements.txt                 # Python dependencies (GEE downloaders & Table S1-S9 XLSX export)
├── HLS_PAR_Phenology.Rproj          # RStudio project file
├── run_demo.R                       # Level 1: Isolated 6-site extraction demonstration
├── run_published_analysis.R         # Level 2: Reproduce published analyses from Zenodo v2
├── run_pipeline.R                   # Level 3: Complete raw-data pipeline (requires restricted inputs)
├── demo_data/                       # Representative 6-site demonstration inputs (3 BE, 3 OK)
├── data/                            # Local raw-input placeholder (excluded from Git; see data/README.md)
├── scripts/
│   ├── 00_data_downloading/         # Provenance GEE (HLS v2.0) & CAMS ADS acquisition scripts
│   ├── extraction/                  # 01_PAR_processing/ and 02_EVI_processing/ (V3 primary)
│   ├── benchmark/                   # Out-of-site adjustment benchmarks & nested LOSO-CV
│   ├── manuscript_figures/          # Data prep and Main Figures 1-7
│   ├── supplementary/               # Final Table S4 bootstrap, Tables S1-S9 CSV/XLSX, Figures S1-S3
│   ├── analysis.R                   # Correspondence, variance partition, within-between LMMs, EVI sens.
│   ├── year_controlled.R            # Fixed-effect site + year partial correspondence & bootstrap
│   ├── path_guard.R                 # Runtime guard preventing reads outside working directory
│   └── validate.R                   # Numerical integrity and assertion checks
├── diagnostics/
│   ├── fixed_reference_2023_2025/   # Fixed 2023-2025 vs annual reference sensitivity script
│   └── evi_amplitude_reference_assessment/ # Factorial V0-V5 amplitude-reference assessment
├── documentation/                   # Frozen method summary, parameters, environment & workflow guide
└── tests/
    └── test_release_smoke.R         # Package, syntax, path-guard, and demo-input smoke test
```

---

## 4. Requirements & Installation

- **R:** Tested on **R 4.6.1** (`x86_64-w64-mingw32`); see [documentation/r_package_manifest.csv](documentation/r_package_manifest.csv) and [documentation/SOFTWARE_ENVIRONMENT.md](documentation/SOFTWARE_ENVIRONMENT.md) for exact verified versions.
- **Python (optional):** **Python 3.13.13** (`pip install -r requirements.txt`) for GEE/CAMS download provenance scripts and supplementary XLSX generation.
- **Fonts:** Manuscript and supplementary figure scripts look for the **Bitter** font locally via `systemfonts::match_fonts("Bitter")` and automatically fall back to `"sans"` if absent.

Install R dependencies:

```r
install.packages(c(
  "tidyverse", "data.table", "lme4", "lmerTest", "MuMIn", "broom.mixed",
  "minpack.lm", "ptw", "pracma", "zoo", "lubridate", "patchwork",
  "ragg", "showtext", "sysfonts", "systemfonts", "jsonlite",
  "sf", "tmap", "rnaturalearth", "ggpattern", "shadowtext", "nloptr", "minqa"
))
```

---

## 5. Three Levels of Reproducibility

### Level 1 — Demonstration (`run_demo.R`)
Runs primary PAR50 and HLS EVI V3 extraction on **6 representative DendroNetwork sites** (3 beech, 3 oak; `2023–2025`) included in `demo_data/` inside a dedicated persistent output directory (`demo_output/demo_<timestamp>/` by default, or a new/empty `--outdir`). Never overwrites `data/` or existing directories.
```bash
Rscript run_demo.R
```
*Scope limit:* Verifies signal-extraction algorithms on 6 sites only; does not reproduce full 30-site statistics, nested LOSO-CV, or restricted CHMI analyses.

### Level 2 — Reproduction from Public Derived Data (`run_published_analysis.R`)
Reproduces published analyses from the accompanying **Zenodo v2** dataset (version `v2` DOI: [`10.5281/zenodo.24975430`](https://doi.org/10.5281/zenodo.24975430); all-versions concept DOI: [`10.5281/zenodo.22297400`](https://doi.org/10.5281/zenodo.22297400); automatically unpacking `reproduction_bundle.zip` if present) inside a persistent timestamped output directory (`published_run/run_<timestamp>/` by default, or a new/empty `--outdir`):
```bash
Rscript run_published_analysis.R --zenodo-dir /path/to/zenodo_v2
```
- **Independently recomputed:** Paired sample selection (`Table 1`), pooled/between/within correspondence (`Table 2`), variance partitioning, within–between LMMs (`Table S5`), year-controlled correspondence, out-of-site fixed-`M3` benchmarks & pairwise CIs (`01`, `03`, `Table S4`), EVI amplitude-reference (`V0`–`V5`, `Table S7`), EVI sensitivities, and Figures `3`, `4`, `5`, `7` (EVI panels), `S1`, and `S2`.
- **Archived by default (`nested_predictions_qa2.csv`):** In the default fast run, `03_final_model_transfer.R` evaluates the archived nested-LOSO fold predictions (`outer_fold_model_selection_qa2.csv` / `nested_predictions_qa2.csv`) alongside freshly computed Fixed-`M3` and offset fits; pass `--run-nested-loso` to recompute all inner/outer LOSO folds from scratch.
- **Regenerated from archived derived/aggregate data:** Figure `1` map (calibration sites + Natural Earth fallback border), Figure `6` (from aggregate `figure_data/` summaries), and Figure `7` PAR transformation sensitivity rows (from archived `par_transformations_phenology.csv`).
- **Requires restricted raw inputs (skipped automatically):** Figure `2` (`smoothed_data_all.csv`), Figure `S3` (`normPAR_*.csv`), fixed-reference PAR local RMSE recalculation, and individual-station CHMI ground analyses.

### Level 3 — Complete Raw-Data Reproduction (`run_pipeline.R`)
Place full raw HLS, CAMS, DendroNetwork PAR, and CHMI inputs in `data/raw_inputs/` (see [data/README.md](data/README.md)) and run:
```bash
Rscript run_pipeline.R
```
*Assembly note:* Figure 1 in the manuscript combines the programmatically generated map (`figure_1_map.png` via `scripts/manuscript_figures/main/figure_1.R`) with a manually assembled workflow diagram (Panel B).

---

## 6. Data Sources, Restrictions & Licensing

- **Software License:** MIT License ([LICENSE](LICENSE)). The MIT license applies solely to the software source code and documentation in this repository; it does not automatically grant redistribution rights for institutional or third-party demonstration datasets under `demo_data/`, which remain subject to their respective custodian and provider terms (CzechGlobe DendroNetwork, Copernicus CAMS, and NASA HLS).
- **Derived Dataset:** Zenodo Dataset `v2` (`CC BY 4.0`, DOI: [`10.5281/zenodo.24975430`](https://doi.org/10.5281/zenodo.24975430); all-versions concept DOI: [`10.5281/zenodo.22297400`](https://doi.org/10.5281/zenodo.22297400)), subject to the third-party notices documented in the dataset `LICENSE`.
- **HLS v2.0 & CAMS GHI:** Publicly accessible via Google Earth Engine / NASA Earthdata and Copernicus ADS.
- **DendroNetwork PAR & Plot Metadata:** Full 30-minute DendroNetwork PAR records are managed by CzechGlobe (available upon reasonable request); the location and coordinates of excluded European larch Site `85` (`085_EL_excluded`) are redacted in public packages.
- **Ground Phenology Provenance & Restrictions:** Approximate locations of ground phenology stations were initially obtained through PEP725. Precise station coordinates and the detailed visual phenology records (`2017–2025`) used in the final analysis were subsequently provided by the Czech Hydrometeorological Institute (CHMI). Individual observations and precise station coordinates are not redistributed in this release (historic `v1.0.0` repository tags/commits remain preserved unaltered while old CHMI/PEP725 demonstration files are excluded from `v2.0.0`). Access to the underlying records should be requested directly from CHMI (`https://www.chmi.cz/`).

---

## 7. Citation & Contact

- **Software Repository:** `https://github.com/Airenek/HLS_PAR_Forest_Phenology` (Version `v2.0.0`; all-versions Zenodo concept DOI: [`10.5281/zenodo.22230942`](https://doi.org/10.5281/zenodo.22230942); previous `v1.0.0` version DOI: `10.5281/zenodo.22230943`; `v2.0.0` version DOI assigned automatically on release). See [CITATION.cff](CITATION.cff) and [.zenodo.json](.zenodo.json).
- **Accompanying Dataset (v2):** [`https://doi.org/10.5281/zenodo.24975430`](https://doi.org/10.5281/zenodo.24975430) (all-versions concept DOI: [`10.5281/zenodo.22297400`](https://doi.org/10.5281/zenodo.22297400); previous `v1` version DOI: `10.5281/zenodo.22297402`).
- **Corresponding Author:** Marian Švik (`svik.m@czechglobe.cz`, ORCID: [`0000-0001-7976-9645`](https://orcid.org/0000-0001-7976-9645)), Department of Remote Sensing, Global Change Research Institute of the Czech Academy of Sciences (CzechGlobe), Brno, Czech Republic.
