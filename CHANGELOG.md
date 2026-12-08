# Changelog — HLS_PAR_Forest_Phenology

## [v2.0.0] — YYYY-MM-DD (pending publication)

Major scientific, methodological, and software release accompanying the revised manuscript:
*"Beyond timing agreement: A multidimensional assessment of forest phenology from satellite greenness and below-canopy light transmission"*.

### Scientific & Methodological Changes from v1.0.0
- **EVI Phenodate Extraction (V3 Common Spring Amplitude):** Adopted target-year `b_spring` (pre-spring winter baseline) and `p_spring` (early-season plateau) to define a single annual common spring amplitude and 50% threshold applied identically to both spring (`SOS`) and autumn (`EOS`), replacing separate autumn baseline/plateau references (`V0`) and the v1 2017–2022 climatological baseline. Keeps 2017–2022 climatological curves (`longterm_reference.csv`) strictly as an atmospheric/radiometric outlier screening envelope and comparative sensitivity variant.
- **PAR Phenodate Extraction (`PAR50`):** Replaced double-logistic inflection points (`t1`, `t2`) with numerical 50% crossings of the season-specific normalized inverted transmission trajectory (`PAR50`) as the primary metric.
- **Reframed Scientific Scope:** Replaced the v1 recalibration / `M1`–`M6` production-model and HR-VPP validation framing with a four-component multidimensional framework:
  1. Absolute timing differences and site-independent temporal adjustment benchmarks (`Raw EVI50`, `Global Offset`, `Species Offset`, `Nested LOSO`, and `Fixed M3`).
  2. Spatial, between-site, within-site, and year-controlled fixed-effects correspondence, exact SS variance decomposition, and within–between linear mixed-effects models (`lmerTest` Satterthwaite inference, Holm-adjusted).
  3. Ecological positioning of unadjusted `EVI50` against independent CHMI visual phenology (`2017–2025`, `EVI QA >= 1`).
  4. Methodological sensitivity suite: fixed 2023–2025 vs annual references, 2017–2022 climatological baseline, factorial EVI amplitude definitions (`V0`–`V5`), derivative/inflection extractions, PAR transformations (`-ln(T_PAR)` and exploratory `-cos(theta_eff) ln(T_PAR)` under `k2 >= 0.05` and relaxed `k2 >= 0.025`), and QA tiers.
- **Removed Obsolete Components:** Removed all Copernicus HR-VPP downloaders, cache extraction utilities, and HR-VPP demo files.

### Software & Reproducibility Improvements
- **Safe Persistent `run_demo.R`:** Executes in a persistent timestamped directory (`demo_output/demo_<timestamp>/`, or a new/empty `--outdir` validated against existing/protected paths) without ever overwriting `data/raw_inputs/`; validates required R packages; omits restricted CHMI records (while leaving historical `v1.0.0` commits intact) and obsolete HR-VPP files.
- **Explicit Validation & Privacy Housekeeping:** `scripts/validate.R` distinguishes completed assertions (`PASS`) from skipped optional/restricted checks (`SKIPPED`); European larch Site `85` (`085_EL_excluded`) location and coordinates are redacted in public packages.
- **New `run_published_analysis.R` Entry Point:** Automatically unpacks Zenodo v2 `reproduction_bundle.zip` (when present) and reproduces all supported tables, mixed models, fixed-`M3` benchmarks, `V0`–`V5` EVI amplitude-reference assessments, and Figures 1 (map fallback), 3–7, S1, and S2 inside a persistent timestamped folder (`published_run/run_<timestamp>/`, or a new/empty `--outdir`), clearly separating independently recomputed outputs from archived nested-LOSO predictions, archived aggregate/derived data, and restricted raw-data steps.
- **Updated Data-Acquisition Provenance Scripts (`scripts/00_data_downloading/`):** Eliminated all hard-coded local machine paths and personal project literals in favor of repository-relative paths and environment variables.
- **Portability & Path Guard:** Preserved `scripts/path_guard.R` runtime containment and verified zero hard-coded user paths or restricted raw data files in the repository.

---

## [v1.0.0] — 2026

- Initial public release (`HLS_PAR_Phenology_Calibration`, Zenodo software version DOI `10.5281/zenodo.22230943`, all-versions concept DOI `10.5281/zenodo.22230942`) accompanying the earlier recalibration-focused manuscript draft.
