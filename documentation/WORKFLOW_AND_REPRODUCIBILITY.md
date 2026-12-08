# Workflow Execution & Reproducibility Guide (`v2.0.0`)

## 1. Execution Entry Points

| Mode | Command | Inputs Needed | Where Outputs Go |
|---|---|---|---|
| **Demo** | `Rscript run_demo.R` | Included `demo_data/raw_inputs/` | Persistent `demo_output/demo_<timestamp>/` (or new/empty `--outdir`) |
| **Published Data** | `Rscript run_published_analysis.R --zenodo-dir <path>` | Public Zenodo v2 package (6-file w/ `reproduction_bundle.zip` or unpacked) | Persistent `published_run/run_<timestamp>/` (or new/empty `--outdir`) |
| **Full Raw Workflow** | `Rscript run_pipeline.R` | Restricted PAR + CHMI + CAMS + HLS in `data/raw_inputs/` | Local `data/`, `tables/`, `figures/`, `supplementary_publication/` |

## 2. Exact Reproducibility Scope for Published Data (`run_published_analysis.R`)

- **Automatic Bundle Unpacking:** When `--zenodo-dir` contains the 6-file Zenodo upload (`site_metadata.csv`, `EVI_phenodates.csv`, `PAR_phenodates.csv`, `README.md`, `LICENSE`, `reproduction_bundle.zip`), `run_published_analysis.R` automatically unpacks `reproduction_bundle.zip` into `_staged_zenodo_bundle` inside the persistent output directory without modifying `--zenodo-dir`.
- **100% Independently Recomputed:** `scripts/analysis.R` (Tables 1 & 2, variance partition, within–between LMMs, species/seasonal contrasts, climatological/derivative EVI & `t1/t2` PAR sensitivities), `scripts/year_controlled.R`, `scripts/benchmark/01_all_models_calibration.R`, Fixed `M3` / offset fits & pairwise contrasts in `scripts/benchmark/03_final_model_transfer.R`, `scripts/manuscript_figures/prepare_data.R`, `diagnostics/evi_amplitude_reference_assessment/scripts/{01,02}_*.R` (calibration `V0`–`V5`), `scripts/supplementary/{export_table_S4_bootstrap_ci,plot_figure_S1,plot_figure_S2}.R`, `scripts/manuscript_figures/main/{figure_3,figure_4,figure_5}.R`, and all EVI sensitivity rows & bootstraps in `figure_7.R`.
- **Archived Nested-LOSO Predictions by Default (`--run-nested-loso` for full recomputation):** By default, `03_final_model_transfer.R` evaluates the archived nested-LOSO outer predictions (`model_evaluation/nested_predictions_qa2.csv`, `outer_fold_model_selection_qa2.csv`) alongside freshly computed Fixed-`M3` and offset fits; pass `--run-nested-loso` to recompute `scripts/benchmark/02_nested_loso_cv_parallel.R` (~10–20 min parallel R sockets).
- **Regenerated from archived derived/aggregate data:**
  - `figure_1.R` plots public DendroNetwork sites on a Natural Earth Czechia boundary (omits restricted CHMI coordinates and optional ČÚZK ArcČR regional boundaries unless provided).
  - `figure_6.R` plots aggregate `ground_progression_base_evi.csv` and `ecological_positioning_intervals.csv` from `zenodo_v2/reproduction_bundle.zip` (`figure_data/`) because individual CHMI station records are not publicly redistributed.
  - `figure_7.R` uses archived `par_transformations_phenology.csv` and `sza_slope_bound_site_years.csv` when daily `normPAR_*.csv` files are absent, while independently recomputing all EVI sensitivities, PAR QA audits, and bootstraps.
- **Skipped (require full restricted raw data):** `figure_2.R` (daily `smoothed_data_all.csv`), `plot_figure_S3.R` and `sza_slope_bound_curves.png` (daily `normPAR_*.csv`), `diagnostics/fixed_reference_2023_2025/run_analysis.R` PAR local RMSE recalculation, and individual-station CHMI ground positioning.
- **Full Raw Workflow (`run_pipeline.R`) Dependencies:** Runs `diagnostics/evi_amplitude_reference_assessment/scripts/run_all.R` before `scripts/manuscript_figures/main/` (including `figure_7.R`), generates `tables/supporting/table_S1_site_characteristics.csv` immediately after `scripts/analysis.R` (before `plot_figure_S3.R`), and invokes `scripts/supplementary/build_supplementary_tables.py --root .` after `figure_7.R` to export `Table_S1`–`Table_S9` CSVs and `Supplementary_Tables_S1_to_S9.xlsx`. Ready-to-use `Table_S1`–`Table_S9` CSVs are also archived in `reproduction_bundle.zip` (`supplementary_data/`).

## 3. Manual Assembly Notice (Main Figure 1)

`scripts/manuscript_figures/main/figure_1.R` generates **Panel A only** (`figure_1_map.png`). The conceptual workflow diagram (**Panel B**) and final composite layout in the published manuscript Figure 1 were assembled manually in vector graphics software outside the automated R pipeline.
