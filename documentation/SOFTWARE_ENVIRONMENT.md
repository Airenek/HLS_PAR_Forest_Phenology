# Software Environment Specification (`v2.0.0`)

Verified analytical runtime on which all frozen publication outputs were generated:

- **R Runtime:** `R version 4.6.1 (2026-06-24 ucrt)` (`x86_64-w64-mingw32`, Windows 10/11 x64).
- **Python Runtime:** `Python 3.13.13` (standard library + `earthengine-api`, `pandas`, `cdsapi` for acquisition provenance; `openpyxl` / `lxml` for `scripts/supplementary/build_supplementary_tables.py`).
- **Exact R Package Manifest:** See [r_package_manifest.csv](r_package_manifest.csv) for all 32 verified package versions (`tidyverse 2.0.0`, `lme4 2.0-1`, `lmerTest 3.2-1`, `ptw 1.9-17`, `pracma 2.4.6`, `minpack.lm 1.2-4`, `zoo 1.8-15`, `sf 1.1-1`, `tmap 4.4`, `ragg 1.5.2`, etc.).

## Font Requirements & Fallback Behavior

- Main manuscript figures (`scripts/manuscript_figures/main/common_main.R`), diagnostic plots, and supplementary figures (`scripts/supplementary/plot_figure_S1..S3.R`) query the local system for the **Bitter** typeface (`systemfonts::match_fonts("Bitter")`, SIL Open Font License; available via Google Fonts at `https://fonts.google.com/specimen/Bitter`).
- **Font binaries are not bundled in this repository.**
- If Bitter is not installed locally, scripts emit an informational warning (`"Local Bitter font not found; falling back to 'sans'."`) and render cleanly using the system `"sans"` typeface without affecting any numerical calculation.
