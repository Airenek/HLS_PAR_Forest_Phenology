# ==============================================================================
# LIGHTWEIGHT SMOKE TEST - HLS_PAR_Forest_Phenology (v2.0.0)
# ==============================================================================
# Verifies repository structure, required R package availability, script syntax,
# demonstration dataset integrity, and path isolation guard.
# ==============================================================================

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(repo_root, "run_demo.R"))) {
  stop("Run tests/test_release_smoke.R from the repository root.")
}

cat("[1/4] Checking required R packages...\n")
req <- c("tidyverse", "data.table", "lme4", "lmerTest", "patchwork",
         "pracma", "ptw", "minpack.lm", "zoo", "lubridate")
miss <- req[!vapply(req, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss) > 0) stop("Missing R package(s): ", paste(miss, collapse = ", "))
cat("  OK: all core R packages available.\n")

cat("[2/4] Parsing all R scripts in repository...\n")
r_files <- list.files(repo_root, pattern = "[.]R$", recursive = TRUE, full.names = TRUE)
for (f in r_files) {
  parse(file = f)
}
cat(sprintf("  OK: parsed %d R files without syntax errors.\n", length(r_files)))

cat("[3/4] Checking path isolation guard...\n")
suppressPackageStartupMessages({ library(data.table); library(readr) })
tmp_guard <- file.path(tempdir(), "hls_par_smoke_guard")
dir.create(file.path(tmp_guard, "logs"), recursive = TRUE, showWarnings = FALSE)
old_wd <- getwd()
setwd(tmp_guard)
source(file.path(repo_root, "scripts", "path_guard.R"), local = TRUE)
setwd(old_wd)
unlink(tmp_guard, recursive = TRUE)
cat("  OK: path_guard.R verified external path rejection.\n")

cat("[4/4] Checking 6-site demonstration dataset files...\n")
demo_req <- c(
  "demo_data/raw_inputs/DendroNetwork_plot_list.csv",
  "demo_data/raw_inputs/HLS_EVI_sites_all.csv"
)
stopifnot(all(file.exists(file.path(repo_root, demo_req))))
par_files <- list.files(file.path(repo_root, "demo_data/raw_inputs/PAR"), pattern = "[.]csv$", recursive = TRUE)
irr_files <- list.files(file.path(repo_root, "demo_data/raw_inputs/irradiation"), pattern = "[.]csv$")
stopifnot(length(par_files) == 18L, length(irr_files) == 6L)
cat("  OK: 6-site demo dataset intact (18 PAR CSVs, 6 CAMS CSVs, HLS EVI).\n")
cat("SMOKE TEST PASSED.\n")
