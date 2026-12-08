# ==============================================================================
# Master Runner for Comprehensive EVI Amplitude Reference Assessment (V0-V5)
# ==============================================================================

.find_dir <- function() {
  if (dir.exists("diagnostics/evi_amplitude_reference_assessment/scripts")) {
    return(normalizePath("diagnostics/evi_amplitude_reference_assessment/scripts", winslash = "/"))
  }
  f_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f_arg) > 0) return(dirname(normalizePath(sub("^--file=", "", f_arg[1]), winslash = "/")))
  stop("Run from repository root or via Rscript <path/to/run_all.R>")
}

sdir <- .find_dir()
scripts <- c(
  "01_extract_variants_and_audit.R",
  "02_statistical_comparison.R",
  "03_mechanistic_and_ground_diagnosis.R",
  "04_make_figures.R"
)

for (sc in scripts) {
  message(sprintf("\n>>> Running %s ...", sc))
  source(file.path(sdir, sc), local = new.env(parent = globalenv()))
}

message("\n=== ALL 4 ASSESSMENT SCRIPTS COMPLETED SUCCESSFULLY ===")
