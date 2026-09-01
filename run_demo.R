# ==============================================================================
# DEMO PIPELINE RUNNER - HLS PAR PHENOLOGY REPRODUCIBILITY DEMO
# ==============================================================================
# This script copies the minimal demo dataset into data/raw_inputs/ and runs
# the complete analytical pipeline to verify all algorithms out-of-the-box.
# ==============================================================================

get_repo_root <- function() {
  if (dir.exists("scripts")) return(getwd())
  if (dir.exists("../scripts")) return(normalizePath(".."))
  if (dir.exists("../../scripts")) return(normalizePath("../.."))
  return(getwd())
}
BASE_DIR <- get_repo_root()

DEMO_RAW <- file.path(BASE_DIR, "demo_data", "raw_inputs")
DATA_RAW <- file.path(BASE_DIR, "data", "raw_inputs")

if (!dir.exists(DEMO_RAW)) {
  stop("Demo data directory not found at: ", DEMO_RAW)
}

cat("==============================================================================\n")
cat("SETTING UP DEMO ENVIRONMENT\n")
cat("==============================================================================\n")
cat("Copying demo files from demo_data/raw_inputs/ into data/raw_inputs/...\n")

copy_tree <- function(src, dst) {
  dir.create(dst, recursive = TRUE, showWarnings = FALSE)
  files <- list.files(src, full.names = TRUE, recursive = TRUE)
  for (f in files) {
    rel <- substring(f, nchar(src) + 2)
    target_f <- file.path(dst, rel)
    dir.create(dirname(target_f), recursive = TRUE, showWarnings = FALSE)
    file.copy(f, target_f, overwrite = TRUE)
  }
}

copy_tree(DEMO_RAW, DATA_RAW)

cat("[OK] Demo data prepared.\n\n")

# Run master pipeline
source(file.path(BASE_DIR, "run_pipeline.R"))
