# ==============================================================================
# FINAL PAR PROCESSING WORKFLOW - CONFIGURATION
# ==============================================================================

# ----------------- REPOSITORY ROOT & DIRECTORIES -----------------
get_repo_root <- function() {
  if (dir.exists("scripts")) return(getwd())
  if (dir.exists("../scripts")) return(normalizePath(".."))
  if (dir.exists("../../scripts")) return(normalizePath("../.."))
  return(getwd())
}
BASE_DIR      <- get_repo_root()

RUN_MODE      <- "calibration"  # Options: "calibration", "validation"

DATA_DIR      <- file.path(BASE_DIR, "data", "PAR", RUN_MODE)
DLI_DIR       <- file.path(DATA_DIR, "DLI")
NORMPAR_DIR   <- file.path(DATA_DIR, "normPAR")
PHENOLOGY_DIR <- file.path(DATA_DIR, "phenology")

# Create directories if they do not exist
dir.create(DLI_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(NORMPAR_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PHENOLOGY_DIR, recursive = TRUE, showWarnings = FALSE)

# ----------------- INPUT DATA PATHS -----------------
PAR_RAW_DIR     <- file.path(BASE_DIR, "data", "raw_inputs", "PAR")
IRRADIATION_DIR <- file.path(BASE_DIR, "data", "raw_inputs", "irradiation")
SITE_LIST       <- file.path(BASE_DIR, "data", "raw_inputs", "DendroNetwork_plot_list.csv")

# ----------------- PARAMS & CONSTANTS -----------------
TARGET_YEARS <- 2023:2025

# QC Filtering
CSI_THRESHOLD <- 0.20

# Phenology Extraction
AUTUMN_QUANTILE      <- 0.25
TRANSITION_START_DOY <- 200
TRANSITION_END_DOY   <- 230
N_MULTISTART         <- 50
SEED                 <- 42

# QA Thresholds
QA_RMSE_QA1      <- 0.10
QA_RMSE_QA0      <- 0.15
MARGIN_PCT       <- 0.02
RMSE_WINDOW_DAYS <- 45

MIN_REQUIRED_POINTS <- 100
