# ==============================================================================
# FINAL PAR PROCESSING WORKFLOW - CONFIGURATION (UNIFIED 50% EXTRACTION)
# ==============================================================================

# ----------------- CONFIGURATION -----------------
RUN_MODE <- "calibration"  # Options: "calibration", "validation"

# ----------------- DIRECTORIES -----------------
UNIFIED_DIR   <- getwd()

# Input directories within the standalone data folder
DLI_DIR         <- file.path(getwd(), "data", "PAR", RUN_MODE, "DLI")
NORMPAR_DIR     <- file.path(getwd(), "data", "PAR", RUN_MODE, "normPAR")
PAR_RAW_DIR     <- file.path(getwd(), "data", "raw_inputs", "PAR")
IRRADIATION_DIR <- file.path(getwd(), "data", "raw_inputs", "irradiation")
SITE_LIST       <- file.path(getwd(), "data", "raw_inputs", "DendroNetwork_plot_list.csv")

# Output directories inside the standalone branch
DATA_DIR      <- file.path(UNIFIED_DIR, "data", "PAR", RUN_MODE)
PHENOLOGY_DIR <- file.path(DATA_DIR, "phenology")
FIG_DIR       <- file.path(UNIFIED_DIR, "figures", "for_manuscript", "supplementary")

# Create output directories if they do not exist
dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PHENOLOGY_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# ----------------- PARAMS & CONSTANTS -----------------
TARGET_YEARS <- 2023:2025

# QC Filtering
CSI_THRESHOLD <- 0.20

# Phenology Extraction (Symmetric 5-day rolling median + 50% season-specific crossings)
N_MULTISTART         <- 50
SEED                 <- 42

# QA Thresholds
QA_RMSE_QA1      <- 0.10
QA_RMSE_QA0      <- 0.15
MARGIN_PCT       <- 0.02
RMSE_WINDOW_DAYS <- 45

MIN_REQUIRED_POINTS <- 100

for (d in intersect(c("DLI_DIR","NORMPAR_DIR","REF_DIR","PROC_DIR"), ls())) dir.create(get(d), recursive=TRUE, showWarnings=FALSE)
