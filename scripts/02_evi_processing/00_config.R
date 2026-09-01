# ==============================================================================
# FINAL EVI PROCESSING WORKFLOW - WHITTAKER CONFIGURATION
# ==============================================================================

# ----------------- CONFIGURATION -----------------
if (!exists("RUN_MODE")) {
  env_mode <- Sys.getenv("RUN_MODE", unset = "")
  RUN_MODE <- if (nzchar(env_mode)) env_mode else "calibration"
}

# ----------------- REPOSITORY ROOT & DIRECTORIES -----------------
get_repo_root <- function() {
  if (dir.exists("scripts")) return(getwd())
  if (dir.exists("../scripts")) return(normalizePath(".."))
  if (dir.exists("../../scripts")) return(normalizePath("../.."))
  return(getwd())
}
BASE_DIR      <- get_repo_root()

DATA_DIR      <- file.path(BASE_DIR, "data", "EVI", RUN_MODE)
REF_DIR       <- file.path(DATA_DIR, "reference")
PROC_DIR      <- file.path(DATA_DIR, "processed")
PHENOLOGY_DIR <- file.path(DATA_DIR, "phenology")

# Create directories if they do not exist
dir.create(REF_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PROC_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PHENOLOGY_DIR, recursive = TRUE, showWarnings = FALSE)

# ----------------- INPUT DATA PATHS -----------------
if (RUN_MODE == "calibration") {
  RAW_HLS_FILE <- file.path(BASE_DIR, "data", "raw_inputs", "HLS_EVI_sites_all.csv")
} else {
  RAW_HLS_FILE <- file.path(BASE_DIR, "data", "raw_inputs", "HLS_EVI_validation.csv")
}
METADATA_FILE <- file.path(BASE_DIR, "data", "raw_inputs", "DendroNetwork_plot_list.csv")

# ----------------- TIMEFRAMES -----------------
# Long-term reference years (strictly avoid target years to prevent circularity)
LONGTERM_YEARS <- 2017:2022
# Target years (2023:2025 for calibration, 2017:2025 for validation)
if (RUN_MODE == "calibration") {
  TARGET_YEARS <- 2023:2025
} else {
  TARGET_YEARS <- 2017:2025
}

# ----------------- FILTERING PARAMS -----------------
HAMPEL_K <- 5
HAMPEL_T0 <- 2
HAMPEL_NOISE_FLOOR <- 0.05

# Local Neighbor Spike Filter (Stage 3)
SPIKE_MAX_GAP_DAYS <- 35  # Maximum gap across which to test local interpolation
SPIKE_THRESHOLD <- 0.10   # Maximum allowable deviation from neighbor secant line (EVI units)

# 2D Elliptical Minkowski Envelope boundaries
BUFFER_DT_DAYS  <- 18     # Maximum interannual phase shift (days)
BUFFER_CONST_UB <- 0.15   # Upper radiometric margin
BUFFER_CONST_LB <- -0.15  # Lower radiometric margin

# ----------------- WHITTAKER PARAMS -----------------
# Smoothing parameters for the phenology reconstruction
LONGTERM_WHITTAKER_LAMBDA <- 10000
TARGET_WHITTAKER_LAMBDA <- 1000
WHITTAKER_D <- 2

MIN_VALID_POINTS <- 15

# ----------------- THRESHOLD PARAMS -----------------
BASELINE_SOS_AMP_FRAC <- 0.50
BASELINE_EOS_AMP_FRAC <- 0.50

CALIBRATED_SOS_AMP_FRAC <- 0.46
CALIBRATED_EOS_AMP_FRAC <- 0.30

# Biological search windows for threshold crossings
SPRING_MIN_DOY <- 60
SPRING_MAX_DOY <- 180
AUTUMN_MIN_DOY <- 230
AUTUMN_MAX_DOY <- 330

# ----------------- QA THRESHOLDS -----------------
QA_RMSE_QA1          <- 0.08
QA_RMSE_QA0          <- 0.12
RMSE_WINDOW_DAYS     <- 45
POINT_QA_WINDOW_DAYS <- 25
MARGIN_PCT           <- 0.02
