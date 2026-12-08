# ==============================================================================
# FINAL EVI PROCESSING WORKFLOW - WHITTAKER CONFIGURATION (V3 COMMON 50% EXTRACTION)
# ==============================================================================

# ----------------- CONFIGURATION -----------------
if (!exists("RUN_MODE")) {
  env_mode <- Sys.getenv("RUN_MODE", unset = "")
  RUN_MODE <- if (nzchar(env_mode)) env_mode else "calibration"
}

# ----------------- DIRECTORIES -----------------
UNIFIED_DIR   <- getwd()

# Input directories within the standalone data folder
REF_DIR       <- file.path(getwd(), "data", "EVI", RUN_MODE, "reference")
PROC_DIR      <- file.path(getwd(), "data", "EVI", RUN_MODE, "processed")

# Output directories inside the standalone branch
DATA_DIR      <- file.path(UNIFIED_DIR, "data", "EVI", RUN_MODE)
PHENOLOGY_DIR <- file.path(DATA_DIR, "phenology")
FIG_DIR       <- file.path(UNIFIED_DIR, "figures", "for_manuscript", "supplementary")

# Create output directories if they do not exist
dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PHENOLOGY_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# ----------------- INPUT DATA PATHS -----------------
if (RUN_MODE == "calibration") {
  RAW_HLS_FILE <- file.path(getwd(), "data", "raw_inputs", "HLS_EVI_sites_all.csv")
} else {
  RAW_HLS_FILE <- file.path(getwd(), "data", "raw_inputs", "HLS_EVI_validation.csv")
}
METADATA_FILE <- file.path(getwd(), "data", "raw_inputs", "DendroNetwork_plot_list.csv")

# ----------------- TIMEFRAMES -----------------
LONGTERM_YEARS <- 2017:2022
if (RUN_MODE == "calibration") {
  TARGET_YEARS <- 2023:2025
} else {
  TARGET_YEARS <- 2017:2025
}

# ----------------- WHITTAKER PARAMS -----------------
LONGTERM_WHITTAKER_LAMBDA <- 10000
TARGET_WHITTAKER_LAMBDA   <- 1000
WHITTAKER_D               <- 2

MIN_VALID_POINTS <- 15

# ----------------- SEASON-SPECIFIC 50% THRESHOLD PARAMS -----------------
BASELINE_SOS_AMP_FRAC <- 0.50
BASELINE_EOS_AMP_FRAC <- 0.50

# Biological search windows for threshold crossings
SPRING_MIN_DOY <- 60
SPRING_MAX_DOY <- 180
AUTUMN_MIN_DOY <- 230
AUTUMN_MAX_DOY <- 330

# Seasonal Reference Windows for Robust Level Estimation
PRE_SPRING_WIN_MIN    <- -30
PRE_SPRING_WIN_MAX    <- 75
PRE_SPRING_FALLBACK_MIN <- -60
PRE_SPRING_FALLBACK_MAX <- 90

SPRING_PEAK_WIN_MIN   <- 145
SPRING_PEAK_WIN_MAX   <- 195
SPRING_OBS_CHECK_MIN  <- 120
SPRING_OBS_CHECK_MAX  <- 215

AUTUMN_PLAT_WIN_MIN   <- 200
AUTUMN_PLAT_WIN_MAX   <- 230
AUTUMN_OBS_CHECK_MIN  <- 180
AUTUMN_OBS_CHECK_MAX  <- 250

POST_AUTUMN_WIN_MIN   <- 315
POST_AUTUMN_WIN_MAX   <- 380
POST_AUTUMN_OBS_MIN   <- 295
POST_AUTUMN_OBS_MAX   <- 420

OBS_SUPPORT_RADIUS_DAYS <- 7
MIN_SEASONAL_AMPLITUDE  <- 0.10
MAX_WINTER_ASYMMETRY    <- 0.025  # Max allowable downward drift of sparse post-autumn winter baseline below pre-spring baseline

# ----------------- QA THRESHOLDS -----------------
QA_RMSE_QA1          <- 0.08
QA_RMSE_QA0          <- 0.12
RMSE_WINDOW_DAYS     <- 45
POINT_QA_WINDOW_DAYS <- 25
MARGIN_PCT           <- 0.02

for (d in intersect(c("DLI_DIR","NORMPAR_DIR","REF_DIR","PROC_DIR"), ls())) dir.create(get(d), recursive=TRUE, showWarnings=FALSE)
HAMPEL_K <- 5
HAMPEL_T0 <- 2
HAMPEL_NOISE_FLOOR <- 0.05
SPIKE_MAX_GAP_DAYS <- 35
SPIKE_THRESHOLD <- 0.10
BUFFER_DT_DAYS <- 18
BUFFER_CONST_UB <- 0.15
BUFFER_CONST_LB <- -0.15
CALIBRATED_SOS_AMP_FRAC <- 0.46
CALIBRATED_EOS_AMP_FRAC <- 0.30
