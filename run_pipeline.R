# ==============================================================================
# MASTER PIPELINE RUNNER - HLS PAR PHENOLOGY REPRODUCIBILITY WORKFLOW
# ==============================================================================
# This script executes the complete end-to-end data processing, calibration,
# and independent validation pipeline across Stages 1 to 5 in sequential order.
# ==============================================================================

options(warn = 1)

# Dynamic Project Root Detection
get_repo_root <- function() {
  if (dir.exists("scripts")) return(getwd())
  if (dir.exists("../scripts")) return(normalizePath(".."))
  if (dir.exists("../../scripts")) return(normalizePath("../.."))
  return(getwd())
}
BASE_DIR <- get_repo_root()
SCRIPTS_DIR <- file.path(BASE_DIR, "scripts")
LOG_DIR <- file.path(BASE_DIR, "logs")
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)

timestamp_str <- format(Sys.time(), "%Y%m%d_%H%M%S")
LOG_FILE <- file.path(LOG_DIR, paste0("pipeline_run_", timestamp_str, ".log"))
LATEST_LOG <- file.path(LOG_DIR, "pipeline_latest.log")

# ----------------- LOGGING FUNCTIONS -----------------
log_msg <- function(msg, level = "INFO", to_console = TRUE) {
  ts <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  formatted <- sprintf("[%s] [%s] %s", ts, level, msg)
  if (to_console) cat(formatted, "\n", sep = "")
  cat(formatted, "\n", file = LOG_FILE, append = TRUE, sep = "")
  cat(formatted, "\n", file = LATEST_LOG, append = TRUE, sep = "")
}

log_header <- function(title) {
  bar <- paste0(rep("=", 90), collapse = "")
  cat("\n", bar, "\n", title, "\n", bar, "\n\n", sep = "")
  cat("\n", bar, "\n", title, "\n", bar, "\n\n", file = LOG_FILE, append = TRUE, sep = "")
  cat("\n", bar, "\n", title, "\n", bar, "\n\n", file = LATEST_LOG, append = TRUE, sep = "")
}

# ----------------- SCRIPT RUNNER FUNCTION -----------------
R_BIN_CANDIDATES <- c(
  file.path(R.home("bin"), "Rscript.exe"),
  file.path(R.home("bin"), "Rscript"),
  "Rscript"
)
R_BIN <- R_BIN_CANDIDATES[file.exists(R_BIN_CANDIDATES)][1]
if (is.na(R_BIN)) R_BIN <- "Rscript"

step_records <- list()

run_step <- function(script_rel_path, desc, env_vars = list(), detailed_stream = FALSE) {
  script_full <- file.path(SCRIPTS_DIR, script_rel_path)
  if (!file.exists(script_full)) {
    log_msg(sprintf("ERROR: Script not found: %s", script_full), level = "ERROR")
    stop("Script missing: ", script_full)
  }
  
  log_msg(sprintf("Starting: %s (%s)", desc, basename(script_full)), level = "RUN")
  t0 <- proc.time()
  
  # Prepare environment
  old_envs <- list()
  for (k in names(env_vars)) {
    old_envs[[k]] <- Sys.getenv(k, unset = NA)
    do.call(Sys.setenv, setNames(list(env_vars[[k]]), k))
  }
  on.exit({
    for (k in names(old_envs)) {
      if (is.na(old_envs[[k]])) Sys.unsetenv(k) else do.call(Sys.setenv, setNames(list(old_envs[[k]]), k))
    }
  }, add = TRUE)
  
  if (detailed_stream) {
    cat("--- [Detailed Output Stream] ---\n")
    res <- system2(
      command = R_BIN,
      args = c("--vanilla", shQuote(script_full)),
      stdout = "",
      stderr = "",
      wait = TRUE
    )
    cat("--- [End of Stream] ---\n")
  } else {
    tmp_out <- tempfile(fileext = ".log")
    res <- system2(
      command = R_BIN,
      args = c("--vanilla", shQuote(script_full)),
      stdout = tmp_out,
      stderr = tmp_out,
      wait = TRUE
    )
    if (file.exists(tmp_out)) {
      out_lines <- readLines(tmp_out, warn = FALSE)
      if (length(out_lines) > 0) {
        cat(paste0("  | ", out_lines), sep = "\n", file = LOG_FILE, append = TRUE)
        cat(paste0("  | ", out_lines), sep = "\n", file = LATEST_LOG, append = TRUE)
      }
      unlink(tmp_out)
    }
  }
  
  elapsed <- proc.time() - t0
  elapsed_sec <- round(elapsed["elapsed"], 1)
  
  if (res != 0) {
    log_msg(sprintf("FAILED: %s (exit code %d after %.1fs)", desc, res, elapsed_sec), level = "ERROR")
    log_msg(sprintf("Check log file for full details: %s", LOG_FILE), level = "ERROR")
    stop(sprintf("Step failed: %s (exit code %d)", desc, res))
  } else {
    log_msg(sprintf("[OK] Completed: %s (took %.1fs)", desc, elapsed_sec), level = "SUCCESS")
  }
  
  step_records[[length(step_records) + 1]] <<- list(
    step = desc,
    script = script_rel_path,
    duration = elapsed_sec,
    status = "SUCCESS"
  )
}

# ==============================================================================
# MAIN EXECUTION SEQUENCE
# ==============================================================================

pipeline_t0 <- proc.time()

# Clear/init latest log file
cat(sprintf("=== HLS PAR Manuscript Pipeline Log: %s ===\n", Sys.time()), file = LATEST_LOG)

log_header(sprintf("STARTING FULL REPRODUCIBILITY PIPELINE\nRoot Directory: %s\nR Binary: %s\nR Version: %s\nLog file: %s", BASE_DIR, R_BIN, R.version.string, LOG_FILE))

# ------------------------------------------------------------------------------
# STAGE 1: PAR PROCESSING
# ------------------------------------------------------------------------------
log_header("STAGE 1 / 5: Below-Canopy PAR Processing (Target Years: 2023:2025)")

run_step("01_par_processing/01_integrate_dli.R", "PAR: Daily light integral integration")
run_step("01_par_processing/02_normalize_par.R", "PAR: Irradiation normalization")
run_step("01_par_processing/03_fit_phenology_and_qa.R", "PAR: Double-logistic fitting & QA extraction")
run_step("01_par_processing/04_compile_final_table.R", "PAR: Compile final PAR table (PAR_final.csv)")

# ------------------------------------------------------------------------------
# STAGE 2: EVI WHITTAKER - CALIBRATION MODE
# ------------------------------------------------------------------------------
log_header("STAGE 2 / 5: EVI Whittaker Pipeline - Calibration Mode (Target Years: 2023:2025)")

run_step("02_evi_processing/01_build_longterm_reference.R", "EVI (Cal): Build 2017:2022 reference & thresholds", env_vars = list(RUN_MODE = "calibration"))
run_step("02_evi_processing/02_prepare_evi_timeseries.R", "EVI (Cal): Prepare unsmoothed EVI time series", env_vars = list(RUN_MODE = "calibration"))
run_step("02_evi_processing/03_fit_whittaker_phenology.R", "EVI (Cal): Whittaker smoothing & phenodate extraction", env_vars = list(RUN_MODE = "calibration"))
run_step("02_evi_processing/04_generate_evi_qa.R", "EVI (Cal): Curve & point QA scoring", env_vars = list(RUN_MODE = "calibration"))
run_step("02_evi_processing/05_compile_final_table.R", "EVI (Cal): Compile final EVI table (EVI_final.csv)", env_vars = list(RUN_MODE = "calibration"))

# ------------------------------------------------------------------------------
# STAGE 3: EVI WHITTAKER - VALIDATION MODE
# ------------------------------------------------------------------------------
log_header("STAGE 3 / 5: EVI Whittaker Pipeline - Validation Mode (Target Years: 2017:2024)")

run_step("02_evi_processing/01_build_longterm_reference.R", "EVI (Val): Build 2017:2022 reference & thresholds", env_vars = list(RUN_MODE = "validation"))
run_step("02_evi_processing/02_prepare_evi_timeseries.R", "EVI (Val): Prepare unsmoothed EVI time series", env_vars = list(RUN_MODE = "validation"))
run_step("02_evi_processing/03_fit_whittaker_phenology.R", "EVI (Val): Whittaker smoothing & phenodate extraction", env_vars = list(RUN_MODE = "validation"))
run_step("02_evi_processing/04_generate_evi_qa.R", "EVI (Val): Curve & point QA scoring", env_vars = list(RUN_MODE = "validation"))
run_step("02_evi_processing/05_compile_final_table.R", "EVI (Val): Compile final validation table (EVI_final.csv)", env_vars = list(RUN_MODE = "validation"))

# ------------------------------------------------------------------------------
# STAGE 4: CALIBRATION & STATISTICAL MODELING
# ------------------------------------------------------------------------------
log_header("STAGE 4 / 5: Calibration & Statistical Modeling")

run_step("03_calibration/01_all_models_calibration.R", "Calibration: Candidate model comparison (QA1 & QA2)")
run_step("03_calibration/02_nested_loso_cv_parallel.R", "Calibration: Parallel Nested LOSO cross-validation", detailed_stream = TRUE)
run_step("03_calibration/03_final_model_transfer.R", "Calibration: Fixed final structure out-of-site transfer (M1 SOS, M6 EOS)", detailed_stream = TRUE)
run_step("03_calibration/04_chosen_models_calibration.R", "Calibration: Fit final production models on full sample")

# ------------------------------------------------------------------------------
# STAGE 5: INDEPENDENT GROUND VALIDATION & BENCHMARKS
# ------------------------------------------------------------------------------
log_header("STAGE 5 / 5: Independent Ground Validation & Benchmarks")

run_step("04_validation/01_final_validation.R", "Validation: Ground alignment & primary bootstrap benchmarking", detailed_stream = TRUE)
run_step("04_validation/02_external_offset_benchmark.R", "Validation: External offset benchmark (Raw, Global, Species, Nested, HR-VPP)", detailed_stream = TRUE)
run_step("04_validation/03_temporal_transfer.R", "Validation: Pre-calibration temporal transfer test (2017-2022 vs 2023-2024)", detailed_stream = TRUE)
run_step("04_validation/04_leaf_fall_interval.R", "Validation: Direct OL10-OL100 leaf-fall interval analysis", detailed_stream = TRUE)

# ------------------------------------------------------------------------------
# SUMMARY & COMPLETION
# ------------------------------------------------------------------------------
total_elapsed <- proc.time() - pipeline_t0
total_min <- round(total_elapsed["elapsed"] / 60, 2)

log_header(sprintf("PIPELINE COMPLETED SUCCESSFULLY IN %.2f MINUTES", total_min))

summary_df <- do.call(rbind, lapply(step_records, as.data.frame))
print(summary_df)

log_msg(sprintf("All datasets, models, and validation outputs have been successfully generated."), level = "INFO")
log_msg(sprintf("Master log written to: %s", LOG_FILE), level = "INFO")
