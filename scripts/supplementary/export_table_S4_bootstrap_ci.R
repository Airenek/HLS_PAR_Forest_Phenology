# ==============================================================================
# Export standalone RMSE (and MAE, Bias, R2, CCC) B = 2,000 site-cluster
# percentile bootstrap 95% confidence intervals for all five Table S4 approaches
# using the exact Main Figures 3-4 procedure (scripts/manuscript_figures/main/common_main.R)
#
# Reads strictly from frozen:
#   - data/calibration/final_model_transfer/final_model_outer_predictions.csv
#   - data/calibration/final_model_transfer/final_model_metrics.csv
# Writes:
#   - supplementary_publication/scripts/table_S4_bootstrap_ci_B2000.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

resolve_workflow_root <- function() {
  wd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (file.exists(file.path(wd, "data", "analysis", "qa2_records.csv"))) return(wd)
  f_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f_arg) > 0) {
    sp <- normalizePath(sub("^--file=", "", f_arg[1]), winslash = "/", mustWork = FALSE)
    cand <- dirname(dirname(dirname(sp)))
    if (file.exists(file.path(cand, "data", "analysis", "qa2_records.csv"))) return(cand)
  }
  wd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (file.exists(file.path(wd, "data", "analysis", "qa2_records.csv"))) return(wd)
  stop("Cannot resolve workflow root.")
}

ROOT <- resolve_workflow_root()
OUT_PATH <- file.path(ROOT, "supplementary_publication", "scripts", "table_S4_bootstrap_ci_B2000.csv")

preds_all <- fread(file.path(ROOT, "data", "calibration", "final_model_transfer", "final_model_outer_predictions.csv")) %>%
  as_tibble() %>%
  filter(qa_rule == "qa2")

frozen_all <- fread(file.path(ROOT, "data", "calibration", "final_model_transfer", "final_model_metrics.csv")) %>%
  as_tibble()

method_cols <- c(
  "pred_raw_EVI50",
  "pred_global_offset",
  "pred_species_offset",
  "pred_nested_selected",
  "pred_final_fixed"
)
method_keys <- c(
  "RAW_EVI50",
  "GLOBAL_OFFSET",
  "SPECIES_OFFSET",
  "NESTED_SELECTED",
  "FINAL_FIXED"
)

calc_ccc <- function(ob, pr) {
  n <- length(ob)
  if (n < 2L) return(NA_real_)
  sxx <- sum((ob - mean(ob))^2)
  syy <- sum((pr - mean(pr))^2)
  sxy <- sum((ob - mean(ob)) * (pr - mean(pr)))
  if (sxx <= 0 || syy <= 0) return(NA_real_)
  denom <- sxx / (n - 1) + syy / (n - 1) + (mean(ob) - mean(pr))^2
  if (!is.finite(denom) || denom <= 0) return(NA_real_)
  2 * (sxy / (n - 1)) / denom
}

out_rows <- list()

for (phase_code in c("SOS", "EOS")) {
  preds <- preds_all %>% filter(phase == phase_code)
  frozen_metrics <- frozen_all %>% filter(phase == phase_code)
  stopifnot(nrow(preds) > 0, !anyDuplicated(preds[c("Site", "Year", "species")]))

  # Identical seed and B = 2,000 site-block bootstrap as common_main.R L138, 158-170
  boot_seed <- if (phase_code == "SOS") 20260819L else 20261819L
  B <- 2000L
  set.seed(boot_seed)

  sites <- sort(unique(preds$Site))
  n_sites <- length(sites)
  boot_rows <- vector("list", B)

  for (b in seq_len(B)) {
    samp <- tibble(Site = sample(sites, n_sites, replace = TRUE))
    sd_b <- inner_join(samp, preds, by = "Site", relationship = "many-to-many")
    ob <- sd_b$observed_PAR_DOY
    boot_rows[[b]] <- map2_dfr(method_cols, method_keys, function(col, mkey) {
      pr <- sd_b[[col]]
      tibble(
        method = mkey,
        RMSE = sqrt(mean((pr - ob)^2)),
        MAE  = mean(abs(pr - ob)),
        Bias = mean(pr - ob),
        R2   = cor(pr, ob)^2,
        CCC  = calc_ccc(ob, pr)
      )
    })
  }
  boot_all <- bind_rows(boot_rows)

  # Point estimates and frozen verification
  point_est <- map2_dfr(method_cols, method_keys, function(col, mkey) {
    pr <- preds[[col]]
    ob <- preds$observed_PAR_DOY
    rmse_v <- sqrt(mean((pr - ob)^2))
    mae_v  <- mean(abs(pr - ob))
    bias_v <- mean(pr - ob)
    r2_v   <- cor(pr, ob)^2
    ccc_v  <- calc_ccc(ob, pr)

    fm <- filter(frozen_metrics, method == mkey)
    stopifnot(
      nrow(fm) == 1L,
      abs(rmse_v - fm$RMSE) < 1e-8,
      abs(mae_v  - fm$MAE)  < 1e-8,
      abs(bias_v - fm$Bias) < 1e-8,
      abs(r2_v   - fm$R2)   < 1e-8,
      abs(ccc_v  - fm$CCC)  < 1e-8
    )
    tibble(
      phase = phase_code,
      method = mkey,
      N = length(ob),
      N_sites = n_sites,
      RMSE = rmse_v,
      MAE = mae_v,
      Bias = bias_v,
      R2 = r2_v,
      CCC = ccc_v,
      bootstrap_reps = B,
      bootstrap_seed = boot_seed
    )
  })

  ci_df <- boot_all %>%
    group_by(method) %>%
    summarise(
      RMSE_ci_low  = as.numeric(quantile(RMSE, 0.025, na.rm = TRUE)),
      RMSE_ci_high = as.numeric(quantile(RMSE, 0.975, na.rm = TRUE)),
      MAE_ci_low   = as.numeric(quantile(MAE,  0.025, na.rm = TRUE)),
      MAE_ci_high  = as.numeric(quantile(MAE,  0.975, na.rm = TRUE)),
      Bias_ci_low  = as.numeric(quantile(Bias, 0.025, na.rm = TRUE)),
      Bias_ci_high = as.numeric(quantile(Bias, 0.975, na.rm = TRUE)),
      R2_ci_low    = as.numeric(quantile(R2,   0.025, na.rm = TRUE)),
      R2_ci_high   = as.numeric(quantile(R2,   0.975, na.rm = TRUE)),
      CCC_ci_low   = as.numeric(quantile(CCC,  0.025, na.rm = TRUE)),
      CCC_ci_high  = as.numeric(quantile(CCC,  0.975, na.rm = TRUE)),
      .groups = "drop"
    )

  out_rows[[phase_code]] <- inner_join(point_est, ci_df, by = "method")
}

final_df <- bind_rows(out_rows)
fwrite(final_df, OUT_PATH)
message("Wrote ", OUT_PATH, " (", nrow(final_df), " rows).")
print(final_df %>% select(phase, method, N, N_sites, RMSE, RMSE_ci_low, RMSE_ci_high, bootstrap_seed))
