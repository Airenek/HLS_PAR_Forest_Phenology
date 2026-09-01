# ==============================================================================
# TEMPORAL TRANSFER TEST ON INDEPENDENT CHMI DATA
# ==============================================================================
# Production analysis script.
#
# Purpose:
#   Test whether the 2023-2025 calibration-derived HLS -> PAR translation also
#   improves ecological alignment in independent ground observations from years
#   that PRECEDE the PAR calibration period.
#
# Periods:
#   - 2017-2022: pre-calibration external period
#   - 2023-2024: calibration-overlap external period
#
# Methods:
#   Raw HLS EVI50, global offset, species-specific offset, PAR-informed LMM.
#
# Ground references:
#   SOS = observed PL50
#   EOS = OL50 temporal midpoint
#
# Outputs:
#   final_manuscript_stuff/data/validation/derived/temporal_transfer/
#     temporal_transfer_records.csv
#     period_metrics.csv
#     period_pairwise.csv
#     yearly_metrics.csv
#
# Inference:
#   2,000-replicate site-block bootstrap for period-level analyses.
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(DescTools)
  library(hydroGOF)
})

options(width = 135, warn = 1, scipen = 999)

# ==============================================================================
# 1. PATHS AND CONSTANTS
# ==============================================================================

get_repo_root <- function() {
  if (dir.exists("scripts")) return(getwd())
  if (dir.exists("../scripts")) return(normalizePath(".."))
  if (dir.exists("../../scripts")) return(normalizePath("../.."))
  return(getwd())
}
BASE_DIR <- get_repo_root()

CALIB_EVI    <- file.path(BASE_DIR, "data", "EVI", "calibration", "EVI_final.csv")
CALIB_PAR    <- file.path(BASE_DIR, "data", "PAR", "calibration", "PAR_final.csv")
DENDRO_FILE  <- file.path(BASE_DIR, "data", "raw_inputs", "DendroNetwork_plot_list.csv")
VAL_DETAILED <- file.path(BASE_DIR, "data", "validation", "detailed_validation_records.csv")

OUT_DIR <- file.path(BASE_DIR, "data", "validation", "derived", "temporal_transfer")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

BOOTSTRAP_REPS <- 2000L
BOOTSTRAP_SEED <- 20260821L

PRE_YEARS <- 2017:2022
OVERLAP_YEARS <- 2023:2025
ALL_YEARS <- 2017:2025

PRED_COLS <- c(
  "HLS_Baseline",
  "HLS_Global_Offset",
  "HLS_Species_Offset",
  "HLS_Recalibrated"
)

METHOD_LABELS <- c(
  "Raw HLS EVI50",
  "Global offset",
  "Species-specific offset",
  "PAR-informed LMM"
)

# ==============================================================================
# 2. HELPERS
# ==============================================================================

print_header <- function(title) {
  cat("\n", paste(rep("=", 105), collapse = ""), "\n", sep = "")
  cat("  ", title, "\n", sep = "")
  cat(paste(rep("=", 105), collapse = ""), "\n\n", sep = "")
}

metric_values <- function(pred, obs) {
  ok <- is.finite(pred) & is.finite(obs)
  pred <- pred[ok]
  obs <- obs[ok]
  n <- length(obs)

  r2 <- if (n >= 2L && sd(pred) > 0 && sd(obs) > 0) cor(pred, obs)^2 else NA_real_
  ccc <- if (n >= 2L && sd(pred) > 0 && sd(obs) > 0) {
    tryCatch(as.numeric(DescTools::CCC(pred, obs)$rho.c$est), error = function(e) NA_real_)
  } else NA_real_
  nse <- if (n >= 2L && sum((obs - mean(obs))^2) > 0) {
    tryCatch(as.numeric(hydroGOF::NSE(sim = pred, obs = obs)), error = function(e) NA_real_)
  } else NA_real_

  tibble(
    N = n,
    RMSE = if (n) sqrt(mean((pred - obs)^2)) else NA_real_,
    MAE = if (n) mean(abs(pred - obs)) else NA_real_,
    Bias = if (n) mean(pred - obs) else NA_real_,
    R2 = r2,
    CCC = ccc,
    NSE = nse
  )
}

fast_site_bootstrap <- function(df, obs_col, pred_cols, method_labels,
                                B = BOOTSTRAP_REPS, seed = BOOTSTRAP_SEED) {

  needed <- c("Site", obs_col, pred_cols)
  x <- df[complete.cases(df[, needed]), , drop = FALSE]

  sites <- sort(unique(as.character(x$Site)))
  n_sites <- length(sites)
  if (n_sites < 2L) stop("Bootstrap requires at least two sites.")

  site_id <- match(as.character(x$Site), sites)
  set.seed(seed)
  counts <- rmultinom(B, size = n_sites, prob = rep(1 / n_sites, n_sites))

  aggregate_site <- function(v) drop(rowsum(v, site_id, reorder = TRUE))
  total_boot <- function(v) drop(crossprod(v, counts))

  obs <- x[[obs_col]]
  n_s <- tabulate(site_id, nbins = n_sites)
  N <- total_boot(n_s)
  SO <- total_boot(aggregate_site(obs))
  SOO <- total_boot(aggregate_site(obs^2))

  boot_metrics <- list()

  for (j in seq_along(pred_cols)) {
    pred <- x[[pred_cols[j]]]
    err <- pred - obs

    SP <- total_boot(aggregate_site(pred))
    SPP <- total_boot(aggregate_site(pred^2))
    SOP <- total_boot(aggregate_site(obs * pred))
    SSE <- total_boot(aggregate_site(err^2))
    SAE <- total_boot(aggregate_site(abs(err)))
    SE <- total_boot(aggregate_site(err))

    SXX <- pmax(SOO - SO^2 / N, 0)
    SYY <- pmax(SPP - SP^2 / N, 0)
    SXY <- SOP - SO * SP / N
    valid <- N > 1 & SXX > 0 & SYY > 0

    boot_r2 <- rep(NA_real_, B)
    boot_r2[valid] <- (SXY[valid] / sqrt(SXX[valid] * SYY[valid]))^2

    denom_ccc <- SXX + SYY + N * (SP / N - SO / N)^2
    boot_ccc <- rep(NA_real_, B)
    ok_ccc <- valid & denom_ccc > 0
    boot_ccc[ok_ccc] <- 2 * SXY[ok_ccc] / denom_ccc[ok_ccc]

    boot_nse <- rep(NA_real_, B)
    boot_nse[valid] <- 1 - SSE[valid] / SXX[valid]

    boot_metrics[[method_labels[j]]] <- list(
      RMSE = sqrt(SSE / N),
      MAE = SAE / N,
      Bias = SE / N,
      R2 = boot_r2,
      CCC = boot_ccc,
      NSE = boot_nse
    )
  }

  point <- map2_dfr(pred_cols, method_labels, function(col, label) {
    metric_values(x[[col]], x[[obs_col]]) %>%
      mutate(Method = label, N_sites = n_sites, .before = 1)
  })

  ci <- map_dfr(method_labels, function(label) {
    p <- point %>% filter(Method == label)
    b <- boot_metrics[[label]]

    tibble(
      Method = label,
      N = nrow(x),
      N_sites = n_sites,
      RMSE = p$RMSE,
      RMSE_low = quantile(b$RMSE, 0.025, na.rm = TRUE),
      RMSE_high = quantile(b$RMSE, 0.975, na.rm = TRUE),
      MAE = p$MAE,
      MAE_low = quantile(b$MAE, 0.025, na.rm = TRUE),
      MAE_high = quantile(b$MAE, 0.975, na.rm = TRUE),
      Bias = p$Bias,
      Bias_low = quantile(b$Bias, 0.025, na.rm = TRUE),
      Bias_high = quantile(b$Bias, 0.975, na.rm = TRUE),
      R2 = p$R2,
      R2_low = quantile(b$R2, 0.025, na.rm = TRUE),
      R2_high = quantile(b$R2, 0.975, na.rm = TRUE),
      CCC = p$CCC,
      CCC_low = quantile(b$CCC, 0.025, na.rm = TRUE),
      CCC_high = quantile(b$CCC, 0.975, na.rm = TRUE),
      NSE = p$NSE,
      NSE_low = quantile(b$NSE, 0.025, na.rm = TRUE),
      NSE_high = quantile(b$NSE, 0.975, na.rm = TRUE)
    )
  })

  calc_diff <- function(from_method, to_method) {
    b_from <- boot_metrics[[from_method]]
    b_to <- boot_metrics[[to_method]]
    p_from <- point %>% filter(Method == from_method)
    p_to <- point %>% filter(Method == to_method)

    d_rmse <- b_from$RMSE - b_to$RMSE
    d_mae <- b_from$MAE - b_to$MAE
    d_absbias <- abs(b_from$Bias) - abs(b_to$Bias)
    d_r2 <- b_to$R2 - b_from$R2
    d_ccc <- b_to$CCC - b_from$CCC

    tibble(
      Comparison = paste0(from_method, " -> ", to_method),
      d_RMSE = p_from$RMSE - p_to$RMSE,
      d_RMSE_low = quantile(d_rmse, 0.025, na.rm = TRUE),
      d_RMSE_high = quantile(d_rmse, 0.975, na.rm = TRUE),
      d_MAE = p_from$MAE - p_to$MAE,
      d_MAE_low = quantile(d_mae, 0.025, na.rm = TRUE),
      d_MAE_high = quantile(d_mae, 0.975, na.rm = TRUE),
      d_absBias = abs(p_from$Bias) - abs(p_to$Bias),
      d_absBias_low = quantile(d_absbias, 0.025, na.rm = TRUE),
      d_absBias_high = quantile(d_absbias, 0.975, na.rm = TRUE),
      d_R2 = p_to$R2 - p_from$R2,
      d_R2_low = quantile(d_r2, 0.025, na.rm = TRUE),
      d_R2_high = quantile(d_r2, 0.975, na.rm = TRUE),
      d_CCC = p_to$CCC - p_from$CCC,
      d_CCC_low = quantile(d_ccc, 0.025, na.rm = TRUE),
      d_CCC_high = quantile(d_ccc, 0.975, na.rm = TRUE)
    )
  }

  list(data = x, point = point, ci = ci, calc_diff = calc_diff)
}

write_csv_fast <- function(x, filename) {
  fwrite(as.data.table(x), file.path(OUT_DIR, filename))
}

# ==============================================================================
# 3. LOAD FROZEN INPUTS AND DERIVE OFFSETS
# ==============================================================================

print_header("1. PREPARE TEMPORAL-TRANSFER INPUTS")

for (f in c(CALIB_EVI, CALIB_PAR, DENDRO_FILE, VAL_DETAILED)) {
  if (!file.exists(f)) stop("Required file not found: ", f)
}

evi_df <- as_tibble(fread(CALIB_EVI)) %>% mutate(Site = as.character(Site))
par_df <- as_tibble(fread(CALIB_PAR)) %>% mutate(Site = as.character(Site))
dendro <- as_tibble(fread(DENDRO_FILE)) %>%
  select(Site = plot_ID, elevation = altitude) %>%
  distinct() %>%
  mutate(Site = as.character(Site))

train <- evi_df %>%
  inner_join(par_df, by = c("Site", "Year"), relationship = "many-to-one") %>%
  inner_join(dendro, by = "Site") %>%
  filter(Species %in% c("BE", "OK"))

sos_train <- train %>% filter(SOS_base_QA == 2, SOS_QA == 2)
eos_train <- train %>% filter(EOS_base_QA == 2, EOS_QA == 2)

global_offset_sos <- mean(sos_train$PAR_SOS - sos_train$EVI_SOS_base)
global_offset_eos <- mean(eos_train$PAR_EOS - eos_train$EVI_EOS_base)

sp_offset_sos <- sos_train %>%
  group_by(Species) %>%
  summarise(offset = mean(PAR_SOS - EVI_SOS_base), .groups = "drop") %>%
  deframe()

sp_offset_eos <- eos_train %>%
  group_by(Species) %>%
  summarise(offset = mean(PAR_EOS - EVI_EOS_base), .groups = "drop") %>%
  deframe()

val <- as_tibble(fread(VAL_DETAILED))
if ("year" %in% names(val) && !"Year" %in% names(val)) val <- rename(val, Year = year)

val <- val %>%
  mutate(
    Site = as.character(Site),
    Year = as.integer(Year),
    species_code = case_when(
      Species == "buk" ~ "BE",
      Species == "dub" ~ "OK",
      Species %in% c("BE", "OK") ~ Species,
      TRUE ~ NA_character_
    ),
    Period = case_when(
      Year %in% PRE_YEARS ~ "2017-2022 pre-calibration",
      Year %in% OVERLAP_YEARS ~ "2023-2025 calibration-overlap",
      TRUE ~ NA_character_
    ),
    HLS_Global_Offset = case_when(
      Phase == "SOS" ~ HLS_Baseline + global_offset_sos,
      Phase == "EOS" ~ HLS_Baseline + global_offset_eos,
      TRUE ~ NA_real_
    ),
    HLS_Species_Offset = case_when(
      Phase == "SOS" & species_code == "BE" ~ HLS_Baseline + sp_offset_sos["BE"],
      Phase == "SOS" & species_code == "OK" ~ HLS_Baseline + sp_offset_sos["OK"],
      Phase == "EOS" & species_code == "BE" ~ HLS_Baseline + sp_offset_eos["BE"],
      Phase == "EOS" & species_code == "OK" ~ HLS_Baseline + sp_offset_eos["OK"],
      TRUE ~ NA_real_
    )
  ) %>%
  filter(Year %in% ALL_YEARS)

write_csv_fast(val, "temporal_transfer_records.csv")

cat(sprintf("Offsets: SOS global %+.2f d | EOS global %+.2f d\n", global_offset_sos, global_offset_eos))

# ==============================================================================
# 4. PERIOD-LEVEL BOOTSTRAP ANALYSES
# ==============================================================================

print_header("2. PERIOD-LEVEL TEMPORAL TRANSFER")

run_period <- function(phase_name, years, period_label, seed) {
  d <- val %>%
    filter(
      Phase == phase_name,
      HLS_QA >= 1,
      Year %in% years,
      is.finite(DOY_valid)
    )

  res <- fast_site_bootstrap(
    d, "DOY_valid", PRED_COLS, METHOD_LABELS,
    B = BOOTSTRAP_REPS, seed = seed
  )

  target <- if_else(phase_name == "SOS", "PL50", "OL50_midpoint")

  metrics <- res$ci %>%
    mutate(
      Phase = phase_name,
      Target = target,
      Period = period_label,
      Years = paste(range(years), collapse = "-"),
      .before = 1
    )

  pairwise <- bind_rows(
    res$calc_diff("Raw HLS EVI50", "Global offset"),
    res$calc_diff("Global offset", "Species-specific offset"),
    res$calc_diff("Global offset", "PAR-informed LMM"),
    res$calc_diff("Species-specific offset", "PAR-informed LMM"),
    res$calc_diff("Raw HLS EVI50", "PAR-informed LMM")
  ) %>%
    mutate(
      Phase = phase_name,
      Target = target,
      Period = period_label,
      Years = paste(range(years), collapse = "-"),
      .before = 1
    )

  cat(sprintf("%s | %s | N=%d | sites=%d\n",
              phase_name, period_label, nrow(res$data), n_distinct(res$data$Site)))
  print(metrics %>% select(Phase, Period, Method, N, N_sites, RMSE, MAE, Bias, R2, CCC))

  list(metrics = metrics, pairwise = pairwise, res = res)
}

eos_pre <- run_period("EOS", PRE_YEARS, "Pre-calibration external", BOOTSTRAP_SEED)
eos_overlap <- run_period("EOS", OVERLAP_YEARS, "Calibration-overlap external", BOOTSTRAP_SEED + 100L)
sos_pre <- run_period("SOS", PRE_YEARS, "Pre-calibration external", BOOTSTRAP_SEED + 200L)
sos_overlap <- run_period("SOS", OVERLAP_YEARS, "Calibration-overlap external", BOOTSTRAP_SEED + 300L)

period_metrics <- bind_rows(
  eos_pre$metrics, eos_overlap$metrics,
  sos_pre$metrics, sos_overlap$metrics
)

period_pairwise <- bind_rows(
  eos_pre$pairwise, eos_overlap$pairwise,
  sos_pre$pairwise, sos_overlap$pairwise
)

write_csv_fast(period_metrics, "period_metrics.csv")
write_csv_fast(period_pairwise, "period_pairwise.csv")

# ==============================================================================
# 5. DESCRIPTIVE YEAR-BY-YEAR CHECK
# ==============================================================================

print_header("3. YEAR-BY-YEAR DESCRIPTIVE CHECK")

yearly_metrics <- map_dfr(c("SOS", "EOS"), function(phase_name) {
  map_dfr(ALL_YEARS, function(y) {
    d <- val %>%
      filter(
        Phase == phase_name,
        HLS_QA >= 1,
        Year == y,
        is.finite(DOY_valid),
        is.finite(HLS_Baseline),
        is.finite(HLS_Global_Offset),
        is.finite(HLS_Species_Offset),
        is.finite(HLS_Recalibrated)
      )

    if (!nrow(d)) return(tibble())

    map2_dfr(PRED_COLS, METHOD_LABELS, function(col, label) {
      metric_values(d[[col]], d$DOY_valid) %>%
        mutate(
          Phase = phase_name,
          Target = if_else(phase_name == "SOS", "PL50", "OL50_midpoint"),
          Year = y,
          Period = if_else(y <= 2022, "Pre-calibration", "Calibration-overlap"),
          Method = label,
          N_sites = n_distinct(d$Site),
          .before = 1
        )
    })
  })
})

write_csv_fast(yearly_metrics, "yearly_metrics.csv")

print(
  yearly_metrics %>%
    select(Phase, Year, Period, Method, N, N_sites, RMSE, Bias) %>%
    arrange(Phase, Year, Method)
)

# ==============================================================================
# 6. COMPACT SUMMARY
# ==============================================================================

print_header("4. COMPACT TEMPORAL-TRANSFER SUMMARY")

summarise_increment <- function(bundle, label) {
  g <- bundle$metrics %>% filter(Method == "Global offset")
  l <- bundle$metrics %>% filter(Method == "PAR-informed LMM")
  d <- bundle$pairwise %>% filter(Comparison == "Global offset -> PAR-informed LMM")

  cat(sprintf("%s\n", label))
  cat(sprintf("  Global offset RMSE %.2f d, bias %+.2f d\n", g$RMSE, g$Bias))
  cat(sprintf("  PAR-informed RMSE %.2f d, bias %+.2f d\n", l$RMSE, l$Bias))
  cat(sprintf("  Global -> LMM RMSE gain %.2f d [%.2f, %.2f]\n\n",
              d$d_RMSE, d$d_RMSE_low, d$d_RMSE_high))
}

summarise_increment(eos_pre, "EOS 2017-2022")
summarise_increment(eos_overlap, "EOS 2023-2025")
summarise_increment(sos_pre, "SOS 2017-2022")
summarise_increment(sos_overlap, "SOS 2023-2025")

cat("Output directory:\n", OUT_DIR, "\n", sep = "")
cat("Analysis completed successfully.\n")

# ==============================================================================
# END
# ==============================================================================
