# ==============================================================================
# EXTERNAL OFFSET BENCHMARK ON INDEPENDENT CHMI DATA
# ==============================================================================
# Production analysis script.
#
# Purpose:
#   Quantify how much of the HLS -> PAR translation can be explained by:
#     1) raw HLS EVI50,
#     2) a training-derived global offset,
#     3) a training-derived species-specific offset,
#     4) the final PAR-informed LMM (M1 SOS / M6 EOS),
#   with Copernicus HR-VPP retained as a contextual reference.
#
# Inputs:
#   Frozen calibration and validation outputs produced by the master pipeline.
#
# Outputs:
#   final_manuscript_stuff/data/validation/derived/offset_benchmark/
#     training_offsets.csv
#     validation_records_with_offsets.csv
#     phenophase_alignment_records_with_offsets.csv
#     primary_metrics.csv
#     primary_pairwise.csv
#     species_metrics.csv
#     phenophase_alignment_metrics.csv
#     anomaly_metrics.csv
#
# Inference:
#   2,000-replicate site-block bootstrap.
#
# Notes:
#   - Primary external HLS rule: QA >= 1.
#   - Primary scalar ground references: PL50 (SOS), OL50 midpoint (EOS).
#   - HR-VPP is contextual only; product definitions/QC differ.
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
VAL_ALIGN    <- file.path(BASE_DIR, "data", "validation", "phenophase_alignment_records.csv")

OUT_DIR <- file.path(BASE_DIR, "data", "validation", "derived", "offset_benchmark")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

BOOTSTRAP_REPS <- 2000L
BOOTSTRAP_SEED <- 20260821L
VALID_YEARS <- 2017:2025

METHOD_COLS <- c(
  "HLS_Baseline",
  "HLS_Global_Offset",
  "HLS_Species_Offset",
  "HLS_Recalibrated",
  "VPP"
)

METHOD_LABELS <- c(
  "Raw HLS EVI50",
  "Global offset",
  "Species-specific offset",
  "PAR-informed LMM",
  "Copernicus HR-VPP"
)

HLS_METHOD_COLS <- METHOD_COLS[1:4]
HLS_METHOD_LABELS <- METHOD_LABELS[1:4]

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
  r <- if (n >= 2L && sd(pred) > 0 && sd(obs) > 0) cor(pred, obs) else NA_real_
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
    r = r,
    CCC = ccc,
    NSE = nse
  )
}

fast_site_bootstrap_all <- function(df, obs_col, pred_cols, method_labels,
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

    boot_r <- rep(NA_real_, B)
    boot_r[valid] <- SXY[valid] / sqrt(SXX[valid] * SYY[valid])
    boot_r2 <- boot_r^2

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
      r = boot_r,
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

print_header("1. TRAINING-DERIVED OFFSETS")

for (f in c(CALIB_EVI, CALIB_PAR, DENDRO_FILE, VAL_DETAILED, VAL_ALIGN)) {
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

offset_table <- tribble(
  ~Phase, ~Species, ~Offset_days, ~N_calibration, ~N_sites,
  "SOS", "All",   global_offset_sos, nrow(sos_train), n_distinct(sos_train$Site),
  "SOS", "Beech", sp_offset_sos["BE"], nrow(filter(sos_train, Species == "BE")), n_distinct(filter(sos_train, Species == "BE")$Site),
  "SOS", "Oak",   sp_offset_sos["OK"], nrow(filter(sos_train, Species == "OK")), n_distinct(filter(sos_train, Species == "OK")$Site),
  "EOS", "All",   global_offset_eos, nrow(eos_train), n_distinct(eos_train$Site),
  "EOS", "Beech", sp_offset_eos["BE"], nrow(filter(eos_train, Species == "BE")), n_distinct(filter(eos_train, Species == "BE")$Site),
  "EOS", "Oak",   sp_offset_eos["OK"], nrow(filter(eos_train, Species == "OK")), n_distinct(filter(eos_train, Species == "OK")$Site)
)

print(offset_table)
write_csv_fast(offset_table, "training_offsets.csv")

# ==============================================================================
# 4. AUGMENT VALIDATION RECORDS WITH OFFSET PREDICTIONS
# ==============================================================================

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
    Species_Name = case_when(
      species_code == "BE" ~ "Beech",
      species_code == "OK" ~ "Oak",
      TRUE ~ as.character(Species)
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
  filter(Year %in% VALID_YEARS)

write_csv_fast(val, "validation_records_with_offsets.csv")

# ==============================================================================
# 5. PRIMARY BENCHMARK (HLS: 2017-2025 COMMON SAMPLE; HR-VPP: 2017-2024)
# ==============================================================================

print_header("2. PRIMARY BENCHMARK (HLS 2017-2025 COMMON; HR-VPP 2017-2024 CONTEXTUAL)")

run_primary_phase <- function(phase_name, target_label, seed) {
  # 1. HLS-based methods: full 2017-2025 available common sample
  d_hls <- val %>%
    filter(
      Phase == phase_name,
      HLS_QA >= 1,
      is.finite(DOY_valid),
      is.finite(HLS_Baseline),
      is.finite(HLS_Recalibrated)
    )

  res_hls <- fast_site_bootstrap_all(
    d_hls, "DOY_valid", HLS_METHOD_COLS, HLS_METHOD_LABELS,
    B = BOOTSTRAP_REPS, seed = seed
  )

  metrics_hls <- res_hls$ci %>%
    mutate(
      Phase = phase_name,
      Target = target_label,
      Sample = "Common sample: 2017-2025",
      .before = 1
    )

  pairwise_hls <- bind_rows(
    res_hls$calc_diff("Raw HLS EVI50", "Global offset"),
    res_hls$calc_diff("Global offset", "Species-specific offset"),
    res_hls$calc_diff("Global offset", "PAR-informed LMM"),
    res_hls$calc_diff("Species-specific offset", "PAR-informed LMM"),
    res_hls$calc_diff("Raw HLS EVI50", "PAR-informed LMM")
  ) %>%
    mutate(
      Phase = phase_name,
      Target = target_label,
      Sample = "Common sample: 2017-2025",
      .before = 1
    )

  # 2. Copernicus HR-VPP: contextual comparator across available 2017-2024 period
  d_vpp <- val %>%
    filter(
      Phase == phase_name,
      is.finite(DOY_valid),
      is.finite(VPP)
    )

  res_vpp <- fast_site_bootstrap_all(
    d_vpp, "DOY_valid", "VPP", "Copernicus HR-VPP",
    B = BOOTSTRAP_REPS, seed = seed + 100L
  )

  metrics_vpp <- res_vpp$ci %>%
    mutate(
      Phase = phase_name,
      Target = target_label,
      Sample = "Contextual comparator: 2017-2024",
      .before = 1
    )

  metrics <- bind_rows(metrics_hls, metrics_vpp)
  pairwise <- pairwise_hls

  cat(sprintf("%s (%s): HLS N = %d (sites = %d), HR-VPP N = %d (sites = %d)\n",
              phase_name, target_label, nrow(res_hls$data), n_distinct(res_hls$data$Site),
              nrow(res_vpp$data), n_distinct(res_vpp$data$Site)))
  print(metrics %>% select(Phase, Method, Sample, N, N_sites, RMSE, MAE, Bias, R2, CCC, NSE))

  list(metrics = metrics, pairwise = pairwise)
}

sos_primary <- run_primary_phase("SOS", "PL50", BOOTSTRAP_SEED + 500L)
eos_primary <- run_primary_phase("EOS", "OL50_midpoint", BOOTSTRAP_SEED)

primary_metrics <- bind_rows(sos_primary$metrics, eos_primary$metrics)
primary_pairwise <- bind_rows(sos_primary$pairwise, eos_primary$pairwise)

write_csv_fast(primary_metrics, "primary_metrics.csv")
write_csv_fast(primary_pairwise, "primary_pairwise.csv")

# ==============================================================================
# 6. SPECIES-STRATIFIED PRIMARY METRICS
# ==============================================================================

print_header("3. SPECIES-STRATIFIED PRIMARY METRICS")

species_metrics <- map_dfr(c("SOS", "EOS"), function(phase_name) {
  target <- if_else(phase_name == "SOS", "PL50", "OL50_midpoint")

  map_dfr(c("Beech", "Oak"), function(sp) {
    d <- val %>%
      filter(
        Phase == phase_name,
        HLS_QA >= 1,
        Species_Name == sp,
        is.finite(DOY_valid),
        is.finite(HLS_Baseline)
      )

    map2_dfr(HLS_METHOD_COLS, HLS_METHOD_LABELS, function(col, label) {
      metric_values(d[[col]], d$DOY_valid) %>%
        mutate(
          Phase = phase_name,
          Target = target,
          Species = sp,
          Method = label,
          N_sites = n_distinct(d$Site[is.finite(d[[col]]) & is.finite(d$DOY_valid)]),
          .before = 1
        )
    })
  })
})

print(species_metrics %>% select(Phase, Species, Method, N, N_sites, RMSE, MAE, Bias, R2, CCC))
write_csv_fast(species_metrics, "species_metrics.csv")

# ==============================================================================
# 7. PHENOPHASE ALIGNMENT ACROSS THE SEASONAL TRAJECTORY
# ==============================================================================

print_header("4. PHENOPHASE ALIGNMENT")

align <- as_tibble(fread(VAL_ALIGN))
if ("Název" %in% names(align) && !"Site" %in% names(align)) align <- rename(align, Site = Název)
if ("year" %in% names(align) && !"Year" %in% names(align)) align <- rename(align, Year = year)

align <- align %>%
  mutate(
    Site = as.character(Site),
    Year = as.integer(Year),
    DOY_ground = na_if(as.numeric(DOY_ground), 444),
    species_code = case_when(
      Species_CZ == "buk" ~ "BE",
      Species_CZ == "dub" ~ "OK",
      Species_CZ %in% c("BE", "OK") ~ Species_CZ,
      TRUE ~ NA_character_
    ),
    HLS_Global_Offset = case_when(
      Satellite_phase == "SOS" ~ HLS_Baseline + global_offset_sos,
      Satellite_phase == "EOS" ~ HLS_Baseline + global_offset_eos,
      TRUE ~ NA_real_
    ),
    HLS_Species_Offset = case_when(
      Satellite_phase == "SOS" & species_code == "BE" ~ HLS_Baseline + sp_offset_sos["BE"],
      Satellite_phase == "SOS" & species_code == "OK" ~ HLS_Baseline + sp_offset_sos["OK"],
      Satellite_phase == "EOS" & species_code == "BE" ~ HLS_Baseline + sp_offset_eos["BE"],
      Satellite_phase == "EOS" & species_code == "OK" ~ HLS_Baseline + sp_offset_eos["OK"],
      TRUE ~ NA_real_
    )
  ) %>%
  filter(HLS_QA_rule == "Primary QA>=1", Year %in% VALID_YEARS)

write_csv_fast(align, "phenophase_alignment_records_with_offsets.csv")

phase_order <- list(
  SOS = c("RA", "PL10", "PL50", "PL100", "LX"),
  EOS = c("ZL10", "ZL100", "OL10", "OL50_midpoint", "OL100")
)

phenophase_alignment_metrics <- map_dfr(names(phase_order), function(sat_phase) {
  map_dfr(phase_order[[sat_phase]], function(ground_phase) {
    d <- align %>%
      filter(
        Satellite_phase == sat_phase,
        Ground_phase == ground_phase,
        is.finite(DOY_ground)
      )

    map2_dfr(METHOD_COLS, METHOD_LABELS, function(col, label) {
      metric_values(d[[col]], d$DOY_ground) %>%
        mutate(
          Satellite_phase = sat_phase,
          Ground_phase = ground_phase,
          Ground_mean_DOY = mean(d$DOY_ground, na.rm = TRUE),
          Method = label,
          N_sites = n_distinct(d$Site[is.finite(d[[col]]) & is.finite(d$DOY_ground)]),
          .before = 1
        )
    })
  })
})

print(phenophase_alignment_metrics %>% select(Satellite_phase, Ground_phase, Method, N, RMSE, MAE, Bias, R2, CCC))
write_csv_fast(phenophase_alignment_metrics, "phenophase_alignment_metrics.csv")

# ==============================================================================
# 8. WITHIN-SITE x SPECIES INTERANNUAL ANOMALIES
# ==============================================================================

print_header("5. WITHIN-SITE INTERANNUAL ANOMALIES")

eval_anomalies <- function(phase_name) {
  records <- val %>%
    filter(
      Phase == phase_name,
      HLS_QA >= 1,
      is.finite(DOY_valid),
      is.finite(HLS_Baseline)
    ) %>%
    mutate(phenology_unit = paste(Site, Species_Name, sep = "__"))

  groups <- c("All species", "Beech", "Oak")

  map_dfr(groups, function(group_name) {
    d0 <- if (group_name == "All species") records else filter(records, Species_Name == group_name)

    map2_dfr(METHOD_COLS, METHOD_LABELS, function(col, label) {
      d <- d0 %>%
        filter(is.finite(.data[[col]])) %>%
        group_by(phenology_unit) %>%
        filter(n() >= 2L) %>%
        mutate(
          obs_anom = DOY_valid - mean(DOY_valid),
          pred_anom = .data[[col]] - mean(.data[[col]])
        ) %>%
        ungroup()

      ok <- is.finite(d$obs_anom) & is.finite(d$pred_anom)
      obs <- d$obs_anom[ok]
      pred <- d$pred_anom[ok]
      n <- length(obs)

      r <- if (n >= 2L && sd(obs) > 0 && sd(pred) > 0) cor(obs, pred) else NA_real_
      slope <- if (n >= 2L && sum(obs^2) > 0) sum(obs * pred) / sum(obs^2) else NA_real_

      tibble(
        Phase = phase_name,
        Group = group_name,
        Method = label,
        N = n,
        N_units = n_distinct(d$phenology_unit),
        r = r,
        R2 = if (is.finite(r)) r^2 else NA_real_,
        RMSE = if (n) sqrt(mean((pred - obs)^2)) else NA_real_,
        MAE = if (n) mean(abs(pred - obs)) else NA_real_,
        Slope = slope
      )
    })
  })
}

anomaly_metrics <- bind_rows(eval_anomalies("SOS"), eval_anomalies("EOS"))
print(anomaly_metrics)
write_csv_fast(anomaly_metrics, "anomaly_metrics.csv")

# ==============================================================================
# 9. DYNAMIC SUMMARY
# ==============================================================================

print_header("6. COMPACT SUMMARY")

eos_m <- eos_primary$metrics
eos_p <- eos_primary$pairwise

raw <- eos_m %>% filter(Method == "Raw HLS EVI50")
glob <- eos_m %>% filter(Method == "Global offset")
m6 <- eos_m %>% filter(Method == "PAR-informed LMM")
glob_to_m6 <- eos_p %>% filter(Comparison == "Global offset -> PAR-informed LMM")

cat(sprintf("EOS strict common sample: N = %d, sites = %d\n", raw$N, raw$N_sites))
cat(sprintf("Raw RMSE %.2f d -> global offset %.2f d -> PAR-informed LMM %.2f d\n",
            raw$RMSE, glob$RMSE, m6$RMSE))
cat(sprintf("Global -> LMM RMSE gain: %.2f d [%.2f, %.2f]\n",
            glob_to_m6$d_RMSE, glob_to_m6$d_RMSE_low, glob_to_m6$d_RMSE_high))
cat(sprintf("Training-derived EOS global offset: %+.2f d\n", global_offset_eos))
cat("\nOutput directory:\n", OUT_DIR, "\n", sep = "")
cat("Analysis completed successfully.\n")

# ==============================================================================
# END
# ==============================================================================
