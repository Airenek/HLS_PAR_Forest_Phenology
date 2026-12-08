# ==============================================================================
# Step 1: Audit Existing Extraction, Extract V0-V5 Amplitude Reference Variants,
#         Recalculate Phenodate-Specific QA, and Verify Exact Equivalences
#
# Output root (isolated from frozen primary workflow):
#   publication_workflow/diagnostics/evi_amplitude_reference_assessment/
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(lubridate)
})

resolve_assessment_dirs <- function() {
  wd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  cand_wd <- file.path(wd, "diagnostics", "evi_amplitude_reference_assessment")
  if (file.exists(file.path(wd, "data", "analysis", "qa2_records.csv"))) return(list(wf_root = wd, assess_dir = cand_wd))
  f_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f_arg) > 0) {
    sp <- normalizePath(sub("^--file=", "", f_arg[1]), winslash = "/", mustWork = FALSE)
    assess_dir <- dirname(dirname(sp))
    wf_root <- dirname(dirname(assess_dir))
    if (file.exists(file.path(wf_root, "data", "analysis", "qa2_records.csv"))) {
      return(list(wf_root = wf_root, assess_dir = assess_dir))
    }
  }
  wd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  cand <- file.path(wd, "diagnostics", "evi_amplitude_reference_assessment")
  if (file.exists(file.path(wd, "data", "analysis", "qa2_records.csv"))) {
    return(list(wf_root = wd, assess_dir = cand))
  }
  stop("Cannot resolve workflow root.")
}

DIRS <- resolve_assessment_dirs()
WF_ROOT <- DIRS$wf_root
ASSESS_DIR <- DIRS$assess_dir
DATA_OUT <- file.path(ASSESS_DIR, "data")
TAB_OUT  <- file.path(ASSESS_DIR, "tables")
FIG_OUT  <- file.path(ASSESS_DIR, "figures")
dir.create(DATA_OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_OUT, recursive = TRUE, showWarnings = FALSE)

# Exact frozen EVI extraction & QA constants (00_config.R)
SPRING_MIN_DOY         <- 60
SPRING_MAX_DOY         <- 180
AUTUMN_MIN_DOY         <- 230
AUTUMN_MAX_DOY         <- 330
MIN_SEASONAL_AMPLITUDE <- 0.10
QA_RMSE_QA1            <- 0.08
QA_RMSE_QA0            <- 0.12
RMSE_WINDOW_DAYS       <- 45
POINT_QA_WINDOW_DAYS   <- 25

# Helper: exact directional first crossing from 03_fit_whittaker_phenology.R
get_crossing <- function(smooth_data, min_doy, max_doy, thresh, type) {
  if (!is.finite(thresh) || nrow(smooth_data) < 2L) return(NA_real_)
  cross_df <- smooth_data %>%
    filter(between(DOY_cont, min_doy, max_doy)) %>%
    mutate(prev_fitted = lag(fitted), prev_DOY = lag(DOY_cont)) %>%
    filter(!is.na(prev_fitted))
  if (type == "sos") {
    cross_df <- cross_df %>% filter(prev_fitted < thresh, fitted >= thresh)
  } else {
    cross_df <- cross_df %>% filter(prev_fitted > thresh, fitted <= thresh)
  }
  if (nrow(cross_df) == 0L) return(NA_real_)
  row <- cross_df[1, ]
  denom <- row$fitted - row$prev_fitted
  if (!is.finite(denom) || denom == 0) return(row$DOY_cont)
  row$prev_DOY + (thresh - row$prev_fitted) / denom * (row$DOY_cont - row$prev_DOY)
}

# Helper: exact phenodate-specific EVI QA from 04_generate_evi_qa.R
calc_evi_qa <- function(doy_val, df_obs_fit) {
  if (!is.finite(doy_val) || nrow(df_obs_fit) == 0L) {
    return(list(point_qa = 0L, curve_qa = 0L, local_rmse = NA_real_, evi_qa = 0L))
  }
  pts_p <- df_obs_fit %>% filter(DOY_cont >= (doy_val - POINT_QA_WINDOW_DAYS),
                                 DOY_cont <= (doy_val + POINT_QA_WINDOW_DAYS))
  point_qa <- if (nrow(pts_p) == 0L) {
    0L
  } else if (any(pts_p$DOY_cont < doy_val) && any(pts_p$DOY_cont > doy_val)) {
    2L
  } else {
    1L
  }

  pts_r <- df_obs_fit %>% filter(DOY_cont >= (doy_val - RMSE_WINDOW_DAYS),
                                 DOY_cont <= (doy_val + RMSE_WINDOW_DAYS))
  if (nrow(pts_r) == 0L) {
    return(list(point_qa = point_qa, curve_qa = 0L, local_rmse = NA_real_, evi_qa = 0L))
  }
  rmse <- sqrt(mean((pts_r$mean_EVI - pts_r$fitted)^2))
  curve_qa <- if (!is.finite(rmse)) {
    0L
  } else if (rmse <= QA_RMSE_QA1) {
    2L
  } else if (rmse <= QA_RMSE_QA0) {
    1L
  } else {
    0L
  }
  list(
    point_qa = point_qa,
    curve_qa = curve_qa,
    local_rmse = rmse,
    evi_qa = min(point_qa, curve_qa)
  )
}

extract_mode_variants <- function(mode) {
  message(sprintf("=== Extracting V0-V5 for EVI mode: %s ===", toupper(mode)))
  evi_final <- fread(file.path(WF_ROOT, "data", "EVI", mode, "EVI_final.csv")) %>%
    as_tibble() %>% mutate(Site = as.character(Site), Species = as.character(Species))
  thresh_tbl <- fread(file.path(WF_ROOT, "data", "EVI", mode, "phenology", "evi_annual_seasonal_thresholds.csv")) %>%
    as_tibble() %>% mutate(Site = as.character(Site), Species = as.character(Species))
  fits_tbl <- fread(file.path(WF_ROOT, "data", "EVI", mode, "phenology", "evi_whittaker_fits.csv")) %>%
    as_tibble() %>% mutate(Site = as.character(Site), Species = as.character(Species))
  obs_tbl <- fread(file.path(WF_ROOT, "data", "EVI", mode, "processed", "EVI_unsmoothed_filtered_all_years.csv")) %>%
    as_tibble() %>% mutate(Site = as.character(Site), Species = as.character(Species)) %>%
    filter(flag_final_keep == TRUE)

  stopifnot(
    !anyDuplicated(evi_final[c("Site", "Species", "Year")]),
    !anyDuplicated(thresh_tbl[c("Site", "Species", "Year")])
  )

  # Pre-split fits & obs by key for fast extraction
  fits_tbl <- fits_tbl %>% arrange(Site, Species, Year, DOY_cont)
  obs_fit_joined <- obs_tbl %>%
    select(Site, Species, Year, DOY_cont, mean_EVI) %>%
    inner_join(fits_tbl %>% select(Site, Species, Year, DOY_cont, fitted),
               by = c("Site", "Species", "Year", "DOY_cont"))

  fits_split <- split(fits_tbl, paste(fits_tbl$Site, fits_tbl$Species, fits_tbl$Year, sep = "|"))
  obs_split  <- split(obs_fit_joined, paste(obs_fit_joined$Site, obs_fit_joined$Species, obs_fit_joined$Year, sep = "|"))

  master <- evi_final %>%
    left_join(thresh_tbl, by = c("Site", "Species", "Year"))

  out_rows <- vector("list", nrow(master))

  for (i in seq_len(nrow(master))) {
    m <- master[i, ]
    key <- paste(m$Site, m$Species, m$Year, sep = "|")
    smooth_df <- fits_split[[key]]
    obs_df    <- obs_split[[key]]

    if (is.null(smooth_df) || nrow(smooth_df) < 2L) {
      # Preserve fit-failed rows cleanly with NA variants and QA = 0
      v_list <- map_dfr(c("V0", "V1", "V2", "V3", "V4", "V5"), function(v) {
        bind_rows(
          tibble(variant = v, phase = "SOS", upper_ref = NA_real_, lower_ref = NA_real_,
                 amplitude = NA_real_, threshold = NA_real_, valid_flag = FALSE,
                 evi_doy = NA_real_, point_qa = 0L, curve_qa = 0L, local_rmse = NA_real_, evi_qa = 0L),
          tibble(variant = v, phase = "EOS", upper_ref = NA_real_, lower_ref = NA_real_,
                 amplitude = NA_real_, threshold = NA_real_, valid_flag = FALSE,
                 evi_doy = NA_real_, point_qa = 0L, curve_qa = 0L, local_rmse = NA_real_, evi_qa = 0L)
        )
      })
      out_rows[[i]] <- v_list %>%
        mutate(
          mode = mode, Site = m$Site, Species = m$Species, Year = as.integer(m$Year),
          b_spring = NA_real_, p_spring = NA_real_, p_autumn = NA_real_,
          b_autumn_raw = NA_real_, b_autumn = NA_real_,
          p_ann_max = NA_real_, b_ann_min = NA_real_, p_q90_summer = NA_real_,
          n_obs_pre_spring = NA_integer_, n_obs_sp_peak = NA_integer_,
          n_obs_au_plat = NA_integer_, n_obs_post_au_check = NA_integer_,
          n_obs_summer_120_250 = NA_integer_,
          flag_winter_floor_applied = NA,
          v0_frozen_doy = if_else(phase == "SOS", m$EVI_SOS_base, m$EVI_EOS_base),
          v0_frozen_qa  = if_else(phase == "SOS", as.integer(m$SOS_base_QA), as.integer(m$EOS_base_QA))
        )
      next
    }

    if (is.null(obs_df)) obs_df <- tibble(DOY_cont = numeric(0), mean_EVI = numeric(0), fitted = numeric(0))

    yr_len <- if (lubridate::leap_year(m$Year)) 366L else 365L
    cal_df <- smooth_df %>% filter(DOY_cont >= 1, DOY_cont <= yr_len)
    sum_df <- smooth_df %>% filter(DOY_cont >= 120, DOY_cont <= 250)

    p_ann_max    <- if (nrow(cal_df) >= 300L) max(cal_df$fitted, na.rm = TRUE) else NA_real_
    b_ann_min    <- if (nrow(cal_df) >= 300L) min(cal_df$fitted, na.rm = TRUE) else NA_real_
    p_q90_summer <- if (nrow(sum_df) > 0L) as.numeric(quantile(sum_df$fitted, probs = 0.90, na.rm = TRUE, names = FALSE, type = 7)) else NA_real_
    n_obs_summer <- sum(obs_df$DOY_cont >= 120 & obs_df$DOY_cont <= 250)

    # Define factorial and robust/extrema variants
    specs <- tribble(
      ~variant, ~phase, ~upper_ref,    ~lower_ref,  ~obs_ok,
      "V0",     "SOS",  m$p_spring,    m$b_spring,  isTRUE(m$n_obs_pre_spring >= 1) && isTRUE(m$n_obs_sp_peak >= 2),
      "V0",     "EOS",  m$p_autumn,    m$b_autumn,  isTRUE(m$n_obs_post_au_check >= 1) && isTRUE(m$n_obs_au_plat >= 2),
      "V1",     "SOS",  m$p_spring,    m$b_spring,  isTRUE(m$n_obs_pre_spring >= 1) && isTRUE(m$n_obs_sp_peak >= 2),
      "V1",     "EOS",  m$p_spring,    m$b_autumn,  isTRUE(m$n_obs_post_au_check >= 1) && isTRUE(m$n_obs_sp_peak >= 2),
      "V2",     "SOS",  m$p_spring,    m$b_spring,  isTRUE(m$n_obs_pre_spring >= 1) && isTRUE(m$n_obs_sp_peak >= 2),
      "V2",     "EOS",  m$p_autumn,    m$b_spring,  isTRUE(m$n_obs_pre_spring >= 1) && isTRUE(m$n_obs_au_plat >= 2),
      "V3",     "SOS",  m$p_spring,    m$b_spring,  isTRUE(m$n_obs_pre_spring >= 1) && isTRUE(m$n_obs_sp_peak >= 2),
      "V3",     "EOS",  m$p_spring,    m$b_spring,  isTRUE(m$n_obs_pre_spring >= 1) && isTRUE(m$n_obs_sp_peak >= 2),
      "V4",     "SOS",  p_ann_max,     b_ann_min,   TRUE,
      "V4",     "EOS",  p_ann_max,     b_ann_min,   TRUE,
      "V5",     "SOS",  p_q90_summer,  m$b_spring,  isTRUE(m$n_obs_pre_spring >= 1) && (n_obs_summer >= 2),
      "V5",     "EOS",  p_q90_summer,  m$b_autumn,  isTRUE(m$n_obs_post_au_check >= 1) && (n_obs_summer >= 2)
    ) %>%
      mutate(
        amplitude = upper_ref - lower_ref,
        valid_flag = is.finite(amplitude) & (amplitude >= MIN_SEASONAL_AMPLITUDE) & obs_ok,
        threshold = if_else(valid_flag, lower_ref + 0.50 * amplitude, NA_real_)
      )

    # Evaluate crossings and QA per variant x phase
    doy_vals <- numeric(nrow(specs))
    pqa_vals <- integer(nrow(specs))
    cqa_vals <- integer(nrow(specs))
    rmses    <- numeric(nrow(specs))
    qas      <- integer(nrow(specs))

    for (k in seq_len(nrow(specs))) {
      if (!specs$valid_flag[k]) {
        doy_vals[k] <- NA_real_
        pqa_vals[k] <- 0L; cqa_vals[k] <- 0L; rmses[k] <- NA_real_; qas[k] <- 0L
      } else {
        ph_k <- specs$phase[k]
        d_k <- if (ph_k == "SOS") {
          get_crossing(smooth_df, SPRING_MIN_DOY, SPRING_MAX_DOY, specs$threshold[k], "sos")
        } else {
          get_crossing(smooth_df, AUTUMN_MIN_DOY, AUTUMN_MAX_DOY, specs$threshold[k], "eos")
        }
        doy_vals[k] <- d_k
        qa_k <- calc_evi_qa(d_k, obs_df)
        pqa_vals[k] <- qa_k$point_qa
        cqa_vals[k] <- qa_k$curve_qa
        rmses[k]    <- qa_k$local_rmse
        qas[k]      <- qa_k$evi_qa
      }
    }

    out_rows[[i]] <- specs %>%
      select(-obs_ok) %>%
      mutate(
        evi_doy = doy_vals,
        point_qa = pqa_vals,
        curve_qa = cqa_vals,
        local_rmse = rmses,
        evi_qa = qas,
        mode = mode,
        Site = m$Site,
        Species = m$Species,
        Year = as.integer(m$Year),
        b_spring = m$b_spring,
        p_spring = m$p_spring,
        p_autumn = m$p_autumn,
        b_autumn_raw = m$b_autumn_raw,
        b_autumn = m$b_autumn,
        p_ann_max = p_ann_max,
        b_ann_min = b_ann_min,
        p_q90_summer = p_q90_summer,
        n_obs_pre_spring = as.integer(m$n_obs_pre_spring),
        n_obs_sp_peak = as.integer(m$n_obs_sp_peak),
        n_obs_au_plat = as.integer(m$n_obs_au_plat),
        n_obs_post_au_check = as.integer(m$n_obs_post_au_check),
        n_obs_summer_120_250 = as.integer(n_obs_summer),
        flag_winter_floor_applied = as.logical(m$flag_winter_floor_applied),
        v0_frozen_doy = if_else(phase == "SOS", m$EVI_SOS_base, m$EVI_EOS_base),
        v0_frozen_qa  = if_else(phase == "SOS", as.integer(m$SOS_base_QA), as.integer(m$EOS_base_QA))
      )
  }

  bind_rows(out_rows)
}

has_val <- file.exists(file.path(WF_ROOT, "data", "EVI", "validation", "EVI_final.csv"))
cal_ext <- extract_mode_variants("calibration")
val_ext <- if (has_val) extract_mode_variants("validation") else NULL

# ------------------------------------------------------------------------------
# Verification 1: V3 (Common spring amplitude) must reproduce primary EVI_final.csv identically
# ------------------------------------------------------------------------------
verify_v0 <- function(df, mode_label) {
  d0 <- df %>% filter(variant == "V3")
  both_fin <- is.finite(d0$evi_doy) & is.finite(d0$v0_frozen_doy)
  na_agree <- all(is.na(d0$evi_doy) == is.na(d0$v0_frozen_doy))
  max_diff <- if (any(both_fin)) max(abs(d0$evi_doy[both_fin] - d0$v0_frozen_doy[both_fin])) else 0
  qa_agree <- all(d0$evi_qa == d0$v0_frozen_qa)
  stopifnot(na_agree, max_diff < 1e-12, qa_agree)
  tibble(
    check = paste0("V3 vs primary EVI_final (", mode_label, ")"),
    n_rows = nrow(d0),
    n_finite = sum(both_fin),
    max_abs_diff_days = max_diff,
    na_pattern_identical = na_agree,
    qa_exact_matches = sum(d0$evi_qa == d0$v0_frozen_qa),
    qa_identical = qa_agree,
    note = "Exact reproduction of primary v2.0 (V3) EVI50 phenodates and QA"
  )
}

chk_v0_cal <- verify_v0(cal_ext, "calibration")
chk_v0_val <- if (has_val) verify_v0(val_ext, "validation") else tibble()

# ------------------------------------------------------------------------------
# Verification 2: V3 vs Figure 7 'Single annual EVI50 amplitude'
# ------------------------------------------------------------------------------
fig7_single_file <- file.path(WF_ROOT, "diagnostics", "figure_7_sensitivity", "data", "evi_single_annual_phenology.csv")
chk_v3 <- tibble()
if (file.exists(fig7_single_file)) {
fig7_single <- fread(fig7_single_file) %>% as_tibble() %>% mutate(Site = as.character(Site))

v3_cmp <- cal_ext %>%
  filter(variant == "V3") %>%
  inner_join(fig7_single, by = c("Site", "Year", "phase"))

both_v3 <- is.finite(v3_cmp$evi_doy) & is.finite(v3_cmp$alt)
v3_max_diff <- max(abs(v3_cmp$evi_doy[both_v3] - v3_cmp$alt[both_v3]))
v3_th_diff  <- max(abs(v3_cmp$threshold.x - v3_cmp$threshold.y), na.rm = TRUE)
v3_qa_diff  <- sum(v3_cmp$evi_qa != v3_cmp$alt_qa)
v3_na_diff  <- sum(is.na(v3_cmp$evi_doy) != is.na(v3_cmp$alt))

chk_v3 <- tibble(
  check = "V3 vs Figure 7 Single annual EVI50 (calibration paired)",
  n_rows = nrow(v3_cmp),
  n_finite = sum(both_v3),
  max_abs_diff_days = v3_max_diff,
  na_pattern_identical = (v3_na_diff == 0L),
  qa_exact_matches = sum(v3_cmp$evi_qa == v3_cmp$alt_qa),
  qa_identical = (v3_qa_diff == 0L),
  note = sprintf("Max threshold diff = %.2e; NA mismatches = %d; QA mismatches = %d (Figure 7 used threshold only; V3 adds formal V3 amplitude/support validity & exact 03_fit crossing inequality)", v3_th_diff, v3_na_diff, v3_qa_diff)
)

# Log any differences between V3 and Figure 7 single_evi if > 0
if (v3_max_diff > 1e-10 || v3_qa_diff > 0L || v3_na_diff > 0L) {
  diffs <- v3_cmp %>%
    filter(
      (is.finite(evi_doy) & is.finite(alt) & abs(evi_doy - alt) > 1e-10) |
      (is.na(evi_doy) != is.na(alt)) |
      (evi_qa != alt_qa)
    ) %>%
    select(Site, Year, Species, phase, threshold_v3 = threshold.x, threshold_fig7 = threshold.y,
           v3_doy = evi_doy, fig7_doy = alt, v3_qa = evi_qa, fig7_qa = alt_qa, valid_flag)
  fwrite(diffs, file.path(DATA_OUT, "v3_vs_fig7_differences.csv"))
  message(sprintf("Note: V3 vs Figure 7 single_evi had %d differing row(s); logged to v3_vs_fig7_differences.csv", nrow(diffs)))
}
}

audit_tbl <- bind_rows(chk_v0_cal, chk_v0_val, chk_v3)
fwrite(audit_tbl, file.path(DATA_OUT, "audit_equivalence_checks.csv"))
print(audit_tbl, width = 140)

# ------------------------------------------------------------------------------
# Join calibration variants with frozen paired PAR records & metadata
# ------------------------------------------------------------------------------
paired_par <- fread(file.path(WF_ROOT, "data", "analysis", "all_paired_records.csv")) %>%
  as_tibble() %>%
  mutate(Site = as.character(Site)) %>%
  select(Site, Year, species_paired = species, elevation, phase, par_doy = y, qa_par, v0_paired_x = x, v0_paired_qaevi = qa_evi)

cal_full <- cal_ext %>%
  left_join(paired_par, by = c("Site", "Year", "phase")) %>%
  mutate(
    variant_label = recode(
      variant,
      "V0" = "V0: Current primary",
      "V1" = "V1: Common spring plateau",
      "V2" = "V2: Common winter baseline",
      "V3" = "V3: Common spring amplitude",
      "V4" = "V4: Annual extrema",
      "V5" = "V5: Robust common plateau (q90)"
    ),
    joint_qa2 = is.finite(evi_doy) & is.finite(par_doy) & (evi_qa == 2L) & (qa_par == 2L),
    joint_qa1 = is.finite(evi_doy) & is.finite(par_doy) & (evi_qa >= 1L) & (qa_par >= 1L),
    summer_plateau_drop = p_spring - p_autumn,
    winter_baseline_diff = b_autumn - b_spring
  )

# Double check primary V3 against paired x and qa_evi for BE/OK
chk_p <- cal_full %>% filter(variant == "V3", !is.na(par_doy))
stopifnot(
  max(abs(chk_p$evi_doy - chk_p$v0_paired_x), na.rm = TRUE) < 1e-12,
  all(chk_p$evi_qa == chk_p$v0_paired_qaevi)
)

fwrite(cal_full, file.path(DATA_OUT, "calibration_site_year_all_variants.csv"))
if (has_val) {
  val_full <- val_ext %>%
    mutate(
      variant_label = recode(
        variant,
        "V0" = "V0: Current primary",
        "V1" = "V1: Common spring plateau",
        "V2" = "V2: Common winter baseline",
        "V3" = "V3: Common spring amplitude",
        "V4" = "V4: Annual extrema",
        "V5" = "V5: Robust common plateau (q90)"
      ),
      summer_plateau_drop = p_spring - p_autumn,
      winter_baseline_diff = b_autumn - b_spring
    )
  fwrite(val_full, file.path(DATA_OUT, "validation_site_year_all_variants.csv"))
} else {
  cat("[INFO] Validation EVI outputs not present; skipped validation variant extraction.\n")
}
message("Step 1 completed successfully.")
