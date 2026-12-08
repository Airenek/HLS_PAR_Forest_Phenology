# ==============================================================================
# STEP 3: Whittaker Phenology Extraction (V3 COMMON SPRING AMPLITUDE 50% METHOD)
# ==============================================================================
source(file.path("scripts", "extraction", "02_EVI_processing", "00_config.R"))

library(tidyverse)
library(data.table)
library(ptw)

message(sprintf("=== Step 3: Common Spring Amplitude 50%% (V3) Whittaker Extraction (%s) ===", toupper(RUN_MODE)))

# 1. Load Filtered Data and Reference Thresholds (for metadata/comparison)
ts_all <- as_tibble(fread(file.path(PROC_DIR, "EVI_unsmoothed_filtered_all_years.csv")))
thresholds_lt <- as_tibble(fread(file.path(REF_DIR, "site_pheno_thresholds.csv")))

# Helper: extract fitted values supported by actual kept observations within +/- radius days
get_obs_supported_fitted <- function(smooth_df, obs_doy, win_min, win_max, radius = OBS_SUPPORT_RADIUS_DAYS) {
  obs_in_win <- obs_doy[obs_doy >= win_min & obs_doy <= win_max]
  obs_near   <- obs_doy[obs_doy >= (win_min - radius) & obs_doy <= (win_max + radius)]
  if (length(obs_near) == 0) {
    return(list(vals = numeric(0), n_obs = 0L))
  }
  win_df <- smooth_df %>% filter(between(DOY_cont, win_min, win_max))
  if (nrow(win_df) == 0) {
    return(list(vals = numeric(0), n_obs = length(obs_in_win)))
  }
  # Keep DOYs within radius of at least one kept observation
  supported_mask <- vapply(win_df$DOY_cont, function(d) any(abs(obs_near - d) <= radius), logical(1))
  list(vals = win_df$fitted[supported_mask], n_obs = length(obs_in_win))
}

# Helper: linear interpolation of threshold crossing
get_crossing <- function(smooth_data, min_doy, max_doy, thresh, type) {
  if (!is.finite(thresh)) return(NA_real_)
  cross_df <- smooth_data %>% 
    filter(between(DOY_cont, min_doy, max_doy)) %>%
    mutate(prev_fitted = lag(fitted), prev_DOY = lag(DOY_cont)) %>%
    filter(!is.na(prev_fitted))
    
  if (type == "sos") {
    cross_df <- cross_df %>% filter(prev_fitted < thresh, fitted >= thresh)
  } else {
    cross_df <- cross_df %>% filter(prev_fitted > thresh, fitted <= thresh)
  }
  
  if (nrow(cross_df) > 0) {
    row <- cross_df[1, ]
    return(row$prev_DOY + (thresh - row$prev_fitted) / (row$fitted - row$prev_fitted))
  }
  return(NA_real_)
}

results <- list()
fit_diagnostics <- list()
annual_thresholds_list <- list()

for (yr in TARGET_YEARS) {
  df_yr <- ts_all %>% filter(Year == yr)
  sites_spp <- df_yr %>% select(Site, Species) %>% distinct()
  
  for (i in seq_len(nrow(sites_spp))) {
    s <- sites_spp$Site[i]
    spp <- sites_spp$Species[i]
    key <- paste(s, spp, yr, sep = "_")
    
    # Get Site Data
    df_sy <- df_yr %>% filter(Site == s, Species == spp, flag_final_keep == TRUE)
    
    if (nrow(df_sy) < MIN_VALID_POINTS) {
      results[[key]] <- tibble(
        Site = s, Year = yr, Species = spp,
        EVI_SOS_base = NA_real_, EVI_EOS_base = NA_real_,
        EVI_SOS_cal = NA_real_, EVI_EOS_cal = NA_real_,
        fit_failed = TRUE, fail_reason = "Insufficient valid points"
      )
      next
    }
    
    # Construct continuous sequence and apply Weighted Whittaker (ptw::whit2)
    min_doy <- min(df_sy$DOY_cont, na.rm = TRUE)
    max_doy <- max(df_sy$DOY_cont, na.rm = TRUE)
    
    smooth_df <- tibble(DOY_cont = seq(min_doy, max_doy)) %>%
      left_join(df_sy %>% select(DOY_cont, mean_EVI), by = "DOY_cont") %>%
      mutate(
        w = ifelse(is.na(mean_EVI), 0, 1),
        y = replace_na(mean_EVI, 0),
        fitted = as.numeric(ptw::whit2(y, lambda = TARGET_WHITTAKER_LAMBDA, w = w))
      )
    
    obs_doys <- df_sy$DOY_cont
    
    # --------------------------------------------------------------------------
    # 1. Pre-Spring Winter Baseline (B_spring)
    # --------------------------------------------------------------------------
    pre_sp <- get_obs_supported_fitted(smooth_df, obs_doys, PRE_SPRING_WIN_MIN, PRE_SPRING_WIN_MAX)
    if (pre_sp$n_obs < 2) {
      pre_sp <- get_obs_supported_fitted(smooth_df, obs_doys, PRE_SPRING_FALLBACK_MIN, PRE_SPRING_FALLBACK_MAX)
    }
    n_obs_pre_spring <- sum(obs_doys >= PRE_SPRING_FALLBACK_MIN & obs_doys <= 95)
    b_spring <- if (length(pre_sp$vals) > 0) {
      median(pre_sp$vals, na.rm = TRUE)
    } else {
      NA_real_
    }
    
    # --------------------------------------------------------------------------
    # 2. Spring / Early-Summer Canopy Level (P_spring)
    # --------------------------------------------------------------------------
    n_obs_sp_peak <- sum(obs_doys >= SPRING_OBS_CHECK_MIN & obs_doys <= SPRING_OBS_CHECK_MAX)
    sp_peak_sup <- get_obs_supported_fitted(smooth_df, obs_doys, SPRING_PEAK_WIN_MIN, SPRING_PEAK_WIN_MAX, radius = 14)
    p_spring <- if (length(sp_peak_sup$vals) >= 5) {
      median(sp_peak_sup$vals, na.rm = TRUE)
    } else {
      win_sp <- smooth_df %>% filter(between(DOY_cont, SPRING_PEAK_WIN_MIN, SPRING_PEAK_WIN_MAX))
      if (nrow(win_sp) > 0) median(win_sp$fitted, na.rm = TRUE) else NA_real_
    }
    
    # --------------------------------------------------------------------------
    # 3. Late-Summer Canopy Level (P_autumn)
    # --------------------------------------------------------------------------
    n_obs_au_plat <- sum(obs_doys >= AUTUMN_OBS_CHECK_MIN & obs_doys <= AUTUMN_OBS_CHECK_MAX)
    au_plat_sup <- get_obs_supported_fitted(smooth_df, obs_doys, AUTUMN_PLAT_WIN_MIN, AUTUMN_PLAT_WIN_MAX, radius = 14)
    p_autumn <- if (length(au_plat_sup$vals) >= 5) {
      median(au_plat_sup$vals, na.rm = TRUE)
    } else {
      win_au <- smooth_df %>% filter(between(DOY_cont, AUTUMN_PLAT_WIN_MIN, AUTUMN_PLAT_WIN_MAX))
      if (nrow(win_au) > 0) median(win_au$fitted, na.rm = TRUE) else NA_real_
    }
    
    # --------------------------------------------------------------------------
    # 4. Post-Autumn Dormant Baseline (B_autumn)
    # --------------------------------------------------------------------------
    n_obs_post_au_check <- sum(obs_doys >= POST_AUTUMN_OBS_MIN & obs_doys <= POST_AUTUMN_OBS_MAX)
    post_au <- get_obs_supported_fitted(smooth_df, obs_doys, POST_AUTUMN_WIN_MIN, POST_AUTUMN_WIN_MAX)
    
    b_autumn_raw <- if (length(post_au$vals) > 0) {
      median(post_au$vals, na.rm = TRUE)
    } else {
      NA_real_
    }
    
    # Safeguard against sparse post-autumn winter gaps or single snow-contaminated buffer dips (e.g. Site 68)
    b_autumn <- b_autumn_raw
    flag_winter_floor_applied <- FALSE
    if (is.finite(b_autumn_raw) && is.finite(b_spring)) {
      if (b_autumn_raw < (b_spring - MAX_WINTER_ASYMMETRY)) {
        b_autumn <- b_spring - MAX_WINTER_ASYMMETRY
        flag_winter_floor_applied <- TRUE
      }
    } else if (!is.finite(b_autumn_raw) && is.finite(b_spring) && n_obs_post_au_check >= 1) {
      # When late-autumn observations exist in [295, 314] or [381, 420] but none inside [315, 380],
      # use the post-senescence fitted plateau [325, 355] bounded by the pre-spring winter baseline
      win_dorm <- smooth_df %>% filter(between(DOY_cont, 325, 355))
      cand_dorm <- if (nrow(win_dorm) > 0) median(win_dorm$fitted, na.rm = TRUE) else b_spring
      b_autumn <- max( min(cand_dorm, b_spring + MAX_WINTER_ASYMMETRY), b_spring - MAX_WINTER_ASYMMETRY )
      flag_winter_floor_applied <- TRUE
    }
    
    # --------------------------------------------------------------------------
    # 5. V3 Common Annual Spring Amplitude, Single 50% Threshold, and Validity
    # --------------------------------------------------------------------------
    ampl_spring <- p_spring - b_spring
    ampl_autumn_v0 <- p_autumn - b_autumn

    annual_valid <- is.finite(ampl_spring) && (ampl_spring >= MIN_SEASONAL_AMPLITUDE) &&
                    (n_obs_pre_spring >= 1) && (n_obs_sp_peak >= 2)
    spring_valid <- annual_valid
    autumn_valid <- annual_valid
    ampl_autumn  <- ampl_spring

    thresh_common_base <- if (annual_valid) b_spring + BASELINE_SOS_AMP_FRAC * ampl_spring else NA_real_
    thresh_sos_base <- thresh_common_base
    thresh_eos_base <- thresh_common_base

    sos_base_val <- if (annual_valid) get_crossing(smooth_df, SPRING_MIN_DOY, SPRING_MAX_DOY, thresh_sos_base, "sos") else NA_real_
    eos_base_val <- if (annual_valid) get_crossing(smooth_df, AUTUMN_MIN_DOY, AUTUMN_MAX_DOY, thresh_eos_base, "eos") else NA_real_

    # Retain _cal columns as identical placeholder for schema compatibility
    sos_cal_val <- sos_base_val
    eos_cal_val <- eos_base_val

    failed <- is.na(sos_base_val) && is.na(eos_base_val)
    reason <- if (failed) {
      if (!annual_valid) "Insufficient seasonal observation support or amplitude"
      else "Missing both SOS and EOS threshold crossings"
    } else {
      NA_character_
    }

    results[[key]] <- tibble(
      Site = s, Year = yr, Species = spp,
      EVI_SOS_base = sos_base_val, EVI_EOS_base = eos_base_val,
      EVI_SOS_cal = sos_cal_val, EVI_EOS_cal = eos_cal_val,
      fit_failed = failed, fail_reason = reason
    )

    annual_thresholds_list[[key]] <- tibble(
      Site = s, Year = yr, Species = spp,
      b_spring = b_spring, p_spring = p_spring, ampl_spring = ampl_spring, thresh_sos_base = thresh_sos_base,
      p_autumn = p_autumn, b_autumn_raw = b_autumn_raw, b_autumn = b_autumn,
      ampl_autumn = ampl_autumn, ampl_autumn_v0 = ampl_autumn_v0, thresh_eos_base = thresh_eos_base,
      n_obs_pre_spring = n_obs_pre_spring, n_obs_sp_peak = n_obs_sp_peak,
      n_obs_au_plat = n_obs_au_plat, n_obs_post_au_check = n_obs_post_au_check,
      spring_valid = spring_valid, autumn_valid = autumn_valid,
      flag_winter_floor_applied = flag_winter_floor_applied
    )
    
    smooth_df$Site <- s
    smooth_df$Species <- spp
    smooth_df$Year <- yr
    fit_diagnostics[[key]] <- smooth_df
  }
}

# Bind and save
all_results <- bind_rows(results)
fwrite(all_results, file.path(PHENOLOGY_DIR, "evi_whittaker_phenology.csv"))

all_fits <- bind_rows(fit_diagnostics)
fwrite(all_fits, file.path(PHENOLOGY_DIR, "evi_whittaker_fits.csv"))

all_annual_thresh <- bind_rows(annual_thresholds_list)
fwrite(all_annual_thresh, file.path(PHENOLOGY_DIR, "evi_annual_seasonal_thresholds.csv"))

n_tot <- nrow(all_results)
n_fail <- sum(all_results$fit_failed)
message(sprintf("Completed %s EVI extraction: %d total site-years, %d failed.", toupper(RUN_MODE), n_tot, n_fail))
message(sprintf("Valid SOS extracted: %d / %d", sum(!is.na(all_results$EVI_SOS_base)), n_tot))
message(sprintf("Valid EOS extracted: %d / %d", sum(!is.na(all_results$EVI_EOS_base)), n_tot))
