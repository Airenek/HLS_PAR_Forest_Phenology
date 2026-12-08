source(file.path("scripts", "extraction", "02_EVI_processing", "00_config.R"))

library(tidyverse)
library(data.table)
library(pracma)
library(ptw)
library(zoo)
library(lubridate)

message("=== Step 1: Building Long-Term EVI Reference ===")
message("Reference years used: ", paste(LONGTERM_YEARS, collapse = ", "))

# 1. Load data and metadata
hls_raw <- as_tibble(fread(RAW_HLS_FILE))
if("point_id" %in% names(hls_raw)) {
  # DendroNetwork format
  hls <- hls_raw %>%
    mutate(date = as.Date(date, format = "%Y-%m-%d")) %>%
    select(point_id, date, EVI) %>%
    left_join(as_tibble(fread(METADATA_FILE)) %>% select(plot_ID, plot_name, spp_abb), by = c("point_id" = "plot_ID"))
} else {
  # Validation format
  hls <- hls_raw %>%
    mutate(date = as.Date(date, format = "%Y-%m-%d"), plot_name = site, spp_abb = species) %>%
    select(plot_name, spp_abb, date, EVI)
}

hls <- hls %>%
  mutate(
    spp_abb = case_when(
      spp_abb %in% c("buk", "BE") ~ "BE",
      spp_abb %in% c("dub", "OK") ~ "OK",
      TRUE ~ spp_abb
    )
  )

# Filter to reference years
hls_ref <- hls %>%
  filter(year(date) %in% LONGTERM_YEARS, between(EVI, 0, 1)) %>%
  mutate(DOY = yday(date))

results <- list()
thresholds_list <- list()
sites_spp <- hls_ref %>% select(plot_name, spp_abb) %>% distinct()

for (i in seq_len(nrow(sites_spp))) {
  site <- sites_spp$plot_name[i]
  spp  <- sites_spp$spp_abb[i]
  
  site_data <- hls_ref %>%
    filter(plot_name == site, spp_abb == spp)
  
  if (nrow(site_data) == 0) next
  
  # Triple-year extension of raw multi-year observations sorted by DOY
  raw_ext <- bind_rows(
    site_data %>% mutate(DOY_ext = DOY - 366, period = "left"),
    site_data %>% mutate(DOY_ext = DOY,       period = "core"),
    site_data %>% mutate(DOY_ext = DOY + 366, period = "right")
  ) %>%
    arrange(DOY_ext)
  
  # 1. Hampel filter directly on the raw multi-year observation cloud to eliminate scene-level outliers
  raw_k <- min(10, max(3, floor(nrow(raw_ext) / 10)))
  if (nrow(raw_ext) >= 7) {
    h_res <- pracma::hampel(raw_ext$EVI, k = raw_k, t0 = HAMPEL_T0)
    raw_ext$is_outlier <- FALSE
    raw_ext$is_outlier[h_res$ind] <- TRUE
  } else {
    raw_ext$is_outlier <- FALSE
  }
  
  # 2. Aggregate only non-outlier observations by DOY (daily mean)
  df_site <- raw_ext %>%
    filter(!is_outlier) %>%
    group_by(plot_name, spp_abb, DOY_ext) %>%
    summarise(mean = mean(EVI, na.rm = TRUE), .groups = "drop") %>%
    arrange(DOY_ext)
  
  if (nrow(df_site) == 0) next
  
  # 3. Complete sequence of DOYs for the extended series and apply Weighted Whittaker (ptw::whit2)
  df_ext_full <- df_site %>%
    complete(DOY_ext = seq(min(DOY_ext), max(DOY_ext)), fill = list(plot_name = site, spp_abb = spp)) %>%
    mutate(
      w = ifelse(is.na(mean), 0, 1),
      y = replace_na(mean, 0),
      hampel = mean,
      hampel_whitt = ptw::whit2(y, lambda = LONGTERM_WHITTAKER_LAMBDA, w = w),
      derivative = c(NA, diff(hampel_whitt))
    )

  # Keep only the actual 1-366 DOY range for longterm_reference.csv
  df_ext <- df_ext_full %>%
    filter(DOY_ext > 0, DOY_ext <= 366) %>%
    mutate(DOY = DOY_ext)
  
  # Compute 2D Elliptical Minkowski Buffer
  y_curve <- df_ext$hampel_whitt
  n_doy <- length(y_curve)
  s_seq <- seq_len(n_doy)
  ub_vec <- numeric(n_doy)
  lb_vec <- numeric(n_doy)
  
  for (t in seq_len(n_doy)) {
    d <- abs(s_seq - t)
    dx <- pmin(d, n_doy - d) # circular distance for seamless year wrapping
    in_win <- which(dx <= BUFFER_DT_DAYS)
    factor <- sqrt(1 - (dx[in_win] / BUFFER_DT_DAYS)^2)
    ub_vec[t] <- max(y_curve[in_win] + BUFFER_CONST_UB * factor)
    lb_vec[t] <- min(y_curve[in_win] - abs(BUFFER_CONST_LB) * factor)
  }
  
  df_ext <- df_ext %>%
    mutate(upper_buffer = ub_vec, lower_buffer = lb_vec) %>%
    select(plot_name, spp_abb, DOY, mean, hampel, hampel_whitt, derivative, upper_buffer, lower_buffer)
  
  results[[paste(site, spp, sep = "_")]] <- df_ext
  
  # Compute site-specific climatological thresholds using V3 reference rules
  # (observation-supported B_spring and P_spring medians on the extended curve)
  get_obs_supported_lt <- function(smooth_df, obs_doy, win_min, win_max, radius = OBS_SUPPORT_RADIUS_DAYS) {
    obs_in_win <- obs_doy[obs_doy >= win_min & obs_doy <= win_max]
    obs_near   <- obs_doy[obs_doy >= (win_min - radius) & obs_doy <= (win_max + radius)]
    if (length(obs_near) == 0L) {
      return(list(vals = numeric(0), n_obs = 0L))
    }
    win_df <- smooth_df %>% filter(between(DOY_ext, win_min, win_max))
    if (nrow(win_df) == 0L) {
      return(list(vals = numeric(0), n_obs = length(obs_in_win)))
    }
    supported_mask <- vapply(win_df$DOY_ext, function(d) any(abs(obs_near - d) <= radius), logical(1))
    list(vals = win_df$hampel_whitt[supported_mask], n_obs = length(obs_in_win))
  }

  obs_doys_lt <- df_site$DOY_ext
  pre_sp_lt <- get_obs_supported_lt(df_ext_full, obs_doys_lt, PRE_SPRING_WIN_MIN, PRE_SPRING_WIN_MAX, OBS_SUPPORT_RADIUS_DAYS)
  if (pre_sp_lt$n_obs < 2L) {
    pre_sp_lt <- get_obs_supported_lt(df_ext_full, obs_doys_lt, PRE_SPRING_FALLBACK_MIN, PRE_SPRING_FALLBACK_MAX, OBS_SUPPORT_RADIUS_DAYS)
  }
  b_spring_ref <- if (length(pre_sp_lt$vals) > 0L) median(pre_sp_lt$vals, na.rm = TRUE) else NA_real_

  sp_peak_lt <- get_obs_supported_lt(df_ext_full, obs_doys_lt, SPRING_PEAK_WIN_MIN, SPRING_PEAK_WIN_MAX, radius = 14)
  p_spring_ref <- if (length(sp_peak_lt$vals) >= 5L) {
    median(sp_peak_lt$vals, na.rm = TRUE)
  } else {
    win_sp_lt <- df_ext_full %>% filter(between(DOY_ext, SPRING_PEAK_WIN_MIN, SPRING_PEAK_WIN_MAX))
    if (nrow(win_sp_lt) > 0L) median(win_sp_lt$hampel_whitt, na.rm = TRUE) else NA_real_
  }

  min_val <- min(df_ext$hampel_whitt, na.rm = TRUE)
  max_val <- max(df_ext$hampel_whitt, na.rm = TRUE)
  ampl <- p_spring_ref - b_spring_ref

  thresh_sos_base <- b_spring_ref + BASELINE_SOS_AMP_FRAC * ampl
  thresh_eos_base <- b_spring_ref + BASELINE_EOS_AMP_FRAC * ampl

  thresh_sos_cal <- b_spring_ref + CALIBRATED_SOS_AMP_FRAC * ampl
  thresh_eos_cal <- b_spring_ref + CALIBRATED_EOS_AMP_FRAC * ampl

  # Map to numeric site ID (if possible, else use NA)
  numeric_site <- as.character(suppressWarnings(as.numeric(substr(site, 1, 3))))
  numeric_site <- ifelse(is.na(numeric_site), site, numeric_site)

  thresholds_list[[paste(site, spp, sep = "_")]] <- tibble(
    Site = numeric_site,
    plot_name = site,
    spp_abb = spp,
    min_ref = min_val,
    max_ref = max_val,
    b_spring_ref = b_spring_ref,
    p_spring_ref = p_spring_ref,
    ampl_ref = ampl,
    thresh_sos_base = thresh_sos_base,
    thresh_eos_base = thresh_eos_base,
    thresh_sos_cal = thresh_sos_cal,
    thresh_eos_cal = thresh_eos_cal
  )
}

# Bind and save longterm reference
longterm_ref <- bind_rows(results)
out_path <- file.path(REF_DIR, "longterm_reference.csv")
fwrite(longterm_ref, out_path)

# Bind and save site specific thresholds
site_thresholds <- bind_rows(thresholds_list)
thresh_path <- file.path(REF_DIR, "site_pheno_thresholds.csv")
fwrite(site_thresholds, thresh_path)

message(sprintf("Processed %d sites.", length(results)))
message("Long-term reference saved to: ", out_path)
message("Site phenology thresholds saved to: ", thresh_path)
