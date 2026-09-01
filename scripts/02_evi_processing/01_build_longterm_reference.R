# Locate and source configuration
find_and_source_config <- function() {
  candidates <- c(
    "00_config.R",
    "scripts/02_evi_processing/00_config.R",
    file.path("..", "00_config.R")
  )
  for (cand in candidates) {
    if (file.exists(cand)) {
      source(cand)
      return(invisible(TRUE))
    }
  }
  stop("Could not locate 00_config.R")
}
find_and_source_config()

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
    DOY = yday(date),
    Year = year(date),
    spp_abb = case_when(
      spp_abb %in% c("buk", "BE") ~ "BE",
      spp_abb %in% c("dub", "OK") ~ "OK",
      TRUE ~ spp_abb
    )
  )

# Filter for reference years (2017-2022)
hls_ref <- hls %>% filter(Year %in% LONGTERM_YEARS)

# 2. Process each Site x Species
sites_spp <- hls_ref %>% select(plot_name, spp_abb) %>% distinct()
results_list <- list()
thresholds_list <- list()

for (i in seq_len(nrow(sites_spp))) {
  site_name <- sites_spp$plot_name[i]
  spp <- sites_spp$spp_abb[i]
  
  df_sub <- hls_ref %>% filter(plot_name == site_name, spp_abb == spp)
  if (nrow(df_sub) == 0) next
  
  # A. Aggregate DOY medians across reference years
  doy_meds <- df_sub %>%
    group_by(DOY) %>%
    summarise(
      median_EVI = median(EVI, na.rm = TRUE),
      p10_EVI = quantile(EVI, 0.10, na.rm = TRUE),
      p90_EVI = quantile(EVI, 0.90, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    complete(DOY = 1:365) %>%
    arrange(DOY)
  
  # B. Initial fill of missing DOY using linear interpolation
  doy_meds$interp_EVI <- zoo::na.approx(doy_meds$median_EVI, x = doy_meds$DOY, na.rm = FALSE, rule = 2)
  
  # C. Stage 1: Hampel filtering on DOY series
  hampel_res <- tryCatch({
    h <- pracma::hampel(doy_meds$interp_EVI, k = HAMPEL_K, t0 = HAMPEL_T0)
    doy_meds$interp_EVI[h$ind] <- NA
    zoo::na.approx(doy_meds$interp_EVI, x = doy_meds$DOY, na.rm = FALSE, rule = 2)
  }, error = function(e) {
    doy_meds$interp_EVI
  })
  
  doy_meds$hampel_EVI <- hampel_res
  
  # D. Whittaker Smoothing on Hampel-cleaned long-term median
  w_vec <- ifelse(is.na(doy_meds$median_EVI), 0, 1)
  whitt_fit <- ptw::whit2(doy_meds$hampel_EVI, lambda = LONGTERM_WHITTAKER_LAMBDA, w = w_vec)
  doy_meds$hampel_whitt <- whitt_fit
  
  # E. Build 2D Elliptical Minkowski Envelope
  r_t <- BUFFER_DT_DAYS
  y_seq <- doy_meds$hampel_whitt
  n_pts <- length(y_seq)
  
  upper_env <- numeric(n_pts)
  lower_env <- numeric(n_pts)
  
  for (t_idx in 1:n_pts) {
    tau_range <- max(1, t_idx - r_t):min(n_pts, t_idx + r_t)
    dt_vals <- tau_range - t_idx
    y_vals <- y_seq[tau_range]
    
    # 2D Minkowski semi-major axis calculation
    dy_max <- BUFFER_CONST_UB * sqrt(pmax(0, 1 - (dt_vals / r_t)^2))
    dy_min <- BUFFER_CONST_LB * sqrt(pmax(0, 1 - (dt_vals / r_t)^2))
    
    upper_env[t_idx] <- max(y_vals + dy_max)
    lower_env[t_idx] <- min(y_vals + dy_min)
  }
  
  doy_meds$upper_buffer <- upper_env
  doy_meds$lower_buffer <- lower_env
  
  # F. Extract Long-Term Dynamic Amplitude & Absolute Thresholds
  spring_sub <- doy_meds %>% filter(between(DOY, SPRING_MIN_DOY, SPRING_MAX_DOY))
  autumn_sub <- doy_meds %>% filter(between(DOY, AUTUMN_MIN_DOY, AUTUMN_MAX_DOY))
  winter_sub <- doy_meds %>% filter(DOY < SPRING_MIN_DOY | DOY > AUTUMN_MAX_DOY)
  
  base_min <- min(winter_sub$hampel_whitt, na.rm = TRUE)
  peak_max <- max(doy_meds$hampel_whitt, na.rm = TRUE)
  amp <- peak_max - base_min
  
  thresh_sos_base <- base_min + amp * BASELINE_SOS_AMP_FRAC
  thresh_eos_base <- base_min + amp * BASELINE_EOS_AMP_FRAC
  
  thresh_sos_cal  <- base_min + amp * CALIBRATED_SOS_AMP_FRAC
  thresh_eos_cal  <- base_min + amp * CALIBRATED_EOS_AMP_FRAC
  
  site_id_clean <- suppressWarnings(as.numeric(substr(site_name, 1, 3)))
  site_id_clean <- if_else(is.na(site_id_clean), site_name, as.character(site_id_clean))
  
  thresholds_list[[paste(site_name, spp, sep="_")]] <- tibble(
    plot_name = site_name,
    Site = site_id_clean,
    spp_abb = spp,
    base_min = base_min,
    peak_max = peak_max,
    amp = amp,
    thresh_sos_base = thresh_sos_base,
    thresh_eos_base = thresh_eos_base,
    thresh_sos_cal = thresh_sos_cal,
    thresh_eos_cal = thresh_eos_cal
  )
  
  doy_meds$plot_name <- site_name
  doy_meds$spp_abb <- spp
  results_list[[paste(site_name, spp, sep="_")]] <- doy_meds
}

longterm_reference <- bind_rows(results_list)
thresholds_df <- bind_rows(thresholds_list)

fwrite(longterm_reference, file.path(REF_DIR, "longterm_reference.csv"))
fwrite(thresholds_df, file.path(REF_DIR, "site_pheno_thresholds.csv"))

message(sprintf("Built reference and envelope for %d Site x Species combinations.", nrow(thresholds_df)))
message("Saved outputs to:\n - ", file.path(REF_DIR, "longterm_reference.csv"), "\n - ", file.path(REF_DIR, "site_pheno_thresholds.csv"))
