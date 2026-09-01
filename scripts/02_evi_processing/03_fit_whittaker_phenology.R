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
library(ptw)

message("=== Step 3: Whittaker Phenology Extraction ===")

# 1. Load Filtered Data and Thresholds
ts_all <- as_tibble(fread(file.path(PROC_DIR, "EVI_unsmoothed_filtered_all_years.csv")))
thresholds <- as_tibble(fread(file.path(REF_DIR, "site_pheno_thresholds.csv")))

results <- list()
fit_diagnostics <- list()

for (yr in TARGET_YEARS) {
  df_yr <- ts_all %>% filter(Year == yr)
  sites_spp <- df_yr %>% select(Site, Species) %>% distinct()
  
  for (i in seq_len(nrow(sites_spp))) {
    s <- sites_spp$Site[i]
    spp <- sites_spp$Species[i]
    
    # Get Site Data
    df_sy <- df_yr %>% filter(Site == s, Species == spp, flag_final_keep == TRUE)
    
    if (nrow(df_sy) < MIN_VALID_POINTS) {
      results[[paste(s, spp, yr, sep="_")]] <- tibble(
        Site = s, Year = yr, Species = spp,
        EVI_SOS_base = NA_real_, EVI_EOS_base = NA_real_,
        EVI_SOS_cal = NA_real_, EVI_EOS_cal = NA_real_,
        fit_failed = TRUE, fail_reason = "Insufficient valid points"
      )
      next
    }
    
    # Get Thresholds
    thresh_sy <- thresholds %>% filter(Site == s, spp_abb == spp)
    if (nrow(thresh_sy) == 0) {
      results[[paste(s, spp, yr, sep="_")]] <- tibble(
        Site = s, Year = yr, Species = spp,
        EVI_SOS_base = NA_real_, EVI_EOS_base = NA_real_,
        EVI_SOS_cal = NA_real_, EVI_EOS_cal = NA_real_,
        fit_failed = TRUE, fail_reason = "Missing thresholds"
      )
      next
    }
    
    thresh_sos_base <- thresh_sy$thresh_sos_base[1]
    thresh_eos_base <- thresh_sy$thresh_eos_base[1]
    thresh_sos_cal <- thresh_sy$thresh_sos_cal[1]
    thresh_eos_cal <- thresh_sy$thresh_eos_cal[1]
    
    # Construct continuous sequence and apply Weighted Whittaker (ptw::whit2)
    min_doy <- min(df_sy$DOY_cont, na.rm = TRUE)
    max_doy <- max(df_sy$DOY_cont, na.rm = TRUE)
    
    smooth_df <- tibble(DOY_cont = seq(min_doy, max_doy)) %>%
      left_join(df_sy %>% select(DOY_cont, mean_EVI), by = "DOY_cont") %>%
      mutate(
        w = ifelse(is.na(mean_EVI), 0, 1),
        y = replace_na(mean_EVI, 0),
        fitted = ptw::whit2(y, lambda = TARGET_WHITTAKER_LAMBDA, w = w)
      )
    
    # Identify Crossings
    get_crossing <- function(smooth_data, min_doy, max_doy, thresh, type) {
      cross_df <- smooth_data %>% 
        filter(between(DOY_cont, min_doy, max_doy)) %>%
        mutate(prev_fitted = lag(fitted), prev_DOY = lag(DOY_cont)) %>%
        filter(!is.na(prev_fitted))
        
      if(type == "sos") {
        cross_df <- cross_df %>% filter(prev_fitted < thresh, fitted >= thresh)
      } else {
        cross_df <- cross_df %>% filter(prev_fitted > thresh, fitted <= thresh)
      }
      
      if(nrow(cross_df) > 0) {
        row <- cross_df[1,]
        return(row$prev_DOY + (thresh - row$prev_fitted) / (row$fitted - row$prev_fitted))
      }
      return(NA_real_)
    }
    
    sos_base_val <- get_crossing(smooth_df, SPRING_MIN_DOY, SPRING_MAX_DOY, thresh_sos_base, "sos")
    eos_base_val <- get_crossing(smooth_df, AUTUMN_MIN_DOY, AUTUMN_MAX_DOY, thresh_eos_base, "eos")
    
    sos_cal_val <- get_crossing(smooth_df, SPRING_MIN_DOY, SPRING_MAX_DOY, thresh_sos_cal, "sos")
    eos_cal_val <- get_crossing(smooth_df, AUTUMN_MIN_DOY, AUTUMN_MAX_DOY, thresh_eos_cal, "eos")
    
    # Fail flags if missing
    failed <- is.na(sos_base_val) && is.na(eos_base_val)
    reason <- if(is.na(sos_base_val) && is.na(eos_base_val)) "Missing base SOS and EOS" else NA_character_
    
    results[[paste(s, spp, yr, sep="_")]] <- tibble(
      Site = s, Year = yr, Species = spp,
      EVI_SOS_base = sos_base_val, EVI_EOS_base = eos_base_val,
      EVI_SOS_cal = sos_cal_val, EVI_EOS_cal = eos_cal_val,
      fit_failed = failed, fail_reason = reason
    )
    
    # Save the smoothed curve for QA local RMSE and plotting
    smooth_df$Site <- s
    smooth_df$Species <- spp
    smooth_df$Year <- yr
    fit_diagnostics[[paste(s, spp, yr, sep="_")]] <- smooth_df
  }
}

# Bind and save
all_results <- bind_rows(results)
fwrite(all_results, file.path(PHENOLOGY_DIR, "evi_whittaker_phenology.csv"))

all_fits <- bind_rows(fit_diagnostics)
fwrite(all_fits, file.path(PHENOLOGY_DIR, "evi_whittaker_fits.csv"))

n_tot <- nrow(all_results)
n_fail <- sum(all_results$fit_failed)

message(sprintf("\nProcessed %d Site-Years. Failed crossings: %d", n_tot, n_fail))
if(n_fail > 0) {
  print(all_results %>% filter(fit_failed) %>% select(Site, Year, fail_reason))
}
