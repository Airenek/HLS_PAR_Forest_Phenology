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
library(lubridate)

message("=== Step 2: Prepare Unsmoothed EVI Time Series ===")

# 1. Load long-term reference and raw data
longterm_ref <- as_tibble(fread(file.path(REF_DIR, "longterm_reference.csv")))

hls_raw <- as_tibble(fread(RAW_HLS_FILE))
if("point_id" %in% names(hls_raw)) {
  hls <- hls_raw %>%
    mutate(date = as.Date(date, format = "%Y-%m-%d"),
           DOY = yday(date)) %>%
    left_join(as_tibble(fread(METADATA_FILE)) %>% select(plot_ID, plot_name, spp_abb), by = c("point_id" = "plot_ID"))
} else {
  hls <- hls_raw %>%
    mutate(date = as.Date(date, format = "%Y-%m-%d"),
           DOY = yday(date),
           plot_name = site,
           spp_abb = species)
}

hls <- hls %>%
  mutate(
    spp_abb = case_when(
      spp_abb %in% c("buk", "BE") ~ "BE",
      spp_abb %in% c("dub", "OK") ~ "OK",
      TRUE ~ spp_abb
    )
  )

all_years <- TARGET_YEARS

sites_spp <- longterm_ref %>% select(plot_name, spp_abb) %>% distinct()
results_all <- list()

for (i in seq_len(nrow(sites_spp))) {
  site_name <- sites_spp$plot_name[i]
  spp <- sites_spp$spp_abb[i]
  
  single_ref <- longterm_ref %>%
    filter(plot_name == site_name, spp_abb == spp) %>%
    select(DOY, hampel_whitt, upper_buffer, lower_buffer)
  
  if (nrow(single_ref) == 0) next
  
  for (yr in all_years) {
    # Extract phenomenological year (Nov previous year to Mar next year)
    start_date <- as.Date(paste0(yr - 1, "-11-01"))
    end_date <- as.Date(paste0(yr + 1, "-03-31"))
    
    current <- hls %>%
      filter(plot_name == site_name & spp_abb == spp & between(date, start_date, end_date))
    
    if (nrow(current) == 0) next
    
    # 2. Daily means and envelope filtering
    current_agg <- current %>%
      group_by(date) %>%
      summarise(mean_EVI = mean(EVI, na.rm = TRUE), DOY = first(DOY), .groups = "drop") %>%
      left_join(single_ref, by = "DOY") %>%
      mutate(
        flag_in_envelope = between(mean_EVI, lower_buffer, upper_buffer),
        DOY_cont = as.numeric(date - as.Date(paste0(yr, "-01-01"))) + 1
      ) %>%
      arrange(DOY_cont)
      
    # 3. Stage 2: Apply Hampel outlier removal on points inside the envelope
    current_agg <- current_agg %>%
      mutate(
        flag_hampel_outlier = FALSE,
        flag_spike_outlier = FALSE,
        flag_final_keep = FALSE
      )
      
    in_env <- which(current_agg$flag_in_envelope)
    
    if (length(in_env) >= 10) {
      hampel_mask <- tryCatch({
        h <- pracma::hampel(current_agg$mean_EVI[in_env], k = HAMPEL_K, t0 = HAMPEL_T0)
        h$ind
      }, error = function(e) { NULL })
      
      if (!is.null(hampel_mask)) {
        current_agg$flag_hampel_outlier[in_env[hampel_mask]] <- TRUE
      }
    }
    
    # 4. Stage 3: Apply Local Neighbor Spike Filter (TIMESAT rule) on points surviving Stage 2
    survived_step2 <- which(current_agg$flag_in_envelope & !current_agg$flag_hampel_outlier)
    n_surv <- length(survived_step2)
    
    if (n_surv >= 3) {
      vals_s <- current_agg$mean_EVI[survived_step2]
      doys_s <- current_agg$DOY_cont[survived_step2]
      max_gap <- if (exists("SPIKE_MAX_GAP_DAYS")) SPIKE_MAX_GAP_DAYS else 35
      spike_thresh <- if (exists("SPIKE_THRESHOLD")) SPIKE_THRESHOLD else 0.10
      
      for (j in 2:(n_surv - 1)) {
        t_p <- doys_s[j - 1]
        t_c <- doys_s[j]
        t_n <- doys_s[j + 1]
        y_p <- vals_s[j - 1]
        y_c <- vals_s[j]
        y_n <- vals_s[j + 1]
        
        dt <- t_n - t_p
        
        if (dt <= max_gap) {
          # Upward spike: must be strictly higher than both neighbors
          is_upward_extremum <- (y_c > y_p) && (y_c > y_n)
          # Downward dip: must be strictly lower than both neighbors
          is_downward_extremum <- (y_c < y_p) && (y_c < y_n)
          
          if (is_upward_extremum || is_downward_extremum) {
            y_interp <- y_p + (y_n - y_p) * (t_c - t_p) / dt
            dev <- y_c - y_interp
            
            if (abs(dev) > spike_thresh) {
              current_agg$flag_spike_outlier[survived_step2[j]] <- TRUE
            }
          }
        }
      }
    }
    
    # Final keep: inside envelope & not Hampel outlier & not spike outlier
    current_agg$flag_final_keep <- current_agg$flag_in_envelope & 
                                  !current_agg$flag_hampel_outlier & 
                                  !current_agg$flag_spike_outlier
    
    # Final cleanup for output (keeping all records)
    final_site_yr <- current_agg %>%
      mutate(
        Year = yr, 
        Site = as.character(suppressWarnings(as.numeric(substr(site_name, 1, 3)))),
        Site = ifelse(is.na(Site), site_name, Site),
        Species = spp
      ) %>%
      select(Site, Year, Species, date, DOY, DOY_cont, mean_EVI, upper_buffer, lower_buffer, 
             flag_in_envelope, flag_hampel_outlier, flag_spike_outlier, flag_final_keep)
      
    results_all[[paste(site_name, spp, yr, sep="_")]] <- final_site_yr
  }
}

final_ts <- bind_rows(results_all)
out_path <- file.path(PROC_DIR, "EVI_unsmoothed_filtered_all_years.csv")
fwrite(final_ts, out_path)

message(sprintf("Processed %d site-years.", length(results_all)))
message("Filtered unsmoothed time series saved to: ", out_path)
