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

message("=== Step 4: Generate QA ===")

# Load data
ts_all <- as_tibble(fread(file.path(PROC_DIR, "EVI_unsmoothed_filtered_all_years.csv")))
pheno <- as_tibble(fread(file.path(PHENOLOGY_DIR, "evi_whittaker_phenology.csv")))
fits <- as_tibble(fread(file.path(PHENOLOGY_DIR, "evi_whittaker_fits.csv")))

qa_list <- list()

for (i in 1:nrow(pheno)) {
  row <- pheno[i,]
  
  s <- row$Site
  yr <- row$Year
  spp <- row$Species
  
  df_obs <- ts_all %>% filter(Site == s, Year == yr, Species == spp, flag_final_keep == TRUE)
  df_fit <- fits %>% filter(Site == s, Year == yr, Species == spp)
  
  # Point bracket check function
  check_point_qa <- function(val, window) {
    if (is.na(val)) return(0)
    pts <- df_obs %>% filter(DOY_cont >= (val - window) & DOY_cont <= (val + window))
    if (nrow(pts) == 0) return(0)
    if (any(pts$DOY_cont < val) && any(pts$DOY_cont > val)) return(2)
    return(1)
  }
  
  qa_p_sos_base <- check_point_qa(row$EVI_SOS_base, POINT_QA_WINDOW_DAYS)
  qa_p_eos_base <- check_point_qa(row$EVI_EOS_base, POINT_QA_WINDOW_DAYS)
  qa_p_sos_cal <- check_point_qa(row$EVI_SOS_cal, POINT_QA_WINDOW_DAYS)
  qa_p_eos_cal <- check_point_qa(row$EVI_EOS_cal, POINT_QA_WINDOW_DAYS)
  
  # Curve RMSE check function
  check_curve_qa <- function(val, window) {
    if (is.na(val)) return(list(qa = 0, rmse = NA_real_))
    pts <- df_obs %>% filter(DOY_cont >= (val - window) & DOY_cont <= (val + window))
    if (nrow(pts) == 0) return(list(qa = 0, rmse = NA_real_))
    
    # join with fit to get predicted values
    pts_fit <- pts %>% inner_join(df_fit %>% select(DOY_cont, fitted), by = "DOY_cont")
    if (nrow(pts_fit) == 0) return(list(qa = 0, rmse = NA_real_))
    
    rmse <- sqrt(mean((pts_fit$mean_EVI - pts_fit$fitted)^2))
    
    qa <- 0
    if (rmse <= QA_RMSE_QA1) { qa <- 2 }
    else if (rmse <= QA_RMSE_QA0) { qa <- 1 }
    
    list(qa = qa, rmse = rmse)
  }
  
  sos_base_curve_res <- check_curve_qa(row$EVI_SOS_base, RMSE_WINDOW_DAYS)
  eos_base_curve_res <- check_curve_qa(row$EVI_EOS_base, RMSE_WINDOW_DAYS)
  sos_cal_curve_res <- check_curve_qa(row$EVI_SOS_cal, RMSE_WINDOW_DAYS)
  eos_cal_curve_res <- check_curve_qa(row$EVI_EOS_cal, RMSE_WINDOW_DAYS)
  
  final_qa_sos_base <- min(qa_p_sos_base, sos_base_curve_res$qa)
  final_qa_eos_base <- min(qa_p_eos_base, eos_base_curve_res$qa)
  final_qa_sos_cal <- min(qa_p_sos_cal, sos_cal_curve_res$qa)
  final_qa_eos_cal <- min(qa_p_eos_cal, eos_cal_curve_res$qa)
  
  qa_list[[i]] <- row %>% mutate(
    SOS_base_QA = final_qa_sos_base,
    RMSE_SOS_base = sos_base_curve_res$rmse,
    
    EOS_base_QA = final_qa_eos_base,
    RMSE_EOS_base = eos_base_curve_res$rmse,
    
    SOS_cal_QA = final_qa_sos_cal,
    RMSE_SOS_cal = sos_cal_curve_res$rmse,
    
    EOS_cal_QA = final_qa_eos_cal,
    RMSE_EOS_cal = eos_cal_curve_res$rmse
  )
}

qa_table <- bind_rows(qa_list)
fwrite(qa_table, file.path(PHENOLOGY_DIR, "evi_qa_all.csv"))

message(sprintf("QA generated for %d site-years.", nrow(qa_table)))
