# ==============================================================================
# STEP 1: Half-hourly PPFD -> Daily DLI
# ==============================================================================
library(tidyverse)
library(data.table)
library(zoo)

# Locate and source configuration
find_and_source_config <- function() {
  candidates <- c(
    "00_config.R",
    "scripts/01_par_processing/00_config.R",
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

# 1. Load Plot List
site_df <- fread(SITE_LIST)
plots <- site_df$plot_name

message(sprintf("Found %d plots in site list.", length(plots)))

# Process each year
for (year in TARGET_YEARS) {
  message(sprintf("\n--- Processing Year %d ---", year))
  
  dli_all <- tibble()
  
  for (plot_name in plots) {
    # Extract number identifier for merging later (e.g. "020_BE..." -> "20")
    plot_num <- sub("^0+", "", substr(plot_name, 1, 3))
    if (nchar(substr(plot_name, 1, 3)) == 3 && plot_num == "") plot_num <- "0"
    
    file_path <- file.path(PAR_RAW_DIR, plot_name, paste0(year, ".csv"))
    
    if (!file.exists(file_path)) {
      next
    }
    
    df <- as_tibble(fread(file_path))
    par_cols <- grep("PAR", names(df), value = TRUE)
    
    if (!"Time" %in% names(df) || length(par_cols) != 1) {
      next
    }
    
    df <- df %>%
      select(Time, PAR = all_of(par_cols[1])) %>%
      mutate(
        datetime = lubridate::parse_date_time(Time, orders = c("dmy HM", "ymd HMS", "dmy HMS", "ymd HM", "y-m-d H:M:S", "d.m.Y H:M")),
        Date = as.Date(datetime),
        PAR = as.numeric(PAR)
      ) %>%
      group_by(Date) %>%
      summarise(
        # Interpolate missing 30-min values internal to the day (rule = 1).
        PAR_interp = list(if(sum(!is.na(PAR)) >= 2) zoo::na.approx(PAR, na.rm = FALSE, rule = 1) else PAR),
        .groups = 'drop'
      ) %>%
      rowwise() %>%
      mutate(
        mean_par = mean(unlist(PAR_interp), na.rm = TRUE),
        DLI = mean_par * 48 * 1800 / 1e6
      ) %>%
      ungroup() %>%
      select(Date, DLI) %>%
      drop_na(DLI) %>%
      mutate(Number = as.character(plot_num))
    
    dli_all <- bind_rows(dli_all, df)
  }
  
  if (nrow(dli_all) > 0) {
    dli_wide <- dli_all %>%
      mutate(days = format(Date, "%m-%d")) %>%
      select(days, Number, DLI) %>%
      pivot_wider(names_from = Number, values_from = DLI)
      
    out_file <- file.path(DLI_DIR, paste0("DLI_", year, ".csv"))
    fwrite(dli_wide, out_file, sep = ";", na = "NaN")
    message(sprintf("Saved %s (N_sites = %d, N_days = %d)", out_file, ncol(dli_wide)-1, nrow(dli_wide)))
  } else {
    message(sprintf("No valid data found for %d", year))
  }
}
