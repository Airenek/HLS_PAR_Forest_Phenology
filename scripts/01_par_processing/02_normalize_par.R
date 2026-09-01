# ==============================================================================
# STEP 2: Irradiation QC and Normalisation
# ==============================================================================
library(tidyverse)
library(data.table)
library(lubridate)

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

site_df <- fread(SITE_LIST)
plots <- site_df$plot_name

# 1. Load CAMS irradiation
message("Loading irradiation data...")
irradiation <- tibble()
for (plot_name in plots) {
  file_path <- file.path(IRRADIATION_DIR, paste0(plot_name, ".csv"))
  
  if (file.exists(file_path)) {
    # Extract number for joining
    plot_num <- sub("^0+", "", substr(plot_name, 1, 3))
    if (nchar(substr(plot_name, 1, 3)) == 3 && plot_num == "") plot_num <- "0"
    
    irr_df <- as_tibble(fread(file_path, skip = 42))
    
    obs_col <- grep("Observation", names(irr_df), value = TRUE)[1]
    clear_col <- grep("Clear.*GHI", names(irr_df), value = TRUE)[1]
    
    if (!is.na(obs_col) && !is.na(clear_col) && "GHI" %in% names(irr_df) && "Reliability" %in% names(irr_df)) {
      irr_df <- irr_df %>%
        mutate(
          Date = ymd(substr(.data[[obs_col]], 1, 10)),
          Number = as.character(plot_num)
        ) %>%
        select(Date, Number, GHI, Clear.sky.GHI = all_of(clear_col), Reliability) %>%
        mutate(
          CSI = GHI / Clear.sky.GHI,
          flag_csi_valid = (CSI >= CSI_THRESHOLD)
        )
      
      irradiation <- bind_rows(irradiation, irr_df)
    }
  }
}

# 2. Process each year
for (year in TARGET_YEARS) {
  message(sprintf("\n--- Normalising Year %d ---", year))
  
  dli_file <- file.path(DLI_DIR, paste0("DLI_", year, ".csv"))
  if (!file.exists(dli_file)) next
  
  daily_dli <- as_tibble(fread(dli_file, header = TRUE)) %>%
    mutate(Date = ymd(paste(year, days, sep = "-")), .before = 1) %>%
    pivot_longer(cols = -(1:2), names_to = "Number", values_to = "DLI") %>%
    mutate(
      DLI = as.numeric(DLI),
      DLI = na_if(DLI, NaN),
      Number = as.character(Number)
    ) %>%
    select(Date, Number, DLI) %>%
    drop_na(DLI)
    
  # Join and calculate
  joined <- left_join(daily_dli, irradiation, by = c("Number", "Date")) %>%
    drop_na(GHI) %>%
    mutate(
      incident_PAR_mol = GHI * 0.0036 * 0.48 * 4.57,
      PAR_fraction = DLI / incident_PAR_mol,
      normPAR = 1 - PAR_fraction
    )
    
  # Some basic reporting
  n_total <- nrow(joined)
  n_invalid <- sum(!joined$flag_csi_valid, na.rm = TRUE)
  
  message(sprintf("Total DLI-GHI matches: %d", n_total))
  message(sprintf("Days removed by CSI filter (for fitting): %d (%.1f%%)", n_invalid, (n_invalid/n_total)*100))
  
  # Save to wide format
  out_file <- file.path(NORMPAR_DIR, paste0("normPAR_", year, ".csv"))
  fwrite(joined, out_file)
  message("Saved ", out_file)
}
