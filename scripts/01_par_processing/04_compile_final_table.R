# ==============================================================================
# STEP 4: Compile Final Calibration Table
# ==============================================================================
library(tidyverse)
library(data.table)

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

# 1. Load Phenology
pheno_file <- file.path(PHENOLOGY_DIR, "phenology_all.csv")
if (!file.exists(pheno_file)) {
  stop("Phenology results not found. Please run Step 3 first.")
}

df <- fread(pheno_file)

# 2. Format output
final_table <- df %>%
  select(
    Year, Site,
    PAR_SOS, PAR_EOS,
    SOS_QA, EOS_QA,
    RMSE_SOS, RMSE_EOS,
    Cov_SOS, Cov_EOS,
    Bound_SOS, Bound_EOS,
    fit_failed, n_converged
  ) %>%
  arrange(Year, Site)

# 3. Save
out_file <- file.path(DATA_DIR, "PAR_final.csv")
fwrite(final_table, out_file)

message(sprintf("Final PAR Calibration Table compiled and saved to:\n%s", out_file))
message(sprintf("Total Records: %d", nrow(final_table)))
