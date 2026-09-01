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

message("=== Step 5: Compile Final Table ===")

evi_qa <- as_tibble(fread(file.path(PHENOLOGY_DIR, "evi_qa_all.csv")))

final_table <- evi_qa %>%
  select(
    # Core metadata
    Site = Site,
    Year = Year,
    Species = Species,
    
    # Phenodates
    EVI_SOS_base = EVI_SOS_base,
    EVI_EOS_base = EVI_EOS_base,
    EVI_SOS_cal = EVI_SOS_cal,
    EVI_EOS_cal = EVI_EOS_cal,
    
    # QA
    SOS_base_QA = SOS_base_QA,
    EOS_base_QA = EOS_base_QA,
    SOS_cal_QA = SOS_cal_QA,
    EOS_cal_QA = EOS_cal_QA,
    
    # Fitting status
    fit_failed = fit_failed,
    fail_reason = fail_reason
  )

out_file <- file.path(DATA_DIR, "EVI_final.csv")
fwrite(final_table, out_file)

message("Final EVI Table compiled and saved to:")
message(out_file)
message(sprintf("Total Records: %d", nrow(final_table)))

cat("SOS Base QA Distribution:\n")
print(table(final_table$SOS_base_QA, useNA = "always"))
cat("\nEOS Base QA Distribution:\n")
print(table(final_table$EOS_base_QA, useNA = "always"))
cat("\nSOS Cal QA Distribution:\n")
print(table(final_table$SOS_cal_QA, useNA = "always"))
cat("\nEOS Cal QA Distribution:\n")
print(table(final_table$EOS_cal_QA, useNA = "always"))
