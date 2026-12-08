# ==============================================================================
# STEP 5: Compile Final EVI Table (V3 COMMON SPRING AMPLITUDE 50% METHOD)
# ==============================================================================
source(file.path("scripts", "extraction", "02_EVI_processing", "00_config.R"))
library(tidyverse)
library(data.table)

message(sprintf("=== Step 5: Compile Final EVI Table (%s) ===", toupper(RUN_MODE)))

evi_qa <- as_tibble(fread(file.path(PHENOLOGY_DIR, "evi_qa_all.csv")))

final_table <- evi_qa %>%
  select(
    Site = Site,
    Year = Year,
    Species = Species,
    
    EVI_SOS_base = EVI_SOS_base,
    EVI_EOS_base = EVI_EOS_base,
    EVI_SOS_cal = EVI_SOS_cal,
    EVI_EOS_cal = EVI_EOS_cal,
    
    SOS_base_QA = SOS_base_QA,
    EOS_base_QA = EOS_base_QA,
    SOS_cal_QA = SOS_cal_QA,
    EOS_cal_QA = EOS_cal_QA,
    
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
