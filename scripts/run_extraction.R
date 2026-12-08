
args <- commandArgs(trailingOnly=TRUE)
mode <- Sys.getenv("EXTRACTION_MODE",unset=if(length(args)) args[[1]] else "all")
stopifnot(file.exists("scripts/extraction/01_PAR_processing/00_config.R"))
options(warn=1)
steps <- list(
  par=c("01_integrate_dli.R","02_normalize_par.R","03_fit_phenology_and_qa.R","04_compile_final_table.R"),
  evi=c("01_build_longterm_reference.R","02_prepare_evi_timeseries.R","03_fit_whittaker_phenology.R","04_generate_evi_qa.R","05_compile_final_table.R")
)
run_one <- function(path, run_mode) {
  cat("\n---",format(Sys.time()),run_mode,path,"---\n")
  Sys.setenv(RUN_MODE=run_mode)
  if(exists("RUN_MODE", envir=.GlobalEnv, inherits=FALSE)) rm("RUN_MODE", envir=.GlobalEnv)
  sys.source(path, envir=.GlobalEnv)
}
if(mode %in% c("all","calibration","par")) for(x in steps$par) run_one(file.path("scripts/extraction/01_PAR_processing",x),"calibration")
evi_modes <- if (mode == "calibration") c("calibration") else c("calibration","validation")
if(mode %in% c("all","calibration","evi")) for(m in evi_modes) for(x in steps$evi) run_one(file.path("scripts/extraction/02_EVI_processing",x),m)
cat("\nExtraction finished:",format(Sys.time()),"\n")


