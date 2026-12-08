# ==============================================================================
# MASTER PIPELINE RUNNER (FULL RAW-DATA WORKFLOW) - HLS_PAR_Forest_Phenology
# ==============================================================================
# Executes the complete raw-data workflow when all restricted and external
# inputs are present in data/raw_inputs/ (DendroNetwork 30-min PAR, CAMS GHI,
# HLS EVI, and CHMI visual phenology records + coords.csv).
#
# Usage:
#   Rscript run_pipeline.R
#   Rscript run_pipeline.R --analysis-only
# ==============================================================================

.write_table_s1_site_characteristics <- function() {
  paired <- data.table::fread("data/analysis/all_paired_records.csv")
  plots <- data.table::fread("data/raw_inputs/DendroNetwork_plot_list.csv", sep = ";")
  paired_ids <- sort(unique(as.integer(paired$Site)))
  sub_plots <- plots[as.integer(plots$plot_ID) %in% paired_ids, ]
  sub_plots <- sub_plots[order(as.integer(sub_plots$plot_ID)), ]
  out <- data.frame(
    Site_ID = as.integer(sub_plots$plot_ID),
    Species_group = ifelse(sub_plots$spp_abb == "BE", "Beech", "Oak"),
    Latitude_N = as.numeric(sub_plots$latitude),
    Longitude_E = as.numeric(sub_plots$longitude),
    Elevation_m_asl = as.numeric(sub_plots$altitude),
    Recorded_stand_age_years = as.numeric(sub_plots$age),
    Slope_deg = as.numeric(sub_plots$slope),
    Aspect_deg = as.numeric(sub_plots$aspect),
    stringsAsFactors = FALSE
  )
  dir.create("tables/supporting", recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(out, "tables/supporting/table_S1_site_characteristics.csv")
  cat("GENERATED tables/supporting/table_S1_site_characteristics.csv rows:", nrow(out), "\n")
}

.run_pipeline <- function() {
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f)) setwd(dirname(normalizePath(sub("^--file=", "", f[[1]]), winslash = "/")))
  stopifnot(file.exists("scripts/analysis.R"), dir.exists("data/raw_inputs"))
  mode <- if ("--analysis-only" %in% commandArgs(trailingOnly = TRUE)) "analysis" else "full"

  suppressPackageStartupMessages({
    library(tidyverse)
    library(data.table)
    library(lme4)
    library(lmerTest)
    library(patchwork)
  })
  dir.create("logs", showWarnings = FALSE)
  log <- file.path("logs", paste0("pipeline_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))
  sink(log, split = TRUE)
  on.exit(sink(), add = TRUE)

  cat("HLS-PAR Forest Phenology (v2.0.0) - Full Raw-Data Workflow\n")
  cat("Root:", getwd(), "\nMode:", mode, "\n")
  source("scripts/path_guard.R", local = .GlobalEnv)

  run <- function(path, isolated = FALSE) {
    .assert_local(path)
    cat("\nSTEP", path, format(Sys.time()), "\n")
    t0 <- proc.time()[3]
    tryCatch(
      sys.source(path, envir = if (isolated) new.env(parent = .GlobalEnv) else .GlobalEnv),
      error = function(e) { cat("FAILED:", conditionMessage(e), "\n"); stop(e) }
    )
    cat("FINISHED", path, "seconds:", proc.time()[3] - t0, "\n")
  }

  if (mode == "full") {
    req_raw <- c("data/raw_inputs/DendroNetwork_plot_list.csv",
                 "data/raw_inputs/HLS_EVI_sites_all.csv",
                 "data/raw_inputs/HLS_EVI_validation.csv",
                 "data/raw_inputs/coords.csv",
                 "data/raw_inputs/from_chmu/Buk_lesni.csv",
                 "data/raw_inputs/from_chmu/Dub_letni.csv")
    miss <- req_raw[!file.exists(req_raw)]
    if (length(miss) > 0) {
      stop("Missing full raw input(s): ", paste(miss, collapse = ", "),
           "\nSee README.md and data/README.md for acquisition & access instructions, or use run_demo.R / run_published_analysis.R.")
    }
    Sys.setenv(EXTRACTION_MODE = "all")
    run("scripts/run_extraction.R")
    for (s in sort(list.files("scripts/benchmark", pattern = "[.]R$", full.names = TRUE))) run(s, isolated = TRUE)
  }

  run("scripts/analysis.R")
  run("scripts/year_controlled.R", isolated = TRUE)
  .write_table_s1_site_characteristics()

  run("diagnostics/fixed_reference_2023_2025/run_analysis.R", isolated = TRUE)
  run("diagnostics/evi_amplitude_reference_assessment/scripts/run_all.R", isolated = TRUE)
  run("scripts/manuscript_figures/prepare_data.R", isolated = TRUE)

  for (plot_script in sort(setdiff(
    list.files("scripts/manuscript_figures/main", pattern = "[.]R$", full.names = TRUE),
    "scripts/manuscript_figures/main/common_main.R"
  ))) {
    run(plot_script, isolated = TRUE)
  }

  for (supp_r in c("export_table_S4_bootstrap_ci.R", "plot_figure_S1.R", "plot_figure_S2.R", "plot_figure_S3.R")) {
    run(file.path("scripts/supplementary", supp_r), isolated = TRUE)
  }

  py_bin <- Sys.which("python3")
  if (!nzchar(py_bin)) py_bin <- Sys.which("python")
  if (nzchar(py_bin) && file.exists("scripts/supplementary/build_supplementary_tables.py")) {
    cat("\nSTEP scripts/supplementary/build_supplementary_tables.py", format(Sys.time()), "\n")
    st <- system2(py_bin, c("scripts/supplementary/build_supplementary_tables.py", "--root", "."))
    if (st != 0L) {
      warning("build_supplementary_tables.py exited with status ", st,
              " (check Python packages lxml/openpyxl or archived diagnostic inputs).")
    }
  } else {
    cat("\n[INFO] Python executable not found; skipping optional build_supplementary_tables.py.\n")
  }

  run("scripts/validate.R")

  cat("\nPIPELINE SUCCESS", format(Sys.time()), "\n")
  writeLines(log, "logs/latest_pipeline.txt")
}

.run_pipeline()
