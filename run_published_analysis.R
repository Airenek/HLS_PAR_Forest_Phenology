# ==============================================================================
# PUBLISHED ANALYSIS RUNNER - HLS_PAR_Forest_Phenology (v2.0.0)
# ==============================================================================
# Reproduces supported manuscript analyses, statistical tables, out-of-site
# M3 transfer benchmarks, EVI amplitude-reference assessments (V0-V5), and
# figures from the public Zenodo v2 dataset (either the 6-file archive with
# reproduction_bundle.zip or an unpacked bundle directory) inside a persistent,
# isolated output directory.
#
# Usage:
#   Rscript run_published_analysis.R --zenodo-dir /path/to/zenodo_v2
#   Rscript run_published_analysis.R --zenodo-dir /path/to/zenodo_v2 --outdir ./my_run
#   Rscript run_published_analysis.R --zenodo-dir /path/to/zenodo_v2 --run-nested-loso
# ==============================================================================

.resolve_repo_root <- function() {
  f_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", f_arg[1]), winslash = "/", mustWork = TRUE)))
  }
  if (file.exists("scripts/analysis.R")) {
    return(normalizePath(getwd(), winslash = "/", mustWork = TRUE))
  }
  stop("Cannot locate repository root. Run Rscript from the repository root.")
}

.parse_arg <- function(flag, default = NULL) {
  args <- commandArgs(trailingOnly = TRUE)
  eq <- grep(paste0("^", flag, "="), args, value = TRUE)
  if (length(eq) > 0) return(sub(paste0("^", flag, "="), "", eq[1]))
  idx <- match(flag, args)
  if (!is.na(idx) && idx < length(args)) return(args[idx + 1L])
  default
}

.has_flag <- function(flag) {
  flag %in% commandArgs(trailingOnly = TRUE)
}

.norm_key <- function(p) {
  sub("/+$", "", tolower(normalizePath(p, winslash = "/", mustWork = FALSE)))
}

.is_same_or_within <- function(path_a, path_b) {
  a <- .norm_key(path_a)
  b <- .norm_key(path_b)
  a == b || startsWith(a, paste0(b, "/"))
}

.validate_and_prepare_outdir <- function(outdir_arg, default_base, default_prefix, protected_roots) {
  target <- if (!is.null(outdir_arg) && nzchar(outdir_arg)) {
    abs_t <- normalizePath(outdir_arg, winslash = "/", mustWork = FALSE)
    if (file.exists(abs_t) && !dir.exists(abs_t)) {
      stop("--outdir exists as a file, not a directory: ", abs_t)
    }
    if (dir.exists(abs_t) && length(list.files(abs_t, all.files = TRUE, no.. = TRUE)) > 0L) {
      stop("--outdir already exists and is non-empty: ", abs_t,
           "\nProvide a new or empty output directory to prevent overwriting existing files.")
    }
    abs_t
  } else {
    stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
    cand <- file.path(default_base, paste0(default_prefix, "_", stamp))
    idx <- 1L
    while (file.exists(cand)) {
      cand <- file.path(default_base, sprintf("%s_%s_%02d", default_prefix, stamp, idx))
      idx <- idx + 1L
    }
    normalizePath(cand, winslash = "/", mustWork = FALSE)
  }

  for (nm in names(protected_roots)) {
    p <- protected_roots[[nm]]
    if (is.null(p) || !dir.exists(p)) next
    if (nm == "repo_root") {
      if (.norm_key(target) == .norm_key(p) || .is_same_or_within(p, target)) {
        stop("Unsafe --outdir: cannot target repository root or an ancestor directory: ", target)
      }
    } else if (.is_same_or_within(target, p) || .is_same_or_within(p, target)) {
      stop("Unsafe --outdir: ", target, " overlaps protected directory ", p)
    }
  }

  ok <- dir.create(target, recursive = TRUE, showWarnings = FALSE)
  if (!ok && !dir.exists(target)) stop("Failed to create output directory: ", target)
  normalizePath(target, winslash = "/", mustWork = TRUE)
}

.copy_tree <- function(src, dst) {
  dir.create(dst, recursive = TRUE, showWarnings = FALSE)
  files <- list.files(src, full.names = TRUE, recursive = TRUE, all.files = FALSE)
  src_norm <- normalizePath(src, winslash = "/", mustWork = TRUE)
  for (f in files) {
    f_norm <- normalizePath(f, winslash = "/", mustWork = TRUE)
    rel <- substring(f_norm, nchar(src_norm) + 2L)
    tgt <- file.path(dst, rel)
    dir.create(dirname(tgt), recursive = TRUE, showWarnings = FALSE)
    ok <- file.copy(f, tgt, overwrite = TRUE)
    if (!ok) stop("Failed copying file: ", f)
  }
}

run_published <- function() {
  repo_root <- .resolve_repo_root()

  # Locate Zenodo v2 directory
  zen_arg <- .parse_arg("--zenodo-dir", NULL)
  if (is.null(zen_arg)) {
    for (cand in c(file.path(dirname(repo_root), "zenodo_v2"), file.path(repo_root, "zenodo_v2"))) {
      if (dir.exists(cand) && file.exists(file.path(cand, "EVI_phenodates.csv"))) {
        zen_arg <- cand
        break
      }
    }
  }
  if (is.null(zen_arg) || !dir.exists(zen_arg)) {
    stop("Zenodo v2 dataset directory not found. Supply --zenodo-dir /path/to/zenodo_v2")
  }
  zen_dir <- normalizePath(zen_arg, winslash = "/", mustWork = TRUE)

  req_top <- c("site_metadata.csv", "EVI_phenodates.csv", "PAR_phenodates.csv")
  miss_top <- req_top[!file.exists(file.path(zen_dir, req_top))]
  if (length(miss_top) > 0) {
    stop("Zenodo v2 directory missing required core CSV file(s): ", paste(miss_top, collapse = ", "))
  }

  has_bundle_zip <- file.exists(file.path(zen_dir, "reproduction_bundle.zip"))
  has_unpacked_bundle <- file.exists(file.path(zen_dir, "derived_evi_intermediates.zip")) &&
    dir.exists(file.path(zen_dir, "analytical_data"))
  if (!has_bundle_zip && !has_unpacked_bundle) {
    stop(
      "Zenodo v2 directory must contain either reproduction_bundle.zip or unpacked bundle folders ",
      "(derived_evi_intermediates.zip, analytical_data/, etc.)."
    )
  }

  req_pkgs <- c("tidyverse", "data.table", "lme4", "lmerTest", "MuMIn", "broom.mixed",
                "patchwork", "pracma", "minpack.lm", "lubridate", "zoo", "ragg",
                "showtext", "sysfonts", "systemfonts", "jsonlite", "sf", "tmap", "rnaturalearth")
  missing_pkgs <- req_pkgs[!vapply(req_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0) {
    stop(
      "Missing required R package(s): ", paste(missing_pkgs, collapse = ", "),
      "\nInstall via install.packages(c(", paste(sprintf('"%s"', missing_pkgs), collapse = ", "), "))."
    )
  }

  protected <- list(
    repo_root     = repo_root,
    zen_dir       = zen_dir,
    scripts       = file.path(repo_root, "scripts"),
    diagnostics   = file.path(repo_root, "diagnostics"),
    demo_data     = file.path(repo_root, "demo_data"),
    data          = file.path(repo_root, "data"),
    documentation = file.path(repo_root, "documentation"),
    tests         = file.path(repo_root, "tests")
  )
  outdir_arg <- .parse_arg("--outdir", NULL)
  workdir <- .validate_and_prepare_outdir(
    outdir_arg = outdir_arg,
    default_base = file.path(repo_root, "published_run"),
    default_prefix = "run",
    protected_roots = protected
  )

  # Resolve bundle root: extract reproduction_bundle.zip if present; else use unpacked zen_dir
  bundle_dir <- if (has_bundle_zip) {
    staged <- file.path(workdir, "_staged_zenodo_bundle")
    dir.create(staged, recursive = TRUE, showWarnings = FALSE)
    unzip(file.path(zen_dir, "reproduction_bundle.zip"), exdir = staged)
    staged
  } else {
    zen_dir
  }

  req_bundle <- c(
    "derived_evi_intermediates.zip",
    "analytical_data/par_double_logistic_parameters.csv",
    "model_evaluation/nested_predictions_qa2.csv",
    "model_evaluation/outer_fold_model_selection_qa2.csv",
    "sensitivity_analysis/par_transformations_phenology.csv",
    "sensitivity_analysis/sza_slope_bound_site_years.csv",
    "sensitivity_analysis/fixed_reference_comparison.csv",
    "figure_data/ground_positioning.csv",
    "figure_data/ground_progression_base_evi.csv",
    "figure_data/ecological_positioning_intervals.csv",
    "figure_data/ground_anomaly_correspondence.csv"
  )
  miss_bundle <- req_bundle[!file.exists(file.path(bundle_dir, req_bundle))]
  if (length(miss_bundle) > 0) {
    stop("Zenodo bundle is missing required file(s): ", paste(miss_bundle, collapse = ", "))
  }

  run_nested_loso <- .has_flag("--run-nested-loso")
  skip_evi_amp    <- .has_flag("--skip-evi-amplitude")

  cat("==============================================================================\n")
  cat("HLS-PAR FOREST PHENOLOGY v2.0.0 - PUBLISHED ANALYSIS REPRODUCTION\n")
  cat("==============================================================================\n")
  cat("Repository root    : ", repo_root, "\n", sep = "")
  cat("Zenodo v2 source   : ", zen_dir, if (has_bundle_zip) " (reproduction_bundle.zip)" else " (unpacked)", "\n", sep = "")
  cat("Persistent workdir : ", workdir, "\n", sep = "")
  cat("Run nested LOSO    : ", run_nested_loso, "\n\n", sep = "")

  suppressPackageStartupMessages({
    library(tidyverse)
    library(data.table)
  })

  # 1. Stage scripts, diagnostics, and Zenodo v2 data into persistent workdir
  .copy_tree(file.path(repo_root, "scripts"), file.path(workdir, "scripts"))
  .copy_tree(file.path(repo_root, "diagnostics"), file.path(workdir, "diagnostics"))
  for (d in c(
    "data/raw_inputs", "data/EVI/calibration", "data/PAR/calibration/phenology",
    "data/analysis", "data/calibration/nested_loso_cv/main", "data/calibration/final_model_transfer",
    "tables/main", "tables/supporting", "figures/for_manuscript/main",
    "supplementary_publication/figures", "supplementary_publication/scripts",
    "diagnostics/figure_6_ecological_positioning", "diagnostics/figure_7_sensitivity/data",
    "diagnostics/fixed_reference_2023_2025/tables", "logs"
  )) {
    dir.create(file.path(workdir, d), recursive = TRUE, showWarnings = FALSE)
  }

  # Stage schema-translated core tables so unmodified analytical scripts run cleanly
  meta_pub <- as_tibble(fread(file.path(zen_dir, "site_metadata.csv")))
  meta_internal <- meta_pub %>%
    transmute(
      plot_ID = Site, plot_name, species, spp_abb,
      latitude, longitude, altitude = elevation
    )
  fwrite(meta_internal, file.path(workdir, "data/raw_inputs/DendroNetwork_plot_list.csv"), sep = ";")

  evi_pub <- as_tibble(fread(file.path(zen_dir, "EVI_phenodates.csv")))
  evi_internal <- evi_pub %>%
    transmute(
      Site, Year, Species,
      EVI_SOS_base = EVI_SOS, EVI_EOS_base = EVI_EOS,
      EVI_SOS_cal  = EVI_SOS, EVI_EOS_cal  = EVI_EOS,
      SOS_base_QA  = SOS_QA,  EOS_base_QA  = EOS_QA,
      SOS_cal_QA   = SOS_QA,  EOS_cal_QA   = EOS_QA,
      fit_failed, fail_reason
    )
  fwrite(evi_internal, file.path(workdir, "data/EVI/calibration/EVI_final.csv"))
  evi_qa_internal <- evi_pub %>%
    transmute(
      Site, Year, Species,
      EVI_SOS_base = EVI_SOS, EVI_EOS_base = EVI_EOS,
      EVI_SOS_cal  = EVI_SOS, EVI_EOS_cal  = EVI_EOS,
      fit_failed, fail_reason,
      SOS_base_QA  = SOS_QA, RMSE_SOS_base = RMSE_SOS,
      EOS_base_QA  = EOS_QA, RMSE_EOS_base = RMSE_EOS,
      SOS_cal_QA   = SOS_QA, RMSE_SOS_cal  = RMSE_SOS,
      EOS_cal_QA   = EOS_QA, RMSE_EOS_cal  = RMSE_EOS
    )

  par_pub <- as_tibble(fread(file.path(zen_dir, "PAR_phenodates.csv")))
  par_internal <- par_pub %>%
    select(Year, Site, PAR_SOS, PAR_EOS, SOS_QA, EOS_QA, RMSE_SOS, RMSE_EOS,
           Cov_SOS, Cov_EOS, Bound_SOS, Bound_EOS, fit_failed, n_converged)
  fwrite(par_internal, file.path(workdir, "data/PAR/calibration/PAR_final.csv"))

  # Unzip derived EVI intermediates
  unzip(file.path(bundle_dir, "derived_evi_intermediates.zip"), exdir = file.path(workdir, "data/EVI/calibration"))
  evi_qa_internal %>% fwrite(file.path(workdir, "data/EVI/calibration/phenology/evi_qa_all.csv"))

  # Copy derived PAR fit parameters & archived nested predictions / sensitivity / aggregate CHMI summaries
  file.copy(file.path(bundle_dir, "analytical_data/par_double_logistic_parameters.csv"),
            file.path(workdir, "data/PAR/calibration/phenology/parameters_all.csv"), overwrite = TRUE)
  file.copy(file.path(bundle_dir, "model_evaluation/nested_predictions_qa2.csv"),
            file.path(workdir, "data/calibration/nested_loso_cv/main/nested_predictions_qa2.csv"), overwrite = TRUE)
  file.copy(file.path(bundle_dir, "model_evaluation/outer_fold_model_selection_qa2.csv"),
            file.path(workdir, "data/calibration/nested_loso_cv/main/outer_fold_model_selection_qa2.csv"), overwrite = TRUE)
  file.copy(file.path(bundle_dir, "sensitivity_analysis/par_transformations_phenology.csv"),
            file.path(workdir, "diagnostics/figure_7_sensitivity/data/par_transformations_phenology.csv"), overwrite = TRUE)
  file.copy(file.path(bundle_dir, "sensitivity_analysis/sza_slope_bound_site_years.csv"),
            file.path(workdir, "diagnostics/figure_7_sensitivity/data/sza_slope_bound_site_years.csv"), overwrite = TRUE)
  file.copy(file.path(bundle_dir, "sensitivity_analysis/fixed_reference_comparison.csv"),
            file.path(workdir, "diagnostics/fixed_reference_2023_2025/tables/comparison.csv"), overwrite = TRUE)
  file.copy(file.path(bundle_dir, "figure_data/ground_positioning.csv"),
            file.path(workdir, "tables/supporting/ground_positioning.csv"), overwrite = TRUE)
  file.copy(file.path(bundle_dir, "figure_data/ground_progression_base_evi.csv"),
            file.path(workdir, "diagnostics/figure_6_ecological_positioning/ground_progression_base_evi.csv"), overwrite = TRUE)
  file.copy(file.path(bundle_dir, "figure_data/ecological_positioning_intervals.csv"),
            file.path(workdir, "diagnostics/figure_6_ecological_positioning/ecological_positioning_intervals.csv"), overwrite = TRUE)
  file.copy(file.path(bundle_dir, "figure_data/ground_anomaly_correspondence.csv"),
            file.path(workdir, "tables/supporting/ground_anomaly_correspondence.csv"), overwrite = TRUE)

  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(workdir)

  source("scripts/path_guard.R", local = .GlobalEnv)
  run_step <- function(path, isolated = FALSE) {
    .assert_local(path)
    cat("\n>>> STEP:", path, format(Sys.time(), "%H:%M:%S"), "\n")
    t0 <- proc.time()[3]
    tryCatch(
      sys.source(path, envir = if (isolated) new.env(parent = .GlobalEnv) else .GlobalEnv),
      error = function(e) stop("Step failed in ", path, ": ", conditionMessage(e))
    )
    cat("<<< DONE:", path, sprintf("(%.1f s)\n", proc.time()[3] - t0))
  }

  # Stage A: Independently recompute all core statistical tables & year-controlled correspondence
  run_step("scripts/analysis.R")
  run_step("scripts/year_controlled.R", isolated = TRUE)

  # Stage B: Out-of-site calibration benchmarks
  run_step("scripts/benchmark/01_all_models_calibration.R", isolated = TRUE)
  if (run_nested_loso) {
    run_step("scripts/benchmark/02_nested_loso_cv_parallel.R", isolated = TRUE)
  } else {
    cat("\n[INFO] Using archived nested LOSO selection/predictions (nested_predictions_qa2.csv & outer_fold_model_selection_qa2.csv).\n")
    cat("       Pass --run-nested-loso to recompute all inner/outer LOSO folds from scratch.\n")
  }
  run_step("scripts/benchmark/03_final_model_transfer.R", isolated = TRUE)

  # Stage C: Prepare figure trajectory bands & generate supported figures
  run_step("scripts/manuscript_figures/prepare_data.R", isolated = TRUE)
  run_step("scripts/manuscript_figures/main/figure_1.R", isolated = TRUE)  # Calibration sites + Natural Earth border fallback
  run_step("scripts/manuscript_figures/main/figure_3.R", isolated = TRUE)
  run_step("scripts/manuscript_figures/main/figure_4.R", isolated = TRUE)
  run_step("scripts/manuscript_figures/main/figure_5.R", isolated = TRUE)
  run_step("scripts/manuscript_figures/main/figure_6.R", isolated = TRUE)  # Aggregate CHMI summary regeneration

  # Optional EVI amplitude-reference V0-V5 diagnostic BEFORE Figure 7 (so calibration_site_year_all_variants.csv exists)
  if (!skip_evi_amp) {
    run_step("diagnostics/evi_amplitude_reference_assessment/scripts/01_extract_variants_and_audit.R", isolated = TRUE)
    run_step("diagnostics/evi_amplitude_reference_assessment/scripts/02_statistical_comparison.R", isolated = TRUE)
  }

  run_step("scripts/manuscript_figures/main/figure_7.R", isolated = TRUE)  # Recomputes EVI variants & bootstraps + archived PAR transform phenodates

  # Stage D: Supplementary outputs reproducible from Zenodo v2
  run_step("scripts/supplementary/export_table_S4_bootstrap_ci.R", isolated = TRUE)
  run_step("scripts/supplementary/plot_figure_S1.R", isolated = TRUE)
  run_step("scripts/supplementary/plot_figure_S2.R", isolated = TRUE)

  # Stage E: Automated validation assertions
  run_step("scripts/validate.R")

  cat("\n==============================================================================\n")
  cat("PUBLISHED ANALYSIS REPRODUCTION SUMMARY\n")
  cat("==============================================================================\n")
  cat("Persistent output directory: ", workdir, "\n", sep = "")
  cat("  - Tables      : ", file.path(workdir, "tables"), "\n", sep = "")
  cat("  - Figures     : ", file.path(workdir, "figures"), " & ", file.path(workdir, "supplementary_publication", "figures"), "\n", sep = "")
  cat("  - Diagnostics : ", file.path(workdir, "diagnostics"), "\n\n", sep = "")
  cat("[A] 100% independently recomputed from Zenodo v2 inputs:\n")
  cat("  - Core tables: Table 1 (availability/QA), Table 2 (timing & correspondence),\n")
  cat("    variance_partition, within_between_mixed_models, formal_species_contrasts,\n")
  cat("    paired_season_contrasts, year_controlled_correspondence\n")
  cat("  - Out-of-site Fixed M3 benchmarks & pairwise bootstrap contrasts (01 & 03)\n")
  cat("  - EVI sensitivities, Table S4 B=2,000 CIs, and EVI amplitude-reference V0-V5\n")
  cat("  - Figures: Figure 3, Figure 4, Figure 5, Figure 7 (EVI & aggregate summary), Fig S1, Fig S2\n\n")
  cat("[B] Out-of-site nested LOSO predictions:\n")
  if (run_nested_loso) {
    cat("  - Recomputed from scratch via 02_nested_loso_cv_parallel.R\n\n")
  } else {
    cat("  - 03_final_model_transfer.R evaluated archived nested_predictions_qa2.csv alongside\n")
    cat("    recomputed Fixed M3/baseline fits (pass --run-nested-loso to recompute folds)\n\n")
  }
  cat("[C] Regenerated from archived aggregate or derived Zenodo v2 tables:\n")
  cat("  - Figure 1 map (DendroNetwork sites + Natural Earth borders; CUZK/CHMI layers omitted)\n")
  cat("  - Figure 6 (aggregate CHMI progression & interval shares; individual records restricted)\n")
  cat("  - Figure 7 PAR transformation & SZA rows (archived par_transformations_phenology.csv)\n\n")
  cat("[D] Skipped (require restricted raw DendroNetwork PAR / daily normPAR / CHMI series):\n")
  cat("  - Figure 2 (Site 69 daily PAR smoothed_data_all.csv)\n")
  cat("  - Figure S3 & sza_slope_bound_curves.png (daily normPAR_2023..2025.csv)\n")
  cat("  - Fixed 2023-2025 PAR local RMSE recalculation (smoothed_data_all.csv)\n")
  cat("  - Raw CHMI ecological positioning & anomaly correspondence (Buk_lesni.csv, Dub_letni.csv, coords.csv)\n")
}

run_published()
