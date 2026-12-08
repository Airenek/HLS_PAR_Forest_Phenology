# ==============================================================================
# DEMONSTRATION RUNNER - HLS_PAR_Forest_Phenology (v2.0.0)
# ==============================================================================
# Runs primary PAR50 and HLS EVI V3 (Common Spring Amplitude) signal extraction
# on six representative DendroNetwork sites (3 beech, 3 oak; 2023-2025) inside
# a dedicated persistent output directory. Never modifies <repo>/data/.
#
# Usage:
#   Rscript run_demo.R
#   Rscript run_demo.R --outdir /path/to/empty_demo_output
# ==============================================================================

.resolve_repo_root <- function() {
  f_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", f_arg[1]), winslash = "/", mustWork = TRUE)))
  }
  if (file.exists("demo_data/raw_inputs/DendroNetwork_plot_list.csv")) {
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
    if (!ok) stop("Failed copying demo file: ", f)
  }
}

run_demo <- function() {
  repo_root <- .resolve_repo_root()
  demo_raw <- file.path(repo_root, "demo_data", "raw_inputs")
  if (!dir.exists(demo_raw)) {
    stop("Demonstration inputs not found at: ", demo_raw)
  }

  req_pkgs <- c("tidyverse", "dplyr", "tidyr", "readr", "purrr", "stringr",
                "lubridate", "data.table", "zoo", "minpack.lm", "ptw", "pracma")
  missing_pkgs <- req_pkgs[!vapply(req_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0) {
    stop(
      "Missing required R package(s) for demonstration: ",
      paste(missing_pkgs, collapse = ", "),
      "\nInstall via install.packages(c(",
      paste(sprintf('"%s"', missing_pkgs), collapse = ", "), "))."
    )
  }

  protected <- list(
    repo_root     = repo_root,
    scripts       = file.path(repo_root, "scripts"),
    diagnostics   = file.path(repo_root, "diagnostics"),
    demo_data     = file.path(repo_root, "demo_data"),
    data          = file.path(repo_root, "data"),
    documentation = file.path(repo_root, "documentation"),
    tests         = file.path(repo_root, "tests")
  )
  # Wait: allow default inside <repo>/demo_output/ while guarding protected subdirs & repo_root itself
  outdir_arg <- .parse_arg("--outdir", NULL)
  workdir <- .validate_and_prepare_outdir(
    outdir_arg = outdir_arg,
    default_base = file.path(repo_root, "demo_output"),
    default_prefix = "demo",
    protected_roots = protected
  )

  cat("==============================================================================\n")
  cat("HLS-PAR FOREST PHENOLOGY v2.0.0 - ISOLATED DEMONSTRATION RUN\n")
  cat("==============================================================================\n")
  cat("Repository root    : ", repo_root, "\n", sep = "")
  cat("Persistent workdir : ", workdir, "\n\n", sep = "")

  # Stage clean copies of demo inputs and extraction scripts into persistent workdir
  .copy_tree(demo_raw, file.path(workdir, "data", "raw_inputs"))
  .copy_tree(file.path(repo_root, "scripts"), file.path(workdir, "scripts"))
  dir.create(file.path(workdir, "logs"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(workdir, "demo_summary"), recursive = TRUE, showWarnings = FALSE)

  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(workdir)

  suppressPackageStartupMessages({
    library(tidyverse)
    library(data.table)
  })
  source("scripts/path_guard.R", local = .GlobalEnv)

  run_step <- function(script_rel, run_mode = "calibration") {
    .assert_local(script_rel)
    cat(sprintf("\n--- [%s] (%s) %s ---\n", format(Sys.time(), "%H:%M:%S"), run_mode, script_rel))
    Sys.setenv(RUN_MODE = run_mode)
    if (exists("RUN_MODE", envir = .GlobalEnv, inherits = FALSE)) {
      rm("RUN_MODE", envir = .GlobalEnv)
    }
    tryCatch(
      sys.source(script_rel, envir = .GlobalEnv),
      error = function(e) stop("Demo step failed in ", script_rel, ": ", conditionMessage(e))
    )
  }

  # Stage 1: PAR integration, CAMS normalization, double-logistic + numerical PAR50 & QA
  par_steps <- c("01_integrate_dli.R", "02_normalize_par.R", "03_fit_phenology_and_qa.R", "04_compile_final_table.R")
  for (s in par_steps) run_step(file.path("scripts/extraction/01_PAR_processing", s), "calibration")

  # Stage 2: HLS EVI 2017-2022 Minkowski reference, Hampel/spike QC, Whittaker + V3 Common Spring Amplitude
  evi_steps <- c("01_build_longterm_reference.R", "02_prepare_evi_timeseries.R",
                 "03_fit_whittaker_phenology.R", "04_generate_evi_qa.R", "05_compile_final_table.R")
  for (s in evi_steps) run_step(file.path("scripts/extraction/02_EVI_processing", s), "calibration")

  # Summarize 6-site demonstration outputs clearly
  evi_tbl <- as_tibble(fread("data/EVI/calibration/EVI_final.csv")) %>%
    mutate(Site = as.character(Site))
  par_tbl <- as_tibble(fread("data/PAR/calibration/PAR_final.csv")) %>%
    mutate(Site = as.character(Site))
  meta <- as_tibble(fread("data/raw_inputs/DendroNetwork_plot_list.csv")) %>%
    transmute(Site = as.character(plot_ID), plot_name, species = spp_abb, elevation = altitude)

  paired <- evi_tbl %>%
    inner_join(par_tbl, by = c("Site", "Year"), suffix = c("_EVI", "_PAR")) %>%
    left_join(meta, by = "Site") %>%
    transmute(
      Site, plot_name, Year, species, elevation,
      EVI_SOS = EVI_SOS_base, PAR_SOS = PAR_SOS, SOS_PAR_minus_EVI = PAR_SOS - EVI_SOS_base,
      SOS_QA_EVI = SOS_base_QA, SOS_QA_PAR = SOS_QA,
      EVI_EOS = EVI_EOS_base, PAR_EOS = PAR_EOS, EOS_PAR_minus_EVI = PAR_EOS - EVI_EOS_base,
      EOS_QA_EVI = EOS_base_QA, EOS_QA_PAR = EOS_QA
    ) %>%
    arrange(Site, Year)

  qa_summary <- bind_rows(
    paired %>%
      filter(SOS_QA_EVI == 2, SOS_QA_PAR == 2, is.finite(EVI_SOS), is.finite(PAR_SOS)) %>%
      summarise(season = "SOS", n_joint_qa2 = n(), n_sites = n_distinct(Site),
                mean_PAR_minus_EVI_d = mean(SOS_PAR_minus_EVI),
                pearson_r = cor(EVI_SOS, PAR_SOS)),
    paired %>%
      filter(EOS_QA_EVI == 2, EOS_QA_PAR == 2, is.finite(EVI_EOS), is.finite(PAR_EOS)) %>%
      summarise(season = "EOS", n_joint_qa2 = n(), n_sites = n_distinct(Site),
                mean_PAR_minus_EVI_d = mean(EOS_PAR_minus_EVI),
                pearson_r = cor(EVI_EOS, PAR_EOS))
  )

  fwrite(paired, file.path(workdir, "demo_summary", "demo_paired_phenodates.csv"))
  fwrite(qa_summary, file.path(workdir, "demo_summary", "demo_qa_summary.csv"))

  cat("\n==============================================================================\n")
  cat("DEMONSTRATION COMPLETE (6 REPRESENTATIVE SITES, 2023-2025)\n")
  cat("==============================================================================\n")
  cat("Paired demonstration site-years: ", nrow(paired), " across ", n_distinct(paired$Site), " sites\n", sep = "")
  print(qa_summary)
  cat("\nPersistent outputs saved in:\n  ", workdir, "\n", sep = "")
  cat("  - Paired table : ", file.path(workdir, "demo_summary", "demo_paired_phenodates.csv"), "\n", sep = "")
  cat("  - QA summary   : ", file.path(workdir, "demo_summary", "demo_qa_summary.csv"), "\n", sep = "")
  cat("\nScope notice: This 6-site demonstration verifies primary PAR50 and EVI V3 extraction\n")
  cat("algorithms only. Full 30-site statistical correspondence, nested LOSO-CV benchmarks,\n")
  cat("sensitivity suites, and restricted CHMI ground analyses are omitted here.\n")
  cat("To reproduce published network analyses from Zenodo v2, run: Rscript run_published_analysis.R\n")
}

run_demo()
