# ==============================================================================
# FINAL MODEL TRANSFER: FIXED FINAL M3/M0 OUTER-SITE PERFORMANCE
# ==============================================================================
# Purpose
#   Production analysis of the FINAL model structures retained after the
#   nested leave-one-site-out (LOSO) selection workflow:
#
#       SOS: M3 = PAR ~ EVI + Elevation + (1 | Site)
#       EOS: M0 = PAR ~ EVI + (1 | Site)
#
#   The existing nested workflow answers:
#       "How well does the complete nested model-SELECTION procedure transfer?"
#
#   This script answers the related but distinct question:
#       "How well does the final model STRUCTURE retained after selection
#        transfer to unseen sites when that structure is fixed in every
#        outer LOSO fold?"
#
#   The script also compares the fixed final structure against transparent
#   training-only benchmarks on exactly the same held-out observations:
#       - Raw HLS EVI50
#       - Global offset
#       - Species-specific offset
#       - Official nested-selected prediction
#       - Fixed final structure (M3 for SOS; M0 for EOS)
#
# IMPORTANT INTERPRETATION
#   - NESTED_SELECTED and FINAL_FIXED are not interchangeable estimands.
#   - The nested-selected result remains the unbiased performance estimate of
#     the complete prespecified selection procedure.
#   - FINAL_FIXED characterizes out-of-site performance of the final structure
#     after that structure has been chosen by the nested workflow.
#   - Both are retained in the outputs for full transparency.
#
# Inputs
#   data/calibration/nested_loso_cv/main/
#       nested_predictions_qa2.csv
#       outer_fold_model_selection_qa2.csv
#
# Outputs
#   data/calibration/final_model_transfer/
#       final_model_outer_predictions.csv
#       final_model_metrics.csv
#       final_model_metrics_by_species.csv
#       final_model_pairwise.csv
#       final_model_fold_audit.csv
#       final_model_fit_diagnostics.csv
#       final_model_site_influence.csv
#       final_model_bootstrap_stability.csv
#       final_model_run_summary.csv
#       README.txt
#
# Statistical design
#   - Primary joint QA2 calibration sample only.
#   - Whole-site outer LOSO.
#   - Fold-specific EVI centering and elevation scaling learned from outer
#     training sites only.
#   - Fixed-effects-only prediction to the unseen outer site.
#   - Training-only global and species-specific offsets in every outer fold.
#   - 100,000-replicate paired site-block bootstrap for final uncertainty.
#   - The same site resamples are used for every method within a phase.
#   - Ordinary two-sided percentile 95% CIs; no seed/CI tuning.
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(lme4)
})

options(width = 180, warn = 1, scipen = 999)

# ==============================================================================
# 1. CONFIGURATION
# ==============================================================================

BASE_DIR <- getwd()
NESTED_DIR <- file.path(BASE_DIR, "data", "calibration", "nested_loso_cv")
MAIN_DIR <- file.path(NESTED_DIR, "main")
OUT_DIR <- file.path(BASE_DIR, "data", "calibration", "final_model_transfer")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PRED_FILE <- file.path(MAIN_DIR, "nested_predictions_qa2.csv")
SEL_FILE  <- file.path(MAIN_DIR, "outer_fold_model_selection_qa2.csv")

if (!file.exists(PRED_FILE)) stop("Missing finalized nested predictions: ", PRED_FILE)
if (!file.exists(SEL_FILE))  stop("Missing finalized fold-selection file: ", SEL_FILE)

SPECIES_LEVELS <- c("BE", "OK")
QA_RULE <- "qa2"

CANDIDATE_MODELS <- tribble(
  ~key, ~complexity, ~formula_text,
  "M0", 2L, "y_PAR ~ y_EVI_c + (1 | Site)",
  "M1", 3L, "y_PAR ~ y_EVI_c + species + (1 | Site)",
  "M2", 4L, "y_PAR ~ y_EVI_c * species + (1 | Site)",
  "M3", 3L, "y_PAR ~ y_EVI_c + elevation_s + (1 | Site)",
  "M4", 4L, "y_PAR ~ y_EVI_c * elevation_s + (1 | Site)",
  "M5", 4L, "y_PAR ~ y_EVI_c + species + elevation_s + (1 | Site)",
  "M6", 5L, "y_PAR ~ y_EVI_c * species + elevation_s + (1 | Site)",
  "M7", 5L, "y_PAR ~ y_EVI_c + species * elevation_s + (1 | Site)",
  "M8", 8L, "y_PAR ~ y_EVI_c * species * elevation_s + (1 | Site)"
) %>% mutate(model_index = as.integer(str_remove(key, "M")))

sel_raw_modal <- readr::read_csv(SEL_FILE, show_col_types = FALSE) %>%
  dplyr::filter(qa_rule == QA_RULE)

select_modal_model <- function(ph) {
  tab <- sel_raw_modal %>%
    dplyr::filter(phase == ph) %>%
    dplyr::group_by(key = selected_model) %>%
    dplyr::summarise(
      n_selected = dplyr::n(),
      mean_inner_rmse = mean(selected_RMSE, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::inner_join(CANDIDATE_MODELS, by = "key") %>%
    dplyr::arrange(desc(n_selected), complexity, mean_inner_rmse, model_index)
  stopifnot(nrow(tab) >= 1L)
  top <- tab[1, ]
  list(
    key = top$key,
    formula = as.formula(top$formula_text, env = globalenv()),
    formula_text = top$formula_text,
    n_selected = top$n_selected,
    n_folds = sum(tab$n_selected)
  )
}

FINAL_MODELS <- list(
  SOS = select_modal_model("SOS"),
  EOS = select_modal_model("EOS")
)
message(sprintf(
  "Dynamically selected modal structures from nested LOSO QA2: SOS = %s (%d/%d folds, %s) | EOS = %s (%d/%d folds, %s)",
  FINAL_MODELS$SOS$key, FINAL_MODELS$SOS$n_selected, FINAL_MODELS$SOS$n_folds, FINAL_MODELS$SOS$formula_text,
  FINAL_MODELS$EOS$key, FINAL_MODELS$EOS$n_selected, FINAL_MODELS$EOS$n_folds, FINAL_MODELS$EOS$formula_text
))

METHOD_LEVELS <- c(
  "RAW_EVI50",
  "GLOBAL_OFFSET",
  "SPECIES_OFFSET",
  "NESTED_SELECTED",
  "FINAL_FIXED"
)

# High replicate count is intentional because the EOS Global -> final fixed model (M0; inherited from earlier M6)
# lower CI is close to zero. This stabilizes Monte-Carlo error; it is NOT used
# to search for a favorable seed or interval.
BOOTSTRAP_REPS <- 100000L
BOOTSTRAP_CHECKPOINTS <- c(2000L, 20000L, BOOTSTRAP_REPS)
BOOTSTRAP_SEED <- 20260822L

OUTPUT_FILES <- c(
  "final_model_outer_predictions.csv",
  "final_model_metrics.csv",
  "final_model_metrics_by_species.csv",
  "final_model_pairwise.csv",
  "final_model_fold_audit.csv",
  "final_model_fit_diagnostics.csv",
  "final_model_site_influence.csv",
  "final_model_bootstrap_stability.csv",
  "final_model_run_summary.csv",
  "README.txt"
)

# Remove only this script's known outputs so stale files cannot survive a rerun.
old_outputs <- file.path(OUT_DIR, OUTPUT_FILES)
unlink(old_outputs[file.exists(old_outputs)])

# ==============================================================================
# 2. HELPERS
# ==============================================================================

header <- function(x) {
  cat("\n", paste(rep("=", 118), collapse = ""), "\n", sep = "")
  cat(x, "\n")
  cat(paste(rep("=", 118), collapse = ""), "\n", sep = "")
}

subheader <- function(x) cat("\n--- ", x, " ---\n", sep = "")

assert_columns <- function(x, required, label) {
  miss <- setdiff(required, names(x))
  if (length(miss)) stop(label, " missing columns: ", paste(miss, collapse = ", "))
}

metric_values <- function(obs, pred) {
  ok <- is.finite(obs) & is.finite(pred)
  obs <- obs[ok]
  pred <- pred[ok]
  n <- length(obs)

  if (!n) {
    return(tibble(
      N = 0L, RMSE = NA_real_, MAE = NA_real_, Bias = NA_real_,
      AbsBias = NA_real_, R2 = NA_real_, CCC = NA_real_, NSE = NA_real_
    ))
  }

  err <- pred - obs
  r2 <- if (n >= 2L && sd(obs) > 0 && sd(pred) > 0) cor(obs, pred)^2 else NA_real_
  ccc <- if (n >= 2L && sd(obs) > 0 && sd(pred) > 0) {
    2 * cov(obs, pred) / (var(obs) + var(pred) + (mean(obs) - mean(pred))^2)
  } else {
    NA_real_
  }
  nse <- if (n >= 2L && sum((obs - mean(obs))^2) > 0) {
    1 - sum((pred - obs)^2) / sum((obs - mean(obs))^2)
  } else {
    NA_real_
  }

  tibble(
    N = n,
    RMSE = sqrt(mean(err^2)),
    MAE = mean(abs(err)),
    Bias = mean(err),
    AbsBias = abs(mean(err)),
    R2 = r2,
    CCC = ccc,
    NSE = nse
  )
}

site_balanced_values <- function(df) {
  df %>%
    group_by(Site) %>%
    summarise(
      site_RMSE = sqrt(mean((predicted - observed)^2)),
      site_MAE = mean(abs(predicted - observed)),
      .groups = "drop"
    ) %>%
    summarise(
      SiteBalanced_RMSE = mean(site_RMSE),
      SiteBalanced_MAE = mean(site_MAE),
      .groups = "drop"
    )
}

fit_lmer_robust <- function(formula, data, reml = TRUE) {
  fixed_formula <- lme4::nobars(formula)
  mm <- model.matrix(fixed_formula, data)
  if (qr(mm)$rank < ncol(mm)) stop("Rank-deficient fixed-effect model matrix.")

  try_one <- function(optimizer, maxfun) {
    ctrl <- lmerControl(
      optimizer = optimizer,
      optCtrl = if (optimizer == "bobyqa") list(maxfun = maxfun) else list(maxeval = maxfun),
      check.rankX = "stop.deficient",
      check.conv.singular = "ignore"
    )

    fit <- tryCatch(
      suppressWarnings(lmer(formula, data = data, REML = reml, control = ctrl)),
      error = function(e) e
    )

    if (inherits(fit, "error")) {
      return(list(ok = FALSE, fit = NULL, msg = conditionMessage(fit)))
    }

    conv <- unlist(fit@optinfo$conv$lme4$messages, use.names = FALSE)
    opt_code <- unlist(fit@optinfo$conv$opt, use.names = FALSE)
    opt_ok <- !length(opt_code) || all(is.na(opt_code) | opt_code == 0)
    finite_coef <- all(is.finite(fixef(fit)))
    ok <- opt_ok && !length(conv) && finite_coef

    list(
      ok = ok,
      fit = fit,
      msg = if (ok) NA_character_ else paste(c(conv, opt_code), collapse = " | ")
    )
  }

  a <- try_one("bobyqa", 20000L)
  if (a$ok) {
    return(list(
      fit = a$fit,
      optimizer = "bobyqa",
      fallback = FALSE,
      singular = isSingular(a$fit, tol = 1e-4)
    ))
  }

  b <- try_one("nloptwrap", 20000L)
  if (b$ok) {
    return(list(
      fit = b$fit,
      optimizer = "nloptwrap",
      fallback = TRUE,
      singular = isSingular(b$fit, tol = 1e-4)
    ))
  }

  stop(
    "Final fixed-structure fit failed with bobyqa and nloptwrap. ",
    "bobyqa: ", a$msg, " | nloptwrap: ", b$msg
  )
}

prepare_fold <- function(train_raw, test_raw) {
  mean_EVI <- mean(train_raw$y_EVI)
  mean_elev <- mean(train_raw$elevation)
  sd_elev <- sd(train_raw$elevation)

  if (!is.finite(mean_EVI)) stop("Invalid outer-training EVI mean.")
  if (!is.finite(sd_elev) || sd_elev <= 0) stop("Invalid outer-training elevation SD.")

  transform_one <- function(x) {
    x %>% mutate(
      y_EVI_c = y_EVI - mean_EVI,
      elevation_s = (elevation - mean_elev) / sd_elev,
      species = factor(as.character(species), levels = SPECIES_LEVELS)
    )
  }

  list(
    train = transform_one(train_raw),
    test = transform_one(test_raw),
    mean_EVI = mean_EVI,
    mean_elevation = mean_elev,
    sd_elevation = sd_elev
  )
}

site_sufficient_stats <- function(df) {
  df %>%
    group_by(Site, method) %>%
    summarise(
      n = n(),
      SSE = sum((predicted - observed)^2),
      SAE = sum(abs(predicted - observed)),
      SE = sum(predicted - observed),
      sum_o = sum(observed),
      sum_p = sum(predicted),
      sum_o2 = sum(observed^2),
      sum_p2 = sum(predicted^2),
      sum_op = sum(observed * predicted),
      .groups = "drop"
    )
}

bootstrap_metric_vectors <- function(stats_df, counts, sites) {
  x <- stats_df %>%
    right_join(tibble(Site = sites), by = "Site") %>%
    arrange(match(Site, sites))

  if (any(is.na(x$n))) stop("Missing site sufficient statistics during bootstrap.")

  n_tot   <- as.numeric(crossprod(x$n, counts))
  SSE_tot <- as.numeric(crossprod(x$SSE, counts))
  SAE_tot <- as.numeric(crossprod(x$SAE, counts))
  SE_tot  <- as.numeric(crossprod(x$SE, counts))
  so      <- as.numeric(crossprod(x$sum_o, counts))
  sp      <- as.numeric(crossprod(x$sum_p, counts))
  so2     <- as.numeric(crossprod(x$sum_o2, counts))
  sp2     <- as.numeric(crossprod(x$sum_p2, counts))
  sop     <- as.numeric(crossprod(x$sum_op, counts))

  RMSE <- sqrt(SSE_tot / n_tot)
  MAE <- SAE_tot / n_tot
  Bias <- SE_tot / n_tot

  var_o <- (so2 - so^2 / n_tot) / pmax(n_tot - 1, 1)
  var_p <- (sp2 - sp^2 / n_tot) / pmax(n_tot - 1, 1)
  cov_op <- (sop - so * sp / n_tot) / pmax(n_tot - 1, 1)
  mean_o <- so / n_tot
  mean_p <- sp / n_tot

  valid_corr <- n_tot >= 2 & var_o > 0 & var_p > 0
  R2 <- rep(NA_real_, length(n_tot))
  CCC <- rep(NA_real_, length(n_tot))
  R2[valid_corr] <- (cov_op[valid_corr] / sqrt(var_o[valid_corr] * var_p[valid_corr]))^2
  CCC[valid_corr] <- 2 * cov_op[valid_corr] /
    (var_o[valid_corr] + var_p[valid_corr] + (mean_o[valid_corr] - mean_p[valid_corr])^2)

  denom <- so2 - so^2 / n_tot
  NSE <- ifelse(denom > 0, 1 - SSE_tot / denom, NA_real_)

  tibble(RMSE = RMSE, MAE = MAE, Bias = Bias, R2 = R2, CCC = CCC, NSE = NSE)
}

summarise_gain_vector <- function(gain, B) {
  g <- gain[seq_len(B)]
  q <- quantile(g, c(0.025, 0.5, 0.975), na.rm = TRUE, names = FALSE, type = 7)
  tibble(
    B = B,
    mean = mean(g, na.rm = TRUE),
    median = q[2],
    low = q[1],
    high = q[3],
    p_gt0 = mean(g > 0, na.rm = TRUE)
  )
}

calc_point_metrics <- function(pred_long) {
  pred_long %>%
    group_by(method) %>%
    group_modify(~ bind_cols(
      metric_values(.x$observed, .x$predicted),
      site_balanced_values(.x)
    )) %>%
    ungroup() %>%
    mutate(N_sites = n_distinct(pred_long$Site), .after = N)
}

point_pairwise <- function(metrics, from, to) {
  a <- metrics %>% filter(method == from)
  b <- metrics %>% filter(method == to)
  if (nrow(a) != 1L || nrow(b) != 1L) stop("Cannot calculate point pairwise comparison: ", from, " -> ", to)

  tibble(
    From_method = from,
    To_method = to,
    d_RMSE = a$RMSE - b$RMSE,
    d_MAE = a$MAE - b$MAE,
    d_absBias = a$AbsBias - b$AbsBias,
    d_R2 = b$R2 - a$R2,
    d_CCC = b$CCC - a$CCC,
    d_NSE = b$NSE - a$NSE
  )
}

make_gain_vectors <- function(from, to) {
  tibble(
    RMSE = from$RMSE - to$RMSE,
    MAE = from$MAE - to$MAE,
    AbsBias = abs(from$Bias) - abs(to$Bias),
    R2 = to$R2 - from$R2,
    CCC = to$CCC - from$CCC,
    NSE = to$NSE - from$NSE
  )
}

summarise_boot_comparison <- function(phase, from, to, gv, B) {
  metric_names <- c("RMSE", "MAE", "AbsBias", "R2", "CCC", "NSE")
  parts <- lapply(metric_names, function(m) {
    s <- summarise_gain_vector(gv[[m]], B)
    names(s)[names(s) != "B"] <- paste0("d_", m, "_", names(s)[names(s) != "B"])
    s %>% select(-B)
  })

  out <- tibble(phase = phase, From_method = from, To_method = to, B = B)
  for (part in parts) out <- bind_cols(out, part)
  out
}

calc_delete_one_site_gain <- function(pred_long, from = "GLOBAL_OFFSET", to = "FINAL_FIXED") {
  calc_on_rows <- function(df) {
    w <- df %>%
      filter(method %in% c(from, to)) %>%
      select(Site, Year, species, observed, method, predicted) %>%
      pivot_wider(names_from = method, values_from = predicted)

    if (!all(c(from, to) %in% names(w))) stop("Missing methods in delete-one-site calculation.")

    pred_from <- w[[from]]
    pred_to <- w[[to]]
    err_from <- pred_from - w$observed
    err_to <- pred_to - w$observed

    tibble(
      N = nrow(w),
      N_sites = n_distinct(w$Site),
      RMSE_from = sqrt(mean(err_from^2)),
      RMSE_to = sqrt(mean(err_to^2)),
      d_RMSE = sqrt(mean(err_from^2)) - sqrt(mean(err_to^2)),
      MAE_from = mean(abs(err_from)),
      MAE_to = mean(abs(err_to)),
      d_MAE = mean(abs(err_from)) - mean(abs(err_to)),
      Bias_from = mean(err_from),
      Bias_to = mean(err_to),
      d_absBias = abs(mean(err_from)) - abs(mean(err_to))
    )
  }

  sites <- sort(unique(pred_long$Site))
  all_sites <- calc_on_rows(pred_long) %>%
    mutate(dropped_site = NA_character_, .before = 1)

  dropped <- map_dfr(sites, function(s) {
    calc_on_rows(pred_long %>% filter(Site != .env$s)) %>%
      mutate(dropped_site = s, .before = 1)
  })

  bind_rows(all_sites, dropped)
}

# ==============================================================================
# 3. LOAD FINALIZED NESTED OUTPUTS
# ==============================================================================

header(sprintf("FINAL MODEL TRANSFER: FIXED FINAL %s/%s", FINAL_MODELS$SOS$key, FINAL_MODELS$EOS$key))
cat("Project: ", BASE_DIR, "\n", sep = "")
cat("Inputs: ", MAIN_DIR, "\n", sep = "")
cat("Outputs: ", OUT_DIR, "\n", sep = "")
cat(sprintf("Primary paired site-block bootstrap: %s replicates.\n", format(BOOTSTRAP_REPS, big.mark = ",")))

nested_all <- read_csv(PRED_FILE, show_col_types = FALSE)
selection_all <- read_csv(SEL_FILE, show_col_types = FALSE)

assert_columns(
  nested_all,
  c(
    "phase", "qa_rule", "outer_site", "Site", "Year", "species", "elevation",
    "evi_phenodate_DOY", "observed_PAR_DOY", "predicted_PAR_DOY", "selected_model"
  ),
  "nested_predictions_qa2.csv"
)

assert_columns(
  selection_all,
  c(
    "phase", "qa_rule", "outer_site", "selected_model", "raw_best_model",
    "raw_best_RMSE", "selected_RMSE", "selected_delta_from_raw_best", "tie_rule_used"
  ),
  "outer_fold_model_selection_qa2.csv"
)

# ==============================================================================
# 4. PHASE-SPECIFIC PRODUCTION ANALYSIS
# ==============================================================================

all_predictions <- list()
all_metrics <- list()
all_species_metrics <- list()
all_pairwise <- list()
all_fold_audit <- list()
all_fit_diag <- list()
all_influence <- list()
all_boot_stability <- list()
all_run_summary <- list()

for (phase_name in names(FINAL_MODELS)) {
  phase_spec <- FINAL_MODELS[[phase_name]]
  final_model <- phase_spec$key
  final_formula <- phase_spec$formula

  header(paste0(phase_name, ": FIXED FINAL ", final_model, " OUTER LOSO"))

  dat <- nested_all %>%
    filter(toupper(.data$phase) == phase_name, .data$qa_rule == QA_RULE) %>%
    transmute(
      phase = toupper(.data$phase),
      outer_site = as.character(outer_site),
      Site = as.character(Site),
      Year = as.integer(Year),
      species = factor(as.character(species), levels = SPECIES_LEVELS),
      elevation = as.numeric(elevation),
      y_EVI = as.numeric(evi_phenodate_DOY),
      y_PAR = as.numeric(observed_PAR_DOY),
      pred_nested = as.numeric(predicted_PAR_DOY),
      selected_model = as.character(selected_model)
    ) %>%
    arrange(Site, Year, species)

  if (!nrow(dat)) stop("No ", phase_name, " ", QA_RULE, " rows found in finalized nested predictions.")
  if (any(!is.finite(dat$y_EVI) | !is.finite(dat$y_PAR) | !is.finite(dat$elevation))) {
    stop("Non-finite values in ", phase_name, " ", QA_RULE, " data.")
  }
  if (any(dat$outer_site != dat$Site)) stop("Expected outer_site == Site for every held-out prediction row in ", phase_name, ".")
  if (anyDuplicated(dat[c("Site", "Year", "species")])) stop("Duplicate held-out observations detected in ", phase_name, ".")
  if (any(is.na(dat$species))) stop("Unexpected species code in ", phase_name, ".")

  selection <- selection_all %>%
    filter(toupper(.data$phase) == phase_name, .data$qa_rule == QA_RULE) %>%
    mutate(outer_site = as.character(outer_site)) %>%
    select(
      outer_site,
      selected_model_file = selected_model,
      raw_best_model,
      raw_best_RMSE,
      selected_RMSE,
      selected_delta_from_raw_best,
      tie_rule_used
    )

  cat(sprintf(
    "%s sample: N=%d | sites=%d | years=%s | final structure=%s\n",
    phase_name, nrow(dat), n_distinct(dat$Site),
    paste(sort(unique(dat$Year)), collapse = ", "), final_model
  ))
  cat("Official selected-model frequency:\n")
  print(
    dat %>% distinct(Site, selected_model) %>% count(selected_model, name = "N_outer_sites") %>% arrange(desc(N_outer_sites)),
    n = Inf
  )

  sites <- sort(unique(dat$Site))
  pred_list <- vector("list", length(sites))
  fit_diag_list <- vector("list", length(sites))

  subheader("Re-fitting fixed final structure in every outer fold")

  for (ii in seq_along(sites)) {
    outer_site <- sites[ii]
    cat(sprintf("[%02d/%02d] %s outer Site %s\n", ii, length(sites), phase_name, outer_site))

    train_raw <- dat %>% filter(Site != .env$outer_site)
    test_raw  <- dat %>% filter(Site == .env$outer_site)

    if (!nrow(test_raw)) stop("No test rows for outer site ", outer_site, " in ", phase_name, ".")
    if (any(train_raw$Site == outer_site)) stop("Outer-site leakage detected in ", phase_name, ".")

    global_offset <- mean(train_raw$y_PAR - train_raw$y_EVI)

    species_offsets <- train_raw %>%
      mutate(species_chr = as.character(species)) %>%
      group_by(species_chr) %>%
      summarise(species_offset = mean(y_PAR - y_EVI), .groups = "drop")

    missing_species <- setdiff(unique(as.character(test_raw$species)), species_offsets$species_chr)
    if (length(missing_species)) {
      stop(
        "Species-specific offset unavailable in outer training fold ", outer_site,
        " (", phase_name, ") for: ", paste(missing_species, collapse = ", ")
      )
    }

    pp <- prepare_fold(train_raw, test_raw)
    ff <- fit_lmer_robust(final_formula, pp$train, reml = TRUE)
    pred_final <- predict(
      ff$fit,
      newdata = pp$test,
      re.form = NA,
      allow.new.levels = TRUE
    )

    if (length(pred_final) != nrow(pp$test) || any(!is.finite(pred_final))) {
      stop("Invalid fixed final-model prediction for site ", outer_site, " in ", phase_name, ".")
    }

    test_out <- test_raw %>%
      mutate(species_chr = as.character(species)) %>%
      left_join(species_offsets, by = "species_chr") %>%
      mutate(
        pred_raw = y_EVI,
        pred_global = y_EVI + global_offset,
        pred_species = y_EVI + species_offset,
        pred_final_fixed = as.numeric(pred_final),
        global_offset = global_offset,
        final_model = final_model,
        mean_EVI_train = pp$mean_EVI,
        mean_elevation_train = pp$mean_elevation,
        sd_elevation_train = pp$sd_elevation
      ) %>%
      select(-species_chr)

    pred_list[[ii]] <- test_out

    fit_diag_list[[ii]] <- tibble(
      phase = phase_name,
      final_model = final_model,
      outer_site = outer_site,
      n_test = nrow(test_raw),
      optimizer = ff$optimizer,
      fallback_optimizer_used = ff$fallback,
      singular = ff$singular,
      mean_EVI_train = pp$mean_EVI,
      mean_elevation_train = pp$mean_elevation,
      sd_elevation_train = pp$sd_elevation,
      global_offset = global_offset
    )
  }

  pred_wide <- bind_rows(pred_list)
  fit_diag <- bind_rows(fit_diag_list)

  # Reproduction audit: where nested selection chose the final structure,
  # predictions must match exactly apart from numerical tolerance.
  repro <- pred_wide %>%
    mutate(
      selected_is_final = selected_model == final_model,
      abs_diff_fixed_vs_nested = abs(pred_final_fixed - pred_nested)
    )

  final_rows <- repro %>% filter(selected_is_final)
  max_repro_diff <- if (nrow(final_rows)) max(final_rows$abs_diff_fixed_vs_nested) else NA_real_
  mean_repro_diff <- if (nrow(final_rows)) mean(final_rows$abs_diff_fixed_vs_nested) else NA_real_

  if (is.finite(max_repro_diff) && max_repro_diff > 1e-4) {
    stop(
      phase_name, " reproduction check failed: max |fixed final - official nested| = ",
      format(max_repro_diff, scientific = FALSE),
      " on folds where the official workflow selected ", final_model, "."
    )
  }

  cat(sprintf(
    "Reproduction PASS: %d rows across %d sites selected %s; max difference %.10f d.\n",
    nrow(final_rows), n_distinct(final_rows$Site), final_model, max_repro_diff
  ))

  # Fold-level audit for every outer site.
  fold_audit <- repro %>%
    group_by(Site, selected_model, final_model) %>%
    summarise(
      N = n(),
      selected_is_final = first(selected_is_final),
      max_abs_diff_fixed_vs_nested = max(abs_diff_fixed_vs_nested),
      RMSE_nested = sqrt(mean((pred_nested - y_PAR)^2)),
      RMSE_final_fixed = sqrt(mean((pred_final_fixed - y_PAR)^2)),
      d_RMSE_nested_to_fixed = RMSE_nested - RMSE_final_fixed,
      SSE_nested = sum((pred_nested - y_PAR)^2),
      SSE_final_fixed = sum((pred_final_fixed - y_PAR)^2),
      d_SSE_nested_to_fixed = SSE_nested - SSE_final_fixed,
      .groups = "drop"
    ) %>%
    left_join(selection, by = c("Site" = "outer_site")) %>%
    mutate(phase = phase_name, .before = 1) %>%
    arrange(desc(abs(d_SSE_nested_to_fixed)))

  # Long format for metrics/bootstrap.
  pred_long <- pred_wide %>%
    transmute(
      phase = phase_name,
      final_model = final_model,
      Site,
      Year,
      species,
      observed = y_PAR,
      RAW_EVI50 = pred_raw,
      GLOBAL_OFFSET = pred_global,
      SPECIES_OFFSET = pred_species,
      NESTED_SELECTED = pred_nested,
      FINAL_FIXED = pred_final_fixed
    ) %>%
    pivot_longer(
      cols = all_of(METHOD_LEVELS),
      names_to = "method",
      values_to = "predicted"
    ) %>%
    mutate(method = factor(method, levels = METHOD_LEVELS))

  metrics <- calc_point_metrics(pred_long) %>%
    mutate(
      phase = phase_name,
      final_model = final_model,
      method = as.character(method),
      .before = 1
    ) %>%
    arrange(match(method, METHOD_LEVELS))

  species_metrics <- pred_long %>%
    group_by(species, method) %>%
    group_modify(~ metric_values(.x$observed, .x$predicted)) %>%
    ungroup() %>%
    mutate(
      phase = phase_name,
      final_model = final_model,
      method = as.character(method),
      .before = 1
    ) %>%
    arrange(species, match(method, METHOD_LEVELS))

  subheader("Overall outer-site performance")
  print(metrics, n = Inf, width = Inf)

  # --------------------------------------------------------------------------
  # Paired site-block bootstrap
  # --------------------------------------------------------------------------

  subheader(paste0("Paired site-block bootstrap (", format(BOOTSTRAP_REPS, big.mark = ","), " replicates)"))

  stats <- site_sufficient_stats(pred_long)
  boot_sites <- sort(unique(pred_long$Site))
  n_sites <- length(boot_sites)

  phase_seed <- BOOTSTRAP_SEED + match(phase_name, names(FINAL_MODELS)) - 1L
  set.seed(phase_seed)
  counts <- rmultinom(BOOTSTRAP_REPS, size = n_sites, prob = rep(1 / n_sites, n_sites))
  rownames(counts) <- boot_sites

  boot_by_method <- list()
  for (method_name in METHOD_LEVELS) {
    ss <- stats %>% filter(as.character(method) == method_name) %>% select(-method)
    boot_by_method[[method_name]] <- bootstrap_metric_vectors(ss, counts, boot_sites)
  }

  comparisons <- tribble(
    ~From_method, ~To_method,
    "RAW_EVI50",       "GLOBAL_OFFSET",
    "RAW_EVI50",       "SPECIES_OFFSET",
    "RAW_EVI50",       "FINAL_FIXED",
    "GLOBAL_OFFSET",   "SPECIES_OFFSET",
    "GLOBAL_OFFSET",   "NESTED_SELECTED",
    "GLOBAL_OFFSET",   "FINAL_FIXED",
    "SPECIES_OFFSET",  "FINAL_FIXED",
    "NESTED_SELECTED", "FINAL_FIXED"
  )

  pairwise_primary <- map2_dfr(comparisons$From_method, comparisons$To_method, function(from, to) {
    point <- point_pairwise(metrics, from, to)
    gv <- make_gain_vectors(boot_by_method[[from]], boot_by_method[[to]])
    boot <- summarise_boot_comparison(phase_name, from, to, gv, BOOTSTRAP_REPS)

    point %>%
      mutate(phase = phase_name, final_model = final_model, .before = 1) %>%
      left_join(boot, by = c("phase", "From_method", "To_method")) %>%
      transmute(
        phase,
        final_model,
        Comparison = paste0(From_method, " -> ", To_method),
        From_method,
        To_method,
        N = nrow(dat),
        N_sites = n_distinct(dat$Site),
        bootstrap_reps = B,
        bootstrap_seed = phase_seed,
        d_RMSE,
        d_RMSE_low = d_RMSE_low,
        d_RMSE_high = d_RMSE_high,
        p_d_RMSE_gt0 = d_RMSE_p_gt0,
        bootstrap_mean_d_RMSE = d_RMSE_mean,
        d_MAE,
        d_MAE_low = d_MAE_low,
        d_MAE_high = d_MAE_high,
        p_d_MAE_gt0 = d_MAE_p_gt0,
        d_absBias,
        d_absBias_low = d_AbsBias_low,
        d_absBias_high = d_AbsBias_high,
        p_d_absBias_gt0 = d_AbsBias_p_gt0,
        d_R2,
        d_R2_low = d_R2_low,
        d_R2_high = d_R2_high,
        p_d_R2_gt0 = d_R2_p_gt0,
        d_CCC,
        d_CCC_low = d_CCC_low,
        d_CCC_high = d_CCC_high,
        p_d_CCC_gt0 = d_CCC_p_gt0,
        d_NSE,
        d_NSE_low = d_NSE_low,
        d_NSE_high = d_NSE_high,
        p_d_NSE_gt0 = d_NSE_p_gt0
      )
  })

  # Bootstrap convergence/stability file. Same point estimates; uncertainty
  # summaries are saved at 2k, 20k and 100k for auditability.
  boot_stability <- map_dfr(BOOTSTRAP_CHECKPOINTS, function(B) {
    map2_dfr(comparisons$From_method, comparisons$To_method, function(from, to) {
      gv <- make_gain_vectors(boot_by_method[[from]], boot_by_method[[to]])
      summarise_boot_comparison(phase_name, from, to, gv, B) %>%
        mutate(final_model = final_model, Comparison = paste0(from, " -> ", to), .after = phase)
    })
  })

  # --------------------------------------------------------------------------
  # Delete-one-site influence for the key Global -> final-fixed contrast.
  # --------------------------------------------------------------------------

  influence <- calc_delete_one_site_gain(pred_long, "GLOBAL_OFFSET", "FINAL_FIXED") %>%
    mutate(
      phase = phase_name,
      final_model = final_model,
      From_method = "GLOBAL_OFFSET",
      To_method = "FINAL_FIXED",
      .before = 1
    )

  # --------------------------------------------------------------------------
  # Run summary
  # --------------------------------------------------------------------------

  metric_lookup <- function(method_name, metric_name) {
    metrics[[metric_name]][match(method_name, metrics$method)]
  }

  key_pair <- pairwise_primary %>%
    filter(From_method == "GLOBAL_OFFSET", To_method == "FINAL_FIXED")

  run_summary <- tibble(
    phase = phase_name,
    qa_rule = QA_RULE,
    final_model = final_model,
    N = nrow(dat),
    N_sites = n_distinct(dat$Site),
    years = paste(sort(unique(dat$Year)), collapse = ","),
    final_model_selected_outer_sites = n_distinct(final_rows$Site),
    non_final_selected_outer_sites = n_distinct(dat$Site) - n_distinct(final_rows$Site),
    max_reproduction_difference_days = max_repro_diff,
    mean_reproduction_difference_days = mean_repro_diff,
    raw_RMSE = metric_lookup("RAW_EVI50", "RMSE"),
    global_offset_RMSE = metric_lookup("GLOBAL_OFFSET", "RMSE"),
    species_offset_RMSE = metric_lookup("SPECIES_OFFSET", "RMSE"),
    nested_selected_RMSE = metric_lookup("NESTED_SELECTED", "RMSE"),
    final_fixed_RMSE = metric_lookup("FINAL_FIXED", "RMSE"),
    global_to_final_d_RMSE = key_pair$d_RMSE,
    global_to_final_d_RMSE_low = key_pair$d_RMSE_low,
    global_to_final_d_RMSE_high = key_pair$d_RMSE_high,
    global_to_final_p_d_RMSE_gt0 = key_pair$p_d_RMSE_gt0,
    delete_one_site_min_d_RMSE = min(influence$d_RMSE[influence$dropped_site %in% sites], na.rm = TRUE),
    delete_one_site_max_d_RMSE = max(influence$d_RMSE[influence$dropped_site %in% sites], na.rm = TRUE),
    final_better_after_every_single_site_deletion = all(influence$d_RMSE[influence$dropped_site %in% sites] > 0),
    bootstrap_reps = BOOTSTRAP_REPS,
    bootstrap_seed = phase_seed
  )

  cat("Key Global offset -> final fixed structure result:\n")
  print(
    pairwise_primary %>%
      filter(From_method == "GLOBAL_OFFSET", To_method == "FINAL_FIXED") %>%
      select(phase, final_model, d_RMSE, d_RMSE_low, d_RMSE_high, p_d_RMSE_gt0),
    width = Inf
  )

  # Production prediction output in wide format for direct figure/table use.
  pred_export <- pred_wide %>%
    transmute(
      phase = phase_name,
      qa_rule = QA_RULE,
      final_model = final_model,
      outer_site,
      Site,
      Year,
      species = as.character(species),
      elevation,
      observed_PAR_DOY = y_PAR,
      EVI50_DOY = y_EVI,
      selected_model,
      pred_raw_EVI50 = pred_raw,
      pred_global_offset = pred_global,
      pred_species_offset = pred_species,
      pred_nested_selected = pred_nested,
      pred_final_fixed = pred_final_fixed,
      global_offset,
      species_offset,
      mean_EVI_train,
      mean_elevation_train,
      sd_elevation_train
    )

  all_predictions[[phase_name]] <- pred_export
  all_metrics[[phase_name]] <- metrics
  all_species_metrics[[phase_name]] <- species_metrics
  all_pairwise[[phase_name]] <- pairwise_primary
  all_fold_audit[[phase_name]] <- fold_audit
  all_fit_diag[[phase_name]] <- fit_diag
  all_influence[[phase_name]] <- influence
  all_boot_stability[[phase_name]] <- boot_stability
  all_run_summary[[phase_name]] <- run_summary

  rm(counts, boot_by_method, stats)
  invisible(gc())
}

# ==============================================================================
# 5. WRITE PRODUCTION OUTPUTS
# ==============================================================================

header("WRITING FINAL MODEL TRANSFER OUTPUTS")

outer_predictions <- bind_rows(all_predictions)
metrics_all <- bind_rows(all_metrics)
species_metrics_all <- bind_rows(all_species_metrics)
pairwise_all <- bind_rows(all_pairwise)
fold_audit_all <- bind_rows(all_fold_audit)
fit_diag_all <- bind_rows(all_fit_diag)
influence_all <- bind_rows(all_influence)
boot_stability_all <- bind_rows(all_boot_stability)
run_summary_all <- bind_rows(all_run_summary)

write_csv(outer_predictions, file.path(OUT_DIR, "final_model_outer_predictions.csv"), na = "")
write_csv(metrics_all, file.path(OUT_DIR, "final_model_metrics.csv"), na = "")
write_csv(species_metrics_all, file.path(OUT_DIR, "final_model_metrics_by_species.csv"), na = "")
write_csv(pairwise_all, file.path(OUT_DIR, "final_model_pairwise.csv"), na = "")
write_csv(fold_audit_all, file.path(OUT_DIR, "final_model_fold_audit.csv"), na = "")
write_csv(fit_diag_all, file.path(OUT_DIR, "final_model_fit_diagnostics.csv"), na = "")
write_csv(influence_all, file.path(OUT_DIR, "final_model_site_influence.csv"), na = "")
write_csv(boot_stability_all, file.path(OUT_DIR, "final_model_bootstrap_stability.csv"), na = "")
write_csv(run_summary_all, file.path(OUT_DIR, "final_model_run_summary.csv"), na = "")

readme <- c(
  "FINAL MODEL TRANSFER OUTPUTS",
  "============================",
  "",
  "Purpose:",
  "Production evaluation of the final fixed model structures retained after nested LOSO selection:",
  sprintf("  SOS: %s (%s)", FINAL_MODELS$SOS$key, FINAL_MODELS$SOS$formula_text),
  sprintf("  EOS: %s (%s)", FINAL_MODELS$EOS$key, FINAL_MODELS$EOS$formula_text),
  "",
  "Interpretation:",
  "  NESTED_SELECTED = performance of the complete prespecified nested model-selection procedure.",
  "  FINAL_FIXED = outer-site LOSO performance of the final retained structure when fixed in every outer fold.",
  "  These are related but distinct estimands and both are preserved.",
  "",
  "Files:",
  "  final_model_outer_predictions.csv      - held-out predictions for Raw, Global, Species, Nested, and Final-fixed methods",
  "  final_model_metrics.csv                - overall metrics by phase and method",
  "  final_model_metrics_by_species.csv     - species-specific descriptive metrics",
  "  final_model_pairwise.csv               - paired point differences and 100k site-block bootstrap CIs",
  "  final_model_fold_audit.csv             - per-outer-site nested-vs-fixed reproduction/performance audit",
  "  final_model_fit_diagnostics.csv        - optimizer, singularity, scaling, and fold-specific global offsets",
  "  final_model_site_influence.csv         - delete-one-site sensitivity for Global offset -> Final fixed",
  "  final_model_bootstrap_stability.csv    - CI convergence summaries at 2k, 20k, and 100k replicates",
  "  final_model_run_summary.csv            - concise phase-level production summary",
  "",
  "Pairwise sign convention:",
  "  Positive d_RMSE, d_MAE, and d_absBias favor To_method (error reduction).",
  "  Positive d_R2, d_CCC, and d_NSE favor To_method (agreement/skill increase).",
  "",
  paste0("Bootstrap: whole-site paired resampling, B = ", format(BOOTSTRAP_REPS, big.mark = ","), ", percentile 95% CI."),
  "",
  "This directory is intended to be consumed by publication table/figure scripts without re-fitting models."
)
writeLines(readme, file.path(OUT_DIR, "README.txt"), useBytes = TRUE)

# ==============================================================================
# 6. FINAL CONSOLE SUMMARY
# ==============================================================================

header("FINAL MODEL TRANSFER COMPLETE")
cat("Outputs written to:\n  ", OUT_DIR, "\n\n", sep = "")

print(run_summary_all, n = Inf, width = Inf)

cat("\nPrimary overall metrics:\n")
print(
  metrics_all %>%
    filter(method %in% c("RAW_EVI50", "GLOBAL_OFFSET", "SPECIES_OFFSET", "NESTED_SELECTED", "FINAL_FIXED")) %>%
    select(phase, final_model, method, N, N_sites, RMSE, MAE, Bias, R2, CCC, NSE, SiteBalanced_RMSE),
  n = Inf,
  width = Inf
)

cat("\nPrimary Global offset -> Final fixed comparisons:\n")
print(
  pairwise_all %>%
    filter(From_method == "GLOBAL_OFFSET", To_method == "FINAL_FIXED") %>%
    select(
      phase, final_model, d_RMSE, d_RMSE_low, d_RMSE_high, p_d_RMSE_gt0,
      d_MAE, d_MAE_low, d_MAE_high,
      d_absBias, d_absBias_low, d_absBias_high
    ),
  n = Inf,
  width = Inf
)

cat("\nFiles written:\n")
for (f in OUTPUT_FILES) {
  p <- file.path(OUT_DIR, f)
  cat(sprintf("  [%s] %s\n", ifelse(file.exists(p), "OK", "MISSING"), p))
}

cat("\nInterpretation guardrail:\n")
cat("  Use NESTED_SELECTED when describing the complete nested selection procedure.\n")
cat(sprintf("  Use FINAL_FIXED when describing transfer performance of the final retained %s/%s structure.\n", FINAL_MODELS$SOS$key, FINAL_MODELS$EOS$key))
cat("  Do not silently replace one estimand with the other.\n")
