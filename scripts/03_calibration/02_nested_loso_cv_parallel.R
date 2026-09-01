# Rigorous nested leave-one-site-out cross-validation for HLS -> PAR calibration
# Fast PSOCK implementation with bounded optimizer effort and vectorized site bootstrap.
# QUICK: primary joint-QA2 analysis only. FINAL: adds joint-QA>=1 sensitivity.

suppressPackageStartupMessages({
  library(lme4)
  library(dplyr)
  library(data.table)
  library(readr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(ggplot2)
})

options(stringsAsFactors = FALSE, warn = 1)
set.seed(20260818)

# ==============================================================================
# 1. Configuration
# ==============================================================================

RUN_MODE <- "final"                  # "quick" or "final"
CLEAR_OUTPUT_AT_START <- TRUE        # deletes only .../nested_loso_cv
PARALLEL_WORKERS <- 6L               # override with HLS_PAR_WORKERS
TIE_RMSE_DOY <- 0.10
REQUIRE_COMPLETE_INNER_COVERAGE <- TRUE
BOOTSTRAP_REPS <- 2000L              # vectorized; fast enough in both modes
BOOTSTRAP_SEED <- 20260819L
SLOW_FIT_SECONDS <- 10

if (!RUN_MODE %in% c("quick", "final")) stop("RUN_MODE must be 'quick' or 'final'.")
QA_RULES <- if (RUN_MODE == "quick") "qa2" else c("qa2", "qa1")

workers_env <- suppressWarnings(as.integer(Sys.getenv("HLS_PAR_WORKERS", unset = as.character(PARALLEL_WORKERS))))
if (is.finite(workers_env) && workers_env >= 1L) PARALLEL_WORKERS <- workers_env
PSOCK_BATCH_SIZE <- max(48L, 8L * PARALLEL_WORKERS)

# QUICK omits derivative/Hessian checks; FINAL restores them. Bounded bobyqa is
# followed by one short nloptwrap retry so a pathological fold cannot monopolize a worker.
LMM_CONFIG <- list(
  inner = list(
    calc_derivs = RUN_MODE == "final",
    restart_edge = RUN_MODE == "final",
    primary_optimizer = "bobyqa",
    primary_limit = if (RUN_MODE == "quick") 1200L else 5000L,
    primary_timeout = if (RUN_MODE == "quick") 15 else 45,
    fallback_optimizer = "nloptwrap",
    fallback_limit = if (RUN_MODE == "quick") 600L else 2000L,
    fallback_timeout = if (RUN_MODE == "quick") 8 else 20
  ),
  outer = list(
    calc_derivs = RUN_MODE == "final",
    restart_edge = RUN_MODE == "final",
    primary_optimizer = "bobyqa",
    primary_limit = if (RUN_MODE == "quick") 3000L else 10000L,
    primary_timeout = if (RUN_MODE == "quick") 30 else 90,
    fallback_optimizer = "nloptwrap",
    fallback_limit = if (RUN_MODE == "quick") 1000L else 3000L,
    fallback_timeout = if (RUN_MODE == "quick") 15 else 45
  )
)

SPECIES_LEVELS <- c("BE", "OK")
SPECIES_LABELS <- c(BE = "Beech", OK = "Oak")

get_repo_root <- function() {
  if (dir.exists("scripts")) return(getwd())
  if (dir.exists("../scripts")) return(normalizePath(".."))
  if (dir.exists("../../scripts")) return(normalizePath("../.."))
  return(getwd())
}
BASE_DIR <- get_repo_root()
OUT_DIR <- file.path(BASE_DIR, "data", "calibration", "nested_loso_cv")
MAIN_DIR <- file.path(OUT_DIR, "main")
SUPP_DIR <- file.path(OUT_DIR, "supplementary")
OTHER_DIR <- file.path(OUT_DIR, "others")
FIG_DIR <- file.path(OUT_DIR, "figures")

if (CLEAR_OUTPUT_AT_START && dir.exists(OUT_DIR)) {
  if (basename(OUT_DIR) != "nested_loso_cv") stop("Output deletion guard failed: ", OUT_DIR)
  message("Removing previous nested_loso_cv output directory...")
  unlink(OUT_DIR, recursive = TRUE, force = TRUE)
  if (dir.exists(OUT_DIR)) stop("Could not remove previous output directory: ", OUT_DIR)
}
for (d in c(MAIN_DIR, SUPP_DIR, OTHER_DIR, FIG_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

EVI_FILE <- file.path(BASE_DIR, "data", "EVI", "calibration", "EVI_final.csv")
PAR_FILE <- file.path(BASE_DIR, "data", "PAR", "calibration", "PAR_final.csv")
META_FILE <- file.path(BASE_DIR, "data", "raw_inputs", "DendroNetwork_plot_list.csv")
OLD_QA1_FILE <- file.path(BASE_DIR, "data", "calibration", "model_comparison_qa1.csv")
OLD_QA2_FILE <- file.path(BASE_DIR, "data", "calibration", "model_comparison_qa2.csv")

required_files <- c(EVI_FILE, PAR_FILE, META_FILE, OLD_QA2_FILE)
if ("qa1" %in% QA_RULES) required_files <- c(required_files, OLD_QA1_FILE)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) stop("Missing required input(s): ", paste(missing_files, collapse = ", "))

message(sprintf(
  "Run mode: %s | QA: %s | workers: %d | batch: %d | bootstrap: %d",
  toupper(RUN_MODE), paste(QA_RULES, collapse = ", "), PARALLEL_WORKERS, PSOCK_BATCH_SIZE, BOOTSTRAP_REPS
))
message(sprintf(
  "Inner optimizer: bobyqa(%d; %ss) -> nloptwrap(%d; %ss); calc.derivs=%s",
  LMM_CONFIG$inner$primary_limit, LMM_CONFIG$inner$primary_timeout,
  LMM_CONFIG$inner$fallback_limit, LMM_CONFIG$inner$fallback_timeout, LMM_CONFIG$inner$calc_derivs
))
message(sprintf(
  "Outer optimizer: bobyqa(%d; %ss) -> nloptwrap(%d; %ss); calc.derivs=%s",
  LMM_CONFIG$outer$primary_limit, LMM_CONFIG$outer$primary_timeout,
  LMM_CONFIG$outer$fallback_limit, LMM_CONFIG$outer$fallback_timeout, LMM_CONFIG$outer$calc_derivs
))

# ==============================================================================
# 2. Data and candidate models
# ==============================================================================

assert_columns <- function(x, required, label) {
  missing <- setdiff(required, names(x))
  if (length(missing)) stop(label, " missing columns: ", paste(missing, collapse = ", "))
}

assert_unique <- function(x, keys, label) {
  dup <- x %>% count(across(all_of(keys)), name = "n") %>% filter(n > 1)
  if (nrow(dup)) {
    fwrite(dup, file.path(OTHER_DIR, paste0("ERROR_duplicates_", str_replace_all(label, "[^A-Za-z0-9]+", "_"), ".csv")))
    stop(label, " is not unique by ", paste(keys, collapse = " x "))
  }
  invisible(TRUE)
}

evi <- as_tibble(fread(EVI_FILE)) %>%
  mutate(Site = as.character(Site), Year = as.integer(Year), Species = as.character(Species))
par <- as_tibble(fread(PAR_FILE)) %>%
  mutate(Site = as.character(Site), Year = as.integer(Year))
meta <- as_tibble(fread(META_FILE)) %>%
  transmute(Site = as.character(plot_ID), elevation = as.numeric(altitude)) %>% distinct()

assert_columns(evi, c("Site", "Year", "Species", "EVI_SOS_base", "EVI_EOS_base", "SOS_base_QA", "EOS_base_QA"), "EVI_final.csv")
assert_columns(par, c("Site", "Year", "PAR_SOS", "PAR_EOS", "SOS_QA", "EOS_QA"), "PAR_final.csv")
assert_unique(evi, c("Site", "Year", "Species"), "EVI input")
assert_unique(par, c("Site", "Year"), "PAR input")
assert_unique(meta, "Site", "elevation metadata")

joined <- evi %>%
  inner_join(par, by = c("Site", "Year"), relationship = "many-to-one") %>%
  inner_join(meta, by = "Site", relationship = "many-to-one") %>%
  filter(Species %in% SPECIES_LEVELS)

assert_unique(joined, c("Site", "Year", "Species"), "joined calibration data")
if (any(!is.finite(joined$elevation))) stop("Non-finite elevation in joined calibration data.")
if (any((joined %>% distinct(Site, Species) %>% count(Site))$n != 1L)) stop("At least one Site maps to multiple species.")
if (!setequal(unique(joined$Species), SPECIES_LEVELS)) stop("Calibration data do not contain exactly BE and OK.")

model_info <- tribble(
  ~model, ~label, ~formula_text, ~complexity, ~includes_species, ~includes_elevation, ~evi_x_species, ~evi_x_elevation, ~species_x_elevation,
  "M0", "EVI", "y_PAR ~ y_EVI_c + (1 | Site)", 2L, FALSE, FALSE, FALSE, FALSE, FALSE,
  "M1", "EVI + Species", "y_PAR ~ y_EVI_c + species + (1 | Site)", 3L, TRUE, FALSE, FALSE, FALSE, FALSE,
  "M2", "EVI x Species", "y_PAR ~ y_EVI_c * species + (1 | Site)", 4L, TRUE, FALSE, TRUE, FALSE, FALSE,
  "M3", "EVI + Elevation", "y_PAR ~ y_EVI_c + elevation_s + (1 | Site)", 3L, FALSE, TRUE, FALSE, FALSE, FALSE,
  "M4", "EVI x Elevation", "y_PAR ~ y_EVI_c * elevation_s + (1 | Site)", 4L, FALSE, TRUE, FALSE, TRUE, FALSE,
  "M5", "EVI + Species + Elevation", "y_PAR ~ y_EVI_c + species + elevation_s + (1 | Site)", 4L, TRUE, TRUE, FALSE, FALSE, FALSE,
  "M6", "EVI x Species + Elevation", "y_PAR ~ y_EVI_c * species + elevation_s + (1 | Site)", 5L, TRUE, TRUE, TRUE, FALSE, FALSE,
  "M7", "EVI + Species x Elevation", "y_PAR ~ y_EVI_c + species * elevation_s + (1 | Site)", 5L, TRUE, TRUE, FALSE, FALSE, TRUE,
  "M8", "EVI x Species x Elevation", "y_PAR ~ y_EVI_c * species * elevation_s + (1 | Site)", 8L, TRUE, TRUE, TRUE, TRUE, TRUE
) %>% mutate(model_index = as.integer(str_remove(model, "M")))
model_formulas <- setNames(lapply(model_info$formula_text, function(x) as.formula(x, env = baseenv())), model_info$model)
fwrite(model_info, file.path(SUPP_DIR, "candidate_model_definitions.csv"))

prepare_phase <- function(data, phase, qa_rule) {
  if (phase == "SOS") {
    out <- data %>% transmute(
      Site, Year, species = Species, elevation,
      y_EVI = as.numeric(EVI_SOS_base), qa_EVI = as.numeric(SOS_base_QA),
      y_PAR = as.numeric(PAR_SOS), qa_PAR = as.numeric(SOS_QA)
    )
  } else {
    out <- data %>% transmute(
      Site, Year, species = Species, elevation,
      y_EVI = as.numeric(EVI_EOS_base), qa_EVI = as.numeric(EOS_base_QA),
      y_PAR = as.numeric(PAR_EOS), qa_PAR = as.numeric(EOS_QA)
    )
  }
  out <- if (qa_rule == "qa2") filter(out, qa_EVI == 2, qa_PAR == 2) else filter(out, qa_EVI >= 1, qa_PAR >= 1)
  out <- out %>%
    filter(is.finite(y_EVI), is.finite(y_PAR), is.finite(elevation)) %>%
    mutate(species = factor(species, levels = SPECIES_LEVELS)) %>%
    arrange(Site, Year, species)
  assert_unique(out, c("Site", "Year", "species"), paste(phase, qa_rule, "analysis data"))
  if (n_distinct(out$Site) < 3L) stop("Fewer than three sites for ", phase, " ", qa_rule)
  out
}

calc_preprocessing <- function(train_raw) {
  list(
    mean_EVI = mean(train_raw$y_EVI),
    mean_elevation = mean(train_raw$elevation),
    sd_elevation = sd(train_raw$elevation),
    n_training_observations = nrow(train_raw),
    n_training_sites = n_distinct(train_raw$Site),
    training_species = paste(sort(unique(as.character(train_raw$species))), collapse = ",")
  )
}

apply_preprocessing <- function(x, p, species_levels) {
  x$y_EVI_c <- x$y_EVI - p$mean_EVI
  x$elevation_s <- (x$elevation - p$mean_elevation) / p$sd_elevation
  x$species <- factor(as.character(x$species), levels = species_levels)
  x
}

# ==============================================================================
# 3. LMM fitting and metrics
# ==============================================================================

fit_once <- function(formula, train, reml, optimizer, limit, timeout_seconds,
                     calc_derivs, restart_edge, start = NULL) {
  warnings <- character()
  opt_ctrl <- if (optimizer == "bobyqa") list(maxfun = limit) else list(maxeval = limit)
  control <- lme4::lmerControl(
    optimizer = optimizer, optCtrl = opt_ctrl, calc.derivs = calc_derivs,
    restart_edge = restart_edge, check.rankX = "stop.deficient",
    check.conv.singular = "ignore"
  )

  # Secondary soft wall-time guard. The optimizer evaluation cap above is the
  # deterministic guard; setTimeLimit catches long fits when R can service an interrupt.
  time_limit_active <- is.finite(timeout_seconds) && timeout_seconds > 0
  if (time_limit_active) {
    setTimeLimit(elapsed = timeout_seconds, transient = TRUE)
    on.exit(setTimeLimit(cpu = Inf, elapsed = Inf, transient = FALSE), add = TRUE)
  }

  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(
    withCallingHandlers(
      lme4::lmer(formula, data = train, REML = reml, control = control, start = start),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) e
  )
  elapsed <- proc.time()[["elapsed"]] - t0
  if (time_limit_active) setTimeLimit(cpu = Inf, elapsed = Inf, transient = FALSE)

  if (inherits(fit, "error")) {
    error_message <- conditionMessage(fit)
    timed_out <- grepl("time limit", error_message, ignore.case = TRUE) ||
      (is.finite(timeout_seconds) && elapsed >= 0.95 * timeout_seconds)
    return(list(
      model = NULL, valid = FALSE, error = error_message,
      warnings = if (length(warnings)) paste(unique(warnings), collapse = " | ") else NA_character_,
      convergence = NA_character_, singular = NA, optimizer = optimizer, elapsed = elapsed,
      feval = NA_real_, limit = limit, limit_hit = FALSE,
      timeout_seconds = timeout_seconds, time_limit_hit = timed_out
    ))
  }

  opt_code <- unlist(fit@optinfo$conv$opt, use.names = FALSE)
  opt_ok <- !length(opt_code) || all(is.na(opt_code) | opt_code == 0)
  conv_messages <- unlist(fit@optinfo$conv$lme4$messages, use.names = FALSE)
  conv_messages <- conv_messages[nzchar(conv_messages)]
  finite_coef <- all(is.finite(lme4::fixef(fit)))
  valid <- opt_ok && !length(conv_messages) && finite_coef
  convergence <- paste(c(if (!opt_ok) paste0("optimizer code ", paste(opt_code, collapse = ",")), conv_messages), collapse = " | ")
  if (!nzchar(convergence)) convergence <- NA_character_
  feval <- suppressWarnings(as.numeric(fit@optinfo$feval)[1])

  list(
    model = fit, valid = valid,
    error = if (valid) NA_character_ else if (!finite_coef) "non-finite fixed-effect coefficient" else "convergence failure",
    warnings = if (length(warnings)) paste(unique(warnings), collapse = " | ") else NA_character_,
    convergence = convergence, singular = lme4::isSingular(fit, tol = 1e-4),
    optimizer = optimizer, elapsed = elapsed, feval = feval, limit = limit,
    limit_hit = is.finite(feval) && feval >= limit,
    timeout_seconds = timeout_seconds, time_limit_hit = FALSE
  )
}

safe_lmer <- function(formula, train, reml, stage, config, slow_seconds) {
  fixed_formula <- lme4::nobars(formula)
  mm <- tryCatch(model.matrix(fixed_formula, data = train), error = function(e) e)
  rank_deficient <- !inherits(mm, "error") && qr(mm)$rank < ncol(mm)
  pre_error <- NA_character_
  if (n_distinct(train$Site) < 2L) pre_error <- "fewer than two training sites"
  if (!is.finite(sd(train$elevation)) || sd(train$elevation) <= 0) pre_error <- "zero/non-finite training elevation SD"
  if (inherits(mm, "error")) pre_error <- paste("model matrix error:", conditionMessage(mm))
  if (rank_deficient && is.na(pre_error)) pre_error <- "rank-deficient fixed-effects model matrix"

  if (!is.na(pre_error)) {
    return(list(
      model = NULL, valid = FALSE, error = pre_error, warnings = NA_character_, convergence = NA_character_,
      singular = NA, rank_deficient = rank_deficient, optimizer_used = NA_character_, fallback_used = FALSE,
      fit_seconds = 0, primary_seconds = 0, fallback_seconds = 0,
      primary_feval = NA_real_, fallback_feval = NA_real_, optimizer_limit_hit = FALSE,
      time_limit_hit = FALSE, capped_failure = FALSE, slow_fit = FALSE
    ))
  }

  cfg <- config[[stage]]
  primary <- fit_once(
    formula, train, reml, cfg$primary_optimizer, cfg$primary_limit, cfg$primary_timeout,
    cfg$calc_derivs, cfg$restart_edge
  )

  if (primary$valid) {
    return(list(
      model = primary$model, valid = TRUE, error = NA_character_, warnings = primary$warnings,
      convergence = primary$convergence, singular = primary$singular, rank_deficient = FALSE,
      optimizer_used = primary$optimizer, fallback_used = FALSE,
      fit_seconds = primary$elapsed, primary_seconds = primary$elapsed, fallback_seconds = 0,
      primary_feval = primary$feval, fallback_feval = NA_real_, optimizer_limit_hit = primary$limit_hit,
      time_limit_hit = primary$time_limit_hit, capped_failure = FALSE,
      slow_fit = primary$elapsed >= slow_seconds
    ))
  }

  start_theta <- NULL
  if (inherits(primary$model, "merMod")) {
    theta <- tryCatch(lme4::getME(primary$model, "theta"), error = function(e) NULL)
    if (!is.null(theta) && all(is.finite(theta))) start_theta <- list(theta = theta)
  }
  fallback <- fit_once(
    formula, train, reml, cfg$fallback_optimizer, cfg$fallback_limit, cfg$fallback_timeout,
    cfg$calc_derivs, FALSE, start = start_theta
  )

  chosen <- if (fallback$valid || is.null(primary$model)) fallback else primary
  total_seconds <- primary$elapsed + fallback$elapsed
  warnings <- paste(na.omit(c(primary$warnings, fallback$warnings)), collapse = " | ")
  if (!nzchar(warnings)) warnings <- NA_character_
  convergence <- paste(na.omit(c(primary$convergence, fallback$convergence)), collapse = " | ")
  if (!nzchar(convergence)) convergence <- NA_character_
  time_limit_hit <- primary$time_limit_hit || fallback$time_limit_hit
  optimizer_limit_hit <- primary$limit_hit || fallback$limit_hit

  list(
    model = chosen$model, valid = fallback$valid,
    error = if (fallback$valid) NA_character_ else paste("bobyqa:", primary$error, "| nloptwrap:", fallback$error),
    warnings = warnings, convergence = if (fallback$valid) fallback$convergence else convergence,
    singular = chosen$singular, rank_deficient = FALSE,
    optimizer_used = paste(primary$optimizer, fallback$optimizer, sep = " -> "), fallback_used = TRUE,
    fit_seconds = total_seconds, primary_seconds = primary$elapsed, fallback_seconds = fallback$elapsed,
    primary_feval = primary$feval, fallback_feval = fallback$feval,
    optimizer_limit_hit = optimizer_limit_hit, time_limit_hit = time_limit_hit,
    capped_failure = !fallback$valid && (optimizer_limit_hit || time_limit_hit),
    slow_fit = total_seconds >= slow_seconds
  )
}

safe_predict <- function(fit, test) {
  p <- tryCatch(predict(fit, newdata = test, re.form = NA, allow.new.levels = TRUE), error = function(e) e)
  if (inherits(p, "error")) return(list(ok = FALSE, values = rep(NA_real_, nrow(test)), error = conditionMessage(p)))
  if (length(p) != nrow(test) || any(!is.finite(p))) {
    return(list(ok = FALSE, values = rep(NA_real_, nrow(test)), error = "non-finite or incomplete prediction"))
  }
  list(ok = TRUE, values = as.numeric(p), error = NA_character_)
}

metric_values <- function(observed, predicted) {
  ok <- is.finite(observed) & is.finite(predicted)
  observed <- observed[ok]; predicted <- predicted[ok]; n <- length(observed)
  if (!n) return(c(N = 0, RMSE = NA, MAE = NA, Bias = NA, R2 = NA, CCC = NA, NSE = NA, slope = NA, intercept = NA))
  err <- predicted - observed
  sxx <- sum((observed - mean(observed))^2)
  syy <- sum((predicted - mean(predicted))^2)
  sxy <- sum((observed - mean(observed)) * (predicted - mean(predicted)))
  r2 <- if (n >= 2L && sxx > 0 && syy > 0) sxy^2 / (sxx * syy) else NA_real_
  ccc <- if (n >= 2L && sxx > 0 && syy > 0) {
    2 * (sxy / (n - 1)) / (sxx / (n - 1) + syy / (n - 1) + (mean(observed) - mean(predicted))^2)
  } else NA_real_
  slope <- if (n >= 2L && sxx > 0) sxy / sxx else NA_real_
  c(
    N = n, RMSE = sqrt(mean(err^2)), MAE = mean(abs(err)), Bias = mean(err),
    R2 = r2, CCC = ccc, NSE = if (n >= 2L && sxx > 0) 1 - sum(err^2) / sxx else NA_real_,
    slope = slope, intercept = if (is.finite(slope)) mean(predicted) - slope * mean(observed) else NA_real_
  )
}

metric_row <- function(observed, predicted, n_sites = NA_integer_) {
  z <- metric_values(observed, predicted)
  tibble(
    N = as.integer(z["N"]), N_outer_Sites = as.integer(n_sites), RMSE = z["RMSE"], MAE = z["MAE"],
    Bias = z["Bias"], R2 = z["R2"], CCC = z["CCC"], NSE = z["NSE"],
    regression_slope = z["slope"], regression_intercept = z["intercept"]
  )
}

select_outer_model <- function(perf) {
  available <- filter(perf, candidate_available)
  if (!nrow(available)) {
    return(tibble(
      selected_model = NA_character_, raw_best_model = NA_character_, raw_best_RMSE = NA_real_,
      second_best_model = NA_character_, second_best_RMSE = NA_real_, best_second_delta_RMSE = NA_real_,
      selected_RMSE = NA_real_, selected_MAE = NA_real_, selected_site_balanced_RMSE = NA_real_,
      selected_delta_from_raw_best = NA_real_, tie_candidates = NA_character_, tie_rule_used = FALSE,
      n_full_coverage_candidates = 0L
    ))
  }
  ranked <- arrange(available, RMSE, MAE, complexity, model_index)
  tied <- available %>%
    filter(RMSE <= ranked$RMSE[[1]] + TIE_RMSE_DOY + sqrt(.Machine$double.eps)) %>%
    arrange(complexity, RMSE, MAE, model_index)
  chosen <- tied[1, ]
  tibble(
    selected_model = chosen$model, raw_best_model = ranked$model[[1]], raw_best_RMSE = ranked$RMSE[[1]],
    second_best_model = if (nrow(ranked) >= 2L) ranked$model[[2]] else NA_character_,
    second_best_RMSE = if (nrow(ranked) >= 2L) ranked$RMSE[[2]] else NA_real_,
    best_second_delta_RMSE = if (nrow(ranked) >= 2L) ranked$RMSE[[2]] - ranked$RMSE[[1]] else NA_real_,
    selected_RMSE = chosen$RMSE, selected_MAE = chosen$MAE, selected_site_balanced_RMSE = chosen$site_balanced_RMSE,
    selected_delta_from_raw_best = chosen$RMSE - ranked$RMSE[[1]], tie_candidates = paste(tied$model, collapse = ","),
    tie_rule_used = nrow(tied) > 1L, n_full_coverage_candidates = nrow(available)
  )
}

# ==============================================================================
# 4. PSOCK worker kernels
# ==============================================================================

run_inner_pair_worker <- function(excluded) {
  ctx <- get(".NL_CTX", envir = .GlobalEnv)
  site_a <- excluded[[1]]; site_b <- excluded[[2]]
  train_raw <- dplyr::filter(ctx$data, !Site %in% excluded)
  if (any(train_raw$Site %in% excluded)) stop("Inner leakage assertion failed.")

  p <- calc_preprocessing(train_raw)
  if (!is.finite(p$sd_elevation) || p$sd_elevation <= 0) stop("Invalid fold elevation SD.")
  train <- apply_preprocessing(train_raw, p, ctx$species_levels)
  test_a <- apply_preprocessing(dplyr::filter(ctx$data, Site == site_a), p, ctx$species_levels)
  test_b <- apply_preprocessing(dplyr::filter(ctx$data, Site == site_b), p, ctx$species_levels)

  predictions <- vector("list", nrow(ctx$model_info) * 2L)
  diagnostics <- vector("list", nrow(ctx$model_info) * 2L)
  timings <- vector("list", nrow(ctx$model_info))
  pi <- 0L; di <- 0L

  for (mi in seq_len(nrow(ctx$model_info))) {
    info <- ctx$model_info[mi, , drop = FALSE]
    model_name <- info$model[[1]]
    fit <- safe_lmer(
      ctx$model_formulas[[model_name]], train, reml = FALSE, stage = "inner",
      config = ctx$lmm_config, slow_seconds = ctx$slow_seconds
    )

    timings[[mi]] <- tibble::tibble(
      phase = ctx$phase, qa_rule = ctx$qa_rule, fit_stage = "inner",
      excluded_site_a = site_a, excluded_site_b = site_b, model = model_name,
      valid = fit$valid, optimizer_used = fit$optimizer_used, fallback_used = fit$fallback_used,
      fit_seconds = fit$fit_seconds, primary_seconds = fit$primary_seconds, fallback_seconds = fit$fallback_seconds,
      primary_feval = fit$primary_feval, fallback_feval = fit$fallback_feval,
      optimizer_limit_hit = fit$optimizer_limit_hit, time_limit_hit = fit$time_limit_hit,
      capped_failure = fit$capped_failure, slow_fit = fit$slow_fit,
      singular = fit$singular, rank_deficient = fit$rank_deficient,
      convergence_message = fit$convergence, fit_error = fit$error
    )

    directions <- list(
      list(outer = site_a, inner = site_b, test = test_b),
      list(outer = site_b, inner = site_a, test = test_a)
    )

    for (direction in directions) {
      pred <- if (fit$valid) safe_predict(fit$model, direction$test) else {
        list(ok = FALSE, values = rep(NA_real_, nrow(direction$test)), error = fit$error)
      }
      valid <- fit$valid && pred$ok
      di <- di + 1L
      diagnostics[[di]] <- tibble::tibble(
        phase = ctx$phase, qa_rule = ctx$qa_rule, fit_stage = "inner",
        outer_site = direction$outer, inner_site = direction$inner, model = model_name, valid = valid,
        fit_error = if (valid) NA_character_ else dplyr::coalesce(pred$error, fit$error),
        warning_messages = fit$warnings, convergence_message = fit$convergence,
        singular = fit$singular, rank_deficient = fit$rank_deficient,
        optimizer_used = fit$optimizer_used, fallback_used = fit$fallback_used,
        fit_seconds = fit$fit_seconds, optimizer_limit_hit = fit$optimizer_limit_hit,
        time_limit_hit = fit$time_limit_hit, capped_failure = fit$capped_failure,
        n_training_observations = nrow(train), n_training_sites = dplyr::n_distinct(train$Site),
        training_species = p$training_species, mean_EVI = p$mean_EVI,
        mean_elevation = p$mean_elevation, sd_elevation = p$sd_elevation,
        outer_site_in_training = any(train$Site == direction$outer),
        inner_site_in_training = any(train$Site == direction$inner), fixed_effect_prediction = TRUE
      )

      if (valid) {
        pi <- pi + 1L
        predictions[[pi]] <- dplyr::transmute(
          direction$test,
          phase = ctx$phase, qa_rule = ctx$qa_rule,
          outer_site = direction$outer, inner_site = direction$inner,
          Site, Year, species = as.character(species), observed_PAR_DOY = y_PAR,
          predicted_PAR_DOY = pred$values, error = predicted_PAR_DOY - observed_PAR_DOY,
          absolute_error = abs(error), model = model_name
        )
      }
    }
  }

  list(
    predictions = dplyr::bind_rows(predictions[seq_len(pi)]),
    diagnostics = dplyr::bind_rows(diagnostics[seq_len(di)]),
    timings = dplyr::bind_rows(timings)
  )
}

run_outer_site_worker <- function(outer_site) {
  ctx <- get(".NL_CTX", envir = .GlobalEnv)
  selected <- ctx$selections$selected_model[ctx$selections$outer_site == outer_site]
  train_raw <- dplyr::filter(ctx$data, Site != outer_site)
  test_raw <- dplyr::filter(ctx$data, Site == outer_site)
  if (any(train_raw$Site == outer_site)) stop("Outer leakage assertion failed.")

  p <- calc_preprocessing(train_raw)
  train <- apply_preprocessing(train_raw, p, ctx$species_levels)
  test <- apply_preprocessing(test_raw, p, ctx$species_levels)
  preprocessing <- tibble::tibble(
    phase = ctx$phase, qa_rule = ctx$qa_rule, outer_site = outer_site,
    outer_site_elevation = unique(test_raw$elevation), n_outer_observations = nrow(test_raw),
    mean_EVI = p$mean_EVI, mean_elevation = p$mean_elevation, sd_elevation = p$sd_elevation,
    n_training_observations = p$n_training_observations, n_training_sites = p$n_training_sites,
    training_species = p$training_species
  )

  if (length(selected) != 1L || is.na(selected)) {
    return(list(
      prediction = tibble::tibble(), coefficients = tibble::tibble(), preprocessing = preprocessing,
      diagnostic = tibble::tibble(
        phase = ctx$phase, qa_rule = ctx$qa_rule, fit_stage = "outer", outer_site = outer_site,
        inner_site = NA_character_, model = NA_character_, valid = FALSE,
        fit_error = "no selectable inner-CV model", warning_messages = NA_character_, convergence_message = NA_character_,
        singular = NA, rank_deficient = NA, optimizer_used = NA_character_, fallback_used = FALSE,
        fit_seconds = 0, optimizer_limit_hit = FALSE, time_limit_hit = FALSE, capped_failure = FALSE,
        n_training_observations = nrow(train), n_training_sites = dplyr::n_distinct(train$Site),
        training_species = p$training_species, mean_EVI = p$mean_EVI,
        mean_elevation = p$mean_elevation, sd_elevation = p$sd_elevation,
        outer_site_in_training = FALSE, inner_site_in_training = NA, fixed_effect_prediction = TRUE
      ),
      timing = tibble::tibble()
    ))
  }

  fit <- safe_lmer(
    ctx$model_formulas[[selected]], train, reml = TRUE, stage = "outer",
    config = ctx$lmm_config, slow_seconds = ctx$slow_seconds
  )
  pred <- if (fit$valid) safe_predict(fit$model, test) else {
    list(ok = FALSE, values = rep(NA_real_, nrow(test)), error = fit$error)
  }
  valid <- fit$valid && pred$ok

  diagnostic <- tibble::tibble(
    phase = ctx$phase, qa_rule = ctx$qa_rule, fit_stage = "outer", outer_site = outer_site,
    inner_site = NA_character_, model = selected, valid = valid,
    fit_error = if (valid) NA_character_ else dplyr::coalesce(pred$error, fit$error),
    warning_messages = fit$warnings, convergence_message = fit$convergence,
    singular = fit$singular, rank_deficient = fit$rank_deficient,
    optimizer_used = fit$optimizer_used, fallback_used = fit$fallback_used,
    fit_seconds = fit$fit_seconds, optimizer_limit_hit = fit$optimizer_limit_hit,
        time_limit_hit = fit$time_limit_hit, capped_failure = fit$capped_failure,
    n_training_observations = nrow(train), n_training_sites = dplyr::n_distinct(train$Site),
    training_species = p$training_species, mean_EVI = p$mean_EVI,
    mean_elevation = p$mean_elevation, sd_elevation = p$sd_elevation,
    outer_site_in_training = any(train$Site == outer_site), inner_site_in_training = NA,
    fixed_effect_prediction = TRUE
  )

  timing <- tibble::tibble(
    phase = ctx$phase, qa_rule = ctx$qa_rule, fit_stage = "outer",
    excluded_site_a = outer_site, excluded_site_b = NA_character_, model = selected,
    valid = fit$valid, optimizer_used = fit$optimizer_used, fallback_used = fit$fallback_used,
    fit_seconds = fit$fit_seconds, primary_seconds = fit$primary_seconds, fallback_seconds = fit$fallback_seconds,
    primary_feval = fit$primary_feval, fallback_feval = fit$fallback_feval,
    optimizer_limit_hit = fit$optimizer_limit_hit, time_limit_hit = fit$time_limit_hit,
      capped_failure = fit$capped_failure, slow_fit = fit$slow_fit,
    singular = fit$singular, rank_deficient = fit$rank_deficient,
    convergence_message = fit$convergence, fit_error = fit$error
  )

  if (!valid) {
    return(list(
      prediction = tibble::tibble(), coefficients = tibble::tibble(), preprocessing = preprocessing,
      diagnostic = diagnostic, timing = timing
    ))
  }

  prediction <- dplyr::transmute(
    test,
    phase = ctx$phase, qa_rule = ctx$qa_rule, outer_site = outer_site,
    Site, Year, species = as.character(species), elevation,
    evi_phenodate_DOY = y_EVI, evi_QA = qa_EVI, par_QA = qa_PAR,
    observed_PAR_DOY = y_PAR, predicted_PAR_DOY = pred$values,
    error = predicted_PAR_DOY - observed_PAR_DOY, absolute_error = abs(error),
    selected_model = selected, training_mean_EVI = p$mean_EVI,
    training_mean_elevation = p$mean_elevation, training_sd_elevation = p$sd_elevation
  )
  coefficients <- tibble::enframe(lme4::fixef(fit$model), name = "term", value = "estimate") %>%
    mutate(phase = ctx$phase, qa_rule = ctx$qa_rule, outer_site = outer_site, selected_model = selected, .before = 1)

  list(
    prediction = prediction, coefficients = coefficients, preprocessing = preprocessing,
    diagnostic = diagnostic, timing = timing
  )
}

format_duration <- function(seconds) {
  if (!is.finite(seconds)) return("--:--:--")
  seconds <- max(0, round(seconds))
  sprintf("%02d:%02d:%02d", seconds %/% 3600, (seconds %% 3600) %/% 60, seconds %% 60)
}

set_worker_context <- function(cluster, context) {
  parallel::clusterCall(cluster, function(x) {
    assign(".NL_CTX", x, envir = .GlobalEnv)
    NULL
  }, context)
  invisible(TRUE)
}

parallel_lapply_progress <- function(cluster, X, FUN, label, batch_size = PSOCK_BATCH_SIZE) {
  n <- length(X)
  if (!n) return(list())
  batches <- split(seq_len(n), ceiling(seq_len(n) / batch_size))
  out <- vector("list", n)
  t0 <- Sys.time(); done <- 0L

  for (idx in batches) {
    batch_t0 <- Sys.time()
    batch_result <- parallel::parLapplyLB(cluster, X[idx], FUN)
    out[idx] <- batch_result
    done <- done + length(idx)
    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    batch_elapsed <- as.numeric(difftime(Sys.time(), batch_t0, units = "secs"))
    eta <- elapsed / done * (n - done)
    message(sprintf(
      "  %s: %d/%d (%.1f%%) | batch %s | elapsed %s | ETA %s",
      label, done, n, 100 * done / n, format_duration(batch_elapsed),
      format_duration(elapsed), format_duration(eta)
    ))

    timing <- bind_rows(lapply(batch_result, function(z) if (!is.null(z$timings)) z$timings else z$timing))
    flagged <- timing %>% filter(slow_fit | capped_failure | time_limit_hit)
    if (nrow(flagged)) {
      flagged <- arrange(flagged, desc(fit_seconds)) %>% slice_head(n = 5)
      for (j in seq_len(nrow(flagged))) {
        message(sprintf(
          "    flagged fit: %s %s | sites %s/%s | %s | %.1fs | %s%s",
          flagged$phase[j], flagged$qa_rule[j], flagged$excluded_site_a[j],
          ifelse(is.na(flagged$excluded_site_b[j]), "outer", flagged$excluded_site_b[j]),
          flagged$model[j], flagged$fit_seconds[j], flagged$optimizer_used[j],
          paste0(
            ifelse(flagged$time_limit_hit[j], " | time limit", ""),
            ifelse(flagged$capped_failure[j], " | capped failure", "")
          )
        ))
      }
    }
  }
  out
}

run_nested <- function(cluster, data, phase, qa_rule) {
  sites <- sort(unique(data$Site))
  pairs <- combn(sites, 2, simplify = FALSE)
  qa_label <- ifelse(qa_rule == "qa2", "PRIMARY QA2", "SENSITIVITY QA>=1")

  message(sprintf("\n[%s | %s] %d observations, %d sites", phase, qa_label, nrow(data), length(sites)))
  message(sprintf(
    "  Inner model-selection CV: %d unordered site pairs x %d candidate models on %d PSOCK workers",
    length(pairs), nrow(model_info), PARALLEL_WORKERS
  ))

  context <- list(
    data = data, phase = phase, qa_rule = qa_rule, model_info = model_info,
    model_formulas = model_formulas, species_levels = SPECIES_LEVELS,
    lmm_config = LMM_CONFIG, slow_seconds = SLOW_FIT_SECONDS
  )
  set_worker_context(cluster, context)
  inner_results <- parallel_lapply_progress(
    cluster, pairs, run_inner_pair_worker, paste(phase, qa_rule, "inner pairs")
  )
  inner_predictions <- bind_rows(lapply(inner_results, `[[`, "predictions"))
  inner_diagnostics <- bind_rows(lapply(inner_results, `[[`, "diagnostics"))
  inner_timings <- bind_rows(lapply(inner_results, `[[`, "timings"))
  message("  Inner model-selection CV complete.")

  expected <- tibble(
    outer_site = sites,
    expected_inner_sites = length(sites) - 1L,
    expected_inner_observations = vapply(sites, function(s) sum(data$Site != s), integer(1))
  )

  inner_site_perf <- inner_predictions %>%
    group_by(outer_site, model, inner_site) %>%
    summarise(MSE = mean(error^2), MAE_site = mean(absolute_error), Bias_site = mean(error), .groups = "drop") %>%
    group_by(outer_site, model) %>%
    summarise(
      site_balanced_RMSE = sqrt(mean(MSE)), site_balanced_MAE = mean(MAE_site),
      site_balanced_Bias = mean(Bias_site), .groups = "drop"
    )

  inner_performance <- inner_predictions %>%
    group_by(outer_site, model) %>%
    summarise(
      n_inner_predictions = n(), n_inner_sites_predicted = n_distinct(inner_site),
      RMSE = sqrt(mean(error^2)), MAE = mean(absolute_error), Bias = mean(error), .groups = "drop"
    ) %>%
    complete(outer_site = sites, model = model_info$model,
             fill = list(n_inner_predictions = 0L, n_inner_sites_predicted = 0L)) %>%
    left_join(inner_site_perf, by = c("outer_site", "model")) %>%
    left_join(
      inner_diagnostics %>% group_by(outer_site, model) %>%
        summarise(successful_inner_folds = sum(valid), failed_inner_folds = sum(!valid), .groups = "drop"),
      by = c("outer_site", "model")
    ) %>%
    left_join(expected, by = "outer_site") %>%
    left_join(select(model_info, model, label, formula_text, complexity, model_index), by = "model") %>%
    mutate(
      successful_inner_folds = coalesce(successful_inner_folds, 0L),
      failed_inner_folds = coalesce(failed_inner_folds, expected_inner_sites),
      prediction_coverage = n_inner_predictions / expected_inner_observations,
      fold_coverage = successful_inner_folds / expected_inner_sites,
      complete_inner_coverage =
        n_inner_predictions == expected_inner_observations &
        n_inner_sites_predicted == expected_inner_sites &
        successful_inner_folds == expected_inner_sites & failed_inner_folds == 0L,
      candidate_available = is.finite(RMSE) & complete_inner_coverage,
      coverage_exclusion_reason = case_when(
        candidate_available ~ NA_character_,
        !is.finite(RMSE) ~ "no finite inner-CV RMSE",
        n_inner_sites_predicted < expected_inner_sites ~ "incomplete inner-site coverage",
        n_inner_predictions < expected_inner_observations ~ "incomplete inner-observation coverage",
        successful_inner_folds < expected_inner_sites ~ "one or more inner folds failed",
        TRUE ~ "incomplete inner coverage"
      )
    )

  selections <- inner_performance %>%
    group_by(outer_site) %>% group_modify(~ select_outer_model(.x)) %>% ungroup() %>%
    mutate(phase = phase, qa_rule = qa_rule, tie_threshold_RMSE_DOY = TIE_RMSE_DOY)

  if (REQUIRE_COMPLETE_INNER_COVERAGE && anyNA(selections$selected_model)) {
    bad <- selections %>% filter(is.na(selected_model)) %>% pull(outer_site)
    fwrite(filter(inner_performance, outer_site %in% bad),
           file.path(OTHER_DIR, paste0("ERROR_no_full_coverage_candidate_", qa_rule, "_", phase, ".csv")))
    stop("No full-coverage candidate for ", phase, " ", qa_rule, " outer Site(s): ", paste(bad, collapse = ", "))
  }

  inner_performance <- inner_performance %>%
    left_join(select(selections, outer_site, selected_model, raw_best_RMSE), by = "outer_site") %>%
    mutate(
      phase = phase, qa_rule = qa_rule, delta_from_best_RMSE = RMSE - raw_best_RMSE,
      within_tie_threshold = candidate_available & RMSE <= raw_best_RMSE + TIE_RMSE_DOY,
      selected = model == selected_model
    ) %>%
    select(phase, qa_rule, everything(), -raw_best_RMSE)

  message(sprintf("  Outer held-out-site refits/predictions: %d sites", length(sites)))
  context$selections <- selections
  set_worker_context(cluster, context)
  outer_results <- parallel_lapply_progress(
    cluster, sites, run_outer_site_worker, paste(phase, qa_rule, "outer sites"),
    batch_size = max(PARALLEL_WORKERS * 4L, 24L)
  )

  predictions <- bind_rows(lapply(outer_results, `[[`, "prediction"))
  outer_diagnostics <- bind_rows(lapply(outer_results, `[[`, "diagnostic"))
  preprocessing <- bind_rows(lapply(outer_results, `[[`, "preprocessing"))
  coefficients <- bind_rows(lapply(outer_results, `[[`, "coefficients"))
  outer_timings <- bind_rows(lapply(outer_results, `[[`, "timing"))
  message("  Outer refits/predictions complete.")

  if (any(!outer_diagnostics$valid)) {
    fwrite(filter(outer_diagnostics, !valid), file.path(OTHER_DIR, paste0("ERROR_outer_fit_", qa_rule, "_", phase, ".csv")))
    stop("At least one outer fit/prediction failed for ", phase, " ", qa_rule, ".")
  }

  selections <- selections %>%
    left_join(
      outer_diagnostics %>% select(
        outer_site, outer_fit_valid = valid, outer_fit_error = fit_error,
        outer_fit_singular = singular, outer_fit_convergence_message = convergence_message,
        outer_optimizer = optimizer_used, outer_fallback_used = fallback_used,
        outer_optimizer_limit_hit = optimizer_limit_hit, outer_time_limit_hit = time_limit_hit,
        outer_fit_seconds = fit_seconds
      ),
      by = "outer_site"
    )

  list(
    data = data, predictions = predictions, selections = selections,
    inner_performance = inner_performance, inner_predictions = inner_predictions,
    preprocessing = preprocessing, coefficients = coefficients,
    fit_diagnostics = bind_rows(inner_diagnostics, outer_diagnostics),
    fit_timings = bind_rows(inner_timings, outer_timings)
  )
}

# ==============================================================================
# 5. Execute nested LOSO
# ==============================================================================

message(sprintf("Starting PSOCK cluster with %d workers...", PARALLEL_WORKERS))
cluster <- parallel::makePSOCKcluster(PARALLEL_WORKERS)
parallel::clusterEvalQ(cluster, {
  suppressPackageStartupMessages({
    library(lme4)
    library(dplyr)
    library(tibble)
  })
  NULL
})
parallel::clusterExport(
  cluster,
  c(
    "calc_preprocessing", "apply_preprocessing", "fit_once", "safe_lmer", "safe_predict",
    "run_inner_pair_worker", "run_outer_site_worker"
  ),
  envir = environment()
)
message("PSOCK workers ready.")

analysis_start <- Sys.time()
analysis_sets <- tryCatch({
  out <- list()
  run_order <- expand_grid(qa_rule = QA_RULES, phase = c("SOS", "EOS"))
  for (i in seq_len(nrow(run_order))) {
    qa_rule <- run_order$qa_rule[[i]]
    phase <- run_order$phase[[i]]
    message(sprintf(
      "\n============================================================\nNested LOSO run %d/%d: %s | %s\n============================================================",
      i, nrow(run_order), phase,
      ifelse(qa_rule == "qa2", "PRIMARY joint QA = 2", "SENSITIVITY joint QA >= 1")
    ))
    out[[paste(qa_rule, phase, sep = "_")]] <- run_nested(
      cluster, prepare_phase(joined, phase, qa_rule), phase, qa_rule
    )
  }
  out
}, finally = {
  parallel::stopCluster(cluster)
  message("PSOCK cluster stopped.")
})

all_predictions <- bind_rows(lapply(analysis_sets, `[[`, "predictions"))
all_selections <- bind_rows(lapply(analysis_sets, `[[`, "selections"))
all_inner_performance <- bind_rows(lapply(analysis_sets, `[[`, "inner_performance"))
all_inner_predictions <- bind_rows(lapply(analysis_sets, `[[`, "inner_predictions"))
all_preprocessing <- bind_rows(lapply(analysis_sets, `[[`, "preprocessing"))
all_coefficients <- bind_rows(lapply(analysis_sets, `[[`, "coefficients"))
all_fit_diagnostics <- bind_rows(lapply(analysis_sets, `[[`, "fit_diagnostics"))
all_fit_timings <- bind_rows(lapply(analysis_sets, `[[`, "fit_timings"))

assert_unique(all_predictions, c("qa_rule", "phase", "Site", "Year", "species"), "nested outer predictions")
if (any(all_predictions$Site != all_predictions$outer_site)) stop("Prediction Site differs from outer Site.")

# ==============================================================================
# 6. Core summaries
# ==============================================================================

calc_group_metrics <- function(x) metric_row(x$observed_PAR_DOY, x$predicted_PAR_DOY, n_distinct(x$outer_site))

metrics_overall <- all_predictions %>%
  group_by(qa_rule, phase) %>% group_modify(~ calc_group_metrics(.x)) %>% ungroup()
metrics_species <- all_predictions %>%
  group_by(qa_rule, phase, species) %>% group_modify(~ calc_group_metrics(.x)) %>% ungroup() %>%
  mutate(species_name = recode(species, !!!SPECIES_LABELS), .after = species)
metrics_site <- all_predictions %>%
  group_by(qa_rule, phase, Site, species) %>% group_modify(~ calc_group_metrics(.x)) %>% ungroup() %>%
  mutate(mean_error = Bias, mean_absolute_error = MAE)
metrics_year <- all_predictions %>%
  group_by(qa_rule, phase, Year) %>% group_modify(~ calc_group_metrics(.x)) %>% ungroup()
site_balanced_overall <- metrics_site %>%
  group_by(qa_rule, phase) %>%
  summarise(
    N_sites = n(), site_balanced_RMSE = sqrt(mean(RMSE^2)),
    site_balanced_MAE = mean(MAE), site_balanced_Bias = mean(Bias),
    median_site_MAE = median(MAE), .groups = "drop"
  )

selection_frequency <- all_selections %>%
  filter(!is.na(selected_model)) %>% count(qa_rule, phase, selected_model, name = "n_outer_folds") %>%
  group_by(qa_rule, phase) %>% mutate(proportion = n_outer_folds / sum(n_outer_folds)) %>% ungroup() %>%
  complete(qa_rule, phase, selected_model = model_info$model, fill = list(n_outer_folds = 0L, proportion = 0)) %>%
  arrange(qa_rule, phase, selected_model)

term_selection <- all_selections %>%
  filter(!is.na(selected_model)) %>%
  left_join(
    select(model_info, model, includes_species, includes_elevation, evi_x_species, evi_x_elevation, species_x_elevation),
    by = c("selected_model" = "model")
  ) %>%
  group_by(qa_rule, phase) %>%
  summarise(
    n_outer_folds = n(),
    Species_n = sum(includes_species), Species_proportion = mean(includes_species),
    Elevation_n = sum(includes_elevation), Elevation_proportion = mean(includes_elevation),
    EVI_x_Species_n = sum(evi_x_species), EVI_x_Species_proportion = mean(evi_x_species),
    EVI_x_Elevation_n = sum(evi_x_elevation), EVI_x_Elevation_proportion = mean(evi_x_elevation),
    Species_x_Elevation_n = sum(species_x_elevation),
    Species_x_Elevation_proportion = mean(species_x_elevation), .groups = "drop"
  )

sos_eos_comparison <- all_selections %>%
  select(qa_rule, phase, outer_site, selected_model) %>%
  pivot_wider(names_from = phase, values_from = selected_model) %>%
  mutate(same_model_SOS_EOS = SOS == EOS)

qa_comparison <- if (all(c("qa1", "qa2") %in% QA_RULES)) {
  all_selections %>%
    select(qa_rule, phase, outer_site, selected_model) %>%
    pivot_wider(names_from = qa_rule, values_from = selected_model) %>%
    mutate(same_model_qa1_qa2 = qa1 == qa2)
} else tibble(
  phase = character(), outer_site = character(), qa1 = character(), qa2 = character(), same_model_qa1_qa2 = logical()
)

fit_failure_summary <- all_fit_diagnostics %>%
  mutate(failure_reason = case_when(
    valid & singular %in% TRUE ~ "valid singular fit",
    valid ~ "valid",
    rank_deficient %in% TRUE ~ "rank deficiency",
    time_limit_hit %in% TRUE ~ "fit time limit reached",
    capped_failure %in% TRUE ~ "optimizer cap reached",
    !is.na(convergence_message) ~ "convergence failure",
    !is.na(fit_error) ~ fit_error,
    TRUE ~ "other"
  )) %>%
  count(qa_rule, phase, fit_stage, model, failure_reason, name = "n")

old_files <- c(qa2 = OLD_QA2_FILE)
if ("qa1" %in% QA_RULES) old_files <- c(old_files, qa1 = OLD_QA1_FILE)
old_results <- bind_rows(lapply(names(old_files), function(q) {
  as_tibble(fread(old_files[[q]])) %>% mutate(qa_rule = q)
})) %>% mutate(phase = toupper(phase), model = model_abb)

previous_best <- old_results %>%
  group_by(qa_rule, phase) %>% slice_min(RMSE_cv, n = 1, with_ties = FALSE) %>% ungroup() %>%
  transmute(
    qa_rule, phase, previous_best_model = model, previous_RMSE = RMSE_cv,
    previous_MAE = MAE_cv, previous_Bias = Bias_cv, previous_R2 = R2_cv
  )
nested_vs_previous <- metrics_overall %>%
  left_join(previous_best, by = c("qa_rule", "phase")) %>%
  mutate(
    delta_RMSE_nested_minus_previous = RMSE - previous_RMSE,
    percent_RMSE_change = 100 * delta_RMSE_nested_minus_previous / previous_RMSE,
    comparison_note = "Previous value is the best fixed-candidate non-nested LOSO result; nested values include inner model selection."
  )

analysis_sample_summary <- bind_rows(lapply(names(analysis_sets), function(key) {
  x <- analysis_sets[[key]]$data
  tibble(
    analysis_set = key, N = nrow(x), N_sites = n_distinct(x$Site),
    N_BE = sum(x$species == "BE"), N_OK = sum(x$species == "OK"),
    sites_BE = n_distinct(x$Site[x$species == "BE"]), sites_OK = n_distinct(x$Site[x$species == "OK"])
  )
})) %>%
  separate(analysis_set, into = c("qa_rule", "phase"), sep = "_", remove = FALSE) %>%
  mutate(analysis_role = if_else(qa_rule == "qa2", "PRIMARY", "SENSITIVITY"))

# ==============================================================================
# 7. Fast generic site-block bootstrap
# ==============================================================================

method_metrics <- function(df, pred_cols, method_labels) {
  bind_rows(lapply(seq_along(pred_cols), function(i) {
    z <- metric_values(df$observed_PAR_DOY, df[[pred_cols[[i]]]])
    tibble(
      method = method_labels[[i]], N = as.integer(z["N"]), RMSE = z["RMSE"], MAE = z["MAE"],
      Bias = z["Bias"], R2 = z["R2"], CCC = z["CCC"], NSE = z["NSE"]
    )
  }))
}

method_improvements <- function(metrics, comparisons) {
  bind_rows(lapply(seq_len(nrow(comparisons)), function(i) {
    from <- metrics[metrics$method == comparisons$from_method[i], , drop = FALSE]
    to <- metrics[metrics$method == comparisons$to_method[i], , drop = FALSE]
    tibble(
      comparison = paste0(comparisons$from_method[i], " -> ", comparisons$to_method[i]),
      from_method = comparisons$from_method[i], to_method = comparisons$to_method[i],
      RMSE_improvement = from$RMSE - to$RMSE,
      MAE_improvement = from$MAE - to$MAE,
      abs_Bias_improvement = abs(from$Bias) - abs(to$Bias),
      R2_gain = to$R2 - from$R2, CCC_gain = to$CCC - from$CCC, NSE_gain = to$NSE - from$NSE
    )
  }))
}

fast_site_bootstrap <- function(df, phase, pred_cols, method_labels, comparisons, B, seed) {
  keep <- complete.cases(df[, c("Site", "observed_PAR_DOY", pred_cols)])
  df <- df[keep, , drop = FALSE]
  sites <- sort(unique(as.character(df$Site)))
  site_id <- match(as.character(df$Site), sites)
  n_sites <- length(sites)
  if (n_sites < 2L) stop("Bootstrap requires at least two sites: ", phase)

  set.seed(seed)
  counts <- rmultinom(B, size = n_sites, prob = rep(1 / n_sites, n_sites))
  aggregate_site <- function(v) drop(rowsum(v, site_id, reorder = TRUE))
  total_boot <- function(v) drop(crossprod(v, counts))

  obs <- df$observed_PAR_DOY
  n_s <- tabulate(site_id, nbins = n_sites)
  SO <- total_boot(aggregate_site(obs))
  SOO <- total_boot(aggregate_site(obs^2))
  N <- total_boot(n_s)
  mean_o <- SO / N
  SXX <- pmax(SOO - SO^2 / N, 0)

  metric_names <- c("RMSE", "MAE", "Bias", "R2", "CCC", "NSE")
  boot <- array(
    NA_real_, dim = c(B, length(pred_cols), length(metric_names)),
    dimnames = list(NULL, method_labels, metric_names)
  )

  for (j in seq_along(pred_cols)) {
    pred <- df[[pred_cols[[j]]]]
    err <- pred - obs
    SP <- total_boot(aggregate_site(pred))
    SPP <- total_boot(aggregate_site(pred^2))
    SOP <- total_boot(aggregate_site(obs * pred))
    SSE <- total_boot(aggregate_site(err^2))
    SAE <- total_boot(aggregate_site(abs(err)))
    SE <- total_boot(aggregate_site(err))

    mean_p <- SP / N
    SYY <- pmax(SPP - SP^2 / N, 0)
    SXY <- SOP - SO * SP / N
    valid_corr <- N > 1 & SXX > 0 & SYY > 0
    r2 <- rep(NA_real_, B)
    r2[valid_corr] <- SXY[valid_corr]^2 / (SXX[valid_corr] * SYY[valid_corr])

    ccc <- rep(NA_real_, B)
    ccc_denom <- SXX / (N - 1) + SYY / (N - 1) + (mean_o - mean_p)^2
    valid_ccc <- valid_corr & is.finite(ccc_denom) & ccc_denom > 0
    ccc[valid_ccc] <- 2 * (SXY[valid_ccc] / (N[valid_ccc] - 1)) / ccc_denom[valid_ccc]

    nse <- rep(NA_real_, B)
    valid_nse <- N > 1 & SXX > 0
    nse[valid_nse] <- 1 - SSE[valid_nse] / SXX[valid_nse]

    boot[, j, "RMSE"] <- sqrt(SSE / N)
    boot[, j, "MAE"] <- SAE / N
    boot[, j, "Bias"] <- SE / N
    boot[, j, "R2"] <- r2
    boot[, j, "CCC"] <- ccc
    boot[, j, "NSE"] <- nse
  }

  point_metrics <- method_metrics(df, pred_cols, method_labels)
  point_improvements <- method_improvements(point_metrics, comparisons)

  method_ci <- bind_rows(lapply(seq_along(method_labels), function(j) {
    bind_rows(lapply(metric_names, function(metric) {
      values <- boot[, j, metric]
      tibble(
        phase = phase, method = method_labels[[j]], metric = metric,
        estimate = point_metrics[[metric]][j],
        ci_lower = quantile(values, 0.025, na.rm = TRUE),
        ci_upper = quantile(values, 0.975, na.rm = TRUE),
        bootstrap_reps = B, bootstrap_unit = "Site"
      )
    }))
  }))

  improvement_names <- c(
    "RMSE_improvement", "MAE_improvement", "abs_Bias_improvement",
    "R2_gain", "CCC_gain", "NSE_gain"
  )
  improvement_ci <- bind_rows(lapply(seq_len(nrow(comparisons)), function(i) {
    from_i <- match(comparisons$from_method[i], method_labels)
    to_i <- match(comparisons$to_method[i], method_labels)
    values <- list(
      RMSE_improvement = boot[, from_i, "RMSE"] - boot[, to_i, "RMSE"],
      MAE_improvement = boot[, from_i, "MAE"] - boot[, to_i, "MAE"],
      abs_Bias_improvement = abs(boot[, from_i, "Bias"]) - abs(boot[, to_i, "Bias"]),
      R2_gain = boot[, to_i, "R2"] - boot[, from_i, "R2"],
      CCC_gain = boot[, to_i, "CCC"] - boot[, from_i, "CCC"],
      NSE_gain = boot[, to_i, "NSE"] - boot[, from_i, "NSE"]
    )
    bind_rows(lapply(improvement_names, function(metric) {
      tibble(
        phase = phase,
        comparison = paste0(comparisons$from_method[i], " -> ", comparisons$to_method[i]),
        from_method = comparisons$from_method[i], to_method = comparisons$to_method[i], metric = metric,
        estimate = point_improvements[[metric]][i],
        ci_lower = quantile(values[[metric]], 0.025, na.rm = TRUE),
        ci_upper = quantile(values[[metric]], 0.975, na.rm = TRUE),
        bootstrap_reps = B, bootstrap_unit = "Site"
      )
    }))
  }))

  list(
    metrics = point_metrics, improvements = point_improvements,
    method_ci = method_ci, improvement_ci = improvement_ci
  )
}

baseline_comparison <- function(x) {
  base <- metric_values(x$observed_PAR_DOY, x$evi_phenodate_DOY)
  nest <- metric_values(x$observed_PAR_DOY, x$predicted_PAR_DOY)
  tibble(
    N = as.integer(base["N"]), N_sites = n_distinct(x$outer_site),
    baseline_RMSE = base["RMSE"], recalibrated_RMSE = nest["RMSE"], RMSE_improvement_days = base["RMSE"] - nest["RMSE"],
    baseline_MAE = base["MAE"], recalibrated_MAE = nest["MAE"], MAE_improvement_days = base["MAE"] - nest["MAE"],
    baseline_Bias = base["Bias"], recalibrated_Bias = nest["Bias"],
    abs_Bias_improvement_days = abs(base["Bias"]) - abs(nest["Bias"]),
    baseline_R2 = base["R2"], recalibrated_R2 = nest["R2"], R2_change = nest["R2"] - base["R2"],
    baseline_CCC = base["CCC"], recalibrated_CCC = nest["CCC"], CCC_change = nest["CCC"] - base["CCC"],
    baseline_NSE = base["NSE"], recalibrated_NSE = nest["NSE"], NSE_change = nest["NSE"] - base["NSE"]
  )
}

baseline_vs_recalibrated <- all_predictions %>%
  group_by(qa_rule, phase) %>% group_modify(~ baseline_comparison(.x)) %>% ungroup() %>%
  mutate(analysis_role = if_else(qa_rule == "qa2", "PRIMARY", "SENSITIVITY"), .after = qa_rule)
baseline_vs_recalibrated_by_year <- all_predictions %>%
  group_by(qa_rule, phase, Year) %>% group_modify(~ baseline_comparison(.x)) %>% ungroup() %>%
  mutate(analysis_role = if_else(qa_rule == "qa2", "PRIMARY", "SENSITIVITY"), .after = qa_rule)

# ==============================================================================
# 8. Four-way QA2 comparison and vectorized bootstrap
# ==============================================================================

FOUR_WAY_METHODS <- c("Raw EVI50", "Global offset-only", "Species-specific offset-only", "Nested recalibrated")
FOUR_WAY_COLS <- c("pred_raw", "pred_global_offset", "pred_species_offset", "pred_nested")
FOUR_WAY_COMPARISONS <- tribble(
  ~from_method, ~to_method,
  "Raw EVI50", "Global offset-only",
  "Raw EVI50", "Species-specific offset-only",
  "Global offset-only", "Species-specific offset-only",
  "Global offset-only", "Nested recalibrated",
  "Species-specific offset-only", "Nested recalibrated",
  "Raw EVI50", "Nested recalibrated"
)

four_way_pred <- all_predictions %>%
  filter(qa_rule == "qa2") %>%
  mutate(
    Site = as.character(Site), outer_site = as.character(outer_site), species = as.character(species),
    Year = as.integer(Year), phase = toupper(phase), offset_difference = observed_PAR_DOY - evi_phenodate_DOY
  ) %>%
  arrange(phase, Site, Year, species)
if (!nrow(four_way_pred)) stop("No QA2 predictions for four-way comparison.")

phase_totals <- four_way_pred %>%
  group_by(phase) %>%
  summarise(phase_n = n(), phase_sum = sum(offset_difference), phase_sites = n_distinct(Site), .groups = "drop")
species_totals <- four_way_pred %>%
  group_by(phase, species) %>%
  summarise(species_n = n(), species_sum = sum(offset_difference), species_sites = n_distinct(Site), .groups = "drop")
site_totals <- four_way_pred %>%
  group_by(phase, Site, outer_site, species) %>%
  summarise(site_n = n(), site_sum = sum(offset_difference), .groups = "drop") %>%
  left_join(phase_totals, by = "phase") %>%
  left_join(species_totals, by = c("phase", "species")) %>%
  mutate(
    global_offset_DOY = (phase_sum - site_sum) / (phase_n - site_n),
    global_n_training_observations = phase_n - site_n,
    global_n_training_sites = phase_sites - 1L,
    species_offset_DOY = (species_sum - site_sum) / (species_n - site_n),
    species_n_training_observations = species_n - site_n,
    species_n_training_sites = species_sites - 1L
  )

if (any(!is.finite(site_totals$global_offset_DOY)) || any(!is.finite(site_totals$species_offset_DOY))) {
  stop("Invalid leave-one-site-out offset estimate.")
}

global_offset_params <- site_totals %>%
  select(phase, outer_site, species, global_offset_DOY, global_n_training_observations, global_n_training_sites)
species_offset_params <- site_totals %>%
  select(phase, outer_site, species, species_offset_DOY, species_n_training_observations, species_n_training_sites)

four_way_wide <- four_way_pred %>%
  left_join(global_offset_params, by = c("phase", "outer_site", "species")) %>%
  left_join(species_offset_params, by = c("phase", "outer_site", "species")) %>%
  mutate(
    pred_raw = evi_phenodate_DOY,
    pred_global_offset = evi_phenodate_DOY + global_offset_DOY,
    pred_species_offset = evi_phenodate_DOY + species_offset_DOY,
    pred_nested = predicted_PAR_DOY
  )

message(sprintf("Running vectorized four-way site-block bootstrap (%d replicates)...", BOOTSTRAP_REPS))
four_way_boot_start <- Sys.time()
four_way_boot <- lapply(c("SOS", "EOS"), function(ph) {
  fast_site_bootstrap(
    filter(four_way_wide, phase == ph), ph, FOUR_WAY_COLS, FOUR_WAY_METHODS,
    FOUR_WAY_COMPARISONS, BOOTSTRAP_REPS, BOOTSTRAP_SEED + ifelse(ph == "EOS", 1000L, 0L)
  )
})
names(four_way_boot) <- c("SOS", "EOS")
message("Vectorized four-way bootstrap complete in ", format_duration(as.numeric(difftime(Sys.time(), four_way_boot_start, units = "secs"))), ".")

four_way_metrics <- bind_rows(lapply(names(four_way_boot), function(ph) {
  four_way_boot[[ph]]$metrics %>%
    mutate(phase = ph, N_sites = n_distinct(four_way_wide$Site[four_way_wide$phase == ph]), .before = 1)
})) %>% mutate(method = factor(method, levels = FOUR_WAY_METHODS)) %>% arrange(phase, method)
four_way_improvements <- bind_rows(lapply(names(four_way_boot), function(ph) {
  mutate(four_way_boot[[ph]]$improvements, phase = ph, .before = 1)
}))
four_way_method_ci <- bind_rows(lapply(four_way_boot, `[[`, "method_ci"))
four_way_improvement_ci <- bind_rows(lapply(four_way_boot, `[[`, "improvement_ci"))

four_way_by_year <- four_way_wide %>%
  group_by(phase, Year) %>%
  group_modify(~ method_metrics(.x, FOUR_WAY_COLS, FOUR_WAY_METHODS)) %>% ungroup() %>%
  mutate(method = factor(method, levels = FOUR_WAY_METHODS)) %>% arrange(phase, Year, method)
four_way_by_species <- four_way_wide %>%
  group_by(phase, species) %>%
  group_modify(~ method_metrics(.x, FOUR_WAY_COLS, FOUR_WAY_METHODS)) %>% ungroup() %>%
  mutate(method = factor(method, levels = FOUR_WAY_METHODS)) %>% arrange(phase, species, method)
four_way_long <- four_way_wide %>%
  select(
    phase, Site, outer_site, Year, species, elevation, evi_phenodate_DOY, observed_PAR_DOY, selected_model,
    global_offset_DOY, global_n_training_observations, global_n_training_sites,
    species_offset_DOY, species_n_training_observations, species_n_training_sites,
    all_of(FOUR_WAY_COLS)
  ) %>%
  pivot_longer(all_of(FOUR_WAY_COLS), names_to = "method_key", values_to = "predicted_DOY") %>%
  mutate(
    method = recode(
      method_key, pred_raw = "Raw EVI50", pred_global_offset = "Global offset-only",
      pred_species_offset = "Species-specific offset-only", pred_nested = "Nested recalibrated"
    ),
    method = factor(method, levels = FOUR_WAY_METHODS),
    error = predicted_DOY - observed_PAR_DOY, absolute_error = abs(error)
  ) %>% select(-method_key)

# Familiar baseline-vs-nested bootstrap table, extracted from the same QA2 bootstrap.
qa2_baseline_bootstrap <- bind_rows(
  four_way_method_ci %>% filter(method == "Raw EVI50") %>% mutate(statistic = paste0("baseline_", metric)),
  four_way_method_ci %>% filter(method == "Nested recalibrated") %>% mutate(statistic = paste0("recalibrated_", metric))
) %>%
  transmute(
    qa_rule = "qa2", analysis_role = "PRIMARY", phase, statistic, estimate,
    ci_low = ci_lower, ci_high = ci_upper, bootstrap_reps, bootstrap_unit
  )
qa2_improvement_bootstrap <- four_way_improvement_ci %>%
  filter(comparison == "Raw EVI50 -> Nested recalibrated") %>%
  mutate(statistic = recode(
    metric,
    RMSE_improvement = "RMSE_improvement_days", MAE_improvement = "MAE_improvement_days",
    abs_Bias_improvement = "abs_Bias_improvement_days", R2_gain = "R2_change",
    CCC_gain = "CCC_change", NSE_gain = "NSE_change"
  )) %>%
  transmute(
    qa_rule = "qa2", analysis_role = "PRIMARY", phase, statistic, estimate,
    ci_low = ci_lower, ci_high = ci_upper, bootstrap_reps, bootstrap_unit
  )

# Optional QA>=1 two-way bootstrap in FINAL mode, using the same fast engine.
qa1_baseline_bootstrap <- tibble()
if ("qa1" %in% QA_RULES) {
  two_way_comparisons <- tibble(from_method = "Raw EVI50", to_method = "Nested recalibrated")
  qa1_boot <- lapply(c("SOS", "EOS"), function(ph) {
    x <- all_predictions %>%
      filter(qa_rule == "qa1", phase == ph) %>%
      mutate(pred_raw = evi_phenodate_DOY, pred_nested = predicted_PAR_DOY)
    fast_site_bootstrap(
      x, ph, c("pred_raw", "pred_nested"), c("Raw EVI50", "Nested recalibrated"),
      two_way_comparisons, BOOTSTRAP_REPS, BOOTSTRAP_SEED + 10000L + ifelse(ph == "EOS", 1000L, 0L)
    )
  })
  names(qa1_boot) <- c("SOS", "EOS")
  qa1_method_ci <- bind_rows(lapply(qa1_boot, `[[`, "method_ci"))
  qa1_imp_ci <- bind_rows(lapply(qa1_boot, `[[`, "improvement_ci"))
  qa1_baseline_bootstrap <- bind_rows(
    qa1_method_ci %>% filter(method == "Raw EVI50") %>% mutate(statistic = paste0("baseline_", metric)),
    qa1_method_ci %>% filter(method == "Nested recalibrated") %>% mutate(statistic = paste0("recalibrated_", metric)),
    qa1_imp_ci %>% mutate(statistic = recode(
      metric,
      RMSE_improvement = "RMSE_improvement_days", MAE_improvement = "MAE_improvement_days",
      abs_Bias_improvement = "abs_Bias_improvement_days", R2_gain = "R2_change",
      CCC_gain = "CCC_change", NSE_gain = "NSE_change"
    ))
  ) %>%
    transmute(
      qa_rule = "qa1", analysis_role = "SENSITIVITY", phase, statistic, estimate,
      ci_low = ci_lower, ci_high = ci_upper, bootstrap_reps, bootstrap_unit
    )
}

# ==============================================================================
# 9. Integrity checks
# ==============================================================================

selected_perf <- all_inner_performance %>% filter(selected)
checks <- tibble(
  check = c(
    "outer predictions unique",
    "outer test sites absent from outer training",
    "inner test sites absent from inner training",
    "all predictions fixed-effects-only",
    "all selected candidates have complete inner coverage",
    "all outer fits and predictions valid",
    "four-way predictions complete and finite",
    "four-way bootstrap estimates finite"
  ),
  passed = c(
    !anyDuplicated(all_predictions[c("qa_rule", "phase", "Site", "Year", "species")]),
    !any(all_fit_diagnostics$fit_stage == "outer" & all_fit_diagnostics$outer_site_in_training %in% TRUE),
    !any(all_fit_diagnostics$fit_stage == "inner" & all_fit_diagnostics$inner_site_in_training %in% TRUE),
    all(all_fit_diagnostics$fixed_effect_prediction),
    nrow(selected_perf) == nrow(all_selections) && all(selected_perf$complete_inner_coverage),
    all(all_fit_diagnostics$valid[all_fit_diagnostics$fit_stage == "outer"]),
    all(complete.cases(four_way_wide[, c("pred_raw", "pred_global_offset", "pred_species_offset", "pred_nested")])),
    all(is.finite(four_way_method_ci$estimate)) && all(is.finite(four_way_improvement_ci$estimate))
  )
)
fwrite(checks, file.path(OTHER_DIR, "analysis_integrity_checks.csv"))
if (any(!checks$passed)) stop("One or more integrity checks failed; see analysis_integrity_checks.csv.")

# ==============================================================================
# 10. Save outputs
# ==============================================================================

message("Writing output tables...")

# Main: primary QA2
fwrite(filter(all_predictions, qa_rule == "qa2"), file.path(MAIN_DIR, "nested_predictions_qa2.csv"))
fwrite(filter(all_selections, qa_rule == "qa2"), file.path(MAIN_DIR, "outer_fold_model_selection_qa2.csv"))
fwrite(filter(metrics_overall, qa_rule == "qa2"), file.path(MAIN_DIR, "nested_metrics_qa2.csv"))
fwrite(filter(selection_frequency, qa_rule == "qa2"), file.path(MAIN_DIR, "selected_model_frequency_qa2.csv"))
fwrite(filter(baseline_vs_recalibrated, qa_rule == "qa2"), file.path(MAIN_DIR, "baseline_vs_recalibrated_metrics_qa2.csv"))
fwrite(bind_rows(qa2_baseline_bootstrap, qa2_improvement_bootstrap), file.path(MAIN_DIR, "baseline_vs_recalibrated_bootstrap_qa2.csv"))
fwrite(filter(metrics_year, qa_rule == "qa2"), file.path(MAIN_DIR, "nested_metrics_by_year_qa2.csv"))
fwrite(four_way_wide, file.path(MAIN_DIR, "four_way_predictions_qa2.csv"))
fwrite(four_way_metrics, file.path(MAIN_DIR, "four_way_metrics_qa2.csv"))
fwrite(four_way_improvements, file.path(MAIN_DIR, "four_way_improvements_qa2.csv"))
fwrite(four_way_method_ci, file.path(MAIN_DIR, "four_way_method_bootstrap_ci_qa2.csv"))
fwrite(four_way_improvement_ci, file.path(MAIN_DIR, "four_way_improvement_bootstrap_ci_qa2.csv"))

# Supplementary
if ("qa1" %in% QA_RULES) {
  fwrite(filter(all_predictions, qa_rule == "qa1"), file.path(SUPP_DIR, "nested_predictions_qa1.csv"))
  fwrite(filter(all_selections, qa_rule == "qa1"), file.path(SUPP_DIR, "outer_fold_model_selection_qa1.csv"))
  fwrite(filter(metrics_overall, qa_rule == "qa1"), file.path(SUPP_DIR, "nested_metrics_qa1.csv"))
  fwrite(filter(selection_frequency, qa_rule == "qa1"), file.path(SUPP_DIR, "selected_model_frequency_qa1.csv"))
  fwrite(filter(baseline_vs_recalibrated, qa_rule == "qa1"), file.path(SUPP_DIR, "baseline_vs_recalibrated_metrics_qa1.csv"))
  fwrite(qa1_baseline_bootstrap, file.path(SUPP_DIR, "baseline_vs_recalibrated_bootstrap_qa1.csv"))
  fwrite(qa_comparison, file.path(SUPP_DIR, "selected_model_comparison_qa1_vs_qa2.csv"))
}
fwrite(baseline_vs_recalibrated_by_year, file.path(SUPP_DIR, "baseline_vs_recalibrated_by_year.csv"))
fwrite(all_inner_performance, file.path(SUPP_DIR, "inner_model_performance_all.csv"))
fwrite(metrics_site, file.path(SUPP_DIR, "nested_metrics_by_site.csv"))
fwrite(metrics_species, file.path(SUPP_DIR, "nested_metrics_by_species.csv"))
fwrite(metrics_year, file.path(SUPP_DIR, "nested_metrics_by_year_all.csv"))
fwrite(site_balanced_overall, file.path(SUPP_DIR, "nested_metrics_site_balanced.csv"))
fwrite(selection_frequency, file.path(SUPP_DIR, "selected_model_frequency_all.csv"))
fwrite(term_selection, file.path(SUPP_DIR, "selected_term_frequency.csv"))
fwrite(sos_eos_comparison, file.path(SUPP_DIR, "selected_model_comparison_sos_vs_eos.csv"))
fwrite(analysis_sample_summary, file.path(SUPP_DIR, "analysis_sample_summary.csv"))
fwrite(global_offset_params, file.path(SUPP_DIR, "global_offset_parameters_by_outer_site_qa2.csv"))
fwrite(species_offset_params, file.path(SUPP_DIR, "species_specific_offset_parameters_by_outer_site_qa2.csv"))
fwrite(four_way_by_year, file.path(SUPP_DIR, "four_way_metrics_by_year_qa2.csv"))
fwrite(four_way_by_species, file.path(SUPP_DIR, "four_way_metrics_by_species_qa2.csv"))
fwrite(four_way_long, file.path(SUPP_DIR, "four_way_predictions_long_qa2.csv"))

# Others: diagnostics and bulky intermediate outputs
fwrite(
  all_inner_performance %>% filter(!candidate_available) %>%
    select(
      qa_rule, phase, outer_site, model, label, RMSE, MAE, Bias,
      expected_inner_sites, successful_inner_folds, failed_inner_folds,
      expected_inner_observations, n_inner_predictions, n_inner_sites_predicted,
      fold_coverage, prediction_coverage, coverage_exclusion_reason
    ),
  file.path(OTHER_DIR, "inner_candidate_coverage_exclusions.csv")
)
fwrite(filter(all_inner_predictions, qa_rule == "qa2"), file.path(OTHER_DIR, "inner_predictions_all_models_qa2.csv"))
if ("qa1" %in% QA_RULES) {
  fwrite(filter(all_inner_predictions, qa_rule == "qa1"), file.path(OTHER_DIR, "inner_predictions_all_models_qa1.csv"))
}
fwrite(all_preprocessing, file.path(OTHER_DIR, "preprocessing_parameters_by_outer_fold.csv"))
fwrite(all_coefficients, file.path(OTHER_DIR, "selected_model_coefficients_by_outer_fold.csv"))
fwrite(all_fit_diagnostics, file.path(OTHER_DIR, "fit_diagnostics_all_inner_outer_models.csv"))
fwrite(all_fit_timings, file.path(OTHER_DIR, "fit_timing_all.csv"))
fwrite(
  filter(all_fit_timings, slow_fit | fallback_used | optimizer_limit_hit | time_limit_hit | capped_failure),
  file.path(OTHER_DIR, "slow_fallback_or_capped_fits.csv")
)
fwrite(fit_failure_summary, file.path(OTHER_DIR, "fit_failure_summary.csv"))
fwrite(nested_vs_previous, file.path(OTHER_DIR, "nested_vs_previous_nonnested_loso.csv"))

input_manifest <- tibble(
  role = c("Whittaker 50% HLS phenodates", "Finalized PAR phenodates", "Site elevation metadata", "Previous non-nested QA2"),
  path = c(EVI_FILE, PAR_FILE, META_FILE, OLD_QA2_FILE)
) %>%
  mutate(bytes = as.numeric(file.info(path)$size), modified = as.character(file.info(path)$mtime))
if ("qa1" %in% QA_RULES) {
  input_manifest <- bind_rows(
    input_manifest,
    tibble(
      role = "Previous non-nested QA>=1", path = OLD_QA1_FILE,
      bytes = as.numeric(file.info(OLD_QA1_FILE)$size), modified = as.character(file.info(OLD_QA1_FILE)$mtime)
    )
  )
}
fwrite(input_manifest, file.path(OTHER_DIR, "input_manifest.csv"))
writeLines(capture.output(sessionInfo()), file.path(OTHER_DIR, "R_session_info.txt"), useBytes = TRUE)

# ==============================================================================
# 11. Compact diagnostic figures
# ==============================================================================

theme_diag <- function() {
  theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92"),
      strip.text = element_text(face = "bold"), legend.position = "bottom",
      plot.title = element_text(face = "bold")
    )
}
png_device <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"
save_plot <- function(p, name, width = 8, height = 5) {
  ggsave(file.path(FIG_DIR, name), p, device = png_device, width = width, height = height, units = "in", dpi = 300, bg = "white")
}
species_colors <- c(BE = "#0072B2", OK = "#D55E00")

for (qa in QA_RULES) {
  pdat <- filter(all_predictions, qa_rule == qa)
  p_obs <- ggplot(pdat, aes(observed_PAR_DOY, predicted_PAR_DOY, color = species)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey35") +
    geom_point(alpha = 0.75, size = 2) +
    geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed", linewidth = 0.6) +
    facet_wrap(~ phase, scales = "free") +
    scale_color_manual(values = species_colors, labels = SPECIES_LABELS) +
    labs(
      title = paste("Nested outer-site predictions -", toupper(qa)),
      x = "Observed PAR phenodate (DOY)", y = "Nested predicted PAR phenodate (DOY)", color = "Species"
    ) + theme_diag()
  save_plot(p_obs, paste0("observed_vs_predicted_", qa, ".png"), 8, 4.5)

  p_freq <- selection_frequency %>% filter(qa_rule == qa) %>%
    ggplot(aes(selected_model, n_outer_folds, fill = selected_model)) +
    geom_col(show.legend = FALSE) + facet_wrap(~ phase, scales = "free_y") +
    scale_fill_viridis_d(option = "C", end = 0.9) +
    labs(title = paste("Selected model frequency -", toupper(qa)), x = "Candidate model", y = "Outer folds") +
    theme_diag()
  save_plot(p_freq, paste0("selected_model_frequency_", qa, ".png"), 8, 4.3)

  p_inner <- all_inner_performance %>% filter(qa_rule == qa, candidate_available) %>%
    ggplot(aes(model, RMSE, fill = model)) +
    geom_boxplot(outlier.shape = NA, show.legend = FALSE) +
    geom_jitter(width = 0.12, alpha = 0.35, size = 0.8, show.legend = FALSE) +
    facet_wrap(~ phase, scales = "free_y") + scale_fill_viridis_d(option = "C", end = 0.9) +
    labs(title = paste("Inner-LOSO RMSE -", toupper(qa)), x = "Candidate model", y = "RMSE (DOY)") +
    theme_diag()
  save_plot(p_inner, paste0("inner_rmse_distribution_", qa, ".png"), 8, 4.5)
}

p_four_rmse <- ggplot(four_way_metrics, aes(method, RMSE, fill = method)) +
  geom_col(show.legend = FALSE) + geom_text(aes(label = sprintf("%.2f", RMSE)), vjust = -0.4, size = 3.4) +
  facet_wrap(~ phase, scales = "free_y") +
  labs(title = "Four-way held-out comparison", x = NULL, y = "RMSE (DOY)") +
  theme_diag() + theme(axis.text.x = element_text(angle = 20, hjust = 1))
save_plot(p_four_rmse, "four_way_rmse_qa2.png", 9, 4.7)

p_four_scatter <- ggplot(four_way_long, aes(observed_PAR_DOY, predicted_DOY, color = species)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey35") +
  geom_point(alpha = 0.75, size = 1.7) +
  facet_grid(phase ~ method, scales = "free") +
  scale_color_manual(values = species_colors, labels = SPECIES_LABELS) +
  labs(
    title = "Four-way held-out prediction comparison",
    x = "Observed PAR phenodate (DOY)", y = "Predicted phenodate (DOY)", color = "Species"
  ) + theme_diag()
save_plot(p_four_scatter, "four_way_observed_vs_predicted_qa2.png", 13, 6.3)

# ==============================================================================
# 12. Run summary
# ==============================================================================

elapsed_total <- as.numeric(difftime(Sys.time(), analysis_start, units = "secs"))
slow_summary <- all_fit_timings %>%
  summarise(
    total_fits = n(), valid_fits = sum(valid), fallback_fits = sum(fallback_used),
    limit_hits = sum(optimizer_limit_hit), time_limit_hits = sum(time_limit_hit),
    capped_failures = sum(capped_failure),
    slow_fits = sum(slow_fit), max_fit_seconds = max(fit_seconds, na.rm = TRUE)
  )

summary_lines <- c(
  "NESTED LOSO RUN SUMMARY",
  "=======================",
  paste("Run mode:", toupper(RUN_MODE)),
  paste("QA rules:", paste(QA_RULES, collapse = ", ")),
  paste("PSOCK workers:", PARALLEL_WORKERS),
  paste("PSOCK batch size:", PSOCK_BATCH_SIZE),
  paste("Bootstrap replicates:", BOOTSTRAP_REPS),
  paste("Inner control:", sprintf("bobyqa %d eval / %ss; nloptwrap %d eval / %ss; calc.derivs=%s",
    LMM_CONFIG$inner$primary_limit, LMM_CONFIG$inner$primary_timeout,
    LMM_CONFIG$inner$fallback_limit, LMM_CONFIG$inner$fallback_timeout, LMM_CONFIG$inner$calc_derivs)),
  paste("Outer control:", sprintf("bobyqa %d eval / %ss; nloptwrap %d eval / %ss; calc.derivs=%s",
    LMM_CONFIG$outer$primary_limit, LMM_CONFIG$outer$primary_timeout,
    LMM_CONFIG$outer$fallback_limit, LMM_CONFIG$outer$fallback_timeout, LMM_CONFIG$outer$calc_derivs)),
  paste("Total elapsed:", format_duration(elapsed_total)),
  paste("Total LMM fits:", slow_summary$total_fits),
  paste("Fallback fits:", slow_summary$fallback_fits),
  paste("Optimizer limit hits:", slow_summary$limit_hits),
  paste("Time-limit hits:", slow_summary$time_limit_hits),
  paste("Capped failures:", slow_summary$capped_failures),
  paste("Fits >=", SLOW_FIT_SECONDS, "s:", slow_summary$slow_fits),
  paste("Maximum fit time (s):", sprintf("%.2f", slow_summary$max_fit_seconds)),
  "",
  "Primary QA2 metrics:",
  paste(capture.output(print(filter(metrics_overall, qa_rule == "qa2"))), collapse = "\n"),
  "",
  "Four-way QA2 metrics:",
  paste(capture.output(print(four_way_metrics)), collapse = "\n")
)
writeLines(summary_lines, file.path(OTHER_DIR, "run_summary.txt"), useBytes = TRUE)

cat("\n============================================================\n")
cat("NESTED LOSO WORKFLOW COMPLETE\n")
cat("============================================================\n")
cat("Mode: ", toupper(RUN_MODE), "\n", sep = "")
cat("Elapsed: ", format_duration(elapsed_total), "\n", sep = "")
cat("Fallback fits: ", slow_summary$fallback_fits, " | time-limit hits: ", slow_summary$time_limit_hits,
    " | capped failures: ", slow_summary$capped_failures,
    " | slow fits: ", slow_summary$slow_fits, "\n", sep = "")
cat("MAIN: ", MAIN_DIR, "\n", sep = "")
cat("SUPPLEMENTARY: ", SUPP_DIR, "\n", sep = "")
cat("OTHERS: ", OTHER_DIR, "\n", sep = "")
cat("FIGURES: ", FIG_DIR, "\n", sep = "")
