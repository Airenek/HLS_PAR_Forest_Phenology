# ==============================================================================
# Step 2: Comprehensive Statistical Comparison Across Amplitude-Reference Variants
#         (V0-V5) on Own QA2, Pairwise Matched QA2, and Common All-Variant QA2
#
# Replicates exact metric & cluster-bootstrap definitions from scripts/analysis.R
# and scripts/year_controlled.R (B = 10,000, seed = 20261110L).
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

resolve_assessment_dirs <- function() {
  wd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  cand_wd <- file.path(wd, "diagnostics", "evi_amplitude_reference_assessment")
  if (file.exists(file.path(wd, "data", "analysis", "qa2_records.csv"))) return(list(wf_root = wd, assess_dir = cand_wd))
  f_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f_arg) > 0) {
    sp <- normalizePath(sub("^--file=", "", f_arg[1]), winslash = "/", mustWork = FALSE)
    assess_dir <- dirname(dirname(sp))
    wf_root <- dirname(dirname(assess_dir))
    if (file.exists(file.path(wf_root, "data", "analysis", "qa2_records.csv"))) {
      return(list(wf_root = wf_root, assess_dir = assess_dir))
    }
  }
  wd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  cand <- file.path(wd, "diagnostics", "evi_amplitude_reference_assessment")
  if (file.exists(file.path(wd, "data", "analysis", "qa2_records.csv"))) {
    return(list(wf_root = wd, assess_dir = cand))
  }
  stop("Cannot resolve workflow root.")
}

DIRS <- resolve_assessment_dirs()
WF_ROOT <- DIRS$wf_root
ASSESS_DIR <- DIRS$assess_dir
DATA_OUT <- file.path(ASSESS_DIR, "data")
TAB_OUT  <- file.path(ASSESS_DIR, "tables")

B_BOOT    <- 10000L
BOOT_SEED <- 20261110L

VARIANTS <- c("V0", "V1", "V2", "V3", "V4", "V5")

# Load calibration extraction table (filtered to BE/OK paired universe)
cal_raw <- fread(file.path(DATA_OUT, "calibration_site_year_all_variants.csv")) %>%
  as_tibble() %>%
  mutate(Site = as.character(Site)) %>%
  filter(!is.na(par_doy), Species %in% c("BE", "OK"))

# ------------------------------------------------------------------------------
# Helper functions matching scripts/analysis.R & scripts/year_controlled.R
# ------------------------------------------------------------------------------
ci_95 <- function(z) {
  z <- z[is.finite(z)]
  if (length(z) < 100L) return(c(NA_real_, NA_real_))
  unname(quantile(z, c(0.025, 0.975), names = FALSE))
}

# Build whole-site weight matrix for a sorted vector of Site IDs
make_weight_matrix <- function(site_ids, B = B_BOOT, seed = BOOT_SEED) {
  k <- length(site_ids)
  set.seed(seed)
  t(replicate(B, tabulate(sample.int(k, k, replace = TRUE), nbins = k)))
}

# Compute pooled / between / within summary & cluster bootstrap draws
# Accepts pre-computed site weight matrix W matching sorted unique Site IDs of prepared d
eval_level_draws <- function(df, level, x_col, y_col = "par_doy", W = NULL) {
  d <- df %>%
    transmute(Site = as.character(Site), x = .data[[x_col]], y = .data[[y_col]]) %>%
    filter(is.finite(x), is.finite(y))

  if (level == "between") {
    d <- d %>% group_by(Site) %>% summarise(x = mean(x), y = mean(y), .groups = "drop")
  } else if (level == "within") {
    d <- d %>% group_by(Site) %>% filter(n() >= 2L) %>%
      mutate(x = x - mean(x), y = y - mean(y)) %>% ungroup()
  }

  n_obs   <- nrow(d)
  n_sites <- n_distinct(d$Site)
  if (n_obs < 3L || n_sites < 3L || sd(d$x) == 0 || sd(d$y) == 0) {
    return(list(
      point = c(n = n_obs, sites = n_sites, r = NA_real_, slope = NA_real_,
                gap = NA_real_, rmse = NA_real_, mae = NA_real_,
                sd_x = NA_real_, sd_y = NA_real_),
      draws = tibble(r = numeric(0), slope = numeric(0), gap = numeric(0),
                     rmse = numeric(0), mae = numeric(0), sd_x = numeric(0), sd_y = numeric(0))
    ))
  }

  r_pt     <- cor(d$x, d$y)
  slope_pt <- cov(d$x, d$y) / var(d$x)
  gap_pt   <- mean(d$y - d$x)
  rmse_pt  <- sqrt(mean((d$y - d$x)^2))
  mae_pt   <- mean(abs(d$y - d$x))
  sdx_pt   <- sd(d$x)
  sdy_pt   <- sd(d$y)

  z <- d %>%
    group_by(Site) %>%
    summarise(
      n   = n(),
      sx  = sum(x),
      sy  = sum(y),
      xx  = sum(x * x),
      yy  = sum(y * y),
      xy  = sum(x * y),
      se2 = sum((y - x)^2),
      sae = sum(abs(y - x)),
      .groups = "drop"
    ) %>%
    arrange(Site)

  if (is.null(W)) {
    W <- make_weight_matrix(z$Site)
  } else {
    stopifnot(ncol(W) == nrow(z))
  }

  n_b   <- drop(W %*% z$n)
  sx_b  <- drop(W %*% z$sx)
  sy_b  <- drop(W %*% z$sy)
  xx_b  <- drop(W %*% z$xx) - sx_b * sx_b / n_b
  yy_b  <- drop(W %*% z$yy) - sy_b * sy_b / n_b
  xy_b  <- drop(W %*% z$xy) - sx_b * sy_b / n_b
  se2_b <- drop(W %*% z$se2)
  sae_b <- drop(W %*% z$sae)

  draws <- tibble(
    r     = xy_b / sqrt(xx_b * yy_b),
    slope = xy_b / xx_b,
    gap   = (sy_b - sx_b) / n_b,
    rmse  = sqrt(se2_b / n_b),
    mae   = sae_b / n_b,
    sd_x  = sqrt(pmax(0, xx_b / (n_b - 1))),
    sd_y  = sqrt(pmax(0, yy_b / (n_b - 1)))
  )

  list(
    point = c(n = n_obs, sites = n_sites, r = r_pt, slope = slope_pt,
              gap = gap_pt, rmse = rmse_pt, mae = mae_pt,
              sd_x = sdx_pt, sd_y = sdy_pt),
    draws = draws
  )
}

# Year-controlled site+year fixed-effect partial correlation & slope (exact year_controlled.R)
eval_year_controlled_draws <- function(df, x_col, y_col = "par_doy", W = NULL) {
  d <- df %>%
    transmute(Site = as.character(Site), Year = as.integer(Year),
              x = .data[[x_col]], y = .data[[y_col]]) %>%
    filter(is.finite(x), is.finite(y)) %>%
    group_by(Site) %>%
    filter(n() >= 2L) %>%
    ungroup()

  n_obs <- nrow(d)
  ids <- sort(unique(d$Site))
  n_sites <- length(ids)
  yrs <- sort(unique(d$Year))

  if (n_obs < 4L || n_sites < 3L || length(yrs) < 2L) {
    return(list(
      point = c(n = n_obs, sites = n_sites, r = NA_real_, slope = NA_real_,
                sd_x = NA_real_, sd_y = NA_real_),
      draws = tibble(r = numeric(0), slope = numeric(0)),
      valid_boot = 0L
    ))
  }

  # Dynamic year dummy columns for >= 2 observed years (t24, t25 matching 2023 ref when present)
  ref_yr <- yrs[1]
  yr_cols <- paste0("t_", yrs[-1])
  for (yc in seq_along(yr_cols)) {
    d[[yr_cols[yc]]] <- as.numeric(d$Year == yrs[yc + 1L])
  }

  z <- d %>%
    group_by(Site) %>%
    mutate(across(all_of(c("x", "y", yr_cols)), ~ .x - mean(.x), .names = "c_{.col}")) %>%
    ungroup()

  c_cols <- paste0("c_", c("x", "y", yr_cols))
  parts <- lapply(ids, function(id) {
    a <- filter(z, Site == id)
    crossprod(as.matrix(a[, c_cols, drop = FALSE]))
  })

  ny <- length(yr_cols)
  est_fn <- function(w) {
    m <- Reduce(`+`, Map(function(a, b) a * b, parts, w))
    Y <- m[3:(2 + ny), 3:(2 + ny), drop = FALSE]
    if (qr(Y, tol = 1e-10)$rank < ny) return(c(r = NA_real_, slope = NA_real_))
    R <- m[1:2, 1:2, drop = FALSE] - m[1:2, 3:(2 + ny), drop = FALSE] %*% solve(Y, m[3:(2 + ny), 1:2, drop = FALSE])
    if (!all(is.finite(R)) || R[1, 1] <= 1e-10 || R[2, 2] <= 1e-10) {
      return(c(r = NA_real_, slope = NA_real_))
    }
    c(r = R[1, 2] / sqrt(R[1, 1] * R[2, 2]), slope = R[1, 2] / R[1, 1])
  }

  est <- est_fn(rep(1, n_sites))
  rx <- resid(lm(x ~ factor(Site) + factor(Year), data = z))
  ry <- resid(lm(y ~ factor(Site) + factor(Year), data = z))
  if (is.finite(est["r"])) {
    stopifnot(abs(est["r"] - cor(rx, ry)) < 1e-8)
  }

  if (is.null(W)) {
    W <- make_weight_matrix(ids)
  } else {
    stopifnot(ncol(W) == n_sites)
  }

  boot <- vapply(seq_len(nrow(W)), function(i) est_fn(W[i, ]), numeric(2))
  ok <- is.finite(boot["r", ]) & is.finite(boot["slope", ])
  nvalid <- sum(ok)

  draws <- tibble(r = boot["r", ], slope = boot["slope", ])
  if (nvalid < 0.95 * nrow(W)) {
    warning(sprintf("Year-controlled valid_boot = %d / %d (< 95%%); reporting NA CIs.", nvalid, nrow(W)))
    draws <- tibble(r = rep(NA_real_, nrow(W)), slope = rep(NA_real_, nrow(W)))
  }

  list(
    point = c(n = n_obs, sites = n_sites, r = unname(est["r"]), slope = unname(est["slope"]),
              sd_x = sd(rx), sd_y = sd(ry)),
    draws = draws,
    valid_boot = nvalid
  )
}

# Helper to pack point + CI row
pack_metric_row <- function(sample_mode, phase, species, variant, level, res_obj,
                            sd_evi_within = NA_real_, sd_par_within = NA_real_, valid_boot_override = NA_integer_) {
  pt <- res_obj$point
  dr <- res_obj$draws
  rci <- if ("r" %in% names(dr)) ci_95(dr$r) else c(NA_real_, NA_real_)
  sci <- if ("slope" %in% names(dr)) ci_95(dr$slope) else c(NA_real_, NA_real_)
  gci <- if ("gap" %in% names(dr)) ci_95(dr$gap) else c(NA_real_, NA_real_)
  rmci <- if ("rmse" %in% names(dr)) ci_95(dr$rmse) else c(NA_real_, NA_real_)
  maci <- if ("mae" %in% names(dr)) ci_95(dr$mae) else c(NA_real_, NA_real_)

  vb <- if (!is.na(valid_boot_override)) {
    valid_boot_override
  } else if ("r" %in% names(dr)) {
    sum(is.finite(dr$r))
  } else {
    0L
  }

  tibble(
    sample_mode = sample_mode,
    phase = phase,
    species = species,
    variant = variant,
    level = level,
    n = as.integer(pt["n"]),
    sites = as.integer(pt["sites"]),
    r = unname(pt["r"]),
    r_lo = rci[1],
    r_hi = rci[2],
    slope = unname(pt["slope"]),
    slope_lo = sci[1],
    slope_hi = sci[2],
    mean_PAR_minus_EVI = if (level == "pooled") unname(pt["gap"]) else NA_real_,
    gap_lo = if (level == "pooled") gci[1] else NA_real_,
    gap_hi = if (level == "pooled") gci[2] else NA_real_,
    unadj_RMSE = if (level == "pooled") unname(pt["rmse"]) else NA_real_,
    rmse_lo = if (level == "pooled") rmci[1] else NA_real_,
    rmse_hi = if (level == "pooled") rmci[2] else NA_real_,
    unadj_MAE = if (level == "pooled") unname(pt["mae"]) else NA_real_,
    mae_lo = if (level == "pooled") maci[1] else NA_real_,
    mae_hi = if (level == "pooled") maci[2] else NA_real_,
    sd_evi_anom = if (level == "within") sd_evi_within else NA_real_,
    sd_par_anom = if (level == "within") sd_par_within else NA_real_,
    valid_boot = as.integer(vb)
  )
}

# ------------------------------------------------------------------------------
# 1. QA Retention Summary (V0-V5 x phase x species)
# ------------------------------------------------------------------------------
message("Computing QA retention summary...")
qa_rows <- list()
for (ph in c("SOS", "EOS")) {
  for (sp in c("All", "BE", "OK")) {
    for (v in VARIANTS) {
      d <- cal_raw %>% filter(phase == ph, variant == v)
      if (sp != "All") d <- filter(d, Species == sp)
      d_qa2 <- filter(d, joint_qa2) %>% group_by(Site) %>% mutate(ny = n()) %>% ungroup()
      qa_rows[[length(qa_rows) + 1L]] <- tibble(
        phase = ph, species = sp, variant = v,
        paired_site_years = nrow(d),
        paired_sites = n_distinct(d$Site),
        valid_evi_phenodates = sum(is.finite(d$evi_doy)),
        evi_qa2 = sum(d$evi_qa == 2L),
        evi_qa1 = sum(d$evi_qa == 1L),
        evi_qa0 = sum(d$evi_qa == 0L),
        joint_qa1_plus = sum(d$joint_qa1),
        joint_qa2 = nrow(d_qa2),
        joint_qa2_pct = 100 * nrow(d_qa2) / nrow(d),
        qa2_sites = n_distinct(d_qa2$Site),
        within_n = sum(d_qa2$ny >= 2L),
        within_sites = n_distinct(d_qa2$Site[d_qa2$ny >= 2L])
      )
    }
  }
}
qa_summary <- bind_rows(qa_rows)
fwrite(qa_summary, file.path(TAB_OUT, "qa_retention_summary.csv"))

# Build wide table keyed by (Site, Year, Species, phase) for matched & common samples
cal_wide <- cal_raw %>%
  select(Site, Year, Species, elevation, phase, par_doy, qa_par, variant, evi_doy, evi_qa, joint_qa2) %>%
  pivot_wider(
    names_from = variant,
    values_from = c(evi_doy, evi_qa, joint_qa2),
    names_sep = "_"
  ) %>%
  mutate(
    common_all_qa2 = joint_qa2_V0 & joint_qa2_V1 & joint_qa2_V2 & joint_qa2_V3 & joint_qa2_V4 & joint_qa2_V5
  )

# ------------------------------------------------------------------------------
# 2. Sample Modes: Own QA2, Pairwise Matched vs V0, Common All-Variant QA2
# ------------------------------------------------------------------------------
message("Running correspondence & paired site-cluster bootstrap comparisons...")
stat_rows <- list()
contrast_rows <- list()
shift_rows <- list()

run_suite_on_df <- function(df_sub, sample_mode, ph, sp, variants_to_run, include_paired_vs_v0 = FALSE) {
  d_sp <- df_sub
  if (sp != "All") d_sp <- filter(d_sp, Species == sp)
  sites_pool <- sort(unique(d_sp$Site))
  W_pool <- if (length(sites_pool) >= 3L) make_weight_matrix(sites_pool) else NULL

  d_win <- d_sp %>% group_by(Site) %>% filter(n() >= 2L) %>% ungroup()
  sites_win <- sort(unique(d_win$Site))
  W_win <- if (length(sites_win) >= 3L) make_weight_matrix(sites_win) else NULL

  # Precompute V0 if paired contrasts are requested
  v0_res <- NULL
  if (include_paired_vs_v0) {
    v0_res <- list(
      pooled  = eval_level_draws(d_sp, "pooled", "evi_doy_V0", W = W_pool),
      between = eval_level_draws(d_sp, "between", "evi_doy_V0", W = W_pool),
      within  = eval_level_draws(d_sp, "within", "evi_doy_V0", W = W_win),
      wy      = eval_year_controlled_draws(d_sp, "evi_doy_V0", W = W_win)
    )
  }

  out_stats <- list()
  out_contrasts <- list()

  for (v in variants_to_run) {
    xcol <- paste0("evi_doy_", v)
    res_p <- eval_level_draws(d_sp, "pooled", xcol, W = W_pool)
    res_b <- eval_level_draws(d_sp, "between", xcol, W = W_pool)
    res_w <- eval_level_draws(d_sp, "within", xcol, W = W_win)
    res_y <- eval_year_controlled_draws(d_sp, xcol, W = W_win)

    sd_evi_w <- unname(res_w$point["sd_x"])
    sd_par_w <- unname(res_w$point["sd_y"])

    out_stats[[length(out_stats) + 1L]] <- pack_metric_row(sample_mode, ph, sp, v, "pooled", res_p)
    out_stats[[length(out_stats) + 1L]] <- pack_metric_row(sample_mode, ph, sp, v, "between", res_b)
    out_stats[[length(out_stats) + 1L]] <- pack_metric_row(sample_mode, ph, sp, v, "within", res_w, sd_evi_w, sd_par_w)
    out_stats[[length(out_stats) + 1L]] <- pack_metric_row(sample_mode, ph, sp, v, "within_year", res_y, valid_boot_override = res_y$valid_boot)

    if (include_paired_vs_v0 && v != "V0") {
      # Paired bootstrap differences (Vk - V0) using identical cluster draws
      mk_contrast <- function(metric_name, pt_alt, pt_v0, dr_alt, dr_v0, n_eval, s_eval) {
        pt_diff <- pt_alt - pt_v0
        dr_diff <- dr_alt - dr_v0
        ok <- is.finite(dr_diff)
        dci <- ci_95(dr_diff)
        tibble(
          sample_mode = sample_mode,
          phase = ph,
          species = sp,
          comparison = paste0(v, " - V0"),
          variant = v,
          metric = metric_name,
          n = as.integer(n_eval),
          sites = as.integer(s_eval),
          v0_estimate = unname(pt_v0),
          alt_estimate = unname(pt_alt),
          diff_alt_minus_v0 = unname(pt_diff),
          diff_ci_lo = dci[1],
          diff_ci_hi = dci[2],
          p_diff_gt0 = if (sum(ok) >= 100L) mean(dr_diff[ok] > 0) else NA_real_,
          ci_excludes_zero = is.finite(dci[1]) && is.finite(dci[2]) && (dci[1] > 0 || dci[2] < 0),
          valid_boot = sum(ok)
        )
      }

      n_p <- nrow(d_sp); s_p <- length(sites_pool)
      n_w <- nrow(d_win); s_w <- length(sites_win)

      out_contrasts[[length(out_contrasts) + 1L]] <- bind_rows(
        mk_contrast("within_r", res_w$point["r"], v0_res$within$point["r"], res_w$draws$r, v0_res$within$draws$r, n_w, s_w),
        mk_contrast("between_r", res_b$point["r"], v0_res$between$point["r"], res_b$draws$r, v0_res$between$draws$r, s_p, s_p),
        mk_contrast("pooled_r", res_p$point["r"], v0_res$pooled$point["r"], res_p$draws$r, v0_res$pooled$draws$r, n_p, s_p),
        mk_contrast("within_year_r", res_y$point["r"], v0_res$wy$point["r"], res_y$draws$r, v0_res$wy$draws$r, n_w, s_w),
        mk_contrast("mean_PAR_minus_EVI", res_p$point["gap"], v0_res$pooled$point["gap"], res_p$draws$gap, v0_res$pooled$draws$gap, n_p, s_p),
        mk_contrast("unadj_RMSE", res_p$point["rmse"], v0_res$pooled$point["rmse"], res_p$draws$rmse, v0_res$pooled$draws$rmse, n_p, s_p),
        mk_contrast("unadj_MAE", res_p$point["mae"], v0_res$pooled$point["mae"], res_p$draws$mae, v0_res$pooled$draws$mae, n_p, s_p),
        mk_contrast("within_slope", res_w$point["slope"], v0_res$within$point["slope"], res_w$draws$slope, v0_res$within$draws$slope, n_w, s_w),
        mk_contrast("sd_evi_anom", res_w$point["sd_x"], v0_res$within$point["sd_x"], res_w$draws$sd_x, v0_res$within$draws$sd_x, n_w, s_w)
      )
    }
  }

  list(stats = bind_rows(out_stats), contrasts = bind_rows(out_contrasts))
}

for (ph in c("SOS", "EOS")) {
  # Mode 1: Own QA2 per variant
  for (v in VARIANTS) {
    qcol <- paste0("joint_qa2_", v)
    df_own <- cal_wide %>% filter(phase == ph, .data[[qcol]])
    for (sp in c("All", "BE", "OK")) {
      res <- run_suite_on_df(df_own, "own_qa2", ph, sp, v, include_paired_vs_v0 = FALSE)
      stat_rows[[length(stat_rows) + 1L]] <- res$stats
    }
  }

  # Mode 2: Pairwise matched QA2 (V0 QA2 intersect Vk QA2)
  for (v in VARIANTS[-1]) {
    qcol <- paste0("joint_qa2_", v)
    df_pair <- cal_wide %>% filter(phase == ph, joint_qa2_V0, .data[[qcol]])
    for (sp in c("All", "BE", "OK")) {
      res <- run_suite_on_df(df_pair, paste0("pairwise_matched_", v), ph, sp, c("V0", v), include_paired_vs_v0 = TRUE)
      stat_rows[[length(stat_rows) + 1L]] <- res$stats
      contrast_rows[[length(contrast_rows) + 1L]] <- res$contrasts

      # Phenodate shift distribution (Vk - V0) on pairwise matched QA2
      dp <- if (sp == "All") df_pair else filter(df_pair, Species == sp)
      sh <- dp[[paste0("evi_doy_", v)]] - dp$evi_doy_V0
      sh <- sh[is.finite(sh)]
      shift_rows[[length(shift_rows) + 1L]] <- tibble(
        sample_mode = paste0("pairwise_matched_", v),
        phase = ph,
        species = sp,
        variant = v,
        n = length(sh),
        sites = n_distinct(dp$Site),
        mean_shift = mean(sh),
        median_shift = median(sh),
        sd_shift = sd(sh),
        iqr_shift = IQR(sh),
        q05 = unname(quantile(sh, 0.05)),
        q25 = unname(quantile(sh, 0.25)),
        q75 = unname(quantile(sh, 0.75)),
        q95 = unname(quantile(sh, 0.95)),
        min_shift = min(sh),
        max_shift = max(sh),
        pct_abs_gt_3d = 100 * mean(abs(sh) > 3),
        pct_abs_gt_5d = 100 * mean(abs(sh) > 5)
      )
    }
  }

  # Mode 3: Common QA2 across all 6 variants
  df_comm <- cal_wide %>% filter(phase == ph, common_all_qa2)
  for (sp in c("All", "BE", "OK")) {
    res <- run_suite_on_df(df_comm, "common_all_qa2", ph, sp, VARIANTS, include_paired_vs_v0 = TRUE)
    stat_rows[[length(stat_rows) + 1L]] <- res$stats
    contrast_rows[[length(contrast_rows) + 1L]] <- res$contrasts

    dc <- if (sp == "All") df_comm else filter(df_comm, Species == sp)
    for (v in VARIANTS[-1]) {
      sh <- dc[[paste0("evi_doy_", v)]] - dc$evi_doy_V0
      shift_rows[[length(shift_rows) + 1L]] <- tibble(
        sample_mode = "common_all_qa2",
        phase = ph,
        species = sp,
        variant = v,
        n = length(sh),
        sites = n_distinct(dc$Site),
        mean_shift = mean(sh),
        median_shift = median(sh),
        sd_shift = sd(sh),
        iqr_shift = IQR(sh),
        q05 = unname(quantile(sh, 0.05)),
        q25 = unname(quantile(sh, 0.25)),
        q75 = unname(quantile(sh, 0.75)),
        q95 = unname(quantile(sh, 0.95)),
        min_shift = min(sh),
        max_shift = max(sh),
        pct_abs_gt_3d = 100 * mean(abs(sh) > 3),
        pct_abs_gt_5d = 100 * mean(abs(sh) > 5)
      )
    }
  }
}

stats_all    <- bind_rows(stat_rows)
contrasts_all <- bind_rows(contrast_rows)
shifts_all   <- bind_rows(shift_rows)

fwrite(stats_all,     file.path(TAB_OUT, "correspondence_summary_all_samples.csv"))
fwrite(contrasts_all, file.path(TAB_OUT, "paired_bootstrap_contrasts_vs_v0.csv"))
fwrite(shifts_all,    file.path(TAB_OUT, "phenodate_shifts_vs_v0.csv"))

# ------------------------------------------------------------------------------
# 3. Verify V3 own_qa2 matches primary Table 2 and year_controlled_correspondence
# ------------------------------------------------------------------------------
t2_frozen <- fread(file.path(WF_ROOT, "tables", "main", "table_2_timing_correspondence.csv")) %>%
  as_tibble()
yc_frozen <- fread(file.path(WF_ROOT, "tables", "supporting", "year_controlled_correspondence.csv")) %>%
  as_tibble()

v0_chk <- stats_all %>%
  filter(sample_mode == "own_qa2", variant == "V3", level %in% c("pooled", "between", "within")) %>%
  inner_join(t2_frozen, by = c("phase", "species", "level"), suffix = c("_calc", "_froz"))
stopifnot(
  nrow(v0_chk) == nrow(t2_frozen),
  all(v0_chk$n_calc == v0_chk$n_froz),
  max(abs(v0_chk$r_calc - v0_chk$r_froz)) < 1e-10,
  max(abs(v0_chk$r_lo_calc - v0_chk$r_lo_froz)) < 1e-10,
  max(abs(v0_chk$r_hi_calc - v0_chk$r_hi_froz)) < 1e-10,
  max(abs(v0_chk$slope_calc - v0_chk$slope_froz)) < 1e-10
)

yc_chk <- stats_all %>%
  filter(sample_mode == "own_qa2", variant == "V3", level == "within_year") %>%
  inner_join(yc_frozen, by = c("phase", "species", "level"), suffix = c("_calc", "_froz"))
stopifnot(
  nrow(yc_chk) == nrow(yc_frozen),
  all(yc_chk$n_calc == yc_chk$n_froz),
  max(abs(yc_chk$r_calc - yc_chk$r_froz)) < 1e-10,
  max(abs(yc_chk$r_lo_calc - yc_chk$r_lo_froz)) < 1e-10
)

message(sprintf("Verified V3 own_qa2 matches primary Table 2 (max diff r = %.2e) & year_controlled (max diff r = %.2e).",
                max(abs(v0_chk$r_calc - v0_chk$r_froz)), max(abs(yc_chk$r_calc - yc_chk$r_froz))))
message("Step 2 completed successfully.")
