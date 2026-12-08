# ==============================================================================
# Figure 7 & Isolated SZA Slope-Bound Sensitivity Diagnostic
#   Four methodological categories on frozen v1.0-results-frozen pipeline:
#     1. Reference amplitude      : Fixed EVI & PAR (2023-2025),
#                                 Climatological EVI50 (2017-2022),
#                                 Single annual EVI50 amplitude
#     2. Transition definition    : EVI inflection point
#     3. PAR signal transformation: PAR optical depth (-ln T_PAR, k2 >= 0.05),
#                                 SZA-adjusted optical depth* (-cos theta_eff ln T_PAR, k2 >= 0.025)
#     4. Quality assessment       : Joint QA >= 1 vs. Joint QA2 (sample inclusion)
#   Outputs (isolated from frozen primary workflow):
#     - figures/for_manuscript/main/figure_7.png (300 dpi PNG only)
#     - diagnostics/figure_7_sensitivity/data/{evi_single_annual_phenology,par_transformations_phenology,sza_slope_bound_site_years}.csv
#     - diagnostics/figure_7_sensitivity/tables/{sza_slope_bound_comparison,figure_7_par_transformation_qa_audit,figure_7_sensitivity_summary}.{csv,html}
#     - diagnostics/figure_7_sensitivity/figures/{sza_slope_bound_curves,sza_k2_and_eos_diagnostics}.png
# ==============================================================================

.find_main_dir <- function() {
  if (file.exists("scripts/manuscript_figures/main/common_main.R")) return("scripts/manuscript_figures/main")
  f_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f_arg) > 0) {
    d <- dirname(normalizePath(sub("^--file=", "", f_arg[1]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "common_main.R"))) return(d)
  }
  stop("Cannot locate common_main.R")
}
source(file.path(.find_main_dir(), "common_main.R"))

suppressPackageStartupMessages({
  library(minpack.lm)
  library(zoo)
  library(lubridate)
})

ROOT_DIR <- resolve_workflow_root()
SENS_OUT_DIR <- file.path(ROOT_DIR, "diagnostics", "figure_7_sensitivity")
SENS_DATA_DIR <- file.path(SENS_OUT_DIR, "data")
SENS_TAB_DIR <- file.path(SENS_OUT_DIR, "tables")
SENS_FIG_DIR <- file.path(SENS_OUT_DIR, "figures")
dir.create(SENS_DATA_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SENS_TAB_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SENS_FIG_DIR, recursive = TRUE, showWarnings = FALSE)

B_BOOT <- 10000L
SEED_BOOT <- 20261110L
N_MULTISTART_PAR <- 50L
SEED_PAR <- 42L

write_diag_table <- function(df, stem) {
  fwrite(df, file.path(SENS_TAB_DIR, paste0(stem, ".csv")))
  esc <- function(x) {
    x <- as.character(x)
    x[is.na(x)] <- ""
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x
  }
  hdr <- paste0("<th>", esc(names(df)), "</th>", collapse = "")
  rows <- apply(as.data.frame(df), 1, function(z) paste0("<tr>", paste0("<td>", esc(z), "</td>", collapse = ""), "</tr>"))
  html <- c(
    '<!doctype html><meta charset="utf-8"><style>body{font:14px Bitter,Georgia,serif;margin:32px;color:#243746}table{border-collapse:collapse}td,th{padding:7px 12px;border-bottom:1px solid #ddd;text-align:left}th{background:#007C91;color:white}</style>',
    paste0("<h2>", stem, "</h2><table><tr>", hdr, "</tr>"),
    rows,
    "</table>"
  )
  writeLines(html, file.path(SENS_TAB_DIR, paste0(stem, ".html")))
}

save_diag_png <- function(plot_obj, filename, width_in, height_in, dpi = 300) {
  out_path <- file.path(SENS_FIG_DIR, filename)
  showtext::showtext_opts(dpi = dpi)
  ggsave(filename = out_path, plot = plot_obj, width = width_in, height = height_in,
         dpi = dpi, device = ragg::agg_png, bg = "white")
  message(sprintf("Saved %s (%.1f x %.1f in)", filename, width_in, height_in))
  invisible(out_path)
}

# Exact site-cluster bootstrap matching scripts/analysis.R
calc_metrics <- function(d, type = "pooled") {
  d <- filter(d, is.finite(x), is.finite(y))
  if (type == "between") {
    d <- d %>% group_by(Site) %>% summarise(x = mean(x), y = mean(y), .groups = "drop")
  } else if (type == "within") {
    d <- d %>% group_by(Site) %>% filter(n() >= 2) %>% mutate(x = x - mean(x), y = y - mean(y)) %>% ungroup()
  }
  if (nrow(d) < 3 || sd(d$x) == 0 || sd(d$y) == 0) return(c(r = NA_real_, slope = NA_real_))
  c(r = cor(d$x, d$y), slope = cov(d$x, d$y) / var(d$x))
}

boot_cluster <- function(d, type = "pooled", B = B_BOOT, seed = SEED_BOOT) {
  d <- filter(d, is.finite(x), is.finite(y))
  if (type == "between") {
    d <- d %>% group_by(Site) %>% summarise(x = mean(x), y = mean(y), .groups = "drop")
  } else if (type == "within") {
    d <- d %>% group_by(Site) %>% filter(n() >= 2) %>% mutate(x = x - mean(x), y = y - mean(y)) %>% ungroup()
  }
  if (n_distinct(d$Site) < 3) return(tibble(r = numeric(0), slope = numeric(0), gap = numeric(0)))
  z <- d %>%
    group_by(Site) %>%
    summarise(n = n(), sx = sum(x), sy = sum(y), xx = sum(x * x), yy = sum(y * y), xy = sum(x * y), .groups = "drop")
  set.seed(seed)
  k <- nrow(z)
  W <- t(replicate(B, tabulate(sample.int(k, k, replace = TRUE), nbins = k)))
  n <- drop(W %*% z$n); sx <- drop(W %*% z$sx); sy <- drop(W %*% z$sy)
  xx <- drop(W %*% z$xx) - sx * sx / n
  yy <- drop(W %*% z$yy) - sy * sy / n
  xy <- drop(W %*% z$xy) - sx * sy / n
  tibble(r = xy / sqrt(xx * yy), slope = xy / xx, gap = (sy - sx) / n)
}

ci_bounds <- function(z) {
  z <- z[is.finite(z)]
  if (length(z) < 100) c(NA_real_, NA_real_) else unname(quantile(z, c(0.025, 0.975)))
}

# Load frozen datasets (read-only)
qa2 <- fread(file.path(ROOT_DIR, "data", "analysis", "qa2_records.csv")) %>%
  as_tibble() %>% mutate(Site = as.character(Site))
n_qa2_sos <- sum(qa2$phase == "SOS")
n_qa2_eos <- sum(qa2$phase == "EOS")
all_paired <- fread(file.path(ROOT_DIR, "data", "analysis", "all_paired_records.csv")) %>%
  as_tibble() %>% mutate(Site = as.character(Site)) %>% filter(species %in% c("BE", "OK"))
comp_fixed <- fread(file.path(ROOT_DIR, "diagnostics", "fixed_reference_2023_2025", "tables", "comparison.csv")) %>%
  as_tibble()
sevi_frozen <- fread(file.path(ROOT_DIR, "tables", "supporting", "sensitivity_EVI.csv")) %>%
  as_tibble()
evi_alt_frozen <- fread(file.path(ROOT_DIR, "data", "analysis", "evi_alternative_dates.csv")) %>%
  as_tibble() %>% mutate(Site = as.character(Site))

summarize_matched_variant <- function(alts, sig, category, alt_key, variant_label, mode_label, require_alt_qa2 = TRUE, qa_note = "") {
  joined <- inner_join(qa2, alts, by = c("Site", "Year", "phase")) %>%
    filter(is.finite(alt))
  if (require_alt_qa2) joined <- filter(joined, alt_qa == 2L)
  joined <- bind_rows(mutate(joined, group = "All"), mutate(joined, group = species))

  joined %>%
    group_by(phase, group) %>%
    group_modify(function(d, k) {
      d_base <- d
      d_alt <- d
      if (sig == "EVI") d_alt$x <- d_alt$alt else d_alt$y <- d_alt$alt

      dw <- d %>% group_by(Site) %>% filter(n() >= 2) %>% ungroup()
      m_base_w <- calc_metrics(d_base, "within")
      m_alt_w <- calc_metrics(d_alt, "within")
      b_base_w <- boot_cluster(d_base, "within")
      b_alt_w <- boot_cluster(d_alt, "within")
      b_base_p <- boot_cluster(d_base, "pooled")
      b_alt_p <- boot_cluster(d_alt, "pooled")

      ci_bw <- ci_bounds(b_base_w$r); ci_aw <- ci_bounds(b_alt_w$r)
      ci_bg <- ci_bounds(b_base_p$gap); ci_ag <- ci_bounds(b_alt_p$gap)

      rep_ok <- (nrow(dw) >= 3 && n_distinct(dw$Site) >= 3)
      tibble(
        category = category,
        alt_key = alt_key,
        variant_label = variant_label,
        signal = sig,
        evaluation_mode = mode_label,
        reporting_status = if (rep_ok) "Reported" else sprintf("Not reported (%d QA2; 0 multi-year sites)", nrow(d)),
        primary_n = nrow(d_base),
        alternative_n = nrow(d_alt),
        sites = n_distinct(d$Site),
        within_n = nrow(dw),
        within_sites = n_distinct(dw$Site),
        primary_within_r = if (rep_ok) unname(m_base_w["r"]) else NA_real_,
        primary_within_r_lo = if (rep_ok) ci_bw[1] else NA_real_,
        primary_within_r_hi = if (rep_ok) ci_bw[2] else NA_real_,
        alternative_within_r = if (rep_ok) unname(m_alt_w["r"]) else NA_real_,
        alternative_within_r_lo = if (rep_ok) ci_aw[1] else NA_real_,
        alternative_within_r_hi = if (rep_ok) ci_aw[2] else NA_real_,
        primary_gap = if (nrow(d_base) >= 3) mean(d_base$y - d_base$x) else NA_real_,
        primary_gap_lo = ci_bg[1],
        primary_gap_hi = ci_bg[2],
        alternative_gap = if (nrow(d_alt) >= 3) mean(d_alt$y - d_alt$x) else NA_real_,
        alternative_gap_lo = ci_ag[1],
        alternative_gap_hi = ci_ag[2],
        qa_note = qa_note
      )
    }) %>%
    ungroup() %>%
    rename(species = group)
}

# ==============================================================================
# 1. FROZEN FIXED REFERENCE + CLIMATOLOGICAL EVI50 + EVI INFLECTION
# ==============================================================================
fixed_summary <- inner_join(
  comp_fixed %>%
    filter(level == "within") %>%
    select(phase, species, variant, win_n = n, win_sites = sites, r, r_lo, r_hi) %>%
    pivot_wider(names_from = variant, values_from = c(r, r_lo, r_hi)),
  comp_fixed %>%
    filter(level == "pooled") %>%
    select(phase, species, variant, pool_n = n, sites, mean_PAR_minus_EVI, gap_lo, gap_hi) %>%
    pivot_wider(names_from = variant, values_from = c(mean_PAR_minus_EVI, gap_lo, gap_hi)),
  by = c("phase", "species")
) %>%
  transmute(
    phase, species,
    category = "Temporal reference",
    alt_key = "fixed",
    variant_label = "Fixed EVI & PAR (2023\u20132025)",
    signal = "EVI+PAR",
    evaluation_mode = "strict_dual_qa2",
    reporting_status = "Reported",
    primary_n = pool_n,
    alternative_n = pool_n,
    sites,
    within_n = win_n,
    within_sites = win_sites,
    primary_within_r = r_annual,
    primary_within_r_lo = r_lo_annual,
    primary_within_r_hi = r_hi_annual,
    alternative_within_r = r_fixed,
    alternative_within_r_lo = r_lo_fixed,
    alternative_within_r_hi = r_hi_fixed,
    primary_gap = mean_PAR_minus_EVI_annual,
    primary_gap_lo = gap_lo_annual,
    primary_gap_hi = gap_hi_annual,
    alternative_gap = mean_PAR_minus_EVI_fixed,
    alternative_gap_lo = gap_lo_fixed,
    alternative_gap_hi = gap_hi_fixed,
    qa_note = "Both annual and fixed methods required to pass QA2"
  )

clim_summary <- summarize_matched_variant(
  filter(evi_alt_frozen, variant == "climatological"), "EVI",
  "Temporal reference", "clim_evi", "Climatological EVI",
  "strict_dual_qa2", TRUE, "Primary joint QA2 intersect alternative QA2"
)
inflect_summary <- summarize_matched_variant(
  filter(evi_alt_frozen, variant == "inflection"), "EVI",
  "Transition definition", "inflect_evi", "EVI inflection",
  "strict_dual_qa2", TRUE, "Primary joint QA2 intersect alternative QA2"
)

chk_evi <- bind_rows(
  mutate(clim_summary, variant = "climatological"),
  mutate(inflect_summary, variant = "inflection")
) %>%
  inner_join(sevi_frozen, by = c("phase", "species", "variant"), suffix = c("_calc", "_froz"))
stopifnot(
  nrow(chk_evi) == nrow(sevi_frozen),
  max(abs(chk_evi$alternative_within_r - chk_evi$within_r)) < 1e-10,
  max(abs(chk_evi$primary_within_r_calc - chk_evi$primary_within_r_froz)) < 1e-10,
  max(abs(chk_evi$alternative_gap_calc - chk_evi$alternative_gap_froz)) < 1e-10,
  max(abs(chk_evi$primary_gap_calc - chk_evi$primary_gap_froz)) < 1e-10
)

# ==============================================================================
# 2. SINGLE ANNUAL EVI50 AMPLITUDE
# ==============================================================================
evi_fits <- fread(file.path(ROOT_DIR, "data", "EVI", "calibration", "phenology", "evi_whittaker_fits.csv")) %>%
  as_tibble() %>% mutate(Site = as.character(Site))
evi_ann <- fread(file.path(ROOT_DIR, "data", "EVI", "calibration", "phenology", "evi_annual_seasonal_thresholds.csv")) %>%
  as_tibble() %>% mutate(Site = as.character(Site))
evi_obs <- fread(file.path(ROOT_DIR, "data", "EVI", "calibration", "processed", "EVI_unsmoothed_filtered_all_years.csv")) %>%
  as_tibble() %>% mutate(Site = as.character(Site)) %>% filter(flag_final_keep)
obsfit <- inner_join(
  evi_obs %>% select(Site, Year, DOY_cont, mean_EVI),
  evi_fits %>% select(Site, Year, DOY_cont, fitted),
  by = c("Site", "Year", "DOY_cont")
)

crossing_evi <- function(t, z, th, ph) {
  ix <- which(t >= (if (ph == "SOS") 60 else 230) & t <= (if (ph == "SOS") 180 else 330))
  if (length(ix) < 2 || !is.finite(th)) return(NA_real_)
  tt <- t[ix]; zz <- z[ix]
  k <- which(if (ph == "SOS") head(zz, -1) <= th & tail(zz, -1) > th else head(zz, -1) >= th & tail(zz, -1) < th)
  if (!length(k)) return(NA_real_)
  k <- k[1]
  tt[k] + (th - zz[k]) / (zz[k + 1] - zz[k]) * (tt[k + 1] - tt[k])
}

calc_evi_qa <- function(Site, Year, alt) {
  if (!is.finite(alt)) return(0L)
  dd <- obsfit %>% filter(.data$Site == .env$Site, .data$Year == .env$Year)
  pp <- dd %>% filter(abs(DOY_cont - alt) <= 25)
  rr <- dd %>% filter(abs(DOY_cont - alt) <= 45)
  if (!nrow(rr)) return(0L)
  pqa <- if (any(pp$DOY_cont < alt) && any(pp$DOY_cont > alt)) 2L else if (nrow(pp)) 1L else 0L
  rmse <- sqrt(mean((rr$mean_EVI - rr$fitted)^2))
  min(pqa, if (rmse <= 0.08) 2L else if (rmse <= 0.12) 1L else 0L)
}

# ==============================================================================
# 2. AMPLITUDE DEFINITION VARIANTS (V1: Common plateau; V2: Common winter)
# ==============================================================================
MIN_SEASONAL_AMPLITUDE <- 0.10

extract_evi_amp_variant <- function(variant_id) {
  paired_sy <- distinct(all_paired, Site, Year)
  evi_fits %>%
    semi_join(paired_sy, by = c("Site", "Year")) %>%
    left_join(
      select(evi_ann, Site, Year, b_spring, p_spring, p_autumn, b_autumn,
             n_obs_pre_spring, n_obs_sp_peak, n_obs_au_plat, n_obs_post_au_check),
      by = c("Site", "Year")
    ) %>%
    group_by(Site, Year) %>%
    group_modify(function(d, key) {
      d <- arrange(d, DOY_cont)
      r0 <- d[1, ]
      # SOS is identical to V3 (b_spring, p_spring) for both V1 and V2
      sos_ok <- isTRUE(r0$n_obs_pre_spring >= 1) && isTRUE(r0$n_obs_sp_peak >= 2)
      th_sos <- if (is.finite(r0$p_spring - r0$b_spring) && (r0$p_spring - r0$b_spring) >= MIN_SEASONAL_AMPLITUDE && sos_ok) {
        r0$b_spring + 0.50 * (r0$p_spring - r0$b_spring)
      } else NA_real_

      if (variant_id == "V1") {
        eos_up <- r0$p_spring
        eos_lo <- r0$b_autumn
        eos_ok <- isTRUE(r0$n_obs_post_au_check >= 1) && isTRUE(r0$n_obs_sp_peak >= 2)
      } else if (variant_id == "V2") {
        eos_up <- r0$p_autumn
        eos_lo <- r0$b_spring
        eos_ok <- isTRUE(r0$n_obs_pre_spring >= 1) && isTRUE(r0$n_obs_au_plat >= 2)
      } else {
        stop("Unsupported amplitude variant: ", variant_id)
      }
      th_eos <- if (is.finite(eos_up - eos_lo) && (eos_up - eos_lo) >= MIN_SEASONAL_AMPLITUDE && eos_ok) {
        eos_lo + 0.50 * (eos_up - eos_lo)
      } else NA_real_

      bind_rows(
        tibble(variant = variant_id, phase = "SOS", threshold = th_sos,
               alt = if (is.finite(th_sos)) crossing_evi(d$DOY_cont, d$fitted, th_sos, "SOS") else NA_real_),
        tibble(variant = variant_id, phase = "EOS", threshold = th_eos,
               alt = if (is.finite(th_eos)) crossing_evi(d$DOY_cont, d$fitted, th_eos, "EOS") else NA_real_)
      )
    }) %>%
    ungroup()
}

evi_v1_df <- extract_evi_amp_variant("V1")
evi_v1_df$alt_qa <- pmap_int(select(evi_v1_df, Site, Year, alt), calc_evi_qa)

evi_v2_df <- extract_evi_amp_variant("V2")
evi_v2_df$alt_qa <- pmap_int(select(evi_v2_df, Site, Year, alt), calc_evi_qa)

evi_v1_v2_df <- bind_rows(evi_v1_df, evi_v2_df)
fwrite(evi_v1_v2_df, file.path(SENS_DATA_DIR, "evi_v1_v2_amplitude_phenology.csv"))

diag_var_file <- file.path(ROOT_DIR, "diagnostics", "evi_amplitude_reference_assessment", "data", "calibration_site_year_all_variants.csv")
if (file.exists(diag_var_file)) {
  diag_v12 <- fread(diag_var_file) %>%
    as_tibble() %>%
    mutate(Site = as.character(Site)) %>%
    filter(variant %in% c("V1", "V2")) %>%
    select(variant, Site, Year, phase, diag_doy = evi_doy, diag_qa = evi_qa)
  chk_v12 <- inner_join(evi_v1_v2_df, diag_v12, by = c("variant", "Site", "Year", "phase"))
  stopifnot(
    nrow(chk_v12) == nrow(evi_v1_v2_df),
    all(is.na(chk_v12$alt) == is.na(chk_v12$diag_doy)),
    max(abs(chk_v12$alt - chk_v12$diag_doy), na.rm = TRUE) < 1e-10,
    all(chk_v12$alt_qa == chk_v12$diag_qa)
  )
}

v1_summary <- summarize_matched_variant(
  evi_v1_df, "EVI",
  "Amplitude definition", "v1_common_plat", "Separate winter baselines",
  "strict_dual_qa2", TRUE, "SOS uses b_spring & p_spring (V3); EOS uses b_autumn & p_spring"
)
v2_summary <- summarize_matched_variant(
  evi_v2_df, "EVI",
  "Amplitude definition", "v2_common_win", "Separate vegetation plateaus",
  "strict_dual_qa2", TRUE, "SOS uses b_spring & p_spring (V3); EOS uses b_spring & p_autumn"
)

# ==============================================================================
# 3. PAR SIGNAL TRANSFORMATIONS & SZA SLOPE-BOUND DIAGNOSTIC (k2 >= 0.05 vs 0.025)
# ==============================================================================
meta <- fread(file.path(ROOT_DIR, "data", "raw_inputs", "DendroNetwork_plot_list.csv")) %>%
  as_tibble() %>%
  transmute(Number = as.character(plot_ID), latitude = as.numeric(latitude), species = spp_abb) %>%
  distinct()

calc_solar_geometry <- function(doy, lat_deg) {
  lat_rad <- lat_deg * pi / 180
  gamma <- 2 * pi * (doy - 1) / 365
  decl <- 0.006918 - 0.399912 * cos(gamma) + 0.070257 * sin(gamma) -
    0.006758 * cos(2 * gamma) + 0.000907 * sin(2 * gamma) -
    0.002697 * cos(3 * gamma) + 0.00148 * sin(3 * gamma)
  cos_noon <- cos(abs(lat_rad - decl))
  h0 <- acos(pmin(pmax(-tan(lat_rad) * tan(decl), -1), 1))
  u <- sin(lat_rad) * sin(decl); v <- cos(lat_rad) * cos(decl)
  denom <- u * h0 + v * sin(h0)
  numer <- u^2 * h0 + 2 * u * v * sin(h0) + v^2 * (h0 / 2 + sin(2 * h0) / 4)
  cos_eff <- pmin(pmax(ifelse(denom > 0, numer / denom, cos_noon), 0.01), 1.0)
  tibble(DOY = doy, cos_theta_eff = cos_eff)
}

double_logistic <- function(t, A1, A2, k1, k2, t1, t2, offset) {
  offset + A1 / (1 + exp(-k1 * (t - t1))) + A2 / (1 + exp(-k2 * (t - t2)))
}

extract_dl_50 <- function(cf) {
  t_grid <- seq(1, 366, by = 0.01)
  y_grid <- double_logistic(t_grid, cf["A1"], cf["A2"], cf["k1"], cf["k2"], cf["t1"], cf["t2"], cf["offset"])
  idx_peak <- which.max(y_grid); p_sum <- y_grid[idx_peak]
  b_sp <- min(y_grid[1:idx_peak]); b_au <- min(y_grid[idx_peak:length(y_grid)])
  th_sp <- b_sp + 0.5 * (p_sum - b_sp); th_au <- b_au + 0.5 * (p_sum - b_au)
  sp_i <- which(y_grid[1:idx_peak] >= th_sp)[1]
  sos <- if (!is.na(sp_i) && sp_i > 1) t_grid[sp_i - 1] + (th_sp - y_grid[sp_i - 1]) / (y_grid[sp_i] - y_grid[sp_i - 1]) * 0.01 else unname(cf["t1"])
  au_sub <- y_grid[idx_peak:length(y_grid)]; t_au <- t_grid[idx_peak:length(t_grid)]
  au_i <- which(au_sub <= th_au)[1]
  eos <- if (!is.na(au_i) && au_i > 1) t_au[au_i - 1] + (th_au - au_sub[au_i - 1]) / (au_sub[au_i] - au_sub[au_i - 1]) * 0.01 else unname(cf["t2"])
  list(
    sos_50 = unname(sos), eos_50 = unname(eos),
    b_sp = b_sp, p_sum = p_sum, b_au = b_au,
    b_au_asymp = unname(cf["offset"] + cf["A1"] + cf["A2"]),
    ampl_sp = p_sum - b_sp, ampl_au = p_sum - b_au
  )
}

hit_bound <- function(val, lower, upper, margin_pct = 0.02) {
  margin <- (upper - lower) * margin_pct
  (val <= (lower + margin)) || (val >= (upper - margin))
}

calc_local_rmse <- function(mod, doy_vec, val_vec, target_t) {
  if (is.null(mod) || is.na(target_t)) return(NA_real_)
  mask <- abs(doy_vec - target_t) <= 22.5
  if (sum(mask) < 3) return(NA_real_)
  pred <- predict(mod, newdata = list(doy_vec = doy_vec[mask]))
  sqrt(mean((val_vec[mask] - pred)^2, na.rm = TRUE))
}

check_cov <- function(doy_vec, target_t) {
  if (is.na(target_t)) return(FALSE)
  (sum(doy_vec >= (target_t - 30) & doy_vec < target_t) >= 3) &&
    (sum(doy_vec > target_t & doy_vec <= (target_t + 30)) >= 3)
}

fit_dl_full <- function(doy_vec, val_vec, k2_min = 0.05, n_starts = N_MULTISTART_PAR) {
  df <- tibble(doy_vec = doy_vec, val_vec = val_vec) %>% drop_na()
  if (nrow(df) < 100) return(list(model = NULL, n_conv = 0L, raw_ampl = NA_real_))
  w <- df$val_vec[df$doy_vec < 60]
  off0 <- median(w, na.rm = TRUE); if (!is.finite(off0)) off0 <- quantile(df$val_vec, 0.05, na.rm = TRUE)[[1]]
  ampl <- max(df$val_vec, na.rm = TRUE) - off0; if (!is.finite(ampl) || ampl <= 0) return(list(model = NULL, n_conv = 0L, raw_ampl = NA_real_))
  off_delta <- max(0.20, 0.25 * ampl)
  lower <- c(A1 = ampl * 0.25, A2 = -ampl * 1.50, k1 = 0.05, k2 = k2_min, t1 = 50,  t2 = 200, offset = off0 - off_delta)
  upper <- c(A1 = ampl * 1.50, A2 = -ampl * 0.25, k1 = 1.0,  k2 = 1.0,    t1 = 180, t2 = 365, offset = off0 + off_delta)
  starts <- c(
    list(c(A1 = ampl, A2 = -ampl, k1 = 0.15, k2 = 0.15, t1 = 110, t2 = 280, offset = off0)),
    replicate(n_starts, setNames(runif(7, lower, upper), names(lower)), simplify = FALSE)
  )
  best <- NULL; best_rss <- Inf; n_conv <- 0L
  for (st in starts) {
    mod <- tryCatch(minpack.lm::nlsLM(
      val_vec ~ double_logistic(doy_vec, A1, A2, k1, k2, t1, t2, offset),
      data = df, start = as.list(st), lower = lower, upper = upper,
      control = minpack.lm::nls.lm.control(maxiter = 300)
    ), error = function(e) NULL)
    if (is.null(mod)) next
    cf <- coef(mod)
    if (any(!is.finite(cf)) || cf["t1"] >= cf["t2"] || cf["k1"] <= 0 || cf["k2"] <= 0 || cf["A1"] <= 0 || cf["A2"] >= 0) next
    pred <- tryCatch(predict(mod), error = function(e) NA_real_)
    if (any(!is.finite(pred)) || max(pred) > max(df$val_vec) + 1.5) next
    n_conv <- n_conv + 1L
    rss <- sum(residuals(mod)^2)
    if (rss < best_rss) { best_rss <- rss; best <- mod }
  }
  list(model = best, n_conv = n_conv, raw_ampl = ampl)
}

all_beok_sy <- all_paired %>% distinct(Site, Year)
geom_all <- map_dfr(unique(all_beok_sy$Site), ~ calc_solar_geometry(1:366, meta$latitude[meta$Number == .x][1]) %>% mutate(Number = .x))

normpar_files <- file.path(ROOT_DIR, "data", "PAR", "calibration", "normPAR", paste0("normPAR_", 2023:2025, ".csv"))
has_normpar <- all(file.exists(normpar_files))
if (has_normpar) {
# Precompute daily transformed PAR series once for all 85 BE/OK site-years
par_daily_list <- list()
for (yr in 2023:2025) {
  sites_yr <- all_beok_sy$Site[all_beok_sy$Year == yr]
  if (length(sites_yr) == 0) next
  raw <- fread(file.path(ROOT_DIR, "data", "PAR", "calibration", "normPAR", paste0("normPAR_", yr, ".csv"))) %>%
    as_tibble() %>%
    mutate(Date = as.Date(Date), DOY = yday(Date), Number = as.character(Number)) %>%
    filter(Number %in% sites_yr) %>%
    left_join(geom_all, by = c("Number", "DOY"))
  for (s in sort(unique(raw$Number))) {
    ds <- filter(raw, Number == s)
    fc <- tibble(Date = seq.Date(min(ds$Date), max(ds$Date), by = "day")) %>%
      mutate(DOY = yday(Date), Number = s) %>%
      left_join(ds, by = c("Date", "DOY", "Number")) %>%
      mutate(
        T_PAR = pmin(pmax(PAR_fraction, 0.001), 1.0),
        opt_raw = -log(T_PAR),
        sza_raw = -cos_theta_eff * log(T_PAR),
        opt_val = ifelse(!is.na(flag_csi_valid) & flag_csi_valid, opt_raw, NA_real_),
        sza_val = ifelse(!is.na(flag_csi_valid) & flag_csi_valid, sza_raw, NA_real_),
        opt_med = zoo::rollapply(opt_val, 5, function(x) if (sum(!is.na(x)) >= 3) median(x, na.rm = TRUE) else NA_real_, fill = NA, align = "center"),
        sza_med = zoo::rollapply(sza_val, 5, function(x) if (sum(!is.na(x)) >= 3) median(x, na.rm = TRUE) else NA_real_, fill = NA, align = "center")
      )
    par_daily_list[[paste(yr, s, sep = "_")]] <- fc
  }
}

run_par_variant <- function(spec_id, sig_col_raw, sig_col_med, k2_min) {
  set.seed(SEED_PAR)
  rows <- vector("list", length(par_daily_list))
  keys <- names(par_daily_list)
  for (idx in seq_along(keys)) {
    k <- keys[idx]
    fc <- par_daily_list[[k]]
    yr <- as.integer(sub("_.*$", "", k))
    s <- sub("^.*_", "", k)
    fr <- fit_dl_full(fc$DOY, fc[[sig_col_med]], k2_min = k2_min)
    mod <- fr$model
    if (is.null(mod)) {
      rows[[idx]] <- tibble(
        Site = s, Year = yr, spec_id = spec_id, k2_min = k2_min, fit_failed = TRUE, n_converged = 0L,
        PAR_SOS = NA_real_, PAR_EOS = NA_real_, SOS_QA = 0L, EOS_QA = 0L,
        A1 = NA_real_, A2 = NA_real_, k1 = NA_real_, k2 = NA_real_, t1 = NA_real_, t2 = NA_real_, offset = NA_real_,
        b_sp = NA_real_, p_sum = NA_real_, b_au = NA_real_, b_au_asymp = NA_real_, b_au_minus_asymp = NA_real_,
        ampl_sp = NA_real_, ampl_au = NA_real_,
        rmse_all = NA_real_, rmse_sos = NA_real_, rmse_eos = NA_real_,
        SOS_rel_rmse = NA_real_, EOS_rel_rmse = NA_real_,
        SOS_cov = FALSE, EOS_cov = FALSE,
        SOS_t_bound = NA, SOS_k_bound = NA, EOS_t_bound = NA, EOS_k_bound = NA,
        k2_exact_floor = NA, A2_bound = NA
      )
      next
    }
    cf <- coef(mod)
    ex <- extract_dl_50(cf)
    df_qa <- fc %>% filter(!is.na(flag_csi_valid), flag_csi_valid == TRUE) %>%
      transmute(DOY, val = .data[[sig_col_raw]]) %>% drop_na()
    pred_all <- predict(mod, newdata = list(doy_vec = df_qa$DOY))
    rmse_all <- sqrt(mean((df_qa$val - pred_all)^2, na.rm = TRUE))
    r_sos <- calc_local_rmse(mod, df_qa$DOY, df_qa$val, ex$sos_50)
    r_eos <- calc_local_rmse(mod, df_qa$DOY, df_qa$val, ex$eos_50)
    sig_amp <- abs(cf["A1"])
    qa2_th <- 0.167 * sig_amp; qa1_th <- 0.250 * sig_amp
    c_sos <- check_cov(df_qa$DOY, ex$sos_50); c_eos <- check_cov(df_qa$DOY, ex$eos_50)
    st_b <- hit_bound(cf["t1"], 50, 180); sk_b <- hit_bound(cf["k1"], 0.05, 1.0)
    et_b <- hit_bound(cf["t2"], 200, 365); ek_b <- hit_bound(cf["k2"], k2_min, 1.0)
    a2_b <- hit_bound(cf["A2"], -fr$raw_ampl * 1.50, -fr$raw_ampl * 0.25)
    sq <- if (!is.na(r_sos) && r_sos <= qa2_th && c_sos) 2L else if (!is.na(r_sos) && r_sos <= qa1_th && c_sos) 1L else 0L
    if (st_b) sq <- 0L else if (sk_b) sq <- min(sq, 1L)
    eq <- if (!is.na(r_eos) && r_eos <= qa2_th && c_eos) 2L else if (!is.na(r_eos) && r_eos <= qa1_th && c_eos) 1L else 0L
    if (et_b) eq <- 0L else if (ek_b) eq <- min(eq, 1L)

    rows[[idx]] <- tibble(
      Site = s, Year = yr, spec_id = spec_id, k2_min = k2_min, fit_failed = FALSE, n_converged = fr$n_conv,
      PAR_SOS = ex$sos_50, PAR_EOS = ex$eos_50, SOS_QA = sq, EOS_QA = eq,
      A1 = unname(cf["A1"]), A2 = unname(cf["A2"]), k1 = unname(cf["k1"]), k2 = unname(cf["k2"]),
      t1 = unname(cf["t1"]), t2 = unname(cf["t2"]), offset = unname(cf["offset"]),
      b_sp = ex$b_sp, p_sum = ex$p_sum, b_au = ex$b_au,
      b_au_asymp = ex$b_au_asymp, b_au_minus_asymp = ex$b_au - ex$b_au_asymp,
      ampl_sp = ex$ampl_sp, ampl_au = ex$ampl_au,
      rmse_all = rmse_all, rmse_sos = r_sos, rmse_eos = r_eos,
      SOS_rel_rmse = r_sos / sig_amp, EOS_rel_rmse = r_eos / sig_amp,
      SOS_cov = c_sos, EOS_cov = c_eos,
      SOS_t_bound = st_b, SOS_k_bound = sk_b, EOS_t_bound = et_b, EOS_k_bound = ek_b,
      k2_exact_floor = (unname(cf["k2"]) <= k2_min + 0.001), A2_bound = a2_b
    )
  }
  bind_rows(rows)
}

par_opt_df <- run_par_variant("opt", "opt_raw", "opt_med", 0.05)
par_sza05_df <- run_par_variant("sza_05", "sza_raw", "sza_med", 0.05)
par_sza025_df <- run_par_variant("sza_025", "sza_raw", "sza_med", 0.025)

par_trans_all <- bind_rows(par_opt_df, par_sza05_df, par_sza025_df) %>%
  left_join(distinct(meta, Site = Number, species), by = "Site")
fwrite(par_trans_all, file.path(SENS_DATA_DIR, "par_transformations_phenology.csv"))

# Paired SZA site-year comparison (0.05 vs 0.025)
sza_paired_sy <- inner_join(
  par_sza05_df %>% select(Site, Year, fit_failed_05 = fit_failed, SOS_05 = PAR_SOS, EOS_05 = PAR_EOS,
                          SOS_QA_05 = SOS_QA, EOS_QA_05 = EOS_QA, k2_05 = k2, t2_05 = t2,
                          ampl_au_05 = ampl_au, b_au_05 = b_au, b_au_asymp_05 = b_au_asymp,
                          rmse_all_05 = rmse_all, rmse_eos_05 = rmse_eos, EOS_k_bound_05 = EOS_k_bound),
  par_sza025_df %>% select(Site, Year, fit_failed_025 = fit_failed, SOS_025 = PAR_SOS, EOS_025 = PAR_EOS,
                           SOS_QA_025 = SOS_QA, EOS_QA_025 = EOS_QA, k2_025 = k2, t2_025 = t2,
                           ampl_au_025 = ampl_au, b_au_025 = b_au, b_au_asymp_025 = b_au_asymp,
                           rmse_all_025 = rmse_all, rmse_eos_025 = rmse_eos, EOS_k_bound_025 = EOS_k_bound,
                           k2_exact_floor_025 = k2_exact_floor),
  by = c("Site", "Year")
) %>%
  left_join(distinct(meta, Site = Number, species), by = "Site") %>%
  left_join(qa2 %>% filter(phase == "EOS") %>% transmute(Site, Year, in_primary_qa2_eos = TRUE), by = c("Site", "Year")) %>%
  mutate(
    in_primary_qa2_eos = replace_na(in_primary_qa2_eos, FALSE),
    delta_EOS_025_minus_05 = EOS_025 - EOS_05,
    delta_ampl_au = ampl_au_025 - ampl_au_05,
    delta_rmse_eos = rmse_eos_025 - rmse_eos_05
  )
fwrite(sza_paired_sy, file.path(SENS_DATA_DIR, "sza_slope_bound_site_years.csv"))
} else {
  message("[INFO] Daily normPAR files not present; using archived derived PAR transformation phenodates (par_transformations_phenology.csv) and independently recomputing all EVI sensitivities, QA audits, bootstraps, and Figure 7.")
  par_trans_all <- fread(file.path(SENS_DATA_DIR, "par_transformations_phenology.csv")) %>% as_tibble() %>% mutate(Site = as.character(Site))
  par_opt_df   <- filter(par_trans_all, spec_id == "opt")
  par_sza05_df <- filter(par_trans_all, spec_id == "sza_05")
  par_sza025_df <- filter(par_trans_all, spec_id == "sza_025")
  sza_paired_sy <- fread(file.path(SENS_DATA_DIR, "sza_slope_bound_site_years.csv")) %>% as_tibble() %>% mutate(Site = as.character(Site))
}


# Build PAR transformation QA audit table (including opt, sza_05, sza_025)
par_long <- bind_rows(
  par_trans_all %>% transmute(
    Site, Year, spec_id, phase = "SOS", fit_failed,
    alt = PAR_SOS, alt_qa = SOS_QA, t_bound = SOS_t_bound, k_bound = SOS_k_bound,
    k2_floor = FALSE, A2_bound = FALSE, cov = SOS_cov, rel_rmse = SOS_rel_rmse
  ),
  par_trans_all %>% transmute(
    Site, Year, spec_id, phase = "EOS", fit_failed,
    alt = PAR_EOS, alt_qa = EOS_QA, t_bound = EOS_t_bound, k_bound = EOS_k_bound,
    k2_floor = k2_exact_floor, A2_bound, cov = EOS_cov, rel_rmse = EOS_rel_rmse
  )
) %>%
  mutate(trans_label = case_when(
    spec_id == "opt"     ~ "PAR optical depth (k2 >= 0.05)",
    spec_id == "sza_05"  ~ "SZA-adjusted optical depth (original k2 >= 0.05)",
    spec_id == "sza_025" ~ "SZA-adjusted optical depth (relaxed k2 >= 0.025)"
  ))

audit_scope <- function(df, scope_lbl) {
  df %>%
    group_by(spec_id, trans_label, phase) %>%
    summarise(
      scope = scope_lbl,
      total_site_years = n(),
      fit_failed_n = sum(fit_failed),
      QA2_n = sum(alt_qa == 2L),
      QA2_pct = round(100 * mean(alt_qa == 2L), 1),
      QA1_n = sum(alt_qa == 1L),
      QA0_n = sum(alt_qa == 0L),
      timing_bound_hits = sum(t_bound, na.rm = TRUE),
      slope_bound_hits = sum(k_bound, na.rm = TRUE),
      k2_floor_hits = sum(k2_floor, na.rm = TRUE),
      A2_bound_hits = sum(A2_bound, na.rm = TRUE),
      coverage_fail_n = sum(!cov, na.rm = TRUE),
      mean_rel_rmse = round(mean(rel_rmse, na.rm = TRUE), 4),
      .groups = "drop"
    )
}

par_qa_audit <- bind_rows(
  audit_scope(par_long, "All paired BE/OK site-years (n=85)"),
  audit_scope(inner_join(select(qa2, Site, Year, phase), par_long, by = c("Site", "Year", "phase")),
              "Primary Joint-QA2 site-years")
) %>% arrange(scope, spec_id, desc(phase))
write_diag_table(par_qa_audit, "figure_7_par_transformation_qa_audit")

# Summaries for Figure 7 & supporting table
opt_long <- filter(par_long, spec_id == "opt")
sza05_long <- filter(par_long, spec_id == "sza_05")
sza025_long <- filter(par_long, spec_id == "sza_025")

fmt_par_qa_note <- function(spec) {
  ps <- filter(par_qa_audit, scope == "Primary Joint-QA2 site-years", spec_id == spec)
  rs <- filter(ps, phase == "SOS"); re <- filter(ps, phase == "EOS")
  sprintf("SOS QA2 %d/%d (%.1f%%); EOS QA2 %d/%d (%.1f%%)",
          rs$QA2_n[1], rs$total_site_years[1], rs$QA2_pct[1],
          re$QA2_n[1], re$total_site_years[1], re$QA2_pct[1])
}

opt_strict <- summarize_matched_variant(
  opt_long, "PAR", "PAR signal transformation", "optdepth_par", "PAR optical depth (k2 >= 0.05)",
  "strict_dual_qa2", TRUE, fmt_par_qa_note("opt")
)
sza025_strict <- summarize_matched_variant(
  sza025_long, "PAR", "PAR signal transformation", "sza_par", "SZA-adjusted optical depth* (k2 >= 0.025)",
  "strict_dual_qa2", TRUE, fmt_par_qa_note("sza_025")
)
sza05_strict <- summarize_matched_variant(
  sza05_long, "PAR", "PAR signal transformation", "sza_par_05", "SZA-adjusted optical depth* (k2 >= 0.05)",
  "strict_dual_qa2", TRUE, fmt_par_qa_note("sza_05")
)
opt_unfilt <- summarize_matched_variant(
  opt_long, "PAR", "PAR signal transformation", "optdepth_par", "PAR optical depth (k2 >= 0.05)",
  "exploratory_primary_qa2_unfiltered", FALSE, "All converged fits on primary QA2 site-years (includes QA<=1)"
)
sza025_unfilt <- summarize_matched_variant(
  sza025_long, "PAR", "PAR signal transformation", "sza_par", "SZA-adjusted optical depth* (k2 >= 0.025)",
  "exploratory_primary_qa2_unfiltered", FALSE, "All converged fits on primary QA2 site-years (includes QA<=1 slope-bound fits)"
)
sza05_unfilt <- summarize_matched_variant(
  sza05_long, "PAR", "PAR signal transformation", "sza_par_05", "SZA-adjusted optical depth* (k2 >= 0.05)",
  "exploratory_primary_qa2_unfiltered", FALSE, "All converged fits on primary QA2 site-years (includes QA<=1 slope-bound fits)"
)

# ==============================================================================
# 4. CONCISE SZA SLOPE-BOUND COMPARISON TABLE (k2 >= 0.05 vs k2 >= 0.025)
# ==============================================================================
build_sza_comp_row <- function(df_sub, scope_lbl, variant_lbl, k2_floor_val, sum_strict_eos, sum_unfilt_eos, sum_strict_sos) {
  all_s_eos <- filter(sum_strict_eos, species == "All")
  all_u_eos <- filter(sum_unfilt_eos, species == "All")
  all_s_sos <- filter(sum_strict_sos, species == "All")

  tibble(
    scope = scope_lbl,
    variant = variant_lbl,
    k2_lower_bound = k2_floor_val,
    total_site_years = nrow(df_sub),
    fit_failed_n = sum(df_sub$fit_failed),
    SOS_QA2_n = sum(df_sub$SOS_QA == 2L),
    SOS_QA2_pct = round(100 * mean(df_sub$SOS_QA == 2L), 1),
    EOS_QA2_n = sum(df_sub$EOS_QA == 2L),
    EOS_QA2_pct = round(100 * mean(df_sub$EOS_QA == 2L), 1),
    EOS_QA1_n = sum(df_sub$EOS_QA == 1L),
    EOS_QA0_n = sum(df_sub$EOS_QA == 0L),
    EOS_t2_bound_hits = sum(df_sub$EOS_t_bound, na.rm = TRUE),
    EOS_k2_margin_hits = sum(df_sub$EOS_k_bound, na.rm = TRUE),
    EOS_k2_exact_floor_hits = sum(df_sub$k2_exact_floor, na.rm = TRUE),
    EOS_A2_bound_hits = sum(df_sub$A2_bound, na.rm = TRUE),
    k2_min = round(min(df_sub$k2, na.rm = TRUE), 4),
    k2_q25 = round(quantile(df_sub$k2, 0.25, na.rm = TRUE), 4),
    k2_median = round(median(df_sub$k2, na.rm = TRUE), 4),
    k2_q75 = round(quantile(df_sub$k2, 0.75, na.rm = TRUE), 4),
    k2_max = round(max(df_sub$k2, na.rm = TRUE), 4),
    mean_overall_rmse = round(mean(df_sub$rmse_all, na.rm = TRUE), 4),
    mean_local_eos_rmse = round(mean(df_sub$rmse_eos, na.rm = TRUE), 4),
    mean_PAR_EOS = round(mean(df_sub$PAR_EOS, na.rm = TRUE), 2),
    mean_t2 = round(mean(df_sub$t2, na.rm = TRUE), 2),
    mean_ampl_au = round(mean(df_sub$ampl_au, na.rm = TRUE), 3),
    mean_b_au_minus_asymp = round(mean(df_sub$b_au_minus_asymp, na.rm = TRUE), 4),
    SOS_dualQA2_n = all_s_sos$primary_n,
    SOS_dualQA2_gap_d = round(all_s_sos$alternative_gap, 2),
    SOS_dualQA2_within_r = round(all_s_sos$alternative_within_r, 3),
    EOS_dualQA2_status = all_s_eos$reporting_status,
    EOS_dualQA2_n = all_s_eos$primary_n,
    EOS_dualQA2_within_n = all_s_eos$within_n,
    EOS_dualQA2_gap_d = round(all_s_eos$alternative_gap, 2),
    EOS_dualQA2_within_r = round(all_s_eos$alternative_within_r, 3),
    EOS_unfiltered_n = all_u_eos$primary_n,
    EOS_unfiltered_gap_d = round(all_u_eos$alternative_gap, 2),
    EOS_unfiltered_within_r = round(all_u_eos$alternative_within_r, 3)
  )
}

qa2_eos_keys <- qa2 %>% filter(phase == "EOS") %>% select(Site, Year)
sza_comp_table <- bind_rows(
  build_sza_comp_row(par_sza05_df, "All paired BE/OK site-years", "SZA original (k2 >= 0.05)", 0.05,
                     filter(sza05_strict, phase == "EOS"), filter(sza05_unfilt, phase == "EOS"), filter(sza05_strict, phase == "SOS")),
  build_sza_comp_row(par_sza025_df, "All paired BE/OK site-years", "SZA relaxed (k2 >= 0.025)", 0.025,
                     filter(sza025_strict, phase == "EOS"), filter(sza025_unfilt, phase == "EOS"), filter(sza025_strict, phase == "SOS")),
  build_sza_comp_row(semi_join(par_sza05_df, qa2_eos_keys, by = c("Site", "Year")),
                     "Primary Joint-QA2 EOS site-years", "SZA original (k2 >= 0.05)", 0.05,
                     filter(sza05_strict, phase == "EOS"), filter(sza05_unfilt, phase == "EOS"), filter(sza05_strict, phase == "SOS")),
  build_sza_comp_row(semi_join(par_sza025_df, qa2_eos_keys, by = c("Site", "Year")),
                     "Primary Joint-QA2 EOS site-years", "SZA relaxed (k2 >= 0.025)", 0.025,
                     filter(sza025_strict, phase == "EOS"), filter(sza025_unfilt, phase == "EOS"), filter(sza025_strict, phase == "SOS"))
)
write_diag_table(sza_comp_table, "sza_slope_bound_comparison")

# ==============================================================================
# 5. REPRESENTATIVE SZA DIAGNOSTIC PLOTS
if (has_normpar) {
p_eos64 <- filter(sza_paired_sy, in_primary_qa2_eos)

# Pick 6 clean, distinct cases automatically across primary QA2 EOS site-years
pick_case <- function(df_cand, exclude_keys) {
  rem <- filter(df_cand, !paste(Year, Site, sep = "_") %in% exclude_keys)
  if (nrow(rem) == 0) return(NULL)
  rem[1, ]
}

used <- character(0)
c1 <- pick_case(p_eos64 %>% filter(species == "BE", EOS_QA_05 == 1L, EOS_QA_025 == 2L) %>% arrange(abs(delta_EOS_025_minus_05)), used)
used <- c(used, paste(c1$Year, c1$Site, sep = "_"))
c2 <- pick_case(p_eos64 %>% filter(species == "OK", EOS_QA_05 == 1L, EOS_QA_025 == 2L) %>% arrange(abs(delta_EOS_025_minus_05)), used)
used <- c(used, paste(c2$Year, c2$Site, sep = "_"))
c3 <- pick_case(p_eos64 %>% filter(species == "BE", EOS_QA_025 == 1L, !k2_exact_floor_025) %>% arrange(abs(k2_025 - 0.038)), used)
used <- c(used, paste(c3$Year, c3$Site, sep = "_"))
c4 <- pick_case(p_eos64 %>% filter(species == "OK", EOS_QA_025 == 1L, !k2_exact_floor_025) %>% arrange(abs(k2_025 - 0.038)), used)
used <- c(used, paste(c4$Year, c4$Site, sep = "_"))
c5 <- pick_case(p_eos64 %>% arrange(desc(abs(delta_EOS_025_minus_05))), used)
used <- c(used, paste(c5$Year, c5$Site, sep = "_"))
c6 <- pick_case(p_eos64 %>% filter(k2_exact_floor_025) %>% arrange(k2_025), used)
if (is.null(c6)) c6 <- pick_case(p_eos64 %>% arrange(k2_025), used)

cases_df <- bind_rows(
  mutate(c1, role = "A) Beech resolved (QA1 \u2192 QA2)"),
  mutate(c2, role = "B) Oak resolved (QA1 \u2192 QA2)"),
  mutate(c3, role = "C) Beech still QA1 (slope < 0.0445)"),
  mutate(c4, role = "D) Oak still QA1 (slope < 0.0445)"),
  mutate(c5, role = sprintf("E) Largest EOS shift (\u0394EOS = %+.1f d)", c5$delta_EOS_025_minus_05)),
  mutate(c6, role = "F) Persistent k\u2082 floor hit (k\u2082 = 0.025)")
)

doy_grid <- seq(1, 365, by = 1)
case_obs <- map_dfr(seq_len(nrow(cases_df)), function(i) {
  r <- cases_df[i, ]
  k <- paste(r$Year, r$Site, sep = "_")
  par_daily_list[[k]] %>%
    filter(!is.na(flag_csi_valid), flag_csi_valid) %>%
    transmute(
      panel_title = sprintf("%s\nSite %s (%s, %d)", r$role, r$Site, ifelse(r$species == "BE", "Beech", "Oak"), r$Year),
      DOY, sza_raw, sza_med
    )
})

case_fits <- map_dfr(seq_len(nrow(cases_df)), function(i) {
  r <- cases_df[i, ]
  p05 <- filter(par_sza05_df, Site == r$Site, Year == r$Year)[1, ]
  p25 <- filter(par_sza025_df, Site == r$Site, Year == r$Year)[1, ]
  ttl <- sprintf("%s\nSite %s (%s, %d)", r$role, r$Site, ifelse(r$species == "BE", "Beech", "Oak"), r$Year)
  bind_rows(
    tibble(panel_title = ttl, Bound = "Original (k\u2082 \u2265 0.05)", DOY = doy_grid,
           Fitted = double_logistic(doy_grid, p05$A1, p05$A2, p05$k1, p05$k2, p05$t1, p05$t2, p05$offset)),
    tibble(panel_title = ttl, Bound = "Relaxed (k\u2082 \u2265 0.025)", DOY = doy_grid,
           Fitted = double_logistic(doy_grid, p25$A1, p25$A2, p25$k1, p25$k2, p25$t1, p25$t2, p25$offset))
  )
})

case_labels <- map_dfr(seq_len(nrow(cases_df)), function(i) {
  r <- cases_df[i, ]
  ttl <- sprintf("%s\nSite %s (%s, %d)", r$role, r$Site, ifelse(r$species == "BE", "Beech", "Oak"), r$Year)
  ymax_obs <- max(case_obs$sza_raw[case_obs$panel_title == ttl], na.rm = TRUE)
  tibble(
    panel_title = ttl,
    x = 185,
    y = ymax_obs * 0.98,
    EOS_05 = r$EOS_05,
    EOS_025 = r$EOS_025,
    lbl = sprintf(
      "k\u2082=0.05:  k\u2082=%.3f, EOS=%.1f, QA%d\nk\u2082=0.025: k\u2082=%.3f, EOS=%.1f, QA%d",
      r$k2_05, r$EOS_05, r$EOS_QA_05, r$k2_025, r$EOS_025, r$EOS_QA_025
    )
  )
})

panel_levels <- unique(case_labels$panel_title)
case_obs$panel_title <- factor(case_obs$panel_title, levels = panel_levels)
case_fits$panel_title <- factor(case_fits$panel_title, levels = panel_levels)
case_labels$panel_title <- factor(case_labels$panel_title, levels = panel_levels)
case_fits$Bound <- factor(case_fits$Bound, levels = c("Original (k\u2082 \u2265 0.05)", "Relaxed (k\u2082 \u2265 0.025)"))

p_curves <- ggplot() +
  geom_point(data = case_obs, aes(DOY, sza_raw), color = "grey65", size = 0.8, alpha = 0.45) +
  geom_line(data = drop_na(case_obs, sza_med), aes(DOY, sza_med), color = "grey45", linewidth = 0.4, alpha = 0.7) +
  geom_vline(data = case_labels, aes(xintercept = EOS_05), color = "#D97706", linetype = "dashed", linewidth = 0.55) +
  geom_vline(data = case_labels, aes(xintercept = EOS_025), color = "#1565C0", linetype = "dotted", linewidth = 0.65) +
  geom_line(data = case_fits, aes(DOY, Fitted, color = Bound, linetype = Bound), linewidth = 0.8) +
  geom_label(data = case_labels, aes(x = x, y = y, label = lbl),
             hjust = 0, vjust = 1, size = 2.6, family = PLOT_FONT,
             fill = alpha("white", 0.88), linewidth = 0.2, color = "grey15") +
  facet_wrap(~ panel_title, ncol = 3, scales = "free_y") +
  scale_color_manual(values = c("Original (k\u2082 \u2265 0.05)" = "#D97706", "Relaxed (k\u2082 \u2265 0.025)" = "#1565C0"), name = "SZA fit bound") +
  scale_linetype_manual(values = c("Original (k\u2082 \u2265 0.05)" = "dashed", "Relaxed (k\u2082 \u2265 0.025)" = "solid"), name = "SZA fit bound") +
  scale_x_continuous(breaks = c(60, 140, 220, 300, 360)) +
  labs(
    title = "Representative Autumn Fits Under Original (k\u2082 \u2265 0.05) vs. Relaxed (k\u2082 \u2265 0.025) SZA Bounds",
    subtitle = "Grey points: CSI-valid \u2212cos(theta_eff) ln(T_PAR); vertical dashed/dotted lines mark extracted EOS50",
    x = "Day of year (DOY)",
    y = "SZA-adjusted optical depth proxy"
  ) +
  theme_main(10.5) +
  theme(strip.text = element_text(size = 9.0, face = "bold", lineheight = 1.1), legend.position = "bottom")


save_diag_png(p_curves, "sza_slope_bound_curves.png", width_in = 12.6, height_in = 8.0)
} else {
  p_eos64 <- filter(sza_paired_sy, in_primary_qa2_eos)
  message("[INFO] Skipping daily SZA curve plot sza_slope_bound_curves.png (requires daily normPAR series).")
}


# Plot 2: 3-panel statistical diagnostic on Primary Joint-QA2 EOS (n=64)
k2_dist_df <- bind_rows(
  p_eos64 %>% transmute(Bound = "Original (k\u2082 \u2265 0.05)", k2 = k2_05),
  p_eos64 %>% transmute(Bound = "Relaxed (k\u2082 \u2265 0.025)", k2 = k2_025)
) %>%
  mutate(Bound = factor(Bound, levels = c("Original (k\u2082 \u2265 0.05)", "Relaxed (k\u2082 \u2265 0.025)")))

p_d1 <- ggplot(k2_dist_df, aes(k2, fill = Bound, color = Bound)) +
  geom_histogram(position = "identity", bins = 24, alpha = 0.42, linewidth = 0.35) +
  geom_vline(xintercept = c(0.025, 0.0445, 0.050, 0.069),
             linetype = c("dotted", "dashed", "dotted", "dashed"),
             color = c("#1565C0", "#1565C0", "#D97706", "#D97706"), linewidth = 0.55) +
  scale_fill_manual(values = c("Original (k\u2082 \u2265 0.05)" = "#F59E0B", "Relaxed (k\u2082 \u2265 0.025)" = "#2563EB"), name = NULL) +
  scale_color_manual(values = c("Original (k\u2082 \u2265 0.05)" = "#D97706", "Relaxed (k\u2082 \u2265 0.025)" = "#1565C0"), name = NULL) +
  labs(title = sprintf("A) Fitted k\u2082 distribution (n = %d)", nrow(p_eos64)),
       subtitle = "Dashed lines mark 2% slope QA margins (0.0445 vs 0.069)",
       x = "Autumn decay slope k\u2082", y = "Site-years") +
  theme_main(10.5)

p_eos_diag <- p_eos64 %>%
  mutate(
    qa_lbl = if_else(EOS_QA_025 == 2L, "QA2 (relaxed)", "QA1 (relaxed)"),
    b_disc = b_au_025 - b_au_asymp_025
  )

p_d2 <- ggplot(p_eos_diag, aes(k2_025, delta_EOS_025_minus_05, color = qa_lbl)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey55") +
  geom_vline(xintercept = 0.0445, linetype = "dashed", color = "grey45") +
  geom_point(size = 2.1, alpha = 0.82) +
  scale_color_manual(values = c("QA2 (relaxed)" = "#007C91", "QA1 (relaxed)" = "#C0392B"), name = NULL) +
  labs(title = "B) EOS sensitivity to slope bound",
       subtitle = "Positive = later EOS under k\u2082 \u2265 0.025",
       x = "Relaxed k\u2082 (k\u2082 \u2265 0.025)", y = "\u0394EOS (relaxed \u2212 original, days)") +
  theme_main(10.5)

p_d3 <- ggplot(p_eos_diag, aes(k2_025, b_disc, color = qa_lbl)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey55") +
  geom_vline(xintercept = 0.0445, linetype = "dashed", color = "grey45") +
  geom_point(size = 2.1, alpha = 0.82) +
  scale_color_manual(values = c("QA2 (relaxed)" = "#007C91", "QA1 (relaxed)" = "#C0392B"), name = NULL) +
  labs(title = "C) Autumn baseline non-asymptote",
       subtitle = "Calendar min at DOY 366 vs asymptotic offset",
       x = "Relaxed k\u2082 (k\u2082 \u2265 0.025)", y = "B_autumn(366) \u2212 B_asymptotic") +
  theme_main(10.5)

p_diag3 <- (p_d1 | p_d2 | p_d3) & theme(legend.position = "bottom")
save_diag_png(p_diag3, "sza_k2_and_eos_diagnostics.png", width_in = 12.6, height_in = 4.4)

# ==============================================================================
# 6. QUALITY ASSESSMENT CONTRAST & MASTER SENSITIVITY SUMMARY TABLE
# ==============================================================================
qa1_pool <- all_paired %>% filter(qa_evi >= 1, qa_par >= 1, is.finite(x), is.finite(y))

qa_summary <- map_dfr(c("SOS", "EOS"), function(ph) {
  map_dfr(c("All", "BE", "OK"), function(sp) {
    d2 <- filter(qa2, phase == ph)
    d1 <- filter(qa1_pool, phase == ph)
    if (sp != "All") { d2 <- filter(d2, species == sp); d1 <- filter(d1, species == sp) }
    w2 <- d2 %>% group_by(Site) %>% filter(n() >= 2) %>% ungroup()
    w1 <- d1 %>% group_by(Site) %>% filter(n() >= 2) %>% ungroup()

    m2_w <- calc_metrics(d2, "within"); m1_w <- calc_metrics(d1, "within")
    b2_w <- boot_cluster(d2, "within"); b1_w <- boot_cluster(d1, "within")
    b2_p <- boot_cluster(d2, "pooled"); b1_p <- boot_cluster(d1, "pooled")

    c2w <- ci_bounds(b2_w$r); c1w <- ci_bounds(b1_w$r)
    c2g <- ci_bounds(b2_p$gap); c1g <- ci_bounds(b1_p$gap)

    tibble(
      phase = ph,
      species = sp,
      category = "Quality assessment",
      alt_key = "qa1_vs_qa2",
      variant_label = "Joint QA >= 1 vs. Joint QA2",
      signal = "EVI+PAR",
      evaluation_mode = "sample_inclusion_contrast",
      reporting_status = "Reported",
      primary_n = nrow(d2),
      alternative_n = nrow(d1),
      sites = n_distinct(d1$Site),
      within_n = nrow(w1),
      within_sites = n_distinct(w1$Site),
      primary_within_r = unname(m2_w["r"]),
      primary_within_r_lo = c2w[1],
      primary_within_r_hi = c2w[2],
      alternative_within_r = unname(m1_w["r"]),
      alternative_within_r_lo = c1w[1],
      alternative_within_r_hi = c1w[2],
      primary_gap = mean(d2$y - d2$x),
      primary_gap_lo = c2g[1],
      primary_gap_hi = c2g[2],
      alternative_gap = mean(d1$y - d1$x),
      alternative_gap_lo = c1g[1],
      alternative_gap_hi = c1g[2],
      qa_note = sprintf("Full Joint-QA2 (n=%d, within=%d) vs expanded Joint-QA>=1 (n=%d, within=%d)",
                        nrow(d2), nrow(w2), nrow(d1), nrow(w1))
    )
  })
})

summary_all <- bind_rows(
  fixed_summary, clim_summary, v1_summary, v2_summary,
  inflect_summary, opt_strict, sza025_strict, sza05_strict,
  opt_unfilt, sza025_unfilt, sza05_unfilt, qa_summary
)
write_diag_table(summary_all, "figure_7_sensitivity_summary")

# ==============================================================================
# 7. ASSEMBLE FINAL FIGURE 7 (Simplified 2-Category Legend, Strict Dual-QA2)
# ==============================================================================
fig_rows <- bind_rows(
  fixed_summary, clim_summary, v1_summary, v2_summary,
  inflect_summary, opt_strict, sza025_strict, qa_summary
)

opt_sos_n <- opt_strict$primary_n[opt_strict$phase == "SOS" & opt_strict$species == "All"]
opt_eos_n <- opt_strict$primary_n[opt_strict$phase == "EOS" & opt_strict$species == "All"]
sza_sos_n <- sza025_strict$primary_n[sza025_strict$phase == "SOS" & sza025_strict$species == "All"]
sza_eos_n <- sza025_strict$primary_n[sza025_strict$phase == "EOS" & sza025_strict$species == "All"]

qa2_counts <- qa2 %>% group_by(phase) %>%
  summarise(n_pool = n(), n_win = sum(Site %in% Site[duplicated(Site)]), .groups = "drop")
qa1_counts <- qa1_pool %>% group_by(phase) %>%
  summarise(n_pool = n(), n_win = sum(Site %in% Site[duplicated(Site)]), .groups = "drop")

long_plot <- bind_rows(
  fig_rows %>% transmute(phase, species, alt_key, state = "Primary",
                         metric = "Within-site Pearson r", val = primary_within_r,
                         n_prim = within_n, n_alt = within_n),
  fig_rows %>% transmute(phase, species, alt_key, state = "Alternative",
                         metric = "Within-site Pearson r", val = alternative_within_r,
                         n_prim = within_n, n_alt = within_n),
  fig_rows %>% transmute(phase, species, alt_key, state = "Primary",
                         metric = "Mean PAR \u2212 EVI (days)", val = primary_gap,
                         n_prim = primary_n, n_alt = alternative_n),
  fig_rows %>% transmute(phase, species, alt_key, state = "Alternative",
                         metric = "Mean PAR \u2212 EVI (days)", val = alternative_gap,
                         n_prim = primary_n, n_alt = alternative_n)
) %>%
  mutate(
    species_lbl = factor(species, levels = c("OK", "BE", "All"), labels = c("Oak", "Beech", "All sites")),
    state = factor(state, levels = c("Primary", "Alternative"))
  )

row_positions <- c(
  fixed          = 11.60,
  clim_evi       = 10.60,
  v1_common_plat = 8.75,
  v2_common_win  = 7.75,
  inflect_evi    = 5.90,
  optdepth_par   = 4.05,
  sza_par        = 3.05,
  qa1_vs_qa2     = 1.20
)

header_df <- tibble(
  y = c(12.50, 9.65, 6.80, 4.95, 2.10),
  ymin = c(12.21, 9.36, 6.51, 4.66, 1.81),
  ymax = c(12.79, 9.94, 7.09, 5.24, 2.39),
  title = c("Temporal reference", "Amplitude definition", "Transition definition", "PAR signal transformation", "Quality assessment")
)

make_sens_panel <- function(ph, met_name, p_title, show_y_labels = TRUE) {
  d <- filter(long_plot, phase == ph, metric == met_name) %>%
    mutate(
      y_base = unname(row_positions[alt_key]),
      y_off = case_when(
        species_lbl == "All sites" ~ 0.23,
        species_lbl == "Beech"     ~ 0,
        species_lbl == "Oak"       ~ -0.23
      ),
      y_pos = y_base + y_off
    )

  n_tab <- d %>% filter(species_lbl == "All sites", state == "Alternative") %>%
    distinct(alt_key, n_prim, n_alt)
  get_n <- function(k, col = "n_prim") {
    v <- n_tab[[col]][n_tab$alt_key == k]
    if (length(v) == 0) NA_integer_ else v[1]
  }
  n_qa2_use <- if (met_name == "Within-site Pearson r") qa2_counts$n_win[qa2_counts$phase == ph] else qa2_counts$n_pool[qa2_counts$phase == ph]
  n_qa1_use <- if (met_name == "Within-site Pearson r") qa1_counts$n_win[qa1_counts$phase == ph] else qa1_counts$n_pool[qa1_counts$phase == ph]

  opt_pct <- if (ph == "SOS") round(100 * opt_sos_n / n_qa2_sos) else round(100 * opt_eos_n / n_qa2_eos)
  sza_pct <- if (ph == "SOS") round(100 * sza_sos_n / n_qa2_sos) else round(100 * sza_eos_n / n_qa2_eos)

  y_map <- c(
    qa1_vs_qa2     = "Relaxed QA (\u22651)",
    sza_par        = "SZA-adjusted optical depth*",
    optdepth_par   = "Optical depth",
    inflect_evi    = "EVI inflection",
    v2_common_win  = "Separate vegetation plateaus",
    v1_common_plat = "Separate winter baselines",
    clim_evi       = "Climatological EVI",
    fixed          = "Fixed 2023\u20132025"
  )
  n_map <- c(
    qa1_vs_qa2     = sprintf("n=%d\u2192%d", n_qa2_use, n_qa1_use),
    sza_par        = sprintf("n=%d (%d%%)", get_n("sza_par"), sza_pct),
    optdepth_par   = sprintf("n=%d (%d%%)", get_n("optdepth_par"), opt_pct),
    inflect_evi    = sprintf("n=%d", get_n("inflect_evi")),
    v2_common_win  = sprintf("n=%d", get_n("v2_common_win")),
    v1_common_plat = sprintf("n=%d", get_n("v1_common_plat")),
    clim_evi       = sprintf("n=%d", get_n("clim_evi")),
    fixed          = sprintf("n=%d", get_n("fixed"))
  )
  y_breaks <- unname(row_positions[names(y_map)])
  y_labels <- unname(y_map)
  n_labels <- unname(n_map)

  seg <- d %>%
    select(alt_key, y_pos, species_lbl, state, val) %>%
    pivot_wider(names_from = state, values_from = val)

  rng_val <- range(d$val, na.rm = TRUE)
  xlim_v <- if (met_name == "Within-site Pearson r") {
    c(min(-0.02, floor((rng_val[1] - 0.03) * 20) / 20), 1.02)
  } else if (ph == "SOS") {
    c(min(-4.0, floor(rng_val[1] - 0.8)), max(8.8, ceiling(rng_val[2] + 0.8)))
  } else {
    c(min(-16.5, floor(rng_val[1] - 1.2)), max(20.5, ceiling(rng_val[2] + 1.2)))
  }
  x_mid <- mean(xlim_v)
  sp_cols <- c("All sites" = "#454F5B", "Beech" = "#007C91", "Oak" = "#D89000")

  p <- ggplot(d, aes(x = val, y = y_pos, color = species_lbl)) +
    geom_vline(xintercept = 0, linetype = "dotted", color = "grey60", linewidth = 0.6) +
    geom_rect(
      data = header_df,
      aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
      fill = "#F3F4F6", color = "#D1D5DB", linewidth = 0.35, inherit.aes = FALSE
    ) +
    geom_text(
      data = mutate(header_df, x = x_mid),
      aes(x = x, y = y, label = title),
      fontface = "bold", size = 3.55, color = "grey15", family = PLOT_FONT, inherit.aes = FALSE
    ) +
    geom_segment(
      data = seg,
      aes(x = Primary, xend = Alternative, y = y_pos, yend = y_pos, color = species_lbl),
      inherit.aes = FALSE, linetype = "solid", linewidth = 0.85, alpha = 0.82
    ) +
    geom_point(
      data = filter(d, state == "Alternative"),
      aes(x = val, y = y_pos, shape = state),
      size = 3.0, fill = "white", stroke = 1.05
    ) +
    geom_point(
      data = filter(d, state == "Primary"),
      aes(x = val, y = y_pos, shape = state),
      size = 2.55
    ) +
    scale_y_continuous(
      breaks = y_breaks,
      labels = if (show_y_labels) y_labels else NULL,
      sec.axis = dup_axis(breaks = y_breaks, labels = n_labels, name = NULL)
    ) +
    scale_color_manual(values = sp_cols, breaks = c("All sites", "Beech", "Oak"), name = "Group") +
    scale_shape_manual(
      breaks = c("Primary", "Alternative"),
      values = c("Primary" = 16, "Alternative" = 21),
      name = "Setting"
    ) +
    guides(
      shape = guide_legend(order = 1, override.aes = list(
        shape = c(16, 21), fill = c("grey20", "white"), color = c("grey20", "grey20"),
        stroke = c(0, 1.05), size = c(2.6, 3.0)
      )),
      color = guide_legend(order = 2, override.aes = list(linewidth = 1.0, size = 3.0))
    ) +
    labs(title = p_title, x = met_name, y = NULL) +
    theme_main(12.0) +
    theme(
      panel.grid.major.y = element_blank(),
      axis.text.y.left = if (show_y_labels) element_text(size = 10.4, color = "grey15") else element_blank(),
      axis.ticks.y.left = if (show_y_labels) element_line() else element_blank(),
      axis.text.y.right = element_text(size = 9.0, color = "grey40", hjust = 0, margin = margin(l = 4)),
      axis.ticks.y.right = element_blank(),
      axis.line.y.right = element_blank(),
      plot.margin = margin(8, if (show_y_labels) 8 else 12, 8, if (show_y_labels) 8 else 6)
    )

  if (met_name == "Within-site Pearson r") {
    p <- p + coord_cartesian(xlim = xlim_v, ylim = c(0.60, 12.95), expand = FALSE) +
      scale_x_continuous(breaks = seq(0, 1, by = 0.25))
  } else if (ph == "SOS") {
    p <- p + coord_cartesian(xlim = xlim_v, ylim = c(0.60, 12.95), expand = FALSE) +
      scale_x_continuous(breaks = seq(-4, 8, by = 4))
  } else {
    p <- p + coord_cartesian(xlim = xlim_v, ylim = c(0.60, 12.95), expand = FALSE) +
      scale_x_continuous(breaks = seq(-15, 25, by = 5))
  }
  p
}

p_A <- make_sens_panel("SOS", "Within-site Pearson r", "A) Spring: within-site Pearson r", TRUE)
p_B <- make_sens_panel("EOS", "Within-site Pearson r", "B) Autumn: within-site Pearson r", FALSE)
p_C <- make_sens_panel("SOS", "Mean PAR \u2212 EVI (days)", "C) Spring: mean PAR \u2212 EVI timing difference", TRUE)
p_D <- make_sens_panel("EOS", "Mean PAR \u2212 EVI (days)", "D) Autumn: mean PAR \u2212 EVI timing difference", FALSE)

fig7 <- ((p_A | p_B) / (p_C | p_D)) +
  plot_layout(guides = "collect", widths = c(1, 1)) &
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.spacing.x = unit(18, "pt"),
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 11.5)
  )

save_main_figure(fig7, "figure_7", width_in = 13.4, height_in = 10.0, root_dir = ROOT_DIR)
