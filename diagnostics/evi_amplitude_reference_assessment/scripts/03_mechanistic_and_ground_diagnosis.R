# ==============================================================================
# Step 3: Mechanistic Diagnosis (Reference Variability, Upper vs. Lower
#         Factorial Decomposition, Summer Decline & Variance/Slope Analysis)
#         and Independent CHMI Ground-Phenology Comparison (2017-2025, QA >= 1)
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
VARIANTS  <- c("V0", "V1", "V2", "V3", "V4", "V5")

ci_95 <- function(z) {
  z <- z[is.finite(z)]
  if (length(z) < 100L) return(c(NA_real_, NA_real_))
  unname(quantile(z, c(0.025, 0.975), names = FALSE))
}

make_weight_matrix <- function(ids, B = B_BOOT, seed = BOOT_SEED) {
  k <- length(ids)
  set.seed(seed)
  t(replicate(B, tabulate(sample.int(k, k, replace = TRUE), nbins = k)))
}

# Load calibration extraction dataset (BE/OK paired universe)
cal_raw <- fread(file.path(DATA_OUT, "calibration_site_year_all_variants.csv")) %>%
  as_tibble() %>%
  mutate(Site = as.character(Site)) %>%
  filter(!is.na(par_doy), Species %in% c("BE", "OK"))

cal_wide <- cal_raw %>%
  select(Site, Year, Species, elevation, phase, par_doy, qa_par,
         b_spring, p_spring, p_autumn, b_autumn_raw, b_autumn,
         p_ann_max, b_ann_min, p_q90_summer,
         n_obs_pre_spring, n_obs_sp_peak, n_obs_au_plat, n_obs_post_au_check, n_obs_summer_120_250,
         flag_winter_floor_applied, summer_plateau_drop, winter_baseline_diff,
         variant, upper_ref, lower_ref, amplitude, threshold, evi_doy, local_rmse, evi_qa, joint_qa2) %>%
  pivot_wider(
    names_from = variant,
    values_from = c(upper_ref, lower_ref, amplitude, threshold, evi_doy, local_rmse, evi_qa, joint_qa2),
    names_sep = "_"
  ) %>%
  mutate(
    common_all_qa2 = joint_qa2_V0 & joint_qa2_V1 & joint_qa2_V2 & joint_qa2_V3 & joint_qa2_V4 & joint_qa2_V5
  )

# ==============================================================================
# PART A: Interannual & Between-Site Variability of Reference Levels & Thresholds
# ==============================================================================
message("Part A: Diagnosing reference-level & threshold interannual variability...")

# Helper to compute grand mean, between-site SD, and within-site SD on multi-year sites
calc_var_decomp <- function(df, cols) {
  d_win <- df %>% group_by(Site) %>% filter(n() >= 2L) %>% ungroup()
  map_dfr(cols, function(col) {
    v_all <- df[[col]]
    ok <- is.finite(v_all)
    if (sum(ok) < 3L) {
      return(tibble(variable = col, n = sum(ok), sites = 0L, within_n = 0L, within_sites = 0L,
                    mean_val = NA_real_, total_sd = NA_real_, between_site_sd = NA_real_, within_site_sd = NA_real_))
    }
    d_sub <- df[ok, ]
    s_means <- d_sub %>% group_by(Site) %>% summarise(m = mean(.data[[col]]), .groups = "drop")
    w_sub <- d_win %>% filter(is.finite(.data[[col]])) %>%
      group_by(Site) %>% filter(n() >= 2L) %>%
      mutate(anom = .data[[col]] - mean(.data[[col]])) %>% ungroup()
    tibble(
      variable = col,
      n = nrow(d_sub),
      sites = n_distinct(d_sub$Site),
      within_n = nrow(w_sub),
      within_sites = n_distinct(w_sub$Site),
      mean_val = mean(d_sub[[col]]),
      total_sd = sd(d_sub[[col]]),
      between_site_sd = sd(s_means$m),
      within_site_sd = if (nrow(w_sub) >= 3L) sd(w_sub$anom) else NA_real_
    )
  })
}

ref_cols <- c(
  "b_spring", "b_autumn", "b_ann_min",
  "p_spring", "p_autumn", "p_ann_max", "p_q90_summer",
  "amplitude_V0", "amplitude_V1", "amplitude_V2", "amplitude_V3", "amplitude_V4", "amplitude_V5",
  "threshold_V0", "threshold_V1", "threshold_V2", "threshold_V3", "threshold_V4", "threshold_V5",
  "evi_doy_V0", "evi_doy_V1", "evi_doy_V2", "evi_doy_V3", "evi_doy_V4", "evi_doy_V5", "par_doy"
)

ref_var_rows <- list()
yr_anom_rows <- list()

for (ph in c("SOS", "EOS")) {
  for (sm in c("common_all_qa2", "v0_qa2")) {
    d_base <- cal_wide %>%
      filter(phase == ph) %>%
      filter(if (sm == "common_all_qa2") common_all_qa2 else joint_qa2_V0)

    for (sp in c("All", "BE", "OK")) {
      d_sp <- if (sp == "All") d_base else filter(d_base, Species == sp)
      ref_var_rows[[length(ref_var_rows) + 1L]] <- calc_var_decomp(d_sp, ref_cols) %>%
        mutate(sample_mode = sm, phase = ph, species = sp, .before = 1)

      # Year-by-year mean site-centered anomalies (multi-year sites)
      d_w <- d_sp %>% group_by(Site) %>% filter(n() >= 2L) %>% ungroup()
      if (nrow(d_w) >= 3L) {
        anom_vars <- c("b_spring", "b_autumn", "p_spring", "p_autumn", "p_q90_summer", "p_ann_max",
                       "threshold_V0", "threshold_V1", "threshold_V3", "threshold_V5",
                       "evi_doy_V0", "evi_doy_V1", "evi_doy_V2", "evi_doy_V3", "evi_doy_V4", "evi_doy_V5", "par_doy")
        for (av in anom_vars) {
          tmp <- d_w %>%
            filter(is.finite(.data[[av]])) %>%
            group_by(Site) %>% filter(n() >= 2L) %>%
            mutate(anom = .data[[av]] - mean(.data[[av]])) %>%
            ungroup() %>%
            group_by(Year) %>%
            summarise(n = n(), mean_anom = mean(anom), sd_anom = sd(anom), .groups = "drop") %>%
            mutate(sample_mode = sm, phase = ph, species = sp, variable = av, .before = 1)
          yr_anom_rows[[length(yr_anom_rows) + 1L]] <- tmp
        }
      }
    }
  }
}

fwrite(bind_rows(ref_var_rows), file.path(TAB_OUT, "reference_variability_and_year_anomalies.csv"))
fwrite(bind_rows(yr_anom_rows), file.path(TAB_OUT, "year_anomalies_by_year.csv"))

# ==============================================================================
# PART B: Factorial Upper-vs-Lower Decomposition, Covariance/Slope Decomp,
#         and Correlates of EOS Shifts on Common All-Variant QA2
# ==============================================================================
message("Part B: Running factorial upper vs. lower reference decomposition...")

cov_decomp_rows <- list()
fact_rows <- list()
pred_rows <- list()

for (ph in c("SOS", "EOS")) {
  dc <- cal_wide %>% filter(phase == ph, common_all_qa2)
  for (sp in c("All", "BE", "OK")) {
    dsp <- if (sp == "All") dc else filter(dc, Species == sp)
    dwin <- dsp %>% group_by(Site) %>% filter(n() >= 2L) %>% ungroup()

    # Exact within-site covariance = cov(x_anom, y_anom), sd_x, sd_y, r, slope
    for (v in VARIANTS) {
      xc <- paste0("evi_doy_", v)
      xa <- dwin %>% group_by(Site) %>% mutate(xa = .data[[xc]] - mean(.data[[xc]]), ya = par_doy - mean(par_doy)) %>% ungroup()
      cov_xy <- cov(xa$xa, xa$ya)
      sdx <- sd(xa$xa); sdy <- sd(xa$ya)
      cov_decomp_rows[[length(cov_decomp_rows) + 1L]] <- tibble(
        phase = ph, species = sp, variant = v,
        within_n = nrow(xa), within_sites = n_distinct(xa$Site),
        sd_evi_anom = sdx, sd_par_anom = sdy, sd_ratio_evi_over_par = sdx / sdy,
        cov_anom = cov_xy, var_evi_anom = var(xa$xa),
        within_r = cov_xy / (sdx * sdy),
        within_slope = cov_xy / var(xa$xa)
      )
    }

    if (ph == "EOS") {
      # Factorial components:
      #   Upper plateau only : V1 - V0 (p_autumn -> p_spring, holding b_autumn fixed)
      #   Lower baseline only: V2 - V0 (b_autumn -> b_spring, holding p_autumn fixed)
      #   Combined spring    : V3 - V0 (both -> spring)
      #   Interaction        : (V3 - V0) - (V1 - V0) - (V2 - V0)
      #   Robust q90 plateau : V5 - V0 (p_autumn -> p_q90, holding b_autumn fixed)
      #   Annual extrema     : V4 - V0
      comps <- list(
        list(name = "Upper plateau (V1 - V0)", a = "evi_doy_V1", b = "evi_doy_V0"),
        list(name = "Lower baseline (V2 - V0)", a = "evi_doy_V2", b = "evi_doy_V0"),
        list(name = "Combined spring (V3 - V0)", a = "evi_doy_V3", b = "evi_doy_V0"),
        list(name = "Robust plateau q90 (V5 - V0)", a = "evi_doy_V5", b = "evi_doy_V0"),
        list(name = "Annual extrema (V4 - V0)", a = "evi_doy_V4", b = "evi_doy_V0")
      )

      sites_w <- sort(unique(dwin$Site))
      Ww <- make_weight_matrix(sites_w)

      eval_w <- function(col) {
        dw <- dwin %>% group_by(Site) %>% mutate(x = .data[[col]] - mean(.data[[col]]), y = par_doy - mean(par_doy)) %>% ungroup()
        z <- dw %>% group_by(Site) %>% summarise(n = n(), sx = sum(x), sy = sum(y), xx = sum(x*x), yy = sum(y*y), xy = sum(x*y), .groups = "drop") %>% arrange(Site)
        nb <- drop(Ww %*% z$n); sxb <- drop(Ww %*% z$sx); syb <- drop(Ww %*% z$sy)
        xxb <- drop(Ww %*% z$xx) - sxb^2/nb; yyb <- drop(Ww %*% z$yy) - syb^2/nb; xyb <- drop(Ww %*% z$xy) - sxb*syb/nb
        list(
          r_pt = cor(dw$x, dw$y), slope_pt = cov(dw$x, dw$y)/var(dw$x), sdx_pt = sd(dw$x), cov_pt = cov(dw$x, dw$y),
          r_dr = xyb / sqrt(xxb * yyb), slope_dr = xyb / xxb, sdx_dr = sqrt(pmax(0, xxb / (nb - 1)))
        )
      }

      w_v0 <- eval_w("evi_doy_V0")
      w_v1 <- eval_w("evi_doy_V1")
      w_v2 <- eval_w("evi_doy_V2")
      w_v3 <- eval_w("evi_doy_V3")

      for (cp in comps) {
        wa <- eval_w(cp$a)
        wb <- eval_w(cp$b)
        sh <- dsp[[cp$a]] - dsp[[cp$b]]
        dr_ci <- ci_95(wa$r_dr - wb$r_dr)
        ds_ci <- ci_95(wa$slope_dr - wb$slope_dr)
        dx_ci <- ci_95(wa$sdx_dr - wb$sdx_dr)
        fact_rows[[length(fact_rows) + 1L]] <- tibble(
          species = sp,
          component = cp$name,
          n_pool = nrow(dsp),
          within_n = nrow(dwin),
          within_sites = length(sites_w),
          mean_eos_shift_d = mean(sh),
          sd_eos_shift_d = sd(sh),
          max_abs_eos_shift_d = max(abs(sh)),
          delta_within_r = wa$r_pt - wb$r_pt,
          delta_within_r_lo = dr_ci[1],
          delta_within_r_hi = dr_ci[2],
          delta_within_slope = wa$slope_pt - wb$slope_pt,
          delta_within_slope_lo = ds_ci[1],
          delta_within_slope_hi = ds_ci[2],
          delta_sd_evi_anom = wa$sdx_pt - wb$sdx_pt,
          delta_sd_evi_lo = dx_ci[1],
          delta_sd_evi_hi = dx_ci[2],
          delta_cov_anom = wa$cov_pt - wb$cov_pt
        )
      }

      # Factorial interaction for delta within_r and mean shift
      int_shift <- (dsp$evi_doy_V3 - dsp$evi_doy_V0) - (dsp$evi_doy_V1 - dsp$evi_doy_V0) - (dsp$evi_doy_V2 - dsp$evi_doy_V0)
      int_r_dr  <- (w_v3$r_dr - w_v0$r_dr) - (w_v1$r_dr - w_v0$r_dr) - (w_v2$r_dr - w_v0$r_dr)
      ir_ci     <- ci_95(int_r_dr)
      fact_rows[[length(fact_rows) + 1L]] <- tibble(
        species = sp,
        component = "Factorial interaction (V3 - V1 - V2 + V0)",
        n_pool = nrow(dsp),
        within_n = nrow(dwin),
        within_sites = length(sites_w),
        mean_eos_shift_d = mean(int_shift),
        sd_eos_shift_d = sd(int_shift),
        max_abs_eos_shift_d = max(abs(int_shift)),
        delta_within_r = (w_v3$r_pt - w_v0$r_pt) - (w_v1$r_pt - w_v0$r_pt) - (w_v2$r_pt - w_v0$r_pt),
        delta_within_r_lo = ir_ci[1],
        delta_within_r_hi = ir_ci[2],
        delta_within_slope = (w_v3$slope_pt - w_v0$slope_pt) - (w_v1$slope_pt - w_v0$slope_pt) - (w_v2$slope_pt - w_v0$slope_pt),
        delta_within_slope_lo = NA_real_, delta_within_slope_hi = NA_real_,
        delta_sd_evi_anom = (w_v3$sdx_pt - w_v0$sdx_pt) - (w_v1$sdx_pt - w_v0$sdx_pt) - (w_v2$sdx_pt - w_v0$sdx_pt),
        delta_sd_evi_lo = NA_real_, delta_sd_evi_hi = NA_real_,
        delta_cov_anom = (w_v3$cov_pt - w_v0$cov_pt) - (w_v1$cov_pt - w_v0$cov_pt) - (w_v2$cov_pt - w_v0$cov_pt)
      )

      # Correlates of EOS(V1) - EOS(V0) & EOS(V2) - EOS(V0)
      dsp_cor <- dsp %>%
        mutate(
          d_v1_v0 = evi_doy_V1 - evi_doy_V0,
          d_v2_v0 = evi_doy_V2 - evi_doy_V0,
          d_v5_v0 = evi_doy_V5 - evi_doy_V0,
          winter_floor_num = as.numeric(flag_winter_floor_applied)
        )
      vars_pred <- c("summer_plateau_drop", "winter_baseline_diff", "n_obs_au_plat", "n_obs_post_au_check", "local_rmse_V0", "winter_floor_num")
      for (vp in vars_pred) {
        x <- dsp_cor[[vp]]
        ok <- is.finite(x) & is.finite(dsp_cor$d_v1_v0)
        pred_rows[[length(pred_rows) + 1L]] <- tibble(
          species = sp, predictor = vp, n = sum(ok),
          cor_with_V1_minus_V0 = if (sum(ok) >= 3 && sd(x[ok]) > 0) cor(x[ok], dsp_cor$d_v1_v0[ok]) else NA_real_,
          cor_with_abs_V1_minus_V0 = if (sum(ok) >= 3 && sd(x[ok]) > 0) cor(x[ok], abs(dsp_cor$d_v1_v0[ok])) else NA_real_,
          cor_with_V2_minus_V0 = if (sum(ok) >= 3 && sd(x[ok]) > 0) cor(x[ok], dsp_cor$d_v2_v0[ok]) else NA_real_,
          cor_with_V5_minus_V0 = if (sum(ok) >= 3 && sd(x[ok]) > 0) cor(x[ok], dsp_cor$d_v5_v0[ok]) else NA_real_
        )
      }
    }
  }
}

fwrite(bind_rows(cov_decomp_rows), file.path(TAB_OUT, "variance_covariance_decomposition.csv"))
fwrite(bind_rows(fact_rows),       file.path(TAB_OUT, "factorial_upper_vs_lower_decomposition.csv"))
fwrite(bind_rows(pred_rows),       file.path(TAB_OUT, "eos_shift_predictors.csv"))

# ==============================================================================
# PART C: Independent CHMI Ground-Phenology Comparison (2017-2025, EVI QA >= 1)
# ==============================================================================
message("Part C: Evaluating V0-V5 against independent CHMI ground phenology...")

val_raw <- fread(file.path(DATA_OUT, "validation_site_year_all_variants.csv")) %>%
  as_tibble() %>%
  mutate(Site = as.character(Site))

val_wide <- val_raw %>%
  select(Site, Year, Species, phase, variant, evi_doy, evi_qa) %>%
  mutate(
    Species_CZ = case_when(
      Species == "oba" ~ "buk,dub",
      Species == "BE"  ~ "buk",
      Species == "OK"  ~ "dub",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Species_CZ)) %>%
  separate_rows(Species_CZ, sep = ",") %>%
  pivot_wider(names_from = variant, values_from = c(evi_doy, evi_qa), names_sep = "_")

coords <- fread(file.path(WF_ROOT, "data", "raw_inputs", "coords.csv")) %>%
  as_tibble() %>%
  filter(Good == TRUE) %>%
  mutate(Species_CZ = if_else(Druh == "oba", "buk,dub", Druh)) %>%
  separate_rows(Species_CZ, sep = ",") %>%
  transmute(
    Indikativ,
    Species_CZ,
    Site = .data[["N\u00e1zev"]],
    cluster = paste(Longitude, Latitude, sep = "_")
  )
stopifnot(!anyDuplicated(coords[c("Indikativ", "Species_CZ")]))

g_raw <- map_dfr(c("Buk_lesni.csv", "Dub_letni.csv"), function(fn) {
  fread(file.path(WF_ROOT, "data", "raw_inputs", "from_chmu", fn)) %>% as_tibble()
}) %>%
  transmute(
    Indikativ = Stanice,
    Year = as.integer(Rok),
    Species_CZ = if_else(str_detect(str_to_lower(Plodina), "buk"), "buk", "dub"),
    Ground_phase = .data[["Fenof\u00e1ze"]],
    ground = na_if(as.numeric(Julian), 444)
  ) %>%
  filter(Year %in% 2017:2025, is.finite(ground)) %>%
  group_by(Indikativ, Year, Species_CZ, Ground_phase) %>%
  summarise(ground = mean(ground), .groups = "drop") %>%
  inner_join(coords, by = c("Indikativ", "Species_CZ"))

g_mid <- g_raw %>%
  filter(Ground_phase %in% c("OL10", "OL100")) %>%
  pivot_wider(names_from = Ground_phase, values_from = ground) %>%
  filter(is.finite(OL10), is.finite(OL100), OL10 <= OL100) %>%
  mutate(Ground_phase = "LF50_midpoint", ground = (OL10 + OL100) / 2) %>%
  select(-OL10, -OL100)

g_all <- bind_rows(g_raw, g_mid) %>%
  filter(Ground_phase %in% c("RA", "PL10", "PL50", "PL100", "LX", "ZL10", "ZL100", "OL10", "LF50_midpoint", "OL100")) %>%
  mutate(
    phase = if_else(Ground_phase %in% c("RA", "PL10", "PL50", "PL100", "LX"), "SOS", "EOS"),
    species = if_else(Species_CZ == "buk", "Beech", "Oak")
  )

g_joined <- g_all %>%
  inner_join(val_wide, by = c("Site", "Year", "Species_CZ", "phase"))

fwrite(g_joined, file.path(DATA_OUT, "ground_matched_all_variants.csv"))

# Helper for coordinate-cluster bootstrap of ground mean(EVI - ground)
eval_gnd_gap <- function(df, ecol, W = NULL) {
  d <- df %>% transmute(cluster, delta = .data[[ecol]] - ground) %>% filter(is.finite(delta))
  z <- d %>% group_by(cluster) %>% summarise(n = n(), s = sum(delta), .groups = "drop") %>% arrange(cluster)
  if (nrow(z) < 3L) return(list(mean = NA_real_, lo = NA_real_, hi = NA_real_, n = nrow(d), locs = nrow(z)))
  if (is.null(W)) W <- make_weight_matrix(z$cluster)
  g <- drop(W %*% z$s) / drop(W %*% z$n)
  ci <- ci_95(g)
  list(mean = mean(d$delta), lo = ci[1], hi = ci[2], n = nrow(d), locs = nrow(z))
}

# Add common QA >= 1 across all 6 variants indicator
g_joined <- g_joined %>%
  mutate(
    common_qa1 = is.finite(evi_doy_V0) & (evi_qa_V0 >= 1L) &
                 is.finite(evi_doy_V1) & (evi_qa_V1 >= 1L) &
                 is.finite(evi_doy_V2) & (evi_qa_V2 >= 1L) &
                 is.finite(evi_doy_V3) & (evi_qa_V3 >= 1L) &
                 is.finite(evi_doy_V4) & (evi_qa_V4 >= 1L) &
                 is.finite(evi_doy_V5) & (evi_qa_V5 >= 1L)
  )

# 1. Ground positioning summary (own QA >= 1 and common QA >= 1)
gpos_rows <- list()
for (sm in c("own_qa1", "common_qa1")) {
  for (ph in c("SOS", "EOS")) {
    gphases <- if (ph == "SOS") c("RA", "PL10", "PL50", "PL100", "LX") else c("ZL10", "ZL100", "OL10", "LF50_midpoint", "OL100")
    for (gp in gphases) {
      for (sp in c("Beech", "Oak")) {
        base_sub <- g_joined %>% filter(phase == ph, Ground_phase == gp, species == sp)
        if (sm == "common_qa1") {
          d_cm <- base_sub %>% filter(common_qa1)
          cl <- sort(unique(d_cm$cluster))
          Wc <- make_weight_matrix(cl)
          for (v in VARIANTS) {
            res <- eval_gnd_gap(d_cm, paste0("evi_doy_", v), Wc)
            gpos_rows[[length(gpos_rows) + 1L]] <- tibble(
              sample_mode = sm, phase = ph, Ground_phase = gp, species = sp, variant = v,
              n = res$n, locations = res$locs, mean_EVI_minus_ground = res$mean, lo = res$lo, hi = res$hi
            )
          }
        } else {
          for (v in VARIANTS) {
            ec <- paste0("evi_doy_", v); qc <- paste0("evi_qa_", v)
            d_o <- base_sub %>% filter(is.finite(.data[[ec]]), .data[[qc]] >= 1L)
            res <- eval_gnd_gap(d_o, ec)
            gpos_rows[[length(gpos_rows) + 1L]] <- tibble(
              sample_mode = sm, phase = ph, Ground_phase = gp, species = sp, variant = v,
              n = res$n, locations = res$locs, mean_EVI_minus_ground = res$mean, lo = res$lo, hi = res$hi
            )
          }
        }
      }
    }
  }
}
gpos_tbl <- bind_rows(gpos_rows)
fwrite(gpos_tbl, file.path(TAB_OUT, "ground_positioning_summary.csv"))

# Verify V0 own_qa1 matches frozen ground_positioning.csv
gp_frozen <- fread(file.path(WF_ROOT, "tables", "supporting", "ground_positioning.csv")) %>% as_tibble()
gp_chk <- gpos_tbl %>%
  filter(sample_mode == "own_qa1", variant == "V0") %>%
  inner_join(gp_frozen, by = c("phase", "Ground_phase", "species"), suffix = c("_calc", "_froz"))
stopifnot(
  nrow(gp_chk) == nrow(gp_frozen),
  all(gp_chk$n_calc == gp_chk$n_froz),
  max(abs(gp_chk$mean_EVI_minus_ground_calc - gp_chk$mean_EVI_minus_ground_froz)) < 1e-10
)
message(sprintf("Verified V0 ground positioning matches frozen table (max diff = %.2e d).",
                max(abs(gp_chk$mean_EVI_minus_ground_calc - gp_chk$mean_EVI_minus_ground_froz))))

# 2. Leaf-fall interval summary (Before OL10 / Within OL10-OL100 / After OL100)
eos_ol <- g_joined %>%
  filter(phase == "EOS", Ground_phase %in% c("OL10", "OL100")) %>%
  pivot_wider(names_from = Ground_phase, values_from = ground) %>%
  filter(is.finite(OL10), is.finite(OL100), OL10 <= OL100)

lf_rows <- list()
for (sm in c("own_qa1", "common_qa1")) {
  for (v in VARIANTS) {
    ec <- paste0("evi_doy_", v); qc <- paste0("evi_qa_", v)
    d_lf <- if (sm == "common_qa1") {
      eos_ol %>% filter(common_qa1)
    } else {
      eos_ol %>% filter(is.finite(.data[[ec]]), .data[[qc]] >= 1L)
    }
    res <- d_lf %>%
      mutate(
        evi = .data[[ec]],
        position = case_when(evi < OL10 ~ "Before", evi > OL100 ~ "After", TRUE ~ "Within")
      ) %>%
      count(species, position) %>%
      group_by(species) %>%
      mutate(total_n = sum(n), percent = 100 * n / total_n, sample_mode = sm, variant = v, .before = 1) %>%
      ungroup()
    lf_rows[[length(lf_rows) + 1L]] <- res
  }
}
fwrite(bind_rows(lf_rows), file.path(TAB_OUT, "ground_leaf_fall_interval_summary.csv"))

# 3. Ground interannual anomaly correspondence (within-coordinate centered PL50 & LF50*)
anom_rows <- list()
for (sm in c("own_qa1", "common_qa1")) {
  for (ph in c("SOS", "EOS")) {
    gp <- if (ph == "SOS") "PL50" else "LF50_midpoint"
    d_tgt <- g_joined %>% filter(phase == ph, Ground_phase == gp)

    for (sp in c("All", "Beech", "Oak")) {
      d_sp <- if (sp == "All") d_tgt else filter(d_tgt, species == sp)
      if (sm == "common_qa1") {
        d_c <- d_sp %>%
          filter(common_qa1) %>%
          group_by(cluster, species) %>% filter(n() >= 2L) %>%
          mutate(g_anom = ground - mean(ground)) %>% ungroup()
        cl_ids <- sort(unique(d_c$cluster))
        Wc <- make_weight_matrix(cl_ids)

        # Evaluate V0 draws first for paired delta_r
        eval_ga <- function(ecol) {
          da <- d_c %>%
            group_by(cluster, species) %>%
            mutate(x = .data[[ecol]] - mean(.data[[ecol]]), y = g_anom) %>%
            ungroup()
          z <- da %>% group_by(cluster) %>% summarise(n = n(), sx = sum(x), sy = sum(y), xx = sum(x*x), yy = sum(y*y), xy = sum(x*y), .groups = "drop") %>% arrange(cluster)
          nb <- drop(Wc %*% z$n); sxb <- drop(Wc %*% z$sx); syb <- drop(Wc %*% z$sy)
          xxb <- drop(Wc %*% z$xx) - sxb^2/nb; yyb <- drop(Wc %*% z$yy) - syb^2/nb; xyb <- drop(Wc %*% z$xy) - sxb*syb/nb
          list(
            n = nrow(da), locs = n_distinct(da$cluster),
            r = cor(da$x, da$y), slope = cov(da$x, da$y)/var(da$x),
            r_dr = xyb / sqrt(xxb * yyb), slope_dr = xyb / xxb
          )
        }
        g_v0 <- eval_ga("evi_doy_V0")
        for (v in VARIANTS) {
          gv <- eval_ga(paste0("evi_doy_", v))
          rci <- ci_95(gv$r_dr); sci <- ci_95(gv$slope_dr)
          dci <- if (v == "V0") c(NA_real_, NA_real_) else ci_95(gv$r_dr - g_v0$r_dr)
          anom_rows[[length(anom_rows) + 1L]] <- tibble(
            sample_mode = sm, phase = ph, Ground_phase = gp, species = sp, variant = v,
            n = gv$n, clusters = gv$locs,
            within_r = gv$r, r_lo = rci[1], r_hi = rci[2],
            within_slope = gv$slope, slope_lo = sci[1], slope_hi = sci[2],
            delta_r_vs_V0 = if (v == "V0") 0 else gv$r - g_v0$r,
            delta_r_lo = dci[1], delta_r_hi = dci[2]
          )
        }
      } else {
        for (v in VARIANTS) {
          ec <- paste0("evi_doy_", v); qc <- paste0("evi_qa_", v)
          da <- d_sp %>%
            filter(is.finite(.data[[ec]]), .data[[qc]] >= 1L) %>%
            group_by(cluster, species) %>% filter(n() >= 2L) %>%
            mutate(x = .data[[ec]] - mean(.data[[ec]]), y = ground - mean(ground)) %>%
            ungroup()
          cl_ids <- sort(unique(da$cluster))
          Wo <- make_weight_matrix(cl_ids)
          z <- da %>% group_by(cluster) %>% summarise(n = n(), sx = sum(x), sy = sum(y), xx = sum(x*x), yy = sum(y*y), xy = sum(x*y), .groups = "drop") %>% arrange(cluster)
          nb <- drop(Wo %*% z$n); sxb <- drop(Wo %*% z$sx); syb <- drop(Wo %*% z$sy)
          xxb <- drop(Wo %*% z$xx) - sxb^2/nb; yyb <- drop(Wo %*% z$yy) - syb^2/nb; xyb <- drop(Wo %*% z$xy) - sxb*syb/nb
          rci <- ci_95(xyb / sqrt(xxb * yyb)); sci <- ci_95(xyb / xxb)
          anom_rows[[length(anom_rows) + 1L]] <- tibble(
            sample_mode = sm, phase = ph, Ground_phase = gp, species = sp, variant = v,
            n = nrow(da), clusters = n_distinct(da$cluster),
            within_r = cor(da$x, da$y), r_lo = rci[1], r_hi = rci[2],
            within_slope = cov(da$x, da$y)/var(da$x), slope_lo = sci[1], slope_hi = sci[2],
            delta_r_vs_V0 = NA_real_, delta_r_lo = NA_real_, delta_r_hi = NA_real_
          )
        }
      }
    }
  }
}
fwrite(bind_rows(anom_rows), file.path(TAB_OUT, "ground_anomaly_correspondence_summary.csv"))

message("Step 3 completed successfully.")
