# ==============================================================================
# STEP 3: PAR Symmetric Smoothing, Fitting, Unified 50% Phenology and QA
# ==============================================================================
library(tidyverse)
library(data.table)
library(minpack.lm)
library(zoo)
library(lubridate)

source(file.path("scripts", "extraction", "01_PAR_processing", "00_config.R"))
set.seed(SEED)

# ============================================================
# MODEL FUNCTIONS
# ============================================================
double_logistic <- function(t, A1, A2, k1, k2, t1, t2, offset) {
  offset +
    A1 / (1 + exp(-k1 * (t - t1))) +
    A2 / (1 + exp(-k2 * (t - t2)))
}

prepare_par_inputs <- function(doy_vec, val_vec) {
  df <- tibble(doy_vec = doy_vec, val_vec = val_vec) %>% drop_na()
  if (nrow(df) < MIN_REQUIRED_POINTS) return(NULL)

  winter_vals <- df$val_vec[df$doy_vec < 60]
  start_offset <- median(winter_vals, na.rm = TRUE)
  if (!is.finite(start_offset)) {
    start_offset <- as.numeric(quantile(df$val_vec, 0.05, na.rm = TRUE))
  }

  ampl <- max(df$val_vec, na.rm = TRUE) - start_offset
  if (!is.finite(ampl) || ampl <= 0) return(NULL)

  list(df = df, start_offset = start_offset, ampl = ampl)
}

fit_one_start <- function(df, start, lower, upper) {
  tryCatch(
    minpack.lm::nlsLM(
      val_vec ~ double_logistic(
        doy_vec, A1, A2, k1, k2, t1, t2, offset
      ),
      data = df,
      start = as.list(start),
      lower = lower,
      upper = upper,
      control = minpack.lm::nls.lm.control(maxiter = 300)
    ),
    error = function(e) NULL
  )
}

is_plausible_fit <- function(mod, df) {
  if (is.null(mod)) return(FALSE)
  cf <- coef(mod)
  if (any(!is.finite(cf))) return(FALSE)
  if (cf["t1"] >= cf["t2"]) return(FALSE)
  if (cf["k1"] <= 0 || cf["k2"] <= 0) return(FALSE)
  if (cf["A1"] <= 0 || cf["A2"] >= 0) return(FALSE)

  pred <- tryCatch(predict(mod, newdata = list(doy_vec = df$doy_vec)), error = function(e) rep(NA_real_, nrow(df)))
  if (any(!is.finite(pred))) return(FALSE)
  if (max(pred, na.rm = TRUE) > max(df$val_vec, na.rm = TRUE) + 1) return(FALSE)

  TRUE
}

fit_par_multistart <- function(doy_vec, val_vec) {
  prep <- prepare_par_inputs(doy_vec, val_vec)
  if (is.null(prep)) {
    return(list(model = NULL, fallback = TRUE, n_converged = 0L))
  }

  default_start <- c(
    A1 = prep$ampl, A2 = -prep$ampl,
    k1 = 0.15, k2 = 0.15,
    t1 = 110, t2 = 280,
    offset = prep$start_offset
  )
  lower <- c(
    A1 = prep$ampl * 0.25, A2 = -prep$ampl * 1.50,
    k1 = 0.05, k2 = 0.05,
    t1 = 50, t2 = 200,
    offset = prep$start_offset - 0.20
  )
  upper <- c(
    A1 = prep$ampl * 1.50, A2 = -prep$ampl * 0.25,
    k1 = 1.0, k2 = 1.0,
    t1 = 180, t2 = 365,
    offset = prep$start_offset + 0.20
  )

  start_list <- list(default_start)
  for (i in seq_len(N_MULTISTART)) {
    random_start <- purrr::map2_dbl(lower, upper, ~ runif(1, .x, .y))
    names(random_start) <- names(lower)
    start_list[[length(start_list) + 1]] <- random_start
  }

  converged <- list()
  rss <- numeric()
  for (start in start_list) {
    mod <- fit_one_start(prep$df, start, lower, upper)
    if (!is_plausible_fit(mod, prep$df)) next
    converged[[length(converged) + 1]] <- mod
    rss[length(rss) + 1] <- sum(residuals(mod)^2)
  }

  if (length(converged) == 0) {
    return(list(model = NULL, fallback = TRUE, n_converged = 0L))
  }
  best <- converged[[which.min(rss)]]
  list(model = best, fallback = FALSE, n_converged = length(converged))
}

#' Extract season-specific 50% crossings from fitted double-logistic parameters
extract_dl_50_crossings <- function(cf) {
  A1 <- unname(cf["A1"])
  A2 <- unname(cf["A2"])
  k1 <- unname(cf["k1"])
  k2 <- unname(cf["k2"])
  t1 <- unname(cf["t1"])
  t2 <- unname(cf["t2"])
  offset <- unname(cf["offset"])

  # Evaluate on a fine sub-daily grid across the calendar year [1, 366]
  t_grid <- seq(1, 366, by = 0.005)
  y_grid <- double_logistic(t_grid, A1, A2, k1, k2, t1, t2, offset)

  idx_peak <- which.max(y_grid)
  t_peak   <- t_grid[idx_peak]
  p_summer <- y_grid[idx_peak]

  # Calendar-domain pre-spring and post-autumn winter baselines
  b_spring <- min(y_grid[1:idx_peak])
  b_autumn <- min(y_grid[idx_peak:length(y_grid)])

  thresh_sos <- b_spring + 0.50 * (p_summer - b_spring)
  thresh_eos <- b_autumn + 0.50 * (p_summer - b_autumn)

  # Find exact 50% crossings on [1, t_peak] and [t_peak, 366]
  sp_idx <- which(y_grid[1:idx_peak] >= thresh_sos)[1]
  sos_50 <- if (!is.na(sp_idx) && sp_idx > 1) {
    t_grid[sp_idx - 1] + (thresh_sos - y_grid[sp_idx - 1]) / (y_grid[sp_idx] - y_grid[sp_idx - 1]) * 0.005
  } else {
    t1
  }

  au_sub <- y_grid[idx_peak:length(y_grid)]
  t_au   <- t_grid[idx_peak:length(t_grid)]
  au_idx <- which(au_sub <= thresh_eos)[1]
  eos_50 <- if (!is.na(au_idx) && au_idx > 1) {
    t_au[au_idx - 1] + (thresh_eos - au_sub[au_idx - 1]) / (au_sub[au_idx] - au_sub[au_idx - 1]) * 0.005
  } else {
    t2
  }

  # Also evaluate asymptotic transition baselines (offset before spring; offset + A1 + A2 after autumn)
  b_spring_asymp <- offset
  b_autumn_asymp <- offset + A1 + A2
  thresh_sos_asymp <- b_spring_asymp + 0.50 * (p_summer - b_spring_asymp)
  thresh_eos_asymp <- b_autumn_asymp + 0.50 * (p_summer - b_autumn_asymp)

  t_ext <- seq(-60, 425, by = 0.005)
  y_ext <- double_logistic(t_ext, A1, A2, k1, k2, t1, t2, offset)
  idx_peak_ext <- which.max(y_ext)

  sp_idx_a <- which(y_ext[1:idx_peak_ext] >= thresh_sos_asymp)[1]
  sos_asymp <- if (!is.na(sp_idx_a) && sp_idx_a > 1) {
    t_ext[sp_idx_a - 1] + (thresh_sos_asymp - y_ext[sp_idx_a - 1]) / (y_ext[sp_idx_a] - y_ext[sp_idx_a - 1]) * 0.005
  } else {
    t1
  }

  au_sub_a <- y_ext[idx_peak_ext:length(y_ext)]
  t_au_a   <- t_ext[idx_peak_ext:length(t_ext)]
  au_idx_a <- which(au_sub_a <= thresh_eos_asymp)[1]
  eos_asymp <- if (!is.na(au_idx_a) && au_idx_a > 1) {
    t_au_a[au_idx_a - 1] + (thresh_eos_asymp - au_sub_a[au_idx_a - 1]) / (au_sub_a[au_idx_a] - au_sub_a[au_idx_a - 1]) * 0.005
  } else {
    t2
  }

  list(
    sos_50 = sos_50,
    eos_50 = eos_50,
    sos_asymp = sos_asymp,
    eos_asymp = eos_asymp,
    t1_inflect = t1,
    t2_inflect = t2,
    t_peak = t_peak,
    p_summer = p_summer,
    b_spring = b_spring,
    b_autumn = b_autumn,
    b_spring_asymp = b_spring_asymp,
    b_autumn_asymp = b_autumn_asymp,
    thresh_sos = thresh_sos,
    thresh_eos = thresh_eos
  )
}

# ============================================================
# QA FUNCTIONS
# ============================================================
calculate_local_rmse <- function(mod, doy_vec, val_vec, target_t) {
  if (is.null(mod) || is.na(target_t)) return(NA_real_)
  mask <- abs(doy_vec - target_t) <= (RMSE_WINDOW_DAYS / 2)
  if (sum(mask) < 3) return(NA_real_)
  pred <- predict(mod, newdata = list(doy_vec = doy_vec[mask]))
  sqrt(mean((val_vec[mask] - pred)^2, na.rm = TRUE))
}

# Require min 3 actual CSI-valid observations in the 30 days before and 30 days after
check_coverage <- function(doy_vec, target_t) {
  if (is.na(target_t)) return(FALSE)
  mask_before <- (doy_vec >= (target_t - 30)) & (doy_vec < target_t)
  mask_after <- (doy_vec > target_t) & (doy_vec <= (target_t + 30))
  (sum(mask_before) >= 3) && (sum(mask_after) >= 3)
}

# Custom smoothing func requiring min 3 valid out of 5
smooth_with_min_valid <- function(x, FUN) {
  if (sum(!is.na(x)) >= 3) {
    return(FUN(x, na.rm = TRUE))
  } else {
    return(NA_real_)
  }
}

# ============================================================
# PROCESS PIPELINE
# ============================================================
all_phenology <- tibble()
all_params <- tibble()
all_smoothed_data <- tibble()

total_sites <- 0
total_failed <- 0

for (year in TARGET_YEARS) {
  message(sprintf("\n--- Fitting Unified PAR Phenology Year %d ---", year))
  
  norm_file <- file.path(NORMPAR_DIR, paste0("normPAR_", year, ".csv"))
  if (!file.exists(norm_file)) next
  
  raw_data <- as_tibble(fread(norm_file)) %>%
    mutate(
      Date = as.Date(Date),
      DOY = yday(Date),
      Number = as.character(Number)
    )
  
  sites_year <- unique(raw_data$Number)
  total_sites <- total_sites + length(sites_year)
  
  for (site in sites_year) {
    df_site_raw <- raw_data %>% filter(Number == site)
    
    # Create continuous calendar for this site
    min_date <- min(df_site_raw$Date)
    max_date <- max(df_site_raw$Date)
    full_calendar <- tibble(
      Date = seq.Date(min_date, max_date, by = "day")
    ) %>% mutate(DOY = yday(Date), Number = site)
    
    # Join the data, preserving calendar gaps as NA
    df_site <- full_calendar %>%
      left_join(df_site_raw, by = c("Date", "DOY", "Number")) %>%
      # Ensure invalid CSI are NA for smoothing
      mutate(
        val_for_smooth = ifelse(!is.na(flag_csi_valid) & flag_csi_valid, normPAR, NA_real_)
      )
      
    # Pure symmetric centered 5-day rolling median throughout the year
    df_site <- df_site %>%
      mutate(
        rolling_med = zoo::rollapply(
          val_for_smooth, width = 5, FUN = function(x) smooth_with_min_valid(x, median), fill = NA, align = "center"
        ),
        rolling_final = rolling_med
      )
      
    all_smoothed_data <- bind_rows(
      all_smoothed_data,
      df_site %>% select(Date, DOY, Number, normPAR, flag_csi_valid, rolling_med, rolling_final)
    )
      
    # Extract the points for fitting
    fit_points <- df_site %>% drop_na(rolling_final)
    
    fit_res <- fit_par_multistart(fit_points$DOY, fit_points$rolling_final)
    mod <- fit_res$model
    
    if (is.null(mod)) {
      total_failed <- total_failed + 1
      all_phenology <- bind_rows(all_phenology, tibble(
        Year = year, Site = site,
        PAR_SOS = NA_real_, PAR_EOS = NA_real_,
        PAR_SOS_asymp = NA_real_, PAR_EOS_asymp = NA_real_,
        t1_inflect = NA_real_, t2_inflect = NA_real_,
        b_spring = NA_real_, p_summer = NA_real_, b_autumn = NA_real_,
        thresh_sos = NA_real_, thresh_eos = NA_real_,
        RMSE_SOS = NA_real_, RMSE_EOS = NA_real_,
        Cov_SOS = FALSE, Cov_EOS = FALSE,
        Bound_SOS = NA, Bound_EOS = NA,
        SOS_QA = 0, EOS_QA = 0,
        fit_failed = TRUE, n_converged = 0
      ))
      next
    }
    
    cf <- coef(mod)
    dl_cross <- extract_dl_50_crossings(cf)
    
    # Primary unified phenodates: 50% crossing of separate spring & autumn amplitudes
    sos <- dl_cross$sos_50
    eos <- dl_cross$eos_50
    
    all_params <- bind_rows(all_params, tibble(
      Year = year, Site = site,
      A1 = cf["A1"], A2 = cf["A2"],
      k1 = cf["k1"], k2 = cf["k2"],
      t1 = cf["t1"], t2 = cf["t2"],
      offset = cf["offset"],
      PAR_SOS_50 = sos, PAR_EOS_50 = eos,
      PAR_SOS_asymp = dl_cross$sos_asymp, PAR_EOS_asymp = dl_cross$eos_asymp,
      b_spring = dl_cross$b_spring, p_summer = dl_cross$p_summer, b_autumn = dl_cross$b_autumn,
      thresh_sos = dl_cross$thresh_sos, thresh_eos = dl_cross$thresh_eos
    ))
    
    # Calculate QA metrics based on CSI-valid observations
    df_qa <- df_site %>% filter(!is.na(flag_csi_valid), flag_csi_valid == TRUE) %>% drop_na(DOY, normPAR)
    
    rmse_sos <- calculate_local_rmse(mod, df_qa$DOY, df_qa$normPAR, sos)
    rmse_eos <- calculate_local_rmse(mod, df_qa$DOY, df_qa$normPAR, eos)
    
    cov_sos <- check_coverage(df_qa$DOY, sos)
    cov_eos <- check_coverage(df_qa$DOY, eos)
    
    hit_bound <- function(val, lower, upper) {
      margin <- (upper - lower) * MARGIN_PCT
      (val <= (lower + margin)) || (val >= (upper - margin))
    }
    
    sos_timing_bound <- hit_bound(cf["t1"], 50, 180)
    sos_slope_bound <- hit_bound(cf["k1"], 0.05, 1.0)
    sos_bounds_issue <- sos_timing_bound || sos_slope_bound
    
    eos_timing_bound <- hit_bound(cf["t2"], 200, 365)
    eos_slope_bound <- hit_bound(cf["k2"], 0.05, 1.0)
    eos_bounds_issue <- eos_timing_bound || eos_slope_bound
    
    sos_qa <- 0
    eos_qa <- 0
    
    if (!is.na(rmse_sos) && rmse_sos <= QA_RMSE_QA1 && cov_sos) { sos_qa <- 2 } else if (!is.na(rmse_sos) && rmse_sos <= QA_RMSE_QA0 && cov_sos) { sos_qa <- 1 } else { sos_qa <- 0 }
    if (sos_timing_bound) { sos_qa <- 0 } else if (sos_slope_bound) { sos_qa <- min(sos_qa, 1) }
    if (fit_res$fallback || is.na(rmse_sos)) sos_qa <- 0
    
    if (!is.na(rmse_eos) && rmse_eos <= QA_RMSE_QA1 && cov_eos) { eos_qa <- 2 } else if (!is.na(rmse_eos) && rmse_eos <= QA_RMSE_QA0 && cov_eos) { eos_qa <- 1 } else { eos_qa <- 0 }
    if (eos_timing_bound) { eos_qa <- 0 } else if (eos_slope_bound) { eos_qa <- min(eos_qa, 1) }
    if (fit_res$fallback || is.na(rmse_eos)) eos_qa <- 0
    
    all_phenology <- bind_rows(all_phenology, tibble(
      Year = year, Site = site,
      PAR_SOS = sos, PAR_EOS = eos,
      PAR_SOS_asymp = dl_cross$sos_asymp, PAR_EOS_asymp = dl_cross$eos_asymp,
      t1_inflect = dl_cross$t1_inflect, t2_inflect = dl_cross$t2_inflect,
      b_spring = dl_cross$b_spring, p_summer = dl_cross$p_summer, b_autumn = dl_cross$b_autumn,
      thresh_sos = dl_cross$thresh_sos, thresh_eos = dl_cross$thresh_eos,
      RMSE_SOS = rmse_sos, RMSE_EOS = rmse_eos,
      Cov_SOS = cov_sos, Cov_EOS = cov_eos,
      Bound_SOS = sos_bounds_issue, Bound_EOS = eos_bounds_issue,
      SOS_QA = sos_qa, EOS_QA = eos_qa,
      fit_failed = FALSE, n_converged = fit_res$n_converged
    ))
  }
}

message("\n=== UNIFIED PAR FITTING COMPLETE ===")
message(sprintf("Total Site-Years: %d", total_sites))
message(sprintf("Total Failed Fits: %d", total_failed))

cat("SOS QA Distribution:\n")
print(table(all_phenology$SOS_QA, useNA = "always"))

cat("EOS QA Distribution:\n")
print(table(all_phenology$EOS_QA, useNA = "always"))

cat("\nCorrespondence between 50% Crossing and Logistic Inflection Parameters (t1, t2):\n")
valid_ph <- all_phenology %>% filter(!fit_failed)
cat(sprintf("  SOS_50 - t1: Mean = %+.4f d, SD = %.4f d, Max|diff| = %.4f d\n",
            mean(valid_ph$PAR_SOS - valid_ph$t1_inflect, na.rm = TRUE),
            sd(valid_ph$PAR_SOS - valid_ph$t1_inflect, na.rm = TRUE),
            max(abs(valid_ph$PAR_SOS - valid_ph$t1_inflect), na.rm = TRUE)))
cat(sprintf("  EOS_50 - t2: Mean = %+.4f d, SD = %.4f d, Max|diff| = %.4f d\n",
            mean(valid_ph$PAR_EOS - valid_ph$t2_inflect, na.rm = TRUE),
            sd(valid_ph$PAR_EOS - valid_ph$t2_inflect, na.rm = TRUE),
            max(abs(valid_ph$PAR_EOS - valid_ph$t2_inflect), na.rm = TRUE)))
cat(sprintf("  EOS_asymp - t2: Mean = %+.4f d, SD = %.4f d, Max|diff| = %.4f d\n",
            mean(valid_ph$PAR_EOS_asymp - valid_ph$t2_inflect, na.rm = TRUE),
            sd(valid_ph$PAR_EOS_asymp - valid_ph$t2_inflect, na.rm = TRUE),
            max(abs(valid_ph$PAR_EOS_asymp - valid_ph$t2_inflect), na.rm = TRUE)))

fwrite(all_phenology, file.path(PHENOLOGY_DIR, "phenology_all.csv"))
fwrite(all_params, file.path(PHENOLOGY_DIR, "parameters_all.csv"))
fwrite(all_smoothed_data, file.path(PHENOLOGY_DIR, "smoothed_data_all.csv"))
