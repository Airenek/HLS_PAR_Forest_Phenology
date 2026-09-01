# ==============================================================================
# STEP 3: PAR Smoothing, Fitting, Phenology and QA
# ==============================================================================
library(tidyverse)
library(data.table)
library(minpack.lm)
library(zoo)
library(lubridate)
library(showtext)

font_add_google("Bitter")
showtext_auto()

# Locate and source configuration
find_and_source_config <- function() {
  candidates <- c(
    "00_config.R",
    "scripts/01_par_processing/00_config.R",
    file.path("..", "00_config.R")
  )
  for (cand in candidates) {
    if (file.exists(cand)) {
      source(cand)
      return(invisible(TRUE))
    }
  }
  stop("Could not locate 00_config.R")
}
find_and_source_config()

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
  message(sprintf("\n--- Fitting Phenology Year %d ---", year))
  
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
      
    # Smooth on true calendar
    df_site <- df_site %>%
      mutate(
        rolling_med = zoo::rollapply(
          val_for_smooth, width = 5, FUN = function(x) smooth_with_min_valid(x, median), fill = NA, align = "center"
        ),
        rolling_low = zoo::rollapply(
          val_for_smooth, width = 5, FUN = function(x) smooth_with_min_valid(x, function(y, na.rm = TRUE) quantile(y, probs = AUTUMN_QUANTILE, na.rm = na.rm)), fill = NA, align = "center"
        )
      ) %>%
      mutate(
        weight = case_when(
          DOY <= TRANSITION_START_DOY ~ 0,
          DOY >= TRANSITION_END_DOY ~ 1,
          TRUE ~ (DOY - TRANSITION_START_DOY) / (TRANSITION_END_DOY - TRANSITION_START_DOY)
        ),
        rolling_final = (1 - weight) * rolling_med + weight * rolling_low
      )
      
    all_smoothed_data <- bind_rows(all_smoothed_data, df_site %>% select(Date, DOY, Number, normPAR, flag_csi_valid, rolling_med, rolling_low, rolling_final))
      
    # Now extract the points for fitting
    fit_points <- df_site %>% drop_na(rolling_final)
    
    fit_res <- fit_par_multistart(fit_points$DOY, fit_points$rolling_final)
    mod <- fit_res$model
    
    if (is.null(mod)) {
      total_failed <- total_failed + 1
      # Log the failed fit properly
      all_phenology <- bind_rows(all_phenology, tibble(
        Year = year, Site = site,
        PAR_SOS = NA_real_, PAR_EOS = NA_real_,
        RMSE_SOS = NA_real_, RMSE_EOS = NA_real_,
        Cov_SOS = FALSE, Cov_EOS = FALSE,
        Bound_SOS = NA, Bound_EOS = NA,
        SOS_QA = 0, EOS_QA = 0,
        fit_failed = TRUE, n_converged = 0
      ))
      next
    }
    
    cf <- coef(mod)
    sos <- unname(cf["t1"])
    eos <- unname(cf["t2"])
    
    all_params <- bind_rows(all_params, tibble(
      Year = year, Site = site,
      A1 = cf["A1"], A2 = cf["A2"],
      k1 = cf["k1"], k2 = cf["k2"],
      t1 = cf["t1"], t2 = cf["t2"],
      offset = cf["offset"]
    ))
    
    # Calculate QA metrics based on original unfiltered PAR for RMSE calculation but using only CSI valid ones!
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
    
    # Baseline QA from RMSE and coverage
    if (!is.na(rmse_sos) && rmse_sos <= QA_RMSE_QA1 && cov_sos) { sos_qa <- 2 } else if (!is.na(rmse_sos) && rmse_sos <= QA_RMSE_QA0 && cov_sos) { sos_qa <- 1 } else { sos_qa <- 0 }
    
    # Apply bounds penalties
    if (sos_timing_bound) { sos_qa <- 0 } else if (sos_slope_bound) { sos_qa <- min(sos_qa, 1) }
    if (fit_res$fallback || is.na(rmse_sos)) sos_qa <- 0
    
    # Baseline QA from RMSE and coverage
    if (!is.na(rmse_eos) && rmse_eos <= QA_RMSE_QA1 && cov_eos) { eos_qa <- 2 } else if (!is.na(rmse_eos) && rmse_eos <= QA_RMSE_QA0 && cov_eos) { eos_qa <- 1 } else { eos_qa <- 0 }
    
    # Apply bounds penalties
    if (eos_timing_bound) { eos_qa <- 0 } else if (eos_slope_bound) { eos_qa <- min(eos_qa, 1) }
    if (fit_res$fallback || is.na(rmse_eos)) eos_qa <- 0
    
    all_phenology <- bind_rows(all_phenology, tibble(
      Year = year, Site = site,
      PAR_SOS = sos, PAR_EOS = eos,
      RMSE_SOS = rmse_sos, RMSE_EOS = rmse_eos,
      Cov_SOS = cov_sos, Cov_EOS = cov_eos,
      Bound_SOS = sos_bounds_issue, Bound_EOS = eos_bounds_issue,
      SOS_QA = sos_qa, EOS_QA = eos_qa,
      fit_failed = FALSE, n_converged = fit_res$n_converged
    ))
  }
}

message("\n=== FITTING COMPLETE ===")
message(sprintf("Total Site-Years: %d", total_sites))
message(sprintf("Total Failed Fits: %d", total_failed))

cat("SOS QA Distribution:\n")
print(table(all_phenology$SOS_QA, useNA = "always"))

cat("EOS QA Distribution:\n")
print(table(all_phenology$EOS_QA, useNA = "always"))

fwrite(all_phenology, file.path(PHENOLOGY_DIR, "phenology_all.csv"))
fwrite(all_params, file.path(PHENOLOGY_DIR, "parameters_all.csv"))
fwrite(all_smoothed_data, file.path(PHENOLOGY_DIR, "smoothed_data_all.csv"))
