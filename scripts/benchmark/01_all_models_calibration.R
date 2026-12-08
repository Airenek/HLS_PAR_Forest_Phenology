# ============================================================
# Libraries
# ============================================================
library(lme4)
library(lmerTest)
library(dplyr)
library(data.table)
library(purrr)
library(stringr)
library(broom.mixed)
library(MuMIn) 

# ============================================================
# Load data
# IMPORTANT: this corrected version uses EVI_*_base (Whittaker 50%)
# and *_base_QA throughout; EVI_*_cal (0.46/0.30) is not used.
# ============================================================
BASE_DIR <- getwd()

# 1. PAR data
par_df <- as_tibble(fread(file.path(BASE_DIR, "data", "PAR", "calibration", "PAR_final.csv"))) %>%
  mutate(Site = as.character(Site))

# 2. EVI data (Calibration)
evi_df <- as_tibble(fread(file.path(BASE_DIR, "data", "EVI", "calibration", "EVI_final.csv"))) %>%
  mutate(Site = as.character(Site))

# 3. Elevation data (from DendroNetwork_plot_list.csv)
dendro <- as_tibble(fread(file.path(getwd(), "data", "raw_inputs", "DendroNetwork_plot_list.csv"))) %>%
  select(Site = plot_ID, elevation = altitude) %>%
  distinct() %>%
  mutate(Site = as.character(Site))

# 4. Assert Uniqueness
if (nrow(evi_df) != nrow(distinct(evi_df, Site, Year, Species))) {
  stop("EVI dataset contains duplicates at Site x Year x Species level!")
}
if (nrow(par_df) != nrow(distinct(par_df, Site, Year))) {
  stop("PAR dataset contains duplicates at Site x Year level!")
}

# Combine datasets
df_train <- evi_df %>%
  inner_join(par_df, by = c("Site", "Year"), relationship = "many-to-one") %>%
  inner_join(dendro, by = "Site") %>%
  rename(species = Species) %>%
  filter(species %in% c("BE", "OK"))

# Calibration plots are expected to be pure BE or OK.
if (any(!df_train$species %in% c("BE", "OK"))) {
  stop("Calibration EVI contains unexpected species levels: ",
       paste(setdiff(unique(df_train$species), c("BE", "OK")), collapse = ", "))
}
if (df_train %>% distinct(Site, species) %>% count(Site) %>% filter(n > 1) %>% nrow() > 0) {
  stop("At least one calibration Site is associated with more than one species; inspect before fitting.")
}
df_train <- df_train %>% mutate(species = factor(species, levels = c("BE", "OK")))


# ============================================================
# QA Attrition Summary
# ============================================================
print_qa_attrition <- function(df, phase = c("sos", "eos")) {
  phase <- match.arg(phase)
  
  if (phase == "sos") {
    tmp <- df %>% transmute(Site, qa_EVI = SOS_base_QA, qa_PAR = SOS_QA)
  } else {
    tmp <- df %>% transmute(Site, qa_EVI = EOS_base_QA, qa_PAR = EOS_QA)
  }
  
  n_total <- nrow(tmp)
  sites_total <- n_distinct(tmp$Site)
  
  tmp_qa1 <- tmp %>% filter(qa_EVI >= 1, qa_PAR >= 1)
  n_qa1 <- nrow(tmp_qa1)
  sites_qa1 <- n_distinct(tmp_qa1$Site)
  
  tmp_qa2 <- tmp %>% filter(qa_EVI == 2, qa_PAR == 2)
  n_qa2 <- nrow(tmp_qa2)
  sites_qa2 <- n_distinct(tmp_qa2$Site)
  
  # Analysis of why records drop below QA2
  dropped_below_2 <- tmp %>% filter(!(qa_EVI == 2 & qa_PAR == 2))
  bad_evi <- sum(dropped_below_2$qa_EVI < 2, na.rm = TRUE)
  bad_par <- sum(dropped_below_2$qa_PAR < 2, na.rm = TRUE)
  both_bad <- sum(dropped_below_2$qa_EVI < 2 & dropped_below_2$qa_PAR < 2, na.rm = TRUE)
  
  cat(sprintf("\n--- QA Attrition Summary for %s ---\n", toupper(phase)))
  cat(sprintf("Total matched records: %d (Sites: %d)\n", n_total, sites_total))
  cat(sprintf("Records with joint QA >= 1: %d (Sites: %d)\n", n_qa1, sites_qa1))
  cat(sprintf("Records with joint QA == 2: %d (Sites: %d)\n", n_qa2, sites_qa2))
  cat("Reason for dropping below QA2:\n")
  cat(sprintf("  EVI < 2: %d\n", bad_evi))
  cat(sprintf("  PAR < 2: %d\n", bad_par))
  cat(sprintf("  Both < 2: %d\n", both_bad))
}

# ============================================================
# Data preparation (QA-filtered ONLY)
# ============================================================
prepare_data <- function(df, phase = c("sos", "eos"), qa_level = 1) {
  
  phase <- match.arg(phase)
  
  if (phase == "sos") {
    df_filtered <- df %>%
      transmute(
        Site,
        Year,
        species,
        elevation, 
        y_EVI = EVI_SOS_base,
        qa_EVI = SOS_base_QA,
        y_PAR = PAR_SOS,
        qa_PAR = SOS_QA
      )
  } else {
    df_filtered <- df %>%
      transmute(
        Site,
        Year,
        species,
        elevation, 
        y_EVI = EVI_EOS_base,
        qa_EVI = EOS_base_QA,
        y_PAR = PAR_EOS,
        qa_PAR = EOS_QA
      )
  }
  
  # Filter based on QA
  if (qa_level == 2) {
    df_filtered <- df_filtered %>% filter(qa_EVI == 2, qa_PAR == 2)
  } else {
    df_filtered <- df_filtered %>% filter(qa_EVI >= qa_level, qa_PAR >= qa_level)
  }
  
  df_filtered %>%
    filter(!is.na(y_EVI), !is.na(y_PAR), !is.na(elevation))
}

# ============================================================
# Model specifications
# ============================================================
model_specs <- list(
  M0_base = y_PAR ~ y_EVI_c + (1 | Site),
  M1_species = y_PAR ~ y_EVI_c + species + (1 | Site),
  M2_interaction = y_PAR ~ y_EVI_c * species + (1 | Site),
  M3_elev_base = y_PAR ~ y_EVI_c + elevation_s + (1 | Site),
  M4_elev_int = y_PAR ~ y_EVI_c * elevation_s + (1 | Site),
  M5_elev_species = y_PAR ~ y_EVI_c + species + elevation_s + (1 | Site),
  M6_inter_sp_add_el = y_PAR ~ y_EVI_c * species + elevation_s + (1 | Site),
  M7_add_evi_inter_sp_el = y_PAR ~ y_EVI_c + species * elevation_s + (1 | Site),
  M8_full_interaction = y_PAR ~ y_EVI_c * species * elevation_s + (1 | Site)
)

# ============================================================
# Model fitting (Full dataset)
# ============================================================
fit_models <- function(df, specs) {
  
  # Center and scale globally for the full model fit
  df_scaled <- df %>%
    mutate(
      y_EVI_c = y_EVI - mean(y_EVI, na.rm = TRUE),
      elevation_s = as.numeric(scale(elevation)) 
    )
    
  imap(specs, function(formula, name) {
    is_mixed_model <- grepl("\\|", deparse(formula))
    fit <- tryCatch(
      {
        if (is_mixed_model) {
          lmer(
            formula,
            data = df_scaled,
            REML = FALSE, # ML for model comparison
            control = lmerControl(optimizer = "bobyqa", check.conv.singular = "ignore")
          )
        } else {
          lm(formula, data = df_scaled)
        }
      },
      error = function(e) e
    )
    
    list(
      model = if (inherits(fit, c("lmerMod", "lm"))) fit else NULL,
      error = if (inherits(fit, "error")) fit$message else NA_character_,
      formula = deparse(formula)
    )
  })
}

# ============================================================
# Strict Training-Fold LOSO (diagnostic only)
# IMPORTANT: these non-nested LOSO metrics are reported only as
# descriptive candidate-model diagnostics. Final model selection
# for the manuscript is based on the separate nested LOSO workflow.
# ============================================================
cross_validate_loso <- function(df, formula_str) {
  sites <- unique(df$Site)
  f <- as.formula(formula_str)
  is_mixed <- grepl("\\|", formula_str)
  
  cv_results <- map_dfr(sites, function(test_site) {
    # 1. Split data
    train_data_raw <- df %>% filter(Site != test_site)
    test_data_raw  <- df %>% filter(Site == test_site)
    
    if (nrow(train_data_raw) == 0 || nrow(test_data_raw) == 0) return(NULL)
    
    # 2. Compute parameters ONLY from training
    mean_EVI  <- mean(train_data_raw$y_EVI, na.rm = TRUE)
    mean_elev <- mean(train_data_raw$elevation, na.rm = TRUE)
    sd_elev   <- sd(train_data_raw$elevation, na.rm = TRUE)
    
    # 3. Apply scaling to BOTH train and test using train-params
    train_data <- train_data_raw %>%
      mutate(
        y_EVI_c = y_EVI - mean_EVI,
        elevation_s = (elevation - mean_elev) / sd_elev
      )
      
    test_data <- test_data_raw %>%
      mutate(
        y_EVI_c = y_EVI - mean_EVI,
        elevation_s = (elevation - mean_elev) / sd_elev
      )
    
    # 4. Fit model
    mod <- tryCatch({
      if (is_mixed) {
        lmer(f, data = train_data, REML = FALSE, control = lmerControl(optimizer = "bobyqa", check.conv.singular = "ignore"))
      } else {
        lm(f, data = train_data)
      }
    }, error = function(e) NULL)
    
    # 5. Predict using fixed effects only
    if (!is.null(mod)) {
      preds <- tryCatch(
        predict(mod, newdata = test_data, re.form = NA, allow.new.levels = TRUE), 
        error = function(e) rep(NA, nrow(test_data))
      )
      tibble(Site = test_site, Year = test_data$Year, species = test_data$species, actual = test_data$y_PAR, predicted = preds)
    } else {
      tibble(Site = character(0), Year = numeric(0), species = character(0), actual = numeric(0), predicted = numeric(0))
    }
  })
  
  if (nrow(cv_results) > 0) {
    rmse_cv <- sqrt(mean((cv_results$actual - cv_results$predicted)^2, na.rm = TRUE))
    mae_cv  <- mean(abs(cv_results$actual - cv_results$predicted), na.rm = TRUE)
    bias_cv <- mean(cv_results$predicted - cv_results$actual, na.rm = TRUE)
    complete_cv <- cv_results %>% filter(is.finite(actual), is.finite(predicted))
    r2_cv <- if (nrow(complete_cv) >= 2 &&
                 sd(complete_cv$actual) > 0 &&
                 sd(complete_cv$predicted) > 0) {
      cor(complete_cv$actual, complete_cv$predicted)^2
    } else {
      NA_real_
    }
    
    # Calculate slope (actual ~ predicted)
    slope_fit <- tryCatch(lm(actual ~ predicted, data = cv_results), error = function(e) NULL)
    slope_cv  <- if (!is.null(slope_fit)) coef(slope_fit)["predicted"] else NA_real_
  } else {
    rmse_cv <- NA_real_; mae_cv <- NA_real_; bias_cv <- NA_real_; r2_cv <- NA_real_; slope_cv <- NA_real_
  }
  
  list(RMSE_cv = rmse_cv, MAE_cv = mae_cv, Bias_cv = bias_cv, R2_cv = r2_cv, Slope_cv = slope_cv, preds_df = cv_results)
}

# ============================================================
# Extract diagnostics
# ============================================================
extract_model_stats <- function(fit_obj, df) {
  
  if (is.null(fit_obj$model)) {
    return(list(
      stats = tibble(
        converged = FALSE,
        error = fit_obj$error,
        AIC = NA_real_,
        RMSE_cv = NA_real_,
        MAE_cv = NA_real_,
        Bias_cv = NA_real_,
        R2_cv = NA_real_,
        Slope_cv = NA_real_,
        R2_marg = NA_real_,
        R2_cond = NA_real_,
        ICC = NA_real_,
        singular = NA
      ),
      preds = tibble()
    ))
  }
  
  m <- fit_obj$model
  is_mixed <- inherits(m, "lmerMod")
  
  # Cross-Validated metrics (Strict LOSO)
  cv_metrics <- cross_validate_loso(df, fit_obj$formula)
  
  var_site <- NA; var_resid <- NA; icc <- NA; r2m <- NA; r2c <- NA
  if (is_mixed) {
    vc <- VarCorr(m)
    var_site <- as.numeric(vc$Site[1])
    var_resid <- attr(vc, "sc")^2
    icc <- var_site / (var_site + var_resid)
    r2_vals <- tryCatch(MuMIn::r.squaredGLMM(m), error = function(e) NULL)
    if (!is.null(r2_vals)) {
      r2m <- r2_vals[1, "R2m"]; r2c <- r2_vals[1, "R2c"]
    }
  } else {
    r2m <- summary(m)$r.squared; r2c <- r2m
  }
  
  res_tibble <- tibble(
    converged = TRUE,
    AIC = AIC(m),
    RMSE_cv = cv_metrics$RMSE_cv,
    MAE_cv = cv_metrics$MAE_cv,
    Bias_cv = cv_metrics$Bias_cv,
    R2_cv = cv_metrics$R2_cv,
    Slope_cv = cv_metrics$Slope_cv,
    R2_marg = r2m,
    R2_cond = r2c,
    ICC = icc,
    singular = if (is_mixed) isSingular(m) else FALSE
  )
  
  list(stats = res_tibble, preds = cv_metrics$preds_df)
}

# ============================================================
# Pipeline
# ============================================================
run_pipeline <- function(df_train, phase = c("sos", "eos"), qa_level = 2) {
  
  phase <- match.arg(phase)
  
  # 1. QA Attrition
  print_qa_attrition(df_train, phase)
  
  # 2. Filter data
  df <- prepare_data(df_train, phase, qa_level = qa_level)
  
  # 3. Fit models
  fits <- fit_models(df, model_specs)
  
  # 4. Extract metrics
  all_preds <- list()
  res <- imap_dfr(fits, function(fit_obj, name) {
    extracted <- extract_model_stats(fit_obj, df)
    
    if (extracted$stats$converged[1]) {
      all_preds[[name]] <<- extracted$preds %>% mutate(model = name, phase = phase)
    }
    
    extracted$stats %>%
      mutate(
        model = name,
        model_abb = substr(model, 1, 2),
        phase = phase,
        qa_level = qa_level,
        formula = fit_obj$formula,
        n_obs = nrow(df),
        n_sites = n_distinct(df$Site)
      )
  })
  
  # --- Post-processing comparison (Delta AIC & Akaike weights) ---
  # AIC comparison is based on full-data ML fits (REML = FALSE).
  finite_aic <- is.finite(res$AIC)
  if (!any(finite_aic)) {
    stop("No candidate model produced a finite AIC for ", toupper(phase),
         " at QA level ", qa_level, ".")
  }
  min_aic <- min(res$AIC[finite_aic])
  denom <- sum(exp(-0.5 * (res$AIC[finite_aic] - min_aic)))

  final_stats <- res %>%
    mutate(
      dAIC = if_else(is.finite(AIC), AIC - min_aic, NA_real_),
      weight = if_else(is.finite(AIC), exp(-0.5 * dAIC) / denom, NA_real_),
      analysis_role = if_else(qa_level == 2, "primary", "sensitivity")
    ) %>%
    arrange(AIC) %>%
    relocate(phase, analysis_role, model_abb, n_obs, n_sites, AIC, dAIC, weight)
    
  list(stats = final_stats, preds = bind_rows(all_preds))
}

# ============================================================
# Run
# ============================================================

dir.create(file.path(BASE_DIR, "data", "calibration"), recursive = TRUE, showWarnings = FALSE)

# 1. PRIMARY: joint QA == 2
cat("\n======================================================\n")
cat("               PRIMARY RUN (JOINT QA == 2)            \n")
cat("======================================================\n")
res_sos_qa2 <- run_pipeline(df_train, "sos", qa_level = 2)
res_eos_qa2 <- run_pipeline(df_train, "eos", qa_level = 2)
stats_qa2 <- bind_rows(res_sos_qa2$stats, res_eos_qa2$stats)
fwrite(stats_qa2, file.path(BASE_DIR, "data", "calibration", "model_comparison_qa2.csv"))
fwrite(bind_rows(res_sos_qa2$preds, res_eos_qa2$preds), file.path(BASE_DIR, "data", "calibration", "loso_predictions_qa2.csv"))

# 2. SENSITIVITY: joint QA >= 1
cat("\n======================================================\n")
cat("               SENSITIVITY RUN (JOINT QA >= 1)        \n")
cat("======================================================\n")
res_sos_qa1 <- run_pipeline(df_train, "sos", qa_level = 1)
res_eos_qa1 <- run_pipeline(df_train, "eos", qa_level = 1)
stats_qa1 <- bind_rows(res_sos_qa1$stats, res_eos_qa1$stats)
fwrite(stats_qa1, file.path(BASE_DIR, "data", "calibration", "model_comparison_qa1.csv"))
fwrite(bind_rows(res_sos_qa1$preds, res_eos_qa1$preds), file.path(BASE_DIR, "data", "calibration", "loso_predictions_qa1.csv"))

# Show summaries
cat("\n\n=== PRIMARY (JOINT QA == 2), 50% WHITTAKER PREDICTOR ===\n")
stats_qa2 %>%
  select(phase, analysis_role, model_abb, n_obs, n_sites, AIC, dAIC, weight,
         RMSE_cv, MAE_cv, Bias_cv, R2_cv, Slope_cv, R2_marg, R2_cond, ICC, singular) %>%
  arrange(desc(phase), dAIC) %>%
  print(n = 50)

cat("\n\n=== SENSITIVITY (JOINT QA >= 1), 50% WHITTAKER PREDICTOR ===\n")
stats_qa1 %>%
  select(phase, analysis_role, model_abb, n_obs, n_sites, AIC, dAIC, weight,
         RMSE_cv, MAE_cv, Bias_cv, R2_cv, Slope_cv, R2_marg, R2_cond, ICC, singular) %>%
  arrange(desc(phase), dAIC) %>%
  print(n = 50)

cat("\nNOTE: RMSE_cv/MAE_cv/etc. above are simple non-nested LOSO diagnostics.\n")
cat("Final manuscript model selection remains based on the separate nested LOSO analysis.\n")
