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
# Repository Root & Data Loading
# IMPORTANT: this corrected version uses EVI_*_base (Whittaker 50%)
# and *_base_QA throughout; EVI_*_cal (0.46/0.30) is not used.
# ============================================================
get_repo_root <- function() {
  if (dir.exists("scripts")) return(getwd())
  if (dir.exists("../scripts")) return(normalizePath(".."))
  if (dir.exists("../../scripts")) return(normalizePath("../.."))
  return(getwd())
}
BASE_DIR <- get_repo_root()

# 1. PAR data
par_df <- as_tibble(fread(file.path(BASE_DIR, "data", "PAR", "calibration", "PAR_final.csv"))) %>%
  mutate(Site = as.character(Site))

# 2. EVI data (Calibration)
evi_df <- as_tibble(fread(file.path(BASE_DIR, "data", "EVI", "calibration", "EVI_final.csv"))) %>%
  mutate(Site = as.character(Site))

# 3. Elevation data (from DendroNetwork_plot_list.csv)
dendro <- as_tibble(fread(file.path(BASE_DIR, "data", "raw_inputs", "DendroNetwork_plot_list.csv"))) %>%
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
# Prepare Data for Final Model Fitting (Strict QA == 2)
# ============================================================
prepare_final_data <- function(df, phase = c("sos", "eos")) {
  phase <- match.arg(phase)
  
  if (phase == "sos") {
    df_filtered <- df %>%
      transmute(
        Site, Year, species, elevation,
        y_EVI = EVI_SOS_base,
        qa_EVI = SOS_base_QA,
        y_PAR = PAR_SOS,
        qa_PAR = SOS_QA
      )
  } else {
    df_filtered <- df %>%
      transmute(
        Site, Year, species, elevation,
        y_EVI = EVI_EOS_base,
        qa_EVI = EOS_base_QA,
        y_PAR = PAR_EOS,
        qa_PAR = EOS_QA
      )
  }
  
  # Strict Joint QA == 2
  df_filtered <- df_filtered %>%
    filter(qa_EVI == 2, qa_PAR == 2) %>%
    filter(!is.na(y_EVI), !is.na(y_PAR), !is.na(elevation))
    
  # Scaling parameters
  mean_EVI  <- mean(df_filtered$y_EVI, na.rm = TRUE)
  mean_elev <- mean(df_filtered$elevation, na.rm = TRUE)
  sd_elev   <- sd(df_filtered$elevation, na.rm = TRUE)
  
  df_scaled <- df_filtered %>%
    mutate(
      y_EVI_c = y_EVI - mean_EVI,
      elevation_s = (elevation - mean_elev) / sd_elev
    )
    
  list(
    data = df_scaled,
    mean_EVI = mean_EVI,
    mean_elev = mean_elev,
    sd_elev = sd_elev
  )
}

# ============================================================
# Fit Final Production Models (REML = TRUE)
# ============================================================

# 1. SOS: Model M1 (Species effect)
# Formula: PAR ~ EVI + species + (1 | Site)
fit_final_sos <- function(prep_obj) {
  cat("\n--- Fitting Final SOS Model (M1: Species Additive, REML = TRUE) ---\n")
  df <- prep_obj$data
  
  mod <- lmer(
    y_PAR ~ y_EVI_c + species + (1 | Site),
    data = df,
    REML = TRUE,
    control = lmerControl(optimizer = "bobyqa")
  )
  
  print(summary(mod))
  
  list(
    model = mod,
    data = df,
    mean_EVI = prep_obj$mean_EVI,
    mean_elev = prep_obj$mean_elev,
    sd_elev = prep_obj$sd_elev,
    singular = isSingular(mod)
  )
}

# 2. EOS: Model M6 (Interaction + Elevation)
# Formula: PAR ~ EVI * species + elevation + (1 | Site)
fit_final_eos <- function(prep_obj) {
  cat("\n--- Fitting Final EOS Model (M6: Species Interaction + Elevation, REML = TRUE) ---\n")
  df <- prep_obj$data
  
  mod <- lmer(
    y_PAR ~ y_EVI_c * species + elevation_s + (1 | Site),
    data = df,
    REML = TRUE,
    control = lmerControl(optimizer = "bobyqa")
  )
  
  print(summary(mod))
  
  list(
    model = mod,
    data = df,
    mean_EVI = prep_obj$mean_EVI,
    mean_elev = prep_obj$mean_elev,
    sd_elev = prep_obj$sd_elev,
    singular = isSingular(mod)
  )
}

# ============================================================
# Execution & Save
# ============================================================

dir.create(file.path(BASE_DIR, "data", "calibration"), recursive = TRUE, showWarnings = FALSE)

# 1. Prepare
data_sos <- prepare_final_data(df_train, "sos")
data_eos <- prepare_final_data(df_train, "eos")

# 2. Fit
final_sos <- fit_final_sos(data_sos)
final_eos <- fit_final_eos(data_eos)

# 3. Save RDS models and scaling metadata
saveRDS(final_sos$model, file.path(BASE_DIR, "data", "calibration", "M1_sos_final.rds"))
saveRDS(final_eos$model, file.path(BASE_DIR, "data", "calibration", "M6_eos_final.rds"))

calibration_params <- tibble(
  phase = c("sos", "eos"),
  model = c("M1", "M6"),
  predictor = "Whittaker 50% baseline phenodate",
  qa_rule = "EVI QA == 2 AND PAR QA == 2",
  mean_EVI = c(final_sos$mean_EVI, final_eos$mean_EVI),
  mean_elev = c(final_sos$mean_elev, final_eos$mean_elev),
  sd_elev = c(final_sos$sd_elev, final_eos$sd_elev),
  n_obs = c(nrow(final_sos$data), nrow(final_eos$data)),
  n_sites = c(n_distinct(final_sos$data$Site), n_distinct(final_eos$data$Site))
)
fwrite(calibration_params, file.path(BASE_DIR, "data", "calibration", "calibration_params.csv"))

coef_table <- bind_rows(
  tibble::enframe(fixef(final_sos$model), name = "term", value = "estimate") %>% mutate(phase = "sos", model = "M1"),
  tibble::enframe(fixef(final_eos$model), name = "term", value = "estimate") %>% mutate(phase = "eos", model = "M6")
) %>%
  select(phase, model, term, estimate)
fwrite(coef_table, file.path(BASE_DIR, "data", "calibration", "final_model_coefficients.csv"))

diagnostics <- tibble(
  phase = c("sos", "eos"),
  model = c("M1", "M6"),
  REML = TRUE,
  singular = c(final_sos$singular, final_eos$singular),
  n_obs = c(nrow(final_sos$data), nrow(final_eos$data)),
  n_sites = c(n_distinct(final_sos$data$Site), n_distinct(final_eos$data$Site))
)
fwrite(diagnostics, file.path(BASE_DIR, "data", "calibration", "final_model_diagnostics.csv"))

cat("\nFinal QA2 50% Whittaker calibration models saved:\n")
print(calibration_params)
print(coef_table)
print(diagnostics)
