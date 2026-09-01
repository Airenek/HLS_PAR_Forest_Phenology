# ============================================================
# Independent validation of HLS phenology against PEP725
# Corrected species-aware implementation
#
# Products:
#   1) HLS Baseline      = Whittaker 50% phenodate
#   2) HLS Recalibrated  = M1 (SOS) / M6 (EOS), fitted to PAR
#                          using the SAME Whittaker 50% predictor
#   3) Copernicus HR-VPP
#
# Primary ground targets:
#   SOS = directly observed PL50
#   EOS = OL50 midpoint = (OL10 + OL100) / 2
#
# Shared coordinates:
#   A coordinate/pixel used for both Beech and Oak is represented
#   by TWO species-specific validation rows. The satellite baseline
#   value is identical for the two rows; the recalibrated value is
#   species-specific in SOS (M1) and species-specific in EOS (M6).
# ============================================================

library(tidyverse)
library(data.table)
library(sf)
library(lme4)
library(DescTools)
library(hydroGOF)

# ============================================================
# 1. PATHS AND SETTINGS
# ============================================================

get_repo_root <- function() {
  if (dir.exists("scripts")) return(getwd())
  if (dir.exists("../scripts")) return(normalizePath(".."))
  if (dir.exists("../../scripts")) return(normalizePath("../.."))
  return(getwd())
}
BASE_DIR <- get_repo_root()
CALIB_DIR <- file.path(BASE_DIR, "data", "calibration")
CALIB_EVI_FILE <- file.path(BASE_DIR, "data", "EVI", "calibration", "EVI_final.csv")
CALIB_PAR_FILE <- file.path(BASE_DIR, "data", "PAR", "calibration", "PAR_final.csv")
DENDRO_FILE <- file.path(BASE_DIR, "data", "raw_inputs", "DendroNetwork_plot_list.csv")
EVI_FILE <- file.path(BASE_DIR, "data", "EVI", "validation", "EVI_final.csv")
OUT_DIR <- file.path(BASE_DIR, "data", "validation")

COORDS_FILE <- file.path(BASE_DIR, "data", "raw_inputs", "PEP725", "coords.csv")
GROUND_FILES <- c(
  file.path(BASE_DIR, "data", "raw_inputs", "PEP725", "beech.csv"),
  file.path(BASE_DIR, "data", "raw_inputs", "PEP725", "oak.csv")
)
HRVPP_CACHE_FILE <- file.path(BASE_DIR, "data", "raw_inputs", "hrvpp_validation_cache.csv")

YEARS <- 2017:2025
HRVPP_YEARS <- 2017:2024

# Primary external HLS eligibility and sensitivity rule.
PRIMARY_HLS_QA_MIN <- 1L
SENSITIVITY_HLS_QA <- 2L

# Dynamic calibration audit mode: verifies positive sample sizes and
# internal consistency between model files and parameter tables.
STRICT_FREEZE_AUDIT <- FALSE

# Phenophase-alignment sensitivity analysis. These are NOT alternative primary
# validation targets; they are used to diagnose which observed canopy stage is
# most closely aligned with the satellite SOS/EOS signal.
SPRING_ALIGNMENT_PHASES <- c("RA", "PL10", "PL50", "PL100", "LX")
AUTUMN_ALIGNMENT_PHASES <- c("ZL10", "ZL100", "OL10", "OL100")
INCLUDE_SYNTHETIC_OL50 <- TRUE

BOOTSTRAP_REPS <- 2000L
BOOTSTRAP_SEED <- 20260820L
ALIGNMENT_BOOTSTRAP <- TRUE

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 2. HELPERS
# ============================================================

assert_columns <- function(df, required, object_name) {
  missing_cols <- setdiff(required, names(df))
  if (length(missing_cols) > 0) {
    stop(
      object_name, " is missing required columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }
}

assert_unique <- function(df, keys, object_name) {
  dup <- df %>%
    count(across(all_of(keys)), name = "n") %>%
    filter(n > 1)

  if (nrow(dup) > 0) {
    print(dup, n = min(50, nrow(dup)))
    stop(
      object_name, " is not unique by: ",
      paste(keys, collapse = " x ")
    )
  }
}

species_cz_from_crop <- function(x) {
  case_when(
    str_detect(str_to_lower(x), "buk") ~ "buk",
    str_detect(str_to_lower(x), "dub") ~ "dub",
    TRUE ~ NA_character_
  )
}

model_species_from_cz <- function(x) {
  case_when(
    x == "buk" ~ "BE",
    x == "dub" ~ "OK",
    TRUE ~ NA_character_
  )
}

# A safe metric function that never silently changes the sample.
metric_values <- function(pred, obs) {
  ok <- is.finite(pred) & is.finite(obs)
  pred <- pred[ok]
  obs <- obs[ok]
  n <- length(pred)

  r2 <- if (n >= 2 && sd(pred) > 0 && sd(obs) > 0) {
    cor(pred, obs)^2
  } else {
    NA_real_
  }

  ccc <- if (n >= 2 && sd(pred) > 0 && sd(obs) > 0) {
    tryCatch(
      as.numeric(DescTools::CCC(pred, obs)$rho.c$est),
      error = function(e) NA_real_
    )
  } else {
    NA_real_
  }

  nse <- if (n >= 2 && sum((obs - mean(obs))^2) > 0) {
    tryCatch(
      as.numeric(hydroGOF::NSE(sim = pred, obs = obs)),
      error = function(e) NA_real_
    )
  } else {
    NA_real_
  }

  tibble(
    N = n,
    R2 = r2,
    RMSE = if (n > 0) sqrt(mean((pred - obs)^2)) else NA_real_,
    MAE = if (n > 0) mean(abs(pred - obs)) else NA_real_,
    Bias = if (n > 0) mean(pred - obs) else NA_real_,
    CCC = ccc,
    NSE = nse
  )
}

# ============================================================
# 3. LOAD AND VERIFY FINAL CALIBRATION MODELS
# ============================================================

sos_model_file <- file.path(CALIB_DIR, "M1_sos_final.rds")
eos_model_file <- file.path(CALIB_DIR, "M6_eos_final.rds")
params_file <- file.path(CALIB_DIR, "calibration_params.csv")

for (f in c(
  sos_model_file, eos_model_file, params_file, CALIB_EVI_FILE, CALIB_PAR_FILE,
  DENDRO_FILE, EVI_FILE, COORDS_FILE, GROUND_FILES
)) {
  if (!file.exists(f)) stop("Required file not found: ", f)
}
if (!file.exists(HRVPP_CACHE_FILE)) {
  stop(
    "Pre-extracted HR-VPP cache not found: ", HRVPP_CACHE_FILE,
    "\nRun 01_extract_hrvpp_to_csv.R first."
  )
}

mod_sos <- readRDS(sos_model_file)
mod_eos <- readRDS(eos_model_file)
calib_params <- as_tibble(fread(params_file))

assert_columns(
  calib_params,
  c(
    "phase", "model", "predictor", "qa_rule",
    "mean_EVI", "mean_elev", "sd_elev", "n_obs", "n_sites"
  ),
  "calibration_params.csv"
)

params_check <- calib_params %>%
  filter(phase %in% c("sos", "eos")) %>%
  arrange(match(phase, c("sos", "eos")))

if (nrow(params_check) != 2) {
  stop("Expected exactly one SOS and one EOS calibration-parameter row.")
}
if (!all(params_check$model == c("M1", "M6"))) {
  stop("Expected final models M1 for SOS and M6 for EOS.")
}
if (!all(params_check$qa_rule == "EVI QA == 2 AND PAR QA == 2")) {
  stop("Final calibration models are not documented as joint-QA2 fits.")
}
if (!all(str_detect(str_to_lower(params_check$predictor), "50"))) {
  stop("Final calibration models do not use the Whittaker 50% predictor.")
}

mean_EVI_sos <- calib_params %>% filter(phase == "sos") %>% pull(mean_EVI)
mean_EVI_eos <- calib_params %>% filter(phase == "eos") %>% pull(mean_EVI)
mean_elev_sos <- calib_params %>% filter(phase == "sos") %>% pull(mean_elev)
sd_elev_sos <- calib_params %>% filter(phase == "sos") %>% pull(sd_elev)
mean_elev_eos <- calib_params %>% filter(phase == "eos") %>% pull(mean_elev)
sd_elev_eos <- calib_params %>% filter(phase == "eos") %>% pull(sd_elev)

if (length(mean_EVI_sos) != 1 || length(mean_EVI_eos) != 1) {
  stop("Expected exactly one calibration mean_EVI for SOS and one for EOS.")
}

# Final-analysis freeze audit: these values are expected from the complete
# joint-QA2 calibration dataset. Deliberate changes to the calibration dataset
# should be reviewed before disabling this check.
if (STRICT_FREEZE_AUDIT) {
  freeze_expected <- tibble(
    phase = c("sos", "eos"),
    expected_n_obs = unname(EXPECTED_CALIB_N[c("sos", "eos")]),
    expected_n_sites = unname(EXPECTED_CALIB_SITES[c("sos", "eos")])
  )

  freeze_check <- params_check %>%
    select(phase, n_obs, n_sites) %>%
    left_join(freeze_expected, by = "phase")

  if (any(freeze_check$n_obs != freeze_check$expected_n_obs) ||
      any(freeze_check$n_sites != freeze_check$expected_n_sites)) {
    print(freeze_check)
    stop("Calibration freeze audit failed: unexpected QA2 N or site count.")
  }
}

# Export fixed-effect uncertainty and a small set of directly interpretable
# linear combinations for the final M1/M6 production models. Wald intervals
# are used here because these are descriptive production-model parameters;
# model selection/transfer inference remains based on nested LOSO.
coef_ci <- function(model, phase, model_name) {
  beta <- fixef(model)
  se <- sqrt(diag(as.matrix(vcov(model))))
  tibble(
    phase = phase, model = model_name, term = names(beta),
    estimate = unname(beta), SE = unname(se),
    CI_low = estimate - qnorm(0.975) * SE,
    CI_high = estimate + qnorm(0.975) * SE,
    CI_method = "Wald 95%"
  )
}

linear_combo_ci <- function(model, weights, phase, model_name, effect, unit) {
  beta <- fixef(model)
  V <- as.matrix(vcov(model))
  w <- setNames(rep(0, length(beta)), names(beta))
  if (any(!names(weights) %in% names(beta))) {
    stop("Derived-effect term missing from ", model_name, ": ",
         paste(setdiff(names(weights), names(beta)), collapse = ", "))
  }
  w[names(weights)] <- weights
  estimate <- sum(w * beta)
  SE <- sqrt(as.numeric(t(w) %*% V %*% w))
  tibble(
    phase = phase, model = model_name, effect = effect, unit = unit,
    estimate = estimate, SE = SE,
    CI_low = estimate - qnorm(0.975) * SE,
    CI_high = estimate + qnorm(0.975) * SE,
    CI_method = "Wald 95%"
  )
}

final_model_fixed_effects_ci <- bind_rows(
  coef_ci(mod_sos, "sos", "M1"),
  coef_ci(mod_eos, "eos", "M6")
)

final_model_random_effects <- bind_rows(
  as.data.frame(VarCorr(mod_sos)) %>% mutate(phase = "sos", model = "M1", .before = 1),
  as.data.frame(VarCorr(mod_eos)) %>% mutate(phase = "eos", model = "M6", .before = 1)
)

final_model_derived_effects <- bind_rows(
  linear_combo_ci(mod_sos, c(y_EVI_c = 1), "sos", "M1",
                  "SOS: EVI50 slope", "days PAR per day HLS EVI50"),
  linear_combo_ci(mod_sos, c(speciesOK = 1), "sos", "M1",
                  "SOS: Oak - Beech difference at mean EVI50", "days"),
  linear_combo_ci(mod_eos, c(y_EVI_c = 1), "eos", "M6",
                  "EOS: EVI50 slope - Beech", "days PAR per day HLS EVI50"),
  linear_combo_ci(mod_eos, c(y_EVI_c = 1, `y_EVI_c:speciesOK` = 1), "eos", "M6",
                  "EOS: EVI50 slope - Oak", "days PAR per day HLS EVI50"),
  linear_combo_ci(mod_eos, c(speciesOK = 1), "eos", "M6",
                  "EOS: Oak - Beech difference at mean EVI50 and mean elevation", "days"),
  linear_combo_ci(mod_eos, c(elevation_s = 100 / sd_elev_eos), "eos", "M6",
                  "EOS: Elevation effect", "days per 100 m")
)

fwrite(final_model_fixed_effects_ci, file.path(OUT_DIR, "final_model_fixed_effects_ci.csv"))
fwrite(final_model_random_effects, file.path(OUT_DIR, "final_model_random_effects.csv"))
fwrite(final_model_derived_effects, file.path(OUT_DIR, "final_model_derived_effects.csv"))

val_metadata <- tibble(
  site_clean = c(
    "belec_nad_orlici", "benesov", "brezina", "cesky_rudolec", "chribska",
    "chrudim", "desna", "doksany", "frydlant_vetrov", "holenice",
    "lednice", "machov", "medenec", "mladecko", "modrava_filipova_hut",
    "msecke_zehrovice", "nemysl", "plzen_bolevec", "prikosice", "rokytnice_v_orlickych_horach",
    "sidonie", "sindelova_obora", "sobotin", "zbiroh"
  ),
  Elevation = c(
    241, 370, 450, 535, 350,
    251, 520, 155, 345, 415,
    165, 500, 830, 441, 1102,
    450, 510, 328, 550, 743,
    330, 600, 425, 490
  )
)

# ============================================================
# 4. COORDINATE MAP: ONE ROW PER VALID SPECIES-SPECIFIC TARGET
# ============================================================

coords_raw <- as_tibble(fread(COORDS_FILE)) %>%
  mutate(
    Druh = str_to_lower(Druh),
    coord_row_id = row_number()
  )

assert_columns(
  coords_raw,
  c("Název", "Indikativ", "Druh", "Longitude", "Latitude", "Good", "coord_row_id"),
  "coords.csv"
)

# Only coordinates explicitly marked Good are eligible for validation.
coords_good <- coords_raw %>%
  filter(Good == TRUE)

# Create the same 30 m reference cells used for HR-VPP extraction.
coords_good_sf <- coords_good %>%
  st_as_sf(
    coords = c("Longitude", "Latitude"),
    crs = 4326,
    remove = FALSE
  ) %>%
  st_transform(32632)

xy <- st_coordinates(coords_good_sf)
coords_good <- coords_good %>%
  mutate(
    x_utm = xy[, 1],
    y_utm = xy[, 2],
    x_min_30m = floor(x_utm / 30) * 30,
    y_min_30m = floor(y_utm / 30) * 30,
    coord_id = sprintf("%.7f_%.7f", Longitude, Latitude),
    pixel_id_30m = sprintf("%.0f_%.0f", x_min_30m, y_min_30m)
  )

# Expand a shared ('oba') coordinate to two species-specific rows.
# No averaging is performed.
coords_species <- coords_good %>%
  mutate(
    coord_species_source = Druh,
    Species_CZ = case_when(
      Druh == "oba" ~ "buk,dub",
      Druh %in% c("buk", "dub") ~ Druh,
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Species_CZ)) %>%
  separate_rows(Species_CZ, sep = ",") %>%
  mutate(
    site_clean = str_to_lower(Název),
    model_species = model_species_from_cz(Species_CZ),
    site = paste0(Název, "_", Species_CZ)
  ) %>%
  left_join(val_metadata, by = "site_clean") %>%
  group_by(coord_id) %>%
  mutate(shared_coordinate = n_distinct(Species_CZ) > 1) %>%
  ungroup() %>%
  group_by(pixel_id_30m) %>%
  mutate(shared_pixel = n_distinct(Species_CZ) > 1) %>%
  ungroup()

# In this dataset there should be only one eligible coordinate per site/species.
assert_unique(coords_species, c("Indikativ", "Species_CZ"), "Good coordinate map")

fwrite(
  coords_species %>%
    select(
      Název, Indikativ, Species_CZ, model_species, coord_species_source,
      Longitude, Latitude, coord_id, pixel_id_30m,
      shared_coordinate, shared_pixel
    ),
  file.path(OUT_DIR, "validation_coordinate_map.csv")
)

# ============================================================
# 5. GROUND PHENOLOGY: OBSERVED PL50 AND OL50 MIDPOINT
# ============================================================

raw_validation <- map_dfr(GROUND_FILES, ~ as_tibble(fread(.x))) %>%
  rename(DOY = Julian, Indikativ = Stanice) %>%
  mutate(
    Species_CZ = species_cz_from_crop(Plodina),
    year = as.integer(Rok),
    DOY = na_if(as.numeric(DOY), 444) # documented CHMI missing-value code
  ) %>%
  filter(year %in% YEARS, !is.na(Species_CZ))

# After recoding the documented 444 missing-value sentinel, all remaining
# observed phenological dates must fall within the calendar year.
bad_ground_doy <- raw_validation %>%
  filter(is.finite(DOY), DOY < 1 | DOY > 366)
if (nrow(bad_ground_doy) > 0) {
  print(bad_ground_doy, n = min(50, nrow(bad_ground_doy)))
  stop("Unexpected ground phenology DOY outside 1-366 after recoding missing values.")
}

# Average only true duplicate observations of the same species/phase/year.
ground_phase <- raw_validation %>%
  group_by(Indikativ, year, Species_CZ, Fenofáze) %>%
  summarise(DOY = mean(DOY, na.rm = TRUE), .groups = "drop")

# SOS target: directly observed PL50.
ground_sos <- ground_phase %>%
  filter(Fenofáze == "PL50") %>%
  transmute(Indikativ, year, Species_CZ, Phase = "SOS", DOY_valid = DOY)

# EOS target: temporal midpoint between OL10 and OL100.
ground_eos <- ground_phase %>%
  filter(Fenofáze %in% c("OL10", "OL100")) %>%
  pivot_wider(names_from = Fenofáze, values_from = DOY) %>%
  filter(!is.na(OL10), !is.na(OL100)) %>%
  transmute(
    Indikativ,
    year,
    Species_CZ,
    Phase = "EOS",
    DOY_valid = (OL10 + OL100) / 2
  )

ground_all <- bind_rows(ground_sos, ground_eos)
assert_unique(ground_all, c("Indikativ", "year", "Species_CZ", "Phase"), "Ground phenology")

# Map ground species to their actual eligible coordinate.
ground_mapped <- ground_all %>%
  left_join(
    coords_species,
    by = c("Indikativ", "Species_CZ"),
    relationship = "many-to-one"
  )

# Keep a diagnostic of records with no valid species-specific coordinate.
ground_no_good_coord <- ground_mapped %>%
  filter(is.na(coord_row_id))
fwrite(
  ground_no_good_coord,
  file.path(OUT_DIR, "validation_ground_excluded_no_good_coordinate.csv")
)

ground_mapped <- ground_mapped %>%
  filter(!is.na(coord_row_id)) %>%
  mutate(
    validation_id = paste(Název, year, Species_CZ, Phase, sep = "__")
  )

assert_unique(ground_mapped, c("validation_id"), "Mapped ground validation")

# ============================================================
# 6. HLS BASELINE AND SPECIES-SPECIFIC RECALIBRATION
# ============================================================

evi_raw <- as_tibble(fread(EVI_FILE))

assert_columns(
  evi_raw,
  c(
    "Site", "Year", "Species",
    "EVI_SOS_base", "EVI_EOS_base",
    "SOS_base_QA", "EOS_base_QA"
  ),
  "validation EVI_final.csv"
)

# Expand upstream 'oba' HLS time series to BE and OK. This duplicates the
# SAME 50% baseline phenodate, then M1/M6 applies species-specific fixed effects.
evi_species <- evi_raw %>%
  mutate(
    hls_species_source = Species,
    model_species = case_when(
      Species == "oba" ~ "BE,OK",
      Species %in% c("BE", "OK") ~ Species,
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(model_species), Year %in% YEARS) %>%
  separate_rows(model_species, sep = ",") %>%
  mutate(
    Species_CZ = case_when(
      model_species == "BE" ~ "buk",
      model_species == "OK" ~ "dub",
      TRUE ~ NA_character_
    )
  )

assert_unique(evi_species, c("Site", "Year", "Species_CZ"), "Expanded HLS EVI")

make_hls_phase <- function(phase = c("sos", "eos")) {
  phase <- match.arg(phase)

  if (phase == "sos") {
    base_col <- "EVI_SOS_base"
    qa_col <- "SOS_base_QA"
    mean_evi <- mean_EVI_sos
    m_elev <- mean_elev_sos
    s_elev <- sd_elev_sos
    model <- mod_sos
  } else {
    base_col <- "EVI_EOS_base"
    qa_col <- "EOS_base_QA"
    mean_evi <- mean_EVI_eos
    m_elev <- mean_elev_eos
    s_elev <- sd_elev_eos
    model <- mod_eos
  }

  out <- evi_species %>%
    mutate(site_clean_join = str_to_lower(Site)) %>%
    left_join(val_metadata, by = c("site_clean_join" = "site_clean")) %>%
    transmute(
      Název = Site,
      year = as.integer(Year),
      Species_CZ,
      model_species,
      hls_species_source,
      Elevation,
      HLS_QA = .data[[qa_col]],
      HLS_Baseline_raw = .data[[base_col]]
    ) %>%
    mutate(
      HLS_Baseline = if_else(
        !is.na(HLS_Baseline_raw) & HLS_QA >= PRIMARY_HLS_QA_MIN,
        HLS_Baseline_raw,
        NA_real_
      ),
      HLS_Recalibrated = NA_real_
    )

  eligible <- which(!is.na(out$HLS_Baseline))

  if (length(eligible) > 0) {
    newdata <- out[eligible, ] %>%
      mutate(
        y_EVI_c = HLS_Baseline - mean_evi,
        elevation_s = (Elevation - m_elev) / s_elev,
        species = factor(model_species, levels = c("BE", "OK")),
        # Site is required by the lmer model frame, but random effects are
        # explicitly excluded in prediction below.
        Site = as.character(Název)
      )

    if (any(is.na(newdata$species))) {
      stop("Unexpected species level while predicting ", toupper(phase), ".")
    }

    pred <- tryCatch(
      predict(
        model,
        newdata = newdata,
        re.form = NA,
        allow.new.levels = TRUE
      ),
      error = function(e) {
        stop("Prediction failed for ", toupper(phase), ": ", conditionMessage(e))
      }
    )

    if (length(pred) != length(eligible) || any(!is.finite(pred))) {
      stop("Non-finite or incomplete recalibrated predictions for ", toupper(phase), ".")
    }

    out$HLS_Recalibrated[eligible] <- as.numeric(pred)
  }

  # The recalibrated product is mathematically derived from the baseline
  # phenodate. Their eligibility must therefore be identical.
  mismatch <- is.na(out$HLS_Baseline) != is.na(out$HLS_Recalibrated)
  if (any(mismatch)) {
    mismatch_df <- out[mismatch, ]
    fwrite(
      mismatch_df,
      file.path(OUT_DIR, paste0("ERROR_hls_baseline_recalibrated_mismatch_", phase, ".csv"))
    )
    stop(
      "HLS Baseline/Recalibrated eligibility mismatch for ", toupper(phase),
      ". Diagnostic CSV written to validation output directory."
    )
  }

  # Phenodates outside the calendar year indicate an upstream/model problem;
  # do not silently drop them, because that would bias validation N.
  bad_doy <- out %>%
    filter(
      (!is.na(HLS_Baseline) & (HLS_Baseline < 1 | HLS_Baseline > 366)) |
      (!is.na(HLS_Recalibrated) & (HLS_Recalibrated < 1 | HLS_Recalibrated > 366))
    )
  if (nrow(bad_doy) > 0) {
    print(bad_doy)
    stop("HLS phenodate outside 1-366 detected for ", toupper(phase), ".")
  }

  out %>%
    select(
      Název, year, Species_CZ,
      hls_species_source,
      HLS_QA, HLS_Baseline, HLS_Recalibrated
    )
}

hls_sos <- make_hls_phase("sos")
hls_eos <- make_hls_phase("eos")

# ============================================================
# 7. LOAD PRE-EXTRACTED HR-VPP CACHE
# ============================================================

# HR-VPP raster I/O is deliberately separated from the validation workflow.
# The cache is created by 01_extract_hrvpp_to_csv.R using the same 30 m
# reference footprints defined from coords.csv. Shared coordinates are cached
# only once and duplicated to species-specific rows below. No QFLAG screening
# is applied because local QFLAG rasters are not available.
hrvpp_cache <- as_tibble(fread(HRVPP_CACHE_FILE))

assert_columns(
  hrvpp_cache,
  c("coord_id", "year", "Phase", "VPP"),
  "hrvpp_validation_cache.csv"
)

hrvpp_cache <- hrvpp_cache %>%
  mutate(
    coord_id = as.character(coord_id),
    year = as.integer(year),
    Phase = str_to_upper(Phase),
    VPP = as.numeric(VPP)
  ) %>%
  filter(year %in% HRVPP_YEARS, Phase %in% c("SOS", "EOS"))

assert_unique(
  hrvpp_cache,
  c("coord_id", "year", "Phase"),
  "Pre-extracted HR-VPP cache"
)

# The cache must cover every currently eligible coordinate for every HR-VPP
# comparison year and phase. VPP itself may legitimately be NA, but the cache
# row must exist; otherwise coords.csv changed or extraction was incomplete.
expected_hrvpp_keys <- tidyr::crossing(
  coord_id = coords_good$coord_id,
  year = as.integer(HRVPP_YEARS),
  Phase = c("SOS", "EOS")
)

missing_hrvpp_keys <- expected_hrvpp_keys %>%
  anti_join(
    hrvpp_cache %>% select(coord_id, year, Phase),
    by = c("coord_id", "year", "Phase")
  )

if (nrow(missing_hrvpp_keys) > 0) {
  print(missing_hrvpp_keys, n = min(50, nrow(missing_hrvpp_keys)))
  stop(
    "HR-VPP cache does not cover the current validation coordinates/years. ",
    "Re-run 01_extract_hrvpp_to_csv.R before validation."
  )
}

make_vpp_table <- function(phase = c("sos", "eos")) {
  phase <- match.arg(phase)
  phase_upper <- str_to_upper(phase)

  grid <- tidyr::crossing(
    coords_species %>% select(Název, Species_CZ, coord_id),
    year = as.integer(YEARS)
  )

  grid %>%
    left_join(
      hrvpp_cache %>%
        filter(Phase == phase_upper) %>%
        select(coord_id, year, VPP),
      by = c("coord_id", "year"),
      relationship = "many-to-one"
    ) %>%
    select(Název, year, Species_CZ, VPP)
}

vpp_sos <- make_vpp_table("sos")
vpp_eos <- make_vpp_table("eos")

assert_unique(vpp_sos, c("Název", "year", "Species_CZ"), "SOS HR-VPP")
assert_unique(vpp_eos, c("Název", "year", "Species_CZ"), "EOS HR-VPP")

# ============================================================
# 8. BUILD ONE MASTER ROW PER GROUND VALIDATION RECORD
# ============================================================

build_master <- function(phase = c("SOS", "EOS"), hls, vpp) {
  phase <- match.arg(phase)

  ground <- ground_mapped %>% filter(Phase == phase)

  master <- ground %>%
    left_join(
      hls,
      by = c("Název", "year", "Species_CZ"),
      relationship = "one-to-one"
    ) %>%
    left_join(
      vpp,
      by = c("Název", "year", "Species_CZ"),
      relationship = "one-to-one"
    ) %>%
    mutate(
      Species = Species_CZ
    ) %>%
    select(
      validation_id,
      Phase,
      Site = Název,
      year,
      Species,
      Longitude,
      Latitude,
      coord_id,
      pixel_id_30m,
      coord_species_source,
      shared_coordinate,
      shared_pixel,
      DOY_valid,
      Elevation,
      HLS_QA,
      hls_species_source,
      HLS_Baseline,
      HLS_Recalibrated,
      VPP
    )

  assert_unique(master, c("validation_id"), paste0(phase, " master validation"))

  mismatch <- master %>%
    filter(is.na(HLS_Baseline) != is.na(HLS_Recalibrated))

  if (nrow(mismatch) > 0) {
    mismatch_file <- file.path(
      OUT_DIR,
      paste0("ERROR_master_hls_N_mismatch_", tolower(phase), ".csv")
    )
    fwrite(mismatch, mismatch_file)
    stop(
      phase, ": HLS Baseline and Recalibrated have different eligibility. ",
      "See: ", mismatch_file
    )
  }

  master
}

data_sos <- build_master("SOS", hls_sos, vpp_sos)
data_eos <- build_master("EOS", hls_eos, vpp_eos)

detailed_df <- bind_rows(data_sos, data_eos) %>%
  arrange(Phase, Site, Species, year)

fwrite(
  detailed_df,
  file.path(OUT_DIR, "detailed_validation_records.csv")
)

# ============================================================
# 8B. CALIBRATION-DOMAIN / EXTRAPOLATION AUDIT
# ============================================================

calib_evi_domain <- as_tibble(fread(CALIB_EVI_FILE)) %>%
  mutate(Site = as.character(Site))
calib_par_domain <- as_tibble(fread(CALIB_PAR_FILE)) %>%
  mutate(Site = as.character(Site))
calib_elev_domain <- as_tibble(fread(DENDRO_FILE)) %>%
  select(Site = plot_ID, elevation = altitude) %>%
  distinct() %>%
  mutate(Site = as.character(Site))

calib_domain_base <- calib_evi_domain %>%
  inner_join(calib_par_domain, by = c("Site", "Year"), relationship = "many-to-one") %>%
  inner_join(calib_elev_domain, by = "Site") %>%
  filter(Species %in% c("BE", "OK")) %>%
  mutate(Species = recode(Species, BE = "buk", OK = "dub"))

calib_domain_records <- bind_rows(
  calib_domain_base %>%
    transmute(
      Phase = "SOS", Species, EVI50 = EVI_SOS_base, elevation,
      qa_EVI = SOS_base_QA, qa_PAR = SOS_QA
    ),
  calib_domain_base %>%
    transmute(
      Phase = "EOS", Species, EVI50 = EVI_EOS_base, elevation,
      qa_EVI = EOS_base_QA, qa_PAR = EOS_QA
    )
) %>%
  filter(qa_EVI == 2, qa_PAR == 2, is.finite(EVI50), is.finite(elevation))

# EVI50 has a species-specific coefficient in EOS M6 and is therefore audited
# within species. Elevation, however, enters M6 as one pooled additive effect
# (no Species x Elevation interaction), so its extrapolation domain must be
# defined across both species rather than separately within each species.
calibration_evi_domain <- calib_domain_records %>%
  group_by(Phase, Species) %>%
  summarise(
    calibration_N = n(),
    EVI50_min = min(EVI50),
    EVI50_max = max(EVI50),
    .groups = "drop"
  )

calibration_elevation_domain <- calib_domain_records %>%
  group_by(Phase) %>%
  summarise(
    elevation_min_model = min(elevation),
    elevation_max_model = max(elevation),
    .groups = "drop"
  )

calibration_domain <- calibration_evi_domain %>%
  left_join(calibration_elevation_domain, by = "Phase", relationship = "many-to-one")

fwrite(calibration_domain, file.path(OUT_DIR, "calibration_domain_ranges.csv"))

external_domain_records <- detailed_df %>%
  filter(is.finite(HLS_Baseline), !is.na(HLS_QA), HLS_QA >= PRIMARY_HLS_QA_MIN) %>%
  left_join(calibration_domain, by = c("Phase", "Species"), relationship = "many-to-one") %>%
  mutate(
    outside_EVI50_species_range = HLS_Baseline < EVI50_min | HLS_Baseline > EVI50_max,
    outside_elevation_model_range = Elevation < elevation_min_model | Elevation > elevation_max_model,
    EVI50_distance_outside_days = pmax(EVI50_min - HLS_Baseline, HLS_Baseline - EVI50_max, 0),
    elevation_distance_outside_m = pmax(elevation_min_model - Elevation, Elevation - elevation_max_model, 0),
    elevation_is_model_covariate = Phase == "EOS",
    outside_model_domain = outside_EVI50_species_range |
      (elevation_is_model_covariate & outside_elevation_model_range)
  ) %>%
  select(
    Phase, Site, year, Species, HLS_QA, HLS_Baseline, Elevation,
    calibration_N, EVI50_min, EVI50_max, elevation_min_model, elevation_max_model,
    outside_EVI50_species_range, EVI50_distance_outside_days,
    outside_elevation_model_range, elevation_distance_outside_m,
    elevation_is_model_covariate, outside_model_domain
  )

external_domain_summary <- external_domain_records %>%
  group_by(Phase, Species) %>%
  summarise(
    N = n(),
    outside_EVI50_N = sum(outside_EVI50_species_range, na.rm = TRUE),
    outside_EVI50_pct = 100 * mean(outside_EVI50_species_range, na.rm = TRUE),
    outside_elevation_N = sum(outside_elevation_model_range, na.rm = TRUE),
    outside_elevation_pct = 100 * mean(outside_elevation_model_range, na.rm = TRUE),
    outside_model_domain_N = sum(outside_model_domain, na.rm = TRUE),
    outside_model_domain_pct = 100 * mean(outside_model_domain, na.rm = TRUE),
    max_EVI50_distance_outside_days = max(EVI50_distance_outside_days, na.rm = TRUE),
    max_elevation_distance_outside_m = max(elevation_distance_outside_m, na.rm = TRUE),
    .groups = "drop"
  )

fwrite(external_domain_records, file.path(OUT_DIR, "external_domain_records.csv"))
fwrite(external_domain_summary, file.path(OUT_DIR, "external_domain_summary.csv"))

cat("\n=== CALIBRATION-DOMAIN AUDIT ===\n")
cat("EVI50 range is audited within species; EOS elevation uses the pooled calibration range.\n")
print(external_domain_summary, n = Inf)

# ============================================================
# 9. PRODUCT-SPECIFIC AND COMMON-SAMPLE METRICS
# ============================================================

product_labels <- c(
  HLS_Baseline = "HLS Baseline",
  HLS_Recalibrated = "HLS Recalibrated",
  VPP = "Copernicus HR-VPP"
)

calc_metrics <- function(df, phase_name, variant_name) {
  # Product-specific samples
  product_specific <- df %>%
    pivot_longer(
      cols = c(HLS_Baseline, HLS_Recalibrated, VPP),
      names_to = "Product_code",
      values_to = "Predicted"
    ) %>%
    filter(is.finite(DOY_valid), is.finite(Predicted)) %>%
    group_by(Product_code) %>%
    group_modify(~ metric_values(.x$Predicted, .x$DOY_valid)) %>%
    ungroup() %>%
    mutate(Sample = "Product-specific")

  # Strict common sample for fair direct product comparison.
  common_wide <- df %>%
    filter(
      is.finite(DOY_valid),
      is.finite(HLS_Baseline),
      is.finite(HLS_Recalibrated),
      is.finite(VPP)
    )

  common <- common_wide %>%
    pivot_longer(
      cols = c(HLS_Baseline, HLS_Recalibrated, VPP),
      names_to = "Product_code",
      values_to = "Predicted"
    ) %>%
    group_by(Product_code) %>%
    group_modify(~ metric_values(.x$Predicted, .x$DOY_valid)) %>%
    ungroup() %>%
    mutate(Sample = "Common sample")

  bind_rows(product_specific, common) %>%
    mutate(
      Phase = phase_name,
      Variant = variant_name,
      Product = recode(Product_code, !!!product_labels)
    ) %>%
    select(Phase, Variant, Sample, Product, N, R2, RMSE, MAE, Bias, CCC, NSE)
}

make_validation_variant <- function(df, qa_min, exclude_shared = FALSE) {
  out <- if (exclude_shared) df %>% filter(!shared_pixel) else df

  # HLS Baseline and HLS Recalibrated must always retain identical eligibility.
  # HR-VPP remains an independent contextual comparator; cached values are used without QFLAG screening.
  out %>%
    mutate(
      HLS_Baseline = if_else(!is.na(HLS_QA) & HLS_QA >= qa_min, HLS_Baseline, NA_real_),
      HLS_Recalibrated = if_else(!is.na(HLS_QA) & HLS_QA >= qa_min, HLS_Recalibrated, NA_real_)
    )
}

variants <- list(
  "Primary QA>=1 - All records" = make_validation_variant(detailed_df, PRIMARY_HLS_QA_MIN, FALSE),
  "Primary QA>=1 - Excluding shared pixels" = make_validation_variant(detailed_df, PRIMARY_HLS_QA_MIN, TRUE),
  "Sensitivity QA==2 - All records" = make_validation_variant(detailed_df, SENSITIVITY_HLS_QA, FALSE),
  "Sensitivity QA==2 - Excluding shared pixels" = make_validation_variant(detailed_df, SENSITIVITY_HLS_QA, TRUE)
)

metrics_list <- list()
for (variant_name in names(variants)) {
  d <- variants[[variant_name]]
  metrics_list[[paste0(variant_name, "_SOS")]] <- calc_metrics(
    d %>% filter(Phase == "SOS"), "SOS", variant_name
  )
  metrics_list[[paste0(variant_name, "_EOS")]] <- calc_metrics(
    d %>% filter(Phase == "EOS"), "EOS", variant_name
  )
}

validation_metrics <- bind_rows(metrics_list) %>%
  mutate(
    across(c(R2, RMSE, MAE, Bias, CCC, NSE), ~ round(.x, 2)),
    Product = factor(
      Product,
      levels = c("HLS Baseline", "HLS Recalibrated", "Copernicus HR-VPP")
    )
  ) %>%
  arrange(Phase, Variant, Sample, Product)

fwrite(
  validation_metrics,
  file.path(OUT_DIR, "validation_metrics.csv")
)

print(validation_metrics, n = Inf)

# ============================================================
# 10. ATTRITION / COVERAGE SUMMARY
# ============================================================

attrition <- map_dfr(names(variants), function(variant_name) {
  d <- variants[[variant_name]]

  d %>%
    group_by(Phase) %>%
    summarise(
      Variant = variant_name,
      Ground_N = n(),
      Ground_sites = n_distinct(Site),
      Shared_pixel_N = sum(shared_pixel),
      HLS_Baseline_N = sum(is.finite(HLS_Baseline)),
      HLS_Recalibrated_N = sum(is.finite(HLS_Recalibrated)),
      HRVPP_N = sum(is.finite(VPP)),
      Common_N = sum(
        is.finite(HLS_Baseline) &
        is.finite(HLS_Recalibrated) &
        is.finite(VPP)
      ),
      .groups = "drop"
    )
}) %>%
  select(Phase, Variant, everything())

# This must hold in every phase/variant.
if (any(attrition$HLS_Baseline_N != attrition$HLS_Recalibrated_N)) {
  print(attrition)
  stop("HLS Baseline N != HLS Recalibrated N after master-table construction.")
}

fwrite(attrition, file.path(OUT_DIR, "validation_attrition.csv"))
cat("\n=== VALIDATION ATTRITION / COVERAGE ===\n")
print(attrition, n = Inf)

# ============================================================
# 11. FAST VECTORIZED SITE-BLOCK BOOTSTRAP FOR MAIN COMPARISON
# ============================================================

product_codes <- c("HLS_Baseline", "HLS_Recalibrated", "VPP")

comparison_def <- tribble(
  ~from_product, ~to_product,
  "HLS_Baseline", "HLS_Recalibrated",
  "HLS_Baseline", "VPP",
  "HLS_Recalibrated", "VPP"
)

method_metrics <- function(df, pred_cols, method_labels) {
  bind_rows(lapply(seq_along(pred_cols), function(i) {
    z <- metric_values(df[[pred_cols[[i]]]], df$DOY_valid)
    tibble(
      method = method_labels[[i]], N = z$N, R2 = z$R2, RMSE = z$RMSE,
      MAE = z$MAE, Bias = z$Bias, CCC = z$CCC, NSE = z$NSE
    )
  }))
}

method_improvements <- function(metrics, comparisons) {
  bind_rows(lapply(seq_len(nrow(comparisons)), function(i) {
    from <- metrics[metrics$method == comparisons$from_method[i], , drop = FALSE]
    to <- metrics[metrics$method == comparisons$to_method[i], , drop = FALSE]
    tibble(
      comparison = paste0(comparisons$from_method[i], " -> ", comparisons$to_method[i]),
      from_method = comparisons$from_method[i],
      to_method = comparisons$to_method[i],
      RMSE_improvement = from$RMSE - to$RMSE,
      MAE_improvement = from$MAE - to$MAE,
      abs_Bias_improvement = abs(from$Bias) - abs(to$Bias),
      R2_gain = to$R2 - from$R2,
      CCC_gain = to$CCC - from$CCC,
      NSE_gain = to$NSE - from$NSE
    )
  }))
}

# Exact site-block bootstrap without rebuilding a data frame in every replicate.
# Whole sites are still sampled with replacement; the speed-up comes only from
# reducing each site to sufficient sums and evaluating all replicates as matrices.
fast_site_bootstrap <- function(df, phase_name, pred_cols, method_labels, comparisons,
                                B = BOOTSTRAP_REPS, seed = BOOTSTRAP_SEED) {
  keep <- complete.cases(df[, c("Site", "DOY_valid", pred_cols)])
  df <- df[keep, , drop = FALSE]
  sites <- sort(unique(as.character(df$Site)))
  site_id <- match(as.character(df$Site), sites)
  n_sites <- length(sites)

  if (n_sites < 2L) stop("Bootstrap requires at least two sites: ", phase_name)

  set.seed(seed)
  counts <- rmultinom(B, size = n_sites, prob = rep(1 / n_sites, n_sites))

  aggregate_site <- function(v) drop(rowsum(v, site_id, reorder = TRUE))
  total_boot <- function(v) drop(crossprod(v, counts))

  obs <- df$DOY_valid
  n_s <- tabulate(site_id, nbins = n_sites)
  N <- total_boot(n_s)
  SO <- total_boot(aggregate_site(obs))
  SOO <- total_boot(aggregate_site(obs^2))
  mean_o <- SO / N
  SXX <- pmax(SOO - SO^2 / N, 0)

  metric_names <- c("RMSE", "MAE", "Bias", "R2", "CCC", "NSE")
  boot <- array(
    NA_real_,
    dim = c(B, length(pred_cols), length(metric_names)),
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
        Phase = phase_name,
        Product = method_labels[[j]],
        Metric = metric,
        Estimate = point_metrics[[metric]][j],
        CI_low = quantile(values, 0.025, na.rm = TRUE),
        CI_high = quantile(values, 0.975, na.rm = TRUE),
        N = nrow(df), N_sites = n_sites,
        Bootstrap_reps = B, Bootstrap_unit = "Site"
      )
    }))
  }))

  improvement_names <- c(
    "RMSE_improvement", "MAE_improvement", "abs_Bias_improvement",
    "R2_gain", "CCC_gain", "NSE_gain"
  )

  comparison_ci <- bind_rows(lapply(seq_len(nrow(comparisons)), function(i) {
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
        Phase = phase_name,
        Comparison = paste0(comparisons$from_method[i], " -> ", comparisons$to_method[i]),
        from_product = comparisons$from_method[i],
        to_product = comparisons$to_method[i],
        Metric = metric,
        Estimate = point_improvements[[metric]][i],
        CI_low = quantile(values[[metric]], 0.025, na.rm = TRUE),
        CI_high = quantile(values[[metric]], 0.975, na.rm = TRUE),
        N = nrow(df), N_sites = n_sites,
        Bootstrap_reps = B, Bootstrap_unit = "Site"
      )
    }))
  }))

  list(method_ci = method_ci, comparison_ci = comparison_ci)
}

MAIN_METHODS <- c("HLS Baseline", "HLS Recalibrated", "Copernicus HR-VPP")
MAIN_COLS <- c("HLS_Baseline", "HLS_Recalibrated", "VPP")
MAIN_COMPARISONS <- tribble(
  ~from_method, ~to_method,
  "HLS Baseline", "HLS Recalibrated",
  "HLS Baseline", "Copernicus HR-VPP",
  "HLS Recalibrated", "Copernicus HR-VPP"
)

message(sprintf("Running fast vectorized site-block bootstrap (%d replicates)...", BOOTSTRAP_REPS))
boot_start <- Sys.time()

bootstrap_results <- list()
i <- 0L
for (variant_name in names(variants)) {
  for (phase_name in c("SOS", "EOS")) {
    i <- i + 1L
    x <- variants[[variant_name]] %>% filter(Phase == phase_name)
    b <- fast_site_bootstrap(
      x, phase_name, MAIN_COLS, MAIN_METHODS, MAIN_COMPARISONS,
      B = BOOTSTRAP_REPS, seed = BOOTSTRAP_SEED + i
    )
    b$method_ci <- b$method_ci %>% mutate(Variant = variant_name, .after = Phase)
    b$comparison_ci <- b$comparison_ci %>% mutate(Variant = variant_name, .after = Phase)
    bootstrap_results[[i]] <- b
  }
}

validation_method_bootstrap <- bind_rows(lapply(bootstrap_results, `[[`, "method_ci"))
validation_pairwise_bootstrap <- bind_rows(lapply(bootstrap_results, `[[`, "comparison_ci"))

fwrite(validation_method_bootstrap, file.path(OUT_DIR, "validation_method_bootstrap_ci.csv"))
fwrite(validation_pairwise_bootstrap, file.path(OUT_DIR, "validation_pairwise_bootstrap_ci.csv"))

message(sprintf(
  "Main bootstrap finished in %.2f s.",
  as.numeric(difftime(Sys.time(), boot_start, units = "secs"))
))

# ============================================================
# 12. PHENOPHASE-ALIGNMENT SENSITIVITY ANALYSIS
# ============================================================

# The primary targets are observed PL50 (SOS) and the OL10-OL100 temporal midpoint
# (EOS). The analysis below is explicitly a phenophase-alignment sensitivity
# analysis and is not used post hoc to redefine the primary target.

phase_lookup <- tibble(
  Ground_phase = c(SPRING_ALIGNMENT_PHASES, AUTUMN_ALIGNMENT_PHASES),
  Satellite_phase = c(
    rep("SOS", length(SPRING_ALIGNMENT_PHASES)),
    rep("EOS", length(AUTUMN_ALIGNMENT_PHASES))
  ),
  Ground_phase_label = c(SPRING_ALIGNMENT_PHASES, AUTUMN_ALIGNMENT_PHASES),
  phase_source = "Observed"
)

alignment_ground <- ground_phase %>%
  filter(Fenofáze %in% phase_lookup$Ground_phase) %>%
  transmute(
    Indikativ, year, Species_CZ,
    Ground_phase = Fenofáze,
    DOY_ground = DOY
  ) %>%
  left_join(phase_lookup, by = "Ground_phase")

if (INCLUDE_SYNTHETIC_OL50) {
  ol50_ground <- ground_phase %>%
    filter(Fenofáze %in% c("OL10", "OL100")) %>%
    select(Indikativ, year, Species_CZ, Fenofáze, DOY) %>%
    pivot_wider(names_from = Fenofáze, values_from = DOY) %>%
    filter(is.finite(OL10), is.finite(OL100)) %>%
    transmute(
      Indikativ, year, Species_CZ,
      Ground_phase = "OL50_midpoint",
      DOY_ground = (OL10 + OL100) / 2,
      Satellite_phase = "EOS",
      Ground_phase_label = "OL50 midpoint",
      phase_source = "Synthetic temporal midpoint"
    )

  alignment_ground <- bind_rows(alignment_ground, ol50_ground)
}

# Map each observed ground record to the precise coordinate already approved
# in coords.csv. New stations without precise coordinates remain excluded until
# their coordinates are supplied.
alignment_ground <- alignment_ground %>%
  left_join(
    coords_species %>%
      select(
        Indikativ, Species_CZ, Název, coord_row_id, Longitude, Latitude,
        coord_id, pixel_id_30m, shared_coordinate, shared_pixel
      ),
    by = c("Indikativ", "Species_CZ"),
    relationship = "many-to-one"
  )

alignment_excluded_no_coord <- alignment_ground %>% filter(is.na(coord_row_id))
fwrite(
  alignment_excluded_no_coord,
  file.path(OUT_DIR, "phenophase_alignment_excluded_no_good_coordinate.csv")
)

alignment_ground <- alignment_ground %>% filter(!is.na(coord_row_id))

satellite_sos <- hls_sos %>%
  left_join(vpp_sos, by = c("Název", "year", "Species_CZ"), relationship = "one-to-one") %>%
  mutate(Satellite_phase = "SOS")

satellite_eos <- hls_eos %>%
  left_join(vpp_eos, by = c("Název", "year", "Species_CZ"), relationship = "one-to-one") %>%
  mutate(Satellite_phase = "EOS")

satellite_all <- bind_rows(satellite_sos, satellite_eos) %>%
  select(
    Název, year, Species_CZ, Satellite_phase,
    HLS_QA, HLS_Baseline, HLS_Recalibrated, VPP
  )

alignment_records_base <- alignment_ground %>%
  left_join(
    satellite_all,
    by = c("Název", "year", "Species_CZ", "Satellite_phase"),
    relationship = "many-to-one"
  ) %>%
  mutate(
    Species = recode(Species_CZ, buk = "Beech", dub = "Oak"),
    Primary_target = case_when(
      Ground_phase == "PL50" ~ TRUE,
      Ground_phase == "OL50_midpoint" ~ TRUE,
      TRUE ~ FALSE
    ),
    phenology_unit = paste(Název, Species_CZ, sep = "__")
  )

alignment_records <- bind_rows(
  alignment_records_base %>%
    mutate(
      HLS_QA_rule = "Primary QA>=1",
      HLS_Baseline = if_else(!is.na(HLS_QA) & HLS_QA >= PRIMARY_HLS_QA_MIN, HLS_Baseline, NA_real_),
      HLS_Recalibrated = if_else(!is.na(HLS_QA) & HLS_QA >= PRIMARY_HLS_QA_MIN, HLS_Recalibrated, NA_real_)
    ),
  alignment_records_base %>%
    mutate(
      HLS_QA_rule = "Sensitivity QA==2",
      HLS_Baseline = if_else(!is.na(HLS_QA) & HLS_QA >= SENSITIVITY_HLS_QA, HLS_Baseline, NA_real_),
      HLS_Recalibrated = if_else(!is.na(HLS_QA) & HLS_QA >= SENSITIVITY_HLS_QA, HLS_Recalibrated, NA_real_)
    )
) %>%
  arrange(HLS_QA_rule, Satellite_phase, Ground_phase, Název, Species_CZ, year)

fwrite(alignment_records, file.path(OUT_DIR, "phenophase_alignment_records.csv"))

# Duplicate rows only for the summary grouping variable: one pooled analysis
# and one species-specific analysis. The underlying observations are unchanged.
alignment_groups <- bind_rows(
  alignment_records %>% mutate(Species_group = "All species"),
  alignment_records %>% mutate(Species_group = Species)
)

alignment_product_labels <- c(
  HLS_Baseline = "HLS Baseline",
  HLS_Recalibrated = "HLS Recalibrated",
  VPP = "Copernicus HR-VPP"
)

calc_alignment_metrics <- function(df, sample_name) {
  df %>%
    pivot_longer(
      cols = c(HLS_Baseline, HLS_Recalibrated, VPP),
      names_to = "Product_code",
      values_to = "Predicted"
    ) %>%
    filter(is.finite(DOY_ground), is.finite(Predicted)) %>%
    group_by(
      HLS_QA_rule, Satellite_phase, Ground_phase, Ground_phase_label, phase_source,
      Primary_target, Species_group, Product_code
    ) %>%
    group_modify(~ {
      z <- metric_values(.x$Predicted, .x$DOY_ground)
      z %>% mutate(N_sites = n_distinct(.x$Název), N_units = n_distinct(.x$phenology_unit))
    }) %>%
    ungroup() %>%
    mutate(
      Sample = sample_name,
      Product = recode(Product_code, !!!alignment_product_labels)
    ) %>%
    select(
      HLS_QA_rule, Satellite_phase, Ground_phase, Ground_phase_label, phase_source,
      Primary_target, Species_group, Sample, Product,
      N, N_sites, N_units, R2, RMSE, MAE, Bias, CCC, NSE
    )
}

alignment_metrics_product_specific <- calc_alignment_metrics(
  alignment_groups,
  "Product-specific"
)

alignment_common <- alignment_groups %>%
  filter(
    is.finite(DOY_ground),
    is.finite(HLS_Baseline),
    is.finite(HLS_Recalibrated),
    is.finite(VPP)
  )

alignment_metrics_common <- calc_alignment_metrics(
  alignment_common,
  "Common sample"
)

phenophase_alignment_metrics <- bind_rows(
  alignment_metrics_product_specific,
  alignment_metrics_common
) %>%
  arrange(Satellite_phase, Ground_phase, Species_group, Sample, Product)

fwrite(
  phenophase_alignment_metrics,
  file.path(OUT_DIR, "phenophase_alignment_metrics.csv")
)

# -----------------------------------------------------------------------------
# Within-site interannual anomalies
# -----------------------------------------------------------------------------
# This directly asks: when a given Site x Species is earlier/later than its own
# mean in a particular year, does the satellite product show the same anomaly?
# At least two valid years are required for a phenology unit to contribute.

alignment_long <- alignment_groups %>%
  pivot_longer(
    cols = c(HLS_Baseline, HLS_Recalibrated, VPP),
    names_to = "Product_code",
    values_to = "Predicted"
  ) %>%
  filter(is.finite(DOY_ground), is.finite(Predicted)) %>%
  group_by(
    HLS_QA_rule, Satellite_phase, Ground_phase, Ground_phase_label, phase_source,
    Primary_target, Species_group, Product_code, phenology_unit
  ) %>%
  filter(n() >= 2L) %>%
  mutate(
    observed_anomaly = DOY_ground - mean(DOY_ground),
    predicted_anomaly = Predicted - mean(Predicted)
  ) %>%
  ungroup()

anomaly_metrics <- alignment_long %>%
  group_by(
    HLS_QA_rule, Satellite_phase, Ground_phase, Ground_phase_label, phase_source,
    Primary_target, Species_group, Product_code
  ) %>%
  group_modify(~ {
    ok <- is.finite(.x$observed_anomaly) & is.finite(.x$predicted_anomaly)
    obs <- .x$observed_anomaly[ok]
    pred <- .x$predicted_anomaly[ok]
    n <- length(obs)

    r <- if (n >= 2L && sd(obs) > 0 && sd(pred) > 0) cor(obs, pred) else NA_real_
    sxx <- sum(obs^2)
    slope <- if (n >= 2L && sxx > 0) sum(obs * pred) / sxx else NA_real_

    tibble(
      N = n,
      N_sites = n_distinct(.x$Název[ok]),
      N_units = n_distinct(.x$phenology_unit[ok]),
      correlation_r = r,
      R2_anomaly = if (is.finite(r)) r^2 else NA_real_,
      RMSE_anomaly = if (n) sqrt(mean((pred - obs)^2)) else NA_real_,
      MAE_anomaly = if (n) mean(abs(pred - obs)) else NA_real_,
      anomaly_slope = slope
    )
  }) %>%
  ungroup() %>%
  mutate(Product = recode(Product_code, !!!alignment_product_labels)) %>%
  select(
    HLS_QA_rule, Satellite_phase, Ground_phase, Ground_phase_label, phase_source,
    Primary_target, Species_group, Product,
    N, N_sites, N_units, correlation_r, R2_anomaly,
    RMSE_anomaly, MAE_anomaly, anomaly_slope
  ) %>%
  arrange(Satellite_phase, Ground_phase, Species_group, Product)

fwrite(
  anomaly_metrics,
  file.path(OUT_DIR, "phenophase_alignment_within_site_anomalies.csv")
)

# -----------------------------------------------------------------------------
# Fast site-block bootstrap CIs for phenophase alignment
# -----------------------------------------------------------------------------
# Product-specific bootstrap is used here because the purpose is alignment
# diagnosis, not a formal head-to-head product ranking. This also allows HLS
# years that are unavailable for HR-VPP (e.g. 2025) to contribute when present.

fast_single_product_ci <- function(df, pred_col, B, seed) {
  keep <- is.finite(df$DOY_ground) & is.finite(df[[pred_col]])
  x <- df[keep, , drop = FALSE]
  sites <- sort(unique(as.character(x$Název)))
  n_sites <- length(sites)

  if (nrow(x) < 2L || n_sites < 2L) {
    return(tibble(
      Metric = c("RMSE", "MAE", "Bias", "R2"),
      Estimate = NA_real_, CI_low = NA_real_, CI_high = NA_real_,
      N = nrow(x), N_sites = n_sites
    ))
  }

  site_id <- match(as.character(x$Název), sites)
  set.seed(seed)
  counts <- rmultinom(B, size = n_sites, prob = rep(1 / n_sites, n_sites))
  aggregate_site <- function(v) drop(rowsum(v, site_id, reorder = TRUE))
  total_boot <- function(v) drop(crossprod(v, counts))

  obs <- x$DOY_ground
  pred <- x[[pred_col]]
  err <- pred - obs
  n_s <- tabulate(site_id, nbins = n_sites)

  N <- total_boot(n_s)
  SO <- total_boot(aggregate_site(obs))
  SP <- total_boot(aggregate_site(pred))
  SOO <- total_boot(aggregate_site(obs^2))
  SPP <- total_boot(aggregate_site(pred^2))
  SOP <- total_boot(aggregate_site(obs * pred))
  SSE <- total_boot(aggregate_site(err^2))
  SAE <- total_boot(aggregate_site(abs(err)))
  SE <- total_boot(aggregate_site(err))

  SXX <- pmax(SOO - SO^2 / N, 0)
  SYY <- pmax(SPP - SP^2 / N, 0)
  SXY <- SOP - SO * SP / N
  valid <- N > 1 & SXX > 0 & SYY > 0

  boot_r2 <- rep(NA_real_, B)
  boot_r2[valid] <- SXY[valid]^2 / (SXX[valid] * SYY[valid])

  boot_values <- list(
    RMSE = sqrt(SSE / N),
    MAE = SAE / N,
    Bias = SE / N,
    R2 = boot_r2
  )

  point <- metric_values(pred, obs)
  point_values <- c(RMSE = point$RMSE, MAE = point$MAE, Bias = point$Bias, R2 = point$R2)

  bind_rows(lapply(names(boot_values), function(metric) {
    tibble(
      Metric = metric,
      Estimate = unname(point_values[[metric]]),
      CI_low = quantile(boot_values[[metric]], 0.025, na.rm = TRUE),
      CI_high = quantile(boot_values[[metric]], 0.975, na.rm = TRUE),
      N = nrow(x), N_sites = n_sites
    )
  }))
}

alignment_bootstrap_ci <- tibble()

if (ALIGNMENT_BOOTSTRAP) {
  message("Running fast phenophase-alignment site-block bootstrap...")
  alignment_boot_start <- Sys.time()

  combos <- alignment_groups %>%
    distinct(
      HLS_QA_rule, Satellite_phase, Ground_phase, Ground_phase_label, phase_source,
      Primary_target, Species_group
    ) %>%
    arrange(Satellite_phase, Ground_phase, Species_group)

  product_map <- c(
    "HLS Baseline" = "HLS_Baseline",
    "HLS Recalibrated" = "HLS_Recalibrated",
    "Copernicus HR-VPP" = "VPP"
  )

  rows <- vector("list", nrow(combos) * length(product_map))
  k <- 0L

  for (i in seq_len(nrow(combos))) {
    c <- combos[i, ]
    x <- alignment_groups %>%
      filter(
        HLS_QA_rule == c$HLS_QA_rule,
        Satellite_phase == c$Satellite_phase,
        Ground_phase == c$Ground_phase,
        Species_group == c$Species_group
      )

    for (product_name in names(product_map)) {
      k <- k + 1L
      rows[[k]] <- fast_single_product_ci(
        x,
        pred_col = unname(product_map[[product_name]]),
        B = BOOTSTRAP_REPS,
        seed = BOOTSTRAP_SEED + 1000L + k
      ) %>%
        mutate(
          HLS_QA_rule = c$HLS_QA_rule,
          Satellite_phase = c$Satellite_phase,
          Ground_phase = c$Ground_phase,
          Ground_phase_label = c$Ground_phase_label,
          phase_source = c$phase_source,
          Primary_target = c$Primary_target,
          Species_group = c$Species_group,
          Product = product_name,
          Bootstrap_reps = BOOTSTRAP_REPS,
          Bootstrap_unit = "Site",
          .before = 1
        )
    }
  }

  alignment_bootstrap_ci <- bind_rows(rows)

  fwrite(
    alignment_bootstrap_ci,
    file.path(OUT_DIR, "phenophase_alignment_bootstrap_ci.csv")
  )

  message(sprintf(
    "Phenophase bootstrap finished in %.2f s.",
    as.numeric(difftime(Sys.time(), alignment_boot_start, units = "secs"))
  ))
}

# Compact tables intended for quick inspection in the console.
cat("\n=== PHENOPHASE ALIGNMENT: POOLED, PRODUCT-SPECIFIC ===\n")
print(
  phenophase_alignment_metrics %>%
    filter(HLS_QA_rule == "Primary QA>=1", Species_group == "All species", Sample == "Product-specific") %>%
    select(Satellite_phase, Ground_phase_label, phase_source, Product, N, N_sites, R2, RMSE, Bias) %>%
    arrange(Satellite_phase, Ground_phase_label, Product),
  n = Inf
)

cat("\n=== WITHIN-SITE INTERANNUAL ANOMALY ALIGNMENT ===\n")
print(
  anomaly_metrics %>%
    filter(HLS_QA_rule == "Primary QA>=1") %>%
    select(
      Satellite_phase, Ground_phase_label, Species_group, Product,
      N, N_sites, N_units, correlation_r, R2_anomaly, anomaly_slope
    ),
  n = Inf
)

# ============================================================
# 13. MANUSCRIPT-READY PRIMARY OUTPUTS AND FINAL AUDIT
# ============================================================

PRIMARY_VARIANT <- "Primary QA>=1 - All records"
QA2_VARIANT <- "Sensitivity QA==2 - All records"

manuscript_external_primary_metrics <- validation_metrics %>%
  filter(Variant == PRIMARY_VARIANT, Sample == "Common sample") %>%
  arrange(Phase, Product)

manuscript_external_primary_pairwise <- validation_pairwise_bootstrap %>%
  filter(Variant == PRIMARY_VARIANT) %>%
  arrange(Phase, Comparison, Metric)

manuscript_external_qa2_metrics <- validation_metrics %>%
  filter(Variant == QA2_VARIANT, Sample == "Common sample") %>%
  arrange(Phase, Product)

fwrite(
  manuscript_external_primary_metrics,
  file.path(OUT_DIR, "manuscript_external_primary_metrics.csv")
)
fwrite(
  manuscript_external_primary_pairwise,
  file.path(OUT_DIR, "manuscript_external_primary_pairwise_bootstrap.csv")
)
fwrite(
  manuscript_external_qa2_metrics,
  file.path(OUT_DIR, "manuscript_external_qa2_sensitivity_metrics.csv")
)

analysis_manifest <- tibble(
  item = c(
    "Calibration SOS model", "Calibration EOS model", "Calibration predictor",
    "Calibration QA", "Primary ground SOS", "Primary ground EOS",
    "Primary external HLS QA", "External HLS QA sensitivity",
    "HR-VPP input", "HR-VPP quality screening", "HR-VPP comparison years",
    "Ground/HLS requested years", "Bootstrap", "Shared-pixel sensitivity"
  ),
  value = c(
    "M1", "M6", "Whittaker EVI 50% amplitude crossing",
    "joint EVI QA2 + PAR QA2", "observed PL50",
    "OL50 temporal midpoint = (OL10 + OL100) / 2",
    "QA >= 1", "QA == 2", basename(HRVPP_CACHE_FILE),
    "none (QFLAG rasters unavailable)", paste(range(HRVPP_YEARS), collapse = "-"),
    paste(range(YEARS), collapse = "-"),
    paste0(BOOTSTRAP_REPS, " site-block replicates"), "exclude shared 30 m pixels"
  )
)
fwrite(analysis_manifest, file.path(OUT_DIR, "analysis_freeze_manifest.csv"))

# Final invariants.
if (any(params_check$n_obs <= 0) || any(params_check$n_sites <= 0)) {
  stop("Final calibration N/site audit failed: non-positive sample size detected.")
}
if (any(attrition$HLS_Baseline_N != attrition$HLS_Recalibrated_N)) {
  stop("Final HLS baseline/recalibrated eligibility audit failed.")
}
if (nrow(manuscript_external_primary_metrics) == 0) {
  stop("Primary common-sample external metrics are empty.")
}

# ============================================================
# 14. FINAL AUDIT MESSAGES
# ============================================================

cat("\nValidation completed successfully.\n")
cat("Important invariants passed:\n")
cat("  - No synthetic mixed/oba validation category was used.\n")
cat("  - Shared coordinates were duplicated into species-specific rows.\n")
cat("  - HLS Baseline and Recalibrated use identical 50% phenodate eligibility.\n")
cat("  - HLS Baseline N equals HLS Recalibrated N.\n")
cat("  - Direct product comparisons use only records available for all three products.\n")
cat("  - HR-VPP is read from the pre-extracted CSV cache; no raster I/O occurs during validation.\n")
cat("  - HR-VPP cache values are used without QFLAG screening because local QFLAG rasters are unavailable.\n")
cat("  - Primary external HLS eligibility is QA >= 1; QA == 2 is exported as sensitivity.\n")
cat("  - Bootstrap uncertainty is estimated by resampling whole sites.\n")
cat("  - Calibration-domain extrapolation is explicitly audited.\n")
cat("  - Final M1/M6 fixed effects and derived effects include Wald 95% CIs.\n")
cat("  - Primary ground targets are observed PL50 and the OL10-OL100 midpoint.\n")
cat("  - Alternative phenophases are reported only as alignment sensitivity analyses.\n")
cat("\nOutputs written to:\n  ", OUT_DIR, "\n", sep = "")
