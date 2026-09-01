# ==============================================================================
# DIRECT OL10-OL100 LEAF-FALL INTERVAL ANALYSIS ON INDEPENDENT CHMI DATA
# ==============================================================================
# Production analysis script.
#
# Purpose:
#   Evaluate autumn satellite transition dates directly against the observed
#   OL10 -> OL100 leaf-fall interval, without treating the temporal midpoint
#   between OL10 and OL100 as an observed 50% leaf-fall event.
#
# Methods:
#   Raw HLS EVI50, global offset, species-specific offset, PAR-informed M6.
#   HR-VPP is retained only as a contextual strict-common-sample comparator.
#
# Primary outputs:
#   final_manuscript_stuff/data/validation/derived/leaf_fall_interval/
#     interval_audit.csv
#     interval_records.csv
#     interval_records_long.csv
#     interval_metrics.csv
#     interval_pairwise.csv
#     hrvpp_context_metrics.csv
#
# Inference:
#   2,000-replicate site-block bootstrap.
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

options(width = 140, warn = 1, scipen = 999)

# ==============================================================================
# 1. PATHS AND CONSTANTS
# ==============================================================================

get_repo_root <- function() {
  if (dir.exists("scripts")) return(getwd())
  if (dir.exists("../scripts")) return(normalizePath(".."))
  if (dir.exists("../../scripts")) return(normalizePath("../.."))
  return(getwd())
}
BASE_DIR <- get_repo_root()

CALIB_EVI   <- file.path(BASE_DIR, "data", "EVI", "calibration", "EVI_final.csv")
CALIB_PAR   <- file.path(BASE_DIR, "data", "PAR", "calibration", "PAR_final.csv")
DENDRO_FILE <- file.path(BASE_DIR, "data", "raw_inputs", "DendroNetwork_plot_list.csv")
VAL_ALIGN   <- file.path(BASE_DIR, "data", "validation", "phenophase_alignment_records.csv")

OUT_DIR <- file.path(BASE_DIR, "data", "validation", "derived", "leaf_fall_interval")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

BOOTSTRAP_REPS <- 2000L
BOOTSTRAP_SEED <- 20260821L
VALID_YEARS <- 2017:2025

HLS_PRED_COLS <- c(
  "HLS_Baseline",
  "HLS_Global_Offset",
  "HLS_Species_Offset",
  "HLS_Recalibrated"
)

HLS_LABELS <- c(
  "Raw HLS EVI50",
  "Global offset",
  "Species-specific offset",
  "PAR-informed M6"
)

# ==============================================================================
# 2. HELPERS
# ==============================================================================

print_header <- function(title) {
  cat("\n", paste(rep("=", 112), collapse = ""), "\n", sep = "")
  cat("  ", title, "\n", sep = "")
  cat(paste(rep("=", 112), collapse = ""), "\n\n", sep = "")
}

interval_components <- function(pred, ol10, ol100) {
  width <- ol100 - ol10
  before <- pred < ol10
  within <- pred >= ol10 & pred <= ol100
  after <- pred > ol100

  signed_distance <- ifelse(
    before, pred - ol10,
    ifelse(after, pred - ol100, 0)
  )

  tibble(
    Position_class = case_when(
      before ~ "Before OL10",
      within ~ "Within OL10-OL100",
      after ~ "After OL100",
      TRUE ~ NA_character_
    ),
    Before = as.numeric(before),
    Within = as.numeric(within),
    After = as.numeric(after),
    Signed_distance = signed_distance,
    Abs_distance = abs(signed_distance),
    Sq_distance = signed_distance^2,
    Relative_position = (pred - ol10) / width
  )
}

interval_point_metrics <- function(pred, ol10, ol100) {
  ok <- is.finite(pred) & is.finite(ol10) & is.finite(ol100) & ol100 > ol10
  pred <- pred[ok]
  ol10 <- ol10[ok]
  ol100 <- ol100[ok]

  z <- interval_components(pred, ol10, ol100)

  tibble(
    N = length(pred),
    Before_pct = 100 * mean(z$Before),
    Within_pct = 100 * mean(z$Within),
    After_pct = 100 * mean(z$After),
    Mean_abs_distance = mean(z$Abs_distance),
    RMSE_distance = sqrt(mean(z$Sq_distance)),
    Mean_relative_position = mean(z$Relative_position),
    Median_relative_position = median(z$Relative_position),
    Q25_relative_position = quantile(z$Relative_position, 0.25, na.rm = TRUE),
    Q75_relative_position = quantile(z$Relative_position, 0.75, na.rm = TRUE)
  )
}

fast_interval_bootstrap <- function(df, pred_cols, method_labels,
                                    B = BOOTSTRAP_REPS, seed = BOOTSTRAP_SEED) {

  needed <- c("Site", "OL10", "OL100", pred_cols)
  x <- df[complete.cases(df[, needed]), , drop = FALSE] %>%
    filter(OL100 > OL10)

  sites <- sort(unique(as.character(x$Site)))
  n_sites <- length(sites)
  if (n_sites < 2L) stop("Bootstrap requires at least two sites.")

  site_id <- match(as.character(x$Site), sites)
  set.seed(seed)
  counts <- rmultinom(B, size = n_sites, prob = rep(1 / n_sites, n_sites))

  aggregate_site <- function(v) drop(rowsum(v, site_id, reorder = TRUE))
  total_boot <- function(v) drop(crossprod(v, counts))

  n_s <- tabulate(site_id, nbins = n_sites)
  N <- total_boot(n_s)

  boot <- list()

  for (j in seq_along(pred_cols)) {
    pred <- x[[pred_cols[j]]]
    z <- interval_components(pred, x$OL10, x$OL100)

    s_before <- total_boot(aggregate_site(z$Before))
    s_within <- total_boot(aggregate_site(z$Within))
    s_after <- total_boot(aggregate_site(z$After))
    s_abs <- total_boot(aggregate_site(z$Abs_distance))
    s_sq <- total_boot(aggregate_site(z$Sq_distance))
    s_pos <- total_boot(aggregate_site(z$Relative_position))

    boot[[method_labels[j]]] <- list(
      Before_pct = 100 * s_before / N,
      Within_pct = 100 * s_within / N,
      After_pct = 100 * s_after / N,
      Mean_abs_distance = s_abs / N,
      RMSE_distance = sqrt(s_sq / N),
      Mean_relative_position = s_pos / N
    )
  }

  point <- map2_dfr(pred_cols, method_labels, function(col, label) {
    interval_point_metrics(x[[col]], x$OL10, x$OL100) %>%
      mutate(Method = label, N_sites = n_sites, .before = 1)
  })

  ci <- map_dfr(method_labels, function(label) {
    p <- point %>% filter(Method == label)
    b <- boot[[label]]

    tibble(
      Method = label,
      N = nrow(x),
      N_sites = n_sites,
      Before_pct = p$Before_pct,
      Before_low = quantile(b$Before_pct, 0.025, na.rm = TRUE),
      Before_high = quantile(b$Before_pct, 0.975, na.rm = TRUE),
      Within_pct = p$Within_pct,
      Within_low = quantile(b$Within_pct, 0.025, na.rm = TRUE),
      Within_high = quantile(b$Within_pct, 0.975, na.rm = TRUE),
      After_pct = p$After_pct,
      After_low = quantile(b$After_pct, 0.025, na.rm = TRUE),
      After_high = quantile(b$After_pct, 0.975, na.rm = TRUE),
      Mean_abs_distance = p$Mean_abs_distance,
      Mean_abs_distance_low = quantile(b$Mean_abs_distance, 0.025, na.rm = TRUE),
      Mean_abs_distance_high = quantile(b$Mean_abs_distance, 0.975, na.rm = TRUE),
      RMSE_distance = p$RMSE_distance,
      RMSE_distance_low = quantile(b$RMSE_distance, 0.025, na.rm = TRUE),
      RMSE_distance_high = quantile(b$RMSE_distance, 0.975, na.rm = TRUE),
      Mean_relative_position = p$Mean_relative_position,
      Mean_relative_position_low = quantile(b$Mean_relative_position, 0.025, na.rm = TRUE),
      Mean_relative_position_high = quantile(b$Mean_relative_position, 0.975, na.rm = TRUE),
      Median_relative_position = p$Median_relative_position,
      Q25_relative_position = p$Q25_relative_position,
      Q75_relative_position = p$Q75_relative_position
    )
  })

  calc_diff <- function(from_method, to_method) {
    b_from <- boot[[from_method]]
    b_to <- boot[[to_method]]
    p_from <- point %>% filter(Method == from_method)
    p_to <- point %>% filter(Method == to_method)

    d_within <- b_to$Within_pct - b_from$Within_pct
    d_abs <- b_from$Mean_abs_distance - b_to$Mean_abs_distance
    d_rmse <- b_from$RMSE_distance - b_to$RMSE_distance

    tibble(
      Comparison = paste0(from_method, " -> ", to_method),
      d_Within_pp = p_to$Within_pct - p_from$Within_pct,
      d_Within_pp_low = quantile(d_within, 0.025, na.rm = TRUE),
      d_Within_pp_high = quantile(d_within, 0.975, na.rm = TRUE),
      d_Mean_abs_distance = p_from$Mean_abs_distance - p_to$Mean_abs_distance,
      d_Mean_abs_distance_low = quantile(d_abs, 0.025, na.rm = TRUE),
      d_Mean_abs_distance_high = quantile(d_abs, 0.975, na.rm = TRUE),
      d_RMSE_distance = p_from$RMSE_distance - p_to$RMSE_distance,
      d_RMSE_distance_low = quantile(d_rmse, 0.025, na.rm = TRUE),
      d_RMSE_distance_high = quantile(d_rmse, 0.975, na.rm = TRUE)
    )
  }

  list(data = x, point = point, ci = ci, calc_diff = calc_diff)
}

write_csv_fast <- function(x, filename) {
  fwrite(as.data.table(x), file.path(OUT_DIR, filename))
}

# ==============================================================================
# 3. DERIVE TRAINING OFFSETS
# ==============================================================================

print_header("1. TRAINING-DERIVED AUTUMN OFFSETS")

for (f in c(CALIB_EVI, CALIB_PAR, DENDRO_FILE, VAL_ALIGN)) {
  if (!file.exists(f)) stop("Required file not found: ", f)
}

evi_df <- as_tibble(fread(CALIB_EVI)) %>% mutate(Site = as.character(Site))
par_df <- as_tibble(fread(CALIB_PAR)) %>% mutate(Site = as.character(Site))
dendro <- as_tibble(fread(DENDRO_FILE)) %>%
  select(Site = plot_ID, elevation = altitude) %>%
  distinct() %>%
  mutate(Site = as.character(Site))

train <- evi_df %>%
  inner_join(par_df, by = c("Site", "Year"), relationship = "many-to-one") %>%
  inner_join(dendro, by = "Site") %>%
  filter(Species %in% c("BE", "OK"))

eos_train <- train %>% filter(EOS_base_QA == 2, EOS_QA == 2)

global_offset_eos <- mean(eos_train$PAR_EOS - eos_train$EVI_EOS_base)
sp_offset_eos <- eos_train %>%
  group_by(Species) %>%
  summarise(offset = mean(PAR_EOS - EVI_EOS_base), .groups = "drop") %>%
  deframe()

cat(sprintf("Global EOS offset: %+.2f d\n", global_offset_eos))
cat(sprintf("Species offsets: Beech %+.2f d | Oak %+.2f d\n",
            sp_offset_eos["BE"], sp_offset_eos["OK"]))

# ==============================================================================
# 4. BUILD OBSERVED OL10-OL100 INTERVALS
# ==============================================================================

print_header("2. BUILD OBSERVED OL10-OL100 INTERVALS")

align <- as_tibble(fread(VAL_ALIGN))
if ("Název" %in% names(align) && !"Site" %in% names(align)) align <- rename(align, Site = Název)
if ("year" %in% names(align) && !"Year" %in% names(align)) align <- rename(align, Year = year)

align <- align %>%
  mutate(
    Site = as.character(Site),
    Year = as.integer(Year),
    DOY_ground = na_if(as.numeric(DOY_ground), 444)
  ) %>%
  filter(
    HLS_QA_rule == "Primary QA>=1",
    Satellite_phase == "EOS",
    Year %in% VALID_YEARS,
    Ground_phase %in% c("OL10", "OL100")
  )

ground_wide <- align %>%
  select(Site, Year, Species_CZ, Ground_phase, DOY_ground) %>%
  distinct() %>%
  group_by(Site, Year, Species_CZ, Ground_phase) %>%
  summarise(DOY_ground = first(DOY_ground), .groups = "drop") %>%
  pivot_wider(names_from = Ground_phase, values_from = DOY_ground)

sat_values <- align %>%
  select(Site, Year, Species_CZ, HLS_Baseline, HLS_Recalibrated, VPP) %>%
  distinct() %>%
  group_by(Site, Year, Species_CZ) %>%
  summarise(
    HLS_Baseline = first(HLS_Baseline),
    HLS_Recalibrated = first(HLS_Recalibrated),
    VPP = first(VPP),
    .groups = "drop"
  )

interval_df <- ground_wide %>%
  left_join(sat_values, by = c("Site", "Year", "Species_CZ")) %>%
  mutate(
    species_code = case_when(
      Species_CZ == "buk" ~ "BE",
      Species_CZ == "dub" ~ "OK",
      Species_CZ %in% c("BE", "OK") ~ Species_CZ,
      TRUE ~ NA_character_
    ),
    Species = case_when(
      species_code == "BE" ~ "Beech",
      species_code == "OK" ~ "Oak",
      TRUE ~ as.character(Species_CZ)
    ),
    HLS_Global_Offset = HLS_Baseline + global_offset_eos,
    HLS_Species_Offset = case_when(
      species_code == "BE" ~ HLS_Baseline + sp_offset_eos["BE"],
      species_code == "OK" ~ HLS_Baseline + sp_offset_eos["OK"],
      TRUE ~ NA_real_
    ),
    Interval_width = OL100 - OL10
  )

bad_missing <- interval_df %>% filter(!is.finite(OL10) | !is.finite(OL100))
bad_range <- interval_df %>% filter(
  is.finite(OL10), is.finite(OL100),
  OL10 < 1 | OL10 > 366 | OL100 < 1 | OL100 > 366
)
bad_order <- interval_df %>% filter(is.finite(OL10), is.finite(OL100), OL100 <= OL10)

interval_valid <- interval_df %>%
  filter(
    is.finite(OL10), is.finite(OL100),
    between(OL10, 1, 366), between(OL100, 1, 366),
    OL100 > OL10,
    is.finite(HLS_Baseline), is.finite(HLS_Recalibrated)
  )

audit <- tibble(
  Candidate_records = nrow(interval_df),
  Missing_endpoint_records = nrow(bad_missing),
  Endpoint_outside_1_366 = nrow(bad_range),
  Reversed_or_nonpositive_intervals = nrow(bad_order),
  Valid_records = nrow(interval_valid),
  N_sites = n_distinct(interval_valid$Site),
  Mean_interval_width = mean(interval_valid$Interval_width),
  Median_interval_width = median(interval_valid$Interval_width),
  Q25_interval_width = quantile(interval_valid$Interval_width, 0.25),
  Q75_interval_width = quantile(interval_valid$Interval_width, 0.75),
  Min_interval_width = min(interval_valid$Interval_width),
  Max_interval_width = max(interval_valid$Interval_width)
)

print(audit)
write_csv_fast(audit, "interval_audit.csv")
write_csv_fast(interval_valid, "interval_records.csv")

# Long record-level file for future plotting.
interval_long <- map2_dfr(HLS_PRED_COLS, HLS_LABELS, function(col, label) {
  z <- interval_components(interval_valid[[col]], interval_valid$OL10, interval_valid$OL100)

  bind_cols(
    interval_valid %>%
      select(Site, Year, Species, Species_CZ, OL10, OL100, Interval_width),
    tibble(Method = label, Predicted_DOY = interval_valid[[col]]),
    z
  )
})

write_csv_fast(interval_long, "interval_records_long.csv")

# ==============================================================================
# 5. OVERALL AND SPECIES-STRATIFIED HLS INTERVAL METRICS
# ==============================================================================

print_header("3. OL10-OL100 INTERVAL METRICS")

run_stratum <- function(df, stratum_label, seed) {
  res <- fast_interval_bootstrap(
    df,
    pred_cols = HLS_PRED_COLS,
    method_labels = HLS_LABELS,
    B = BOOTSTRAP_REPS,
    seed = seed
  )

  metrics <- res$ci %>%
    mutate(Stratum = stratum_label, .before = 1)

  pairwise <- bind_rows(
    res$calc_diff("Raw HLS EVI50", "Global offset"),
    res$calc_diff("Global offset", "Species-specific offset"),
    res$calc_diff("Global offset", "PAR-informed M6"),
    res$calc_diff("Species-specific offset", "PAR-informed M6"),
    res$calc_diff("Raw HLS EVI50", "PAR-informed M6")
  ) %>%
    mutate(Stratum = stratum_label, .before = 1)

  list(metrics = metrics, pairwise = pairwise)
}

overall <- run_stratum(interval_valid, "All species", BOOTSTRAP_SEED)
beech <- run_stratum(filter(interval_valid, Species == "Beech"), "Beech", BOOTSTRAP_SEED + 100L)
oak <- run_stratum(filter(interval_valid, Species == "Oak"), "Oak", BOOTSTRAP_SEED + 200L)

interval_metrics <- bind_rows(overall$metrics, beech$metrics, oak$metrics)
interval_pairwise <- bind_rows(overall$pairwise, beech$pairwise, oak$pairwise)

print(
  interval_metrics %>%
    select(Stratum, Method, N, N_sites, Before_pct, Within_pct, After_pct,
           Mean_abs_distance, RMSE_distance, Median_relative_position)
)

write_csv_fast(interval_metrics, "interval_metrics.csv")
write_csv_fast(interval_pairwise, "interval_pairwise.csv")

# ==============================================================================
# 6. CONTEXTUAL STRICT-COMMON-SAMPLE HR-VPP COMPARISON
# ==============================================================================

print_header("4. CONTEXTUAL STRICT-COMMON-SAMPLE INCLUDING HR-VPP")

strict_all <- interval_valid %>%
  filter(
    is.finite(VPP),
    is.finite(HLS_Baseline),
    is.finite(HLS_Global_Offset),
    is.finite(HLS_Species_Offset),
    is.finite(HLS_Recalibrated)
  )

all_cols <- c(HLS_PRED_COLS, "VPP")
all_labels <- c(HLS_LABELS, "Copernicus HR-VPP")

strict_boot <- fast_interval_bootstrap(
  strict_all,
  pred_cols = all_cols,
  method_labels = all_labels,
  B = BOOTSTRAP_REPS,
  seed = BOOTSTRAP_SEED + 500L
)

hrvpp_context_metrics <- strict_boot$ci %>%
  mutate(
    Sample = "Strict common: HLS + HR-VPP + OL10/OL100",
    .before = 1
  )

print(
  hrvpp_context_metrics %>%
    select(Method, N, N_sites, Before_pct, Within_pct, After_pct,
           Mean_abs_distance, RMSE_distance, Median_relative_position)
)

write_csv_fast(hrvpp_context_metrics, "hrvpp_context_metrics.csv")

# ==============================================================================
# 7. COMPACT SUMMARY
# ==============================================================================

print_header("5. COMPACT LEAF-FALL INTERVAL SUMMARY")

g <- overall$metrics %>% filter(Method == "Global offset")
m6 <- overall$metrics %>% filter(Method == "PAR-informed M6")
d <- overall$pairwise %>% filter(Comparison == "Global offset -> PAR-informed M6")

cat(sprintf("Global offset: %.1f%% within OL10-OL100 [%.1f, %.1f]\n",
            g$Within_pct, g$Within_low, g$Within_high))
cat(sprintf("M6:            %.1f%% within OL10-OL100 [%.1f, %.1f]\n",
            m6$Within_pct, m6$Within_low, m6$Within_high))
cat(sprintf("M6 - global:   %+.1f pp [%.1f, %.1f]\n",
            d$d_Within_pp, d$d_Within_pp_low, d$d_Within_pp_high))
cat(sprintf("Global -> M6 mean-distance reduction: %.2f d [%.2f, %.2f]\n",
            d$d_Mean_abs_distance, d$d_Mean_abs_distance_low, d$d_Mean_abs_distance_high))
cat(sprintf("Global -> M6 RMSE-distance reduction: %.2f d [%.2f, %.2f]\n",
            d$d_RMSE_distance, d$d_RMSE_distance_low, d$d_RMSE_distance_high))

cat("\nOutput directory:\n", OUT_DIR, "\n", sep = "")
cat("Analysis completed successfully.\n")

# ==============================================================================
# END
# ==============================================================================
