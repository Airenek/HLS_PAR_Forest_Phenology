# ============================================================
# Pre-extract Copernicus HR-VPP phenology at validation sites
#
# Purpose:
#   Read the large HR-VPP rasters only once and cache the extracted
#   30 m-footprint means in a compact CSV. Subsequent validation runs
#   should read this CSV instead of reopening the rasters.
#
# Output:
#   final_manuscript_stuff/data/raw_inputs/hrvpp_validation_cache_v2.csv
#
# Notes:
#   - Uses the same 30 m UTM reference cells as the validation workflow.
#   - Shared coordinates are extracted only once; species duplication is
#     performed later in the validation script.
#   - No HR-VPP QFLAG screening is applied.
# ============================================================

library(tidyverse)
library(data.table)
library(sf)
library(terra)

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
RAW_INPUT_DIR <- file.path(BASE_DIR, "data", "raw_inputs")
COORDS_FILE <- file.path(RAW_INPUT_DIR, "PEP725", "coords.csv")
if (!file.exists(COORDS_FILE)) COORDS_FILE <- file.path(RAW_INPUT_DIR, "coords.csv")
if (!file.exists(COORDS_FILE)) COORDS_FILE <- file.path(RAW_INPUT_DIR, "coords_v2.csv")

# Set this to the directory containing Copernicus HR-VPP raster VPP files
HRVPP_DIR <- Sys.getenv("HRVPP_DIR", file.path(BASE_DIR, "data", "raw_inputs", "hrvpp_rasters"))
OUT_FILE <- file.path(RAW_INPUT_DIR, "hrvpp_validation_cache.csv")

HRVPP_YEARS <- 2017:2024
PHASES <- c("SOS", "EOS")

dir.create(RAW_INPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 2. HELPERS
# ============================================================

assert_columns <- function(df, required, object_name) {
  missing_cols <- setdiff(required, names(df))
  if (length(missing_cols) > 0) {
    stop(object_name, " is missing required columns: ", paste(missing_cols, collapse = ", "))
  }
}

assert_unique <- function(df, keys, object_name) {
  dup <- df %>% count(across(all_of(keys)), name = "n") %>% filter(n > 1)
  if (nrow(dup) > 0) {
    print(dup, n = min(50, nrow(dup)))
    stop(object_name, " is not unique by: ", paste(keys, collapse = " x "))
  }
}

make_30m_cells <- function(coords) {
  geometries <- lapply(seq_len(nrow(coords)), function(i) {
    x0 <- coords$x_min_30m[i]
    y0 <- coords$y_min_30m[i]
    xy <- matrix(
      c(x0, y0,
        x0 + 30, y0,
        x0 + 30, y0 + 30,
        x0, y0 + 30,
        x0, y0),
      ncol = 2, byrow = TRUE
    )
    st_polygon(list(xy))
  })

  st_sf(
    coord_id = coords$coord_id,
    geometry = st_sfc(geometries, crs = 32632)
  )
}

extract_hrvpp_block <- function(coords, year, phase) {
  phase_lower <- str_to_lower(phase)
  raster_path <- file.path(HRVPP_DIR, sprintf("hrvpp_%s_%d.tif", phase_lower, year))

  if (!file.exists(raster_path)) stop("HR-VPP raster not found: ", raster_path)
  if (nrow(coords) == 0) return(tibble())

  cat(sprintf("Extracting HR-VPP %s %d for %d coordinate(s)... ", phase, year, nrow(coords)))
  t0 <- proc.time()[[3]]

  vpp_raster <- terra::rast(raster_path)
  if (terra::nlyr(vpp_raster) != 1) {
    stop("Expected one HR-VPP layer, found ", terra::nlyr(vpp_raster), ": ", raster_path)
  }

  cells_sf <- make_30m_cells(coords)
  cells <- terra::vect(cells_sf)
  if (!terra::same.crs(cells, vpp_raster)) {
    cells <- terra::project(cells, terra::crs(vpp_raster))
  }

  extracted <- terra::extract(vpp_raster, cells, fun = mean, na.rm = TRUE)
  value_col <- setdiff(names(extracted), "ID")
  if (length(value_col) != 1) {
    stop("Could not identify one HR-VPP value column in: ", raster_path)
  }

  values <- rep(NA_real_, nrow(coords))
  values[extracted$ID] <- extracted[[value_col]]
  values[is.nan(values)] <- NA_real_

  # Local HR-VPP mosaics encode dates as (year - 2000) * 1000 + DOY.
  doy <- values - ((year - 2000) * 1000)
  doy[!is.finite(doy) | doy < 1 | doy > 366] <- NA_real_

  out <- coords %>%
    transmute(
      Název, Indikativ, Longitude, Latitude, coord_id, pixel_id_30m,
      year = as.integer(year), Phase = phase, VPP = doy
    )

  cat(sprintf("done in %.1f s (valid: %d/%d)\n", proc.time()[[3]] - t0, sum(is.finite(out$VPP)), nrow(out)))
  out
}

# ============================================================
# 3. PREPARE CURRENT VALIDATION COORDINATES
# ============================================================

if (!file.exists(COORDS_FILE)) stop("Coordinate file not found: ", COORDS_FILE)

coords_raw <- as_tibble(fread(COORDS_FILE)) %>%
  mutate(Druh = str_to_lower(Druh))

assert_columns(
  coords_raw,
  c("Název", "Indikativ", "Druh", "Longitude", "Latitude", "Good"),
  "coords_v2.csv"
)

# Extract for all eligible (Good == TRUE) unique coordinates
coords_good <- coords_raw %>%
  filter(Good == TRUE) %>%
  distinct(Longitude, Latitude, .keep_all = TRUE)

cat("Distinct Good coordinates to extract:", nrow(coords_good), "\n")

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

# ============================================================
# 4. EXTRACT ACROSS ALL YEARS AND PHASES
# ============================================================

all_extracted <- list()
for (yr in HRVPP_YEARS) {
  for (ph in PHASES) {
    all_extracted[[length(all_extracted) + 1]] <- extract_hrvpp_block(coords_good, yr, ph)
  }
}

cache_v2 <- bind_rows(all_extracted) %>%
  arrange(year, Phase, Název, coord_id)

assert_unique(cache_v2, c("coord_id", "year", "Phase"), "HR-VPP cache v2")

expected_n <- nrow(coords_good) * length(HRVPP_YEARS) * length(PHASES)
if (nrow(cache_v2) != expected_n) {
  stop("HR-VPP cache incomplete: expected ", expected_n, " rows, found ", nrow(cache_v2), ".")
}

fwrite(cache_v2, OUT_FILE)

cat("\n=== HR-VPP CACHE COMPLETE ===\n")
cat("File: ", OUT_FILE, "\n", sep = "")
cat("Rows: ", nrow(cache_v2), "\n", sep = "")
cat("Finite HR-VPP values: ", sum(is.finite(cache_v2$VPP)), "/", nrow(cache_v2), "\n", sep = "")
