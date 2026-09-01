# ==============================================================================
# Copernicus HR-VPP Downloader via openEO API
#
# Description:
#   Connects to the Copernicus Data Space Ecosystem (CDSE) openEO endpoint to
#   retrieve 10 m High-Resolution Vegetation Phenology and Productivity (HR-VPP)
#   raster tiles (SOSD and EOSD) for the study region.
#
# Prerequisites:
#   1. Install openEO R client: install.packages(c("openeo", "sf", "tidyverse"))
#   2. Register a free CDSE account at: https://dataspace.copernicus.eu/
#   3. Run openEO login interactively once to authenticate: login()
# ==============================================================================

library(tidyverse)
library(openeo)
library(sf)

# -----------------------------
# 1. Paths & Configuration
# -----------------------------
get_repo_root <- function() {
  if (dir.exists("scripts")) return(getwd())
  if (dir.exists("../scripts")) return(normalizePath(".."))
  if (dir.exists("../../scripts")) return(normalizePath("../.."))
  return(getwd())
}

BASE_DIR <- get_repo_root()
OUT_DIR  <- Sys.getenv("HRVPP_DIR", file.path(BASE_DIR, "data", "raw_inputs", "hrvpp_rasters"))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Study area: Czech Republic bounding box in WGS84 (EPSG:4326)
# Alternatively, transform to UTM 33N (EPSG:32633)
czechia_bbox_wgs84 <- list(
  west  = 12.09,
  south = 48.55,
  east  = 18.86,
  north = 51.06,
  crs   = 4326
)

# Target Years and Phenophase Bands
TARGET_YEARS <- 2017:2024
BANDS <- c("SOSD", "EOSD")

# -----------------------------
# 2. Connect to CDSE openEO
# -----------------------------
con <- connect(
  host    = "https://openeo.dataspace.copernicus.eu/openeo/1.2",
  version = "1.2.0"
)

# Interactive authentication (opens browser or prompts for CDSE credentials)
login()

p <- processes(con)

# -----------------------------
# 3. Submit Batch Jobs per Year & Band
# -----------------------------
for (yr in TARGET_YEARS) {
  for (b in BANDS) {
    t_start <- sprintf("%d-01-01", yr)
    t_end   <- sprintf("%d-01-01", yr + 1)
    job_title <- sprintf("Czechia_HRVPP_%s_%d", b, yr)
    
    cat(sprintf("Configuring openEO job: %s...\n", job_title))
    
    cube <- p$load_collection(
      id              = "COPERNICUS_VEGETATION_PHENOLOGY_PRODUCTIVITY_10M_SEASON1",
      spatial_extent  = czechia_bbox_wgs84,
      temporal_extent = c(t_start, t_end),
      bands           = c(b)
    )
    
    job <- create_job(
      graph      = cube,
      title      = job_title,
      out_format = "GTiff",
      con        = con
    )
    
    job <- start_job(
      job = job,
      con = con
    )
    
    cat(sprintf("  -> Job started! ID: %s\n", job$id))
  }
}

cat("\nAll openEO HR-VPP extraction jobs submitted successfully.\n")
cat("Track job status at: https://dataspace.copernicus.eu/ (openEO dashboard)\n")
cat(sprintf("Download completed GeoTIFFs to: %s\n", OUT_DIR))
