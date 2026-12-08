"""
PROVENANCE / DATA-ACQUISITION SCRIPT: CAMS Solar Surface Radiation Downloader (Copernicus Atmosphere Monitoring Service)

This script queries the Copernicus Atmosphere Data Store (ADS / CDS API) to retrieve
daily surface solar irradiation (global horizontal irradiance, GHI) time series for all
calibration forest plots listed in DendroNetwork_plot_list.csv.

Prerequisites:
  1. Install cdsapi: pip install cdsapi
  2. Configure your CDS/ADS API key in ~/.cdsapirc as documented at:
     https://ads.atmosphere.copernicus.eu/api-how-to
"""

import os
import sys
import logging
from datetime import datetime
import pandas as pd

# -----------------------------
# 1. Resolve paths
# -----------------------------
script_dir = os.path.dirname(os.path.abspath(__file__))
repo_root = os.path.abspath(os.path.join(script_dir, "..", ".."))
raw_inputs_dir = os.path.join(repo_root, "data", "raw_inputs")
plot_list_path = os.path.join(raw_inputs_dir, "DendroNetwork_plot_list.csv")
out_dir = os.path.join(raw_inputs_dir, "irradiation")
logs_dir = os.path.join(repo_root, "logs")

os.makedirs(out_dir, exist_ok=True)
os.makedirs(logs_dir, exist_ok=True)

# -----------------------------
# 2. Setup logging
# -----------------------------
log_file = os.path.join(logs_dir, "cams_irradiation_download.log")
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s]: %(message)s",
    handlers=[
        logging.FileHandler(log_file, mode="a", encoding="utf-8"),
        logging.StreamHandler(sys.stdout),
    ],
)

# -----------------------------
# 3. Load plot metadata
# -----------------------------
if not os.path.exists(plot_list_path):
    # Fallback check
    plot_list_path = os.path.join(repo_root, "demo_data", "raw_inputs", "DendroNetwork_plot_list.csv")

if not os.path.exists(plot_list_path):
    raise FileNotFoundError(f"Plot list metadata not found at: {plot_list_path}")

logging.info(f"Loading plot metadata from: {plot_list_path}")
try:
    params_df = pd.read_csv(plot_list_path, sep=";")
    if "longitude" not in params_df.columns and "plot_name" not in params_df.columns:
        params_df = pd.read_csv(plot_list_path, sep=",")
except Exception:
    params_df = pd.read_csv(plot_list_path, sep=",")

# Standardize column names to lowercase
params_df.columns = [c.strip().lower() for c in params_df.columns]

# Filter plots with PAR sensors if column exists
if "phenology_par" in params_df.columns:
    filtered_df = params_df[params_df["phenology_par"].astype(str).str.lower() == "yes"]
else:
    filtered_df = params_df

logging.info(f"Found {len(filtered_df)} target plots for CAMS irradiation retrieval.")

# -----------------------------
# 4. Initialize CDS client & download
# -----------------------------
try:
    import cdsapi
    client = cdsapi.Client()
except Exception as e:
    logging.error(f"Failed to initialize cdsapi Client: {e}")
    logging.error("Ensure 'cdsapi' is installed (pip install cdsapi) and ~/.cdsapirc is configured with your API key.")
    sys.exit(1)

start_date = os.environ.get("CAMS_START_DATE", "2023-01-01")
end_date = os.environ.get("CAMS_END_DATE", "2025-12-31")

for idx, row in filtered_df.iterrows():
    lon = float(row.get("longitude", row.get("lon")))
    lat = float(row.get("latitude", row.get("lat")))
    alt = float(row.get("altitude", row.get("elevation", 0)))
    plot_name = str(row.get("plot_name", row.get("site", f"plot_{idx}"))).strip()

    out_file = os.path.join(out_dir, f"{plot_name}.csv")
    
    if os.path.exists(out_file) and os.path.getsize(out_file) > 1000:
        logging.info(f"[{plot_name}] File already exists ({os.path.getsize(out_file)} bytes), skipping.")
        continue

    logging.info(f"[{plot_name}] Downloading CAMS solar radiation for ({lon:.4f}, {lat:.4f}, alt: {alt}m)...")
    
    request = {
        "sky_type": "observed_cloud",
        "location": {"longitude": lon, "latitude": lat},
        "altitude": alt,
        "date": [f"{start_date}/{end_date}"],
        "time_step": "1day",
        "time_reference": "universal_time",
        "format": "csv",
    }

    try:
        client.retrieve("cams-solar-radiation-timeseries", request).download(out_file)
        logging.info(f"[{plot_name}] Successfully saved to: {out_file}")
    except Exception as err:
        logging.error(f"[{plot_name}] Download failed: {err}")

logging.info("CAMS solar surface irradiation download process completed.")
