"""
PROVENANCE / DATA-ACQUISITION SCRIPT (Google Earth Engine HLS v2.0 - Calibration Sites)

Documents the exact Google Earth Engine extraction used to generate HLS_EVI_sites_all.csv.
Re-running queries live NASA/HLS/HLSS30/v002 and NASA/HLS/HLSL30/v002 archives and will
produce a new export snapshot rather than modifying the frozen Zenodo v2 derived dataset.
Set optional environment variables GEE_PROJECT and GEE_DENDRONET_ASSET, or place
data/raw_inputs/DendroNetwork_plot_list.csv in the repository to construct points locally.
"""

import os
import ee
import time
import logging
from datetime import datetime

# -----------------------------
# Setup logging directory & handler
# -----------------------------
repo_root = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
logs_dir = os.path.join(repo_root, "logs")
os.makedirs(logs_dir, exist_ok=True)
log_file_path = os.path.join(logs_dir, "gee_export_calibration.log")

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s]: %(message)s',
    handlers=[
        logging.FileHandler(log_file_path, mode='a', encoding='utf-8'),
        logging.StreamHandler()
    ]
)

# -----------------------------
# Initialize Earth Engine
# -----------------------------
gee_project = os.environ.get('GEE_PROJECT', '').strip()
try:
    if gee_project:
        ee.Initialize(project=gee_project)
        logging.info(f"Earth Engine initialized with project '{gee_project}'.")
    else:
        ee.Initialize()
        logging.info("Earth Engine initialized with default credentials.")
except Exception as err:
    raise RuntimeError("Earth Engine initialization failed. Authenticate via 'earthengine authenticate' and set GEE_PROJECT if required.") from err

# -----------------------------
# 1. Load calibration points
# -----------------------------
gee_asset = os.environ.get("GEE_DENDRONET_ASSET", "").strip()
if gee_asset:
    dendronet_PAR = ee.FeatureCollection(gee_asset)
else:
    import pandas as pd
    meta_path = os.path.join(repo_root, "data", "raw_inputs", "DendroNetwork_plot_list.csv")
    if not os.path.exists(meta_path):
        meta_path = os.path.join(repo_root, "demo_data", "raw_inputs", "DendroNetwork_plot_list.csv")
    sep = ";" if ";" in open(meta_path, encoding="utf-8-sig").readline() else ","
    df_meta = pd.read_csv(meta_path, sep=sep)
    id_col = "plot_ID" if "plot_ID" in df_meta.columns else "Site"
    feats = [ee.Feature(ee.Geometry.Point([float(r["longitude"]), float(r["latitude"])]), {"plot_ID": int(r[id_col])}) for _, r in df_meta.iterrows()]
    dendronet_PAR = ee.FeatureCollection(feats)

# -----------------------------
# 2. Define date range (2017 through April 2026 inclusive)
# -----------------------------
start_str = '2017-01-01'
end_str   = '2026-05-01'  # '2026-05-01' makes GEE filterDate include all of April 30, 2026

logging.info(f"Fetching HLS EVI calibration data from {start_str} to {end_str}")

# -----------------------------
# 3. Load HLS collections
# -----------------------------
HLSS30 = (ee.ImageCollection("NASA/HLS/HLSS30/v002")
          .filterDate(start_str, end_str)
          .filterBounds(dendronet_PAR))

HLSL30 = (ee.ImageCollection("NASA/HLS/HLSL30/v002")
          .filterDate(start_str, end_str)
          .filterBounds(dendronet_PAR))

# -----------------------------
# 4. Rename bands consistently (Using Sentinel-2 B8A narrow NIR)
# -----------------------------
def rename_s2(image):
    # Map B8A (narrow NIR, 865 nm) to common NIR band B5
    return (image.select(['B2', 'B3', 'B4', 'B8A', 'B11', 'B12', 'Fmask'],
                         ['B2', 'B3', 'B4', 'B5',  'B6',  'B7',  'Fmask'])
            .copyProperties(image, image.propertyNames())
            .set('platform', 'S30'))


def rename_l8(image):
    # Landsat-8/9 B5 is already the narrow NIR band (865 nm)
    return (image.select(['B2', 'B3', 'B4', 'B5', 'B6', 'B7', 'Fmask'])
            .copyProperties(image, image.propertyNames())
            .set('platform', 'L30'))


s2_renamed = HLSS30.map(rename_s2)
l8_renamed = HLSL30.map(rename_l8)

merged_HLS = s2_renamed.merge(l8_renamed)

# -----------------------------
# 5. Define Fmask-based QA masking
# -----------------------------
def mask_HLS(image):
    fmask = image.select('Fmask')
    mask = (fmask.bitwiseAnd(1 << 1).eq(0)    # Cloud
            .And(fmask.bitwiseAnd(1 << 3).eq(0))  # Cloud shadow
            .And(fmask.bitwiseAnd(1 << 4).eq(0))  # Snow/ice
            .And(fmask.bitwiseAnd(1 << 5).eq(0))) # Water
    return image.updateMask(mask)

# -----------------------------
# 6. Compute EVI (Original formula)
# -----------------------------
def add_EVI(image):
    evi = image.expression(
        '2.5 * ((B5 - B4) / (B5 + 6 * B4 - 7.5 * B2 + 1))',
        {
            'B5': image.select('B5'),  # NIR (S2: B8A, L8/9: B5)
            'B4': image.select('B4'),  # RED (B4)
            'B2': image.select('B2')   # BLUE (B2)
        }
    ).rename('EVI')
    return image.addBands(evi)

# -----------------------------
# 7. Process merged collection
# -----------------------------
processed_HLS = (merged_HLS
                 .map(mask_HLS)
                 .map(add_EVI)
                 .select('EVI')
                 .sort('system:time_start'))

# -----------------------------
# 8. Sample EVI at each calibration point over time
# -----------------------------
def extract_time_series(feature):
    geometry = feature.geometry()
    point_id = feature.get('plot_ID')  # Unique identifier for the calibration plot

    ts = processed_HLS.map(lambda image: ee.Feature(None, {
        'point_id': point_id,
        'date': image.date().format('YYYY-MM-dd'),
        'platform': image.get('platform'),
        'image_id': image.get('system:index'),
        'EVI': image.reduceRegion(
            reducer=ee.Reducer.mean(),
            geometry=geometry,
            scale=30,
            maxPixels=1e9
        ).get('EVI')
    }))

    return ts


time_series = dendronet_PAR.map(extract_time_series).flatten()
time_series = time_series.filter(ee.Filter.notNull(['EVI']))

# -----------------------------
# 9. Export table to Personal Google Drive
# -----------------------------
export_filename = f"HLS_EVI_sites_2017_202604_{datetime.utcnow().date().strftime('%Y%m%d')}"
task = ee.batch.Export.table.toDrive(
    collection=time_series,
    description=export_filename,
    folder='sites',  # Creates/uses folder 'sites' in your personal Google Drive
    fileNamePrefix=export_filename,
    fileFormat='CSV',
    selectors=['point_id', 'date', 'platform', 'image_id', 'EVI']
)

logging.info(f"Starting export task: {export_filename}")
task.start()

logging.info("Monitoring export task on Earth Engine... (checking every 2 minutes)")
while task.active():
    logging.info(f"Task status: {task.status()['state']}")
    time.sleep(120)

status = task.status()
if status['state'] == 'COMPLETED':
    logging.info("Export task completed successfully. File is ready in your Google Drive 'sites' folder.")
else:
    logging.error("Export task failed or was cancelled.")
    logging.error(f"Final status: {status['state']}")
    if 'error_message' in status:
        logging.error(f"Error: {status['error_message']}")
