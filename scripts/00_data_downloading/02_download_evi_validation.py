"""
PROVENANCE / DATA-ACQUISITION SCRIPT (Google Earth Engine HLS v2.0 - CHMI Ground Sites)

Documents the exact Earth Engine extraction used to generate HLS_EVI_validation.csv from
restricted CHMI phenological station coordinates (data/raw_inputs/coords.csv).
"""

import os
import ee
import time
import logging
import pandas as pd
from datetime import datetime

# -----------------------------
# Setup logging directory & handler
# -----------------------------
repo_root = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
logs_dir = os.path.join(repo_root, "logs")
os.makedirs(logs_dir, exist_ok=True)
log_file_path = os.path.join(logs_dir, "gee_export_validation.log")

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s]: %(message)s',
    handlers=[
        logging.FileHandler(log_file_path, mode='a', encoding='utf-8'),
        logging.StreamHandler()
    ]
)

# Initialize Earth Engine (assumes auth is already set up)
gee_project = os.environ.get('GEE_PROJECT', '').strip()
ee.Initialize(project=gee_project) if gee_project else ee.Initialize()

# -----------------------------
# 1. Load validation points (coords_v2)
# -----------------------------
# We load coords_v2.csv directly from the raw_inputs directory
coords_csv_path = os.path.join(repo_root, "data", "raw_inputs", "coords.csv")

if not os.path.exists(coords_csv_path):
    raise FileNotFoundError(f"Required coordinate file not found: {coords_csv_path}")

logging.info(f"Loading coordinates from: {coords_csv_path}")
df_coords = pd.read_csv(coords_csv_path)

# Build Earth Engine FeatureCollection from all coordinates
features = []
for _, row in df_coords.iterrows():
    lon = float(row['Longitude'])
    lat = float(row['Latitude'])
    geom = ee.Geometry.Point([lon, lat])
    feat = ee.Feature(geom, {
        'Název': str(row['Název']),
        'Indikativ': str(row['Indikativ']),
        'Druh': str(row['Druh']),
        'Good': bool(row['Good'])
    })
    features.append(feat)

pheno_validation = ee.FeatureCollection(features)
logging.info(f"Initialized FeatureCollection with {len(features)} validation coordinates.")

# -----------------------------
# 2. Define date range (2017 through April 2026 inclusive)
# -----------------------------
start_str = '2017-01-01'
end_str   = '2026-05-01'  # '2026-05-01' makes GEE filterDate include all of April 30, 2026

logging.info(f"Fetching HLS EVI validation data from {start_str} to {end_str}")

# -----------------------------
# 3. Load HLS collections
# -----------------------------
HLSS30 = (ee.ImageCollection("NASA/HLS/HLSS30/v002")
          .filterDate(start_str, end_str)
          .filterBounds(pheno_validation))

HLSL30 = (ee.ImageCollection("NASA/HLS/HLSL30/v002")
          .filterDate(start_str, end_str)
          .filterBounds(pheno_validation))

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
# 8. Sample EVI at each validation point over time
# -----------------------------
def extract_time_series(feature):
    geometry = feature.geometry()
    site = feature.get('Název')
    species = feature.get('Druh')
    good = feature.get('Good')

    ts = processed_HLS.map(lambda image: ee.Feature(None, {
        'site': site,
        'species': species,
        'Good': good,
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


time_series = pheno_validation.map(extract_time_series).flatten()
time_series = time_series.filter(ee.Filter.notNull(['EVI']))

# -----------------------------
# 9. Export table to Google Drive
# -----------------------------
export_filename = f"HLS_EVI_validation_v2_{datetime.utcnow().date().strftime('%Y%m%d')}"
task = ee.batch.Export.table.toDrive(
    collection=time_series,
    description=export_filename,
    folder='hls_par_validation',
    fileNamePrefix=export_filename,
    fileFormat='CSV',
    selectors=['site', 'species', 'Good', 'date', 'platform', 'image_id', 'EVI']
)

logging.info(f"Prepared export task: {export_filename}")
logging.info(f"Output columns: ['site', 'species', 'Good', 'date', 'platform', 'image_id', 'EVI']")
logging.info(f"Destination Google Drive folder: 'CESNET Phenology'")

# To launch export, uncomment task.start() and the monitoring block below:
# task.start()
# logging.info(f"Started export task: {export_filename}")
#
# logging.info("Monitoring task... (checking every 2 minutes)")
# while task.active():
#     logging.info(f"Task status: {task.status()['state']}")
#     time.sleep(120)
#
# status = task.status()
# if status['state'] == 'COMPLETED':
#     logging.info("Export task completed successfully.")
# else:
#     logging.error("Export task failed or was cancelled.")
#     logging.error(f"Final status: {status['state']}")
#     if 'error_message' in status:
#         logging.error(f"Error: {status['error_message']}")
