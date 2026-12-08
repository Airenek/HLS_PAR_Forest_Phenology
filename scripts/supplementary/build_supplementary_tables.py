"""Build publication-ready supplementary tables S1-S9 (CSV, DOCX, XLSX).

Strictly reads from frozen v2.0-results-frozen outputs in publication_workflow/
without modifying any existing frozen file or rerunning analytical pipelines.
"""

from __future__ import annotations

import csv
import os
import zipfile
from collections import Counter
from dataclasses import dataclass, field
from typing import Any

from lxml import etree
import openpyxl
from openpyxl.styles import Alignment, Border, Font, Side
from openpyxl.utils import get_column_letter

import argparse
ROOT = os.environ.get("HLS_PAR_WORKFLOW_ROOT", os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
OUT_DIR = os.path.join(ROOT, "supplementary_publication")
TABLES_DIR = os.path.join(OUT_DIR, "tables")
SCRIPTS_DIR = os.path.join(OUT_DIR, "scripts")
TEMPLATE_DOCX = os.environ.get("HLS_PAR_TEMPLATE_DOCX", "")

W_NS = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
R_NS = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
XML_NS = "http://www.w3.org/XML/1998/namespace"
W = f"{{{W_NS}}}"
XML = f"{{{XML_NS}}}"


def read_csv(rel_path: str, delimiter: str = ",") -> list[dict[str, str]]:
    path = os.path.join(ROOT, rel_path)
    with open(path, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def write_csv(filename: str, fieldnames: list[str], rows: list[dict[str, Any]]) -> str:
    path = os.path.join(TABLES_DIR, filename)
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fieldnames})
    return path


def fmt_num(val: Any, dec: int = 2, signed: bool = False) -> str:
    if val is None or val == "" or str(val).upper() == "NA":
        return "—"
    v = float(val)
    if abs(v) < 0.5 * (10 ** (-dec)):
        v = 0.0
    if signed:
        return f"{v:+.{dec}f}" if v != 0 else f"0.{''.join(['0']*dec)}" if dec > 0 else "0"
    return f"{v:.{dec}f}"


def fmt_ci(val: Any, lo: Any, hi: Any, dec: int = 2, signed: bool = False) -> str:
    if val in (None, "", "NA") or lo in (None, "", "NA") or hi in (None, "", "NA"):
        return "—"
    return f"{fmt_num(val, dec, signed)} [{fmt_num(lo, dec, signed)}, {fmt_num(hi, dec, signed)}]"


def fmt_p(val: Any) -> str:
    if val in (None, "", "NA"):
        return "—"
    v = float(val)
    if v < 0.001:
        return "< 0.001"
    return f"{v:.3f}"


# ---------------------------------------------------------------------------
# Table Specification Data Structures
# ---------------------------------------------------------------------------
@dataclass
class TableBlock:
    """Represents a formatted table grid (either single or panel)."""
    headers: list[str]
    rows: list[list[str]]
    col_widths_in: list[float]
    alignments: list[str]  # 'left', 'right', 'center'
    panel_title: str | None = None
    bold_rows: set[int] = field(default_factory=set)
    section_rows: set[int] = field(default_factory=set)  # rows spanning or acting as group header
    page_break_before: bool = False


@dataclass
class TableSpec:
    table_id: str
    section_label: str
    title: str
    csv_filename: str
    docx_filename: str
    sheet_name: str
    landscape: bool
    caption: str
    notes: list[str]
    csv_fields: list[str]
    csv_rows: list[dict[str, Any]]
    blocks: list[TableBlock]
    page_break_before: bool = False


# ---------------------------------------------------------------------------
# Build Individual Table Contents Strictly From Frozen Sources
# ---------------------------------------------------------------------------
def build_table_s1() -> TableSpec:
    plot_list = read_csv("data/raw_inputs/DendroNetwork_plot_list.csv", delimiter=";")
    paired = read_csv("data/analysis/all_paired_records.csv")
    qa2 = read_csv("data/analysis/qa2_records.csv")

    paired_sites = sorted({r["Site"] for r in paired}, key=int)
    plot_meta = {r["plot_ID"]: r for r in plot_list}
    s1_path = os.path.join(ROOT, "tables", "supporting", "table_S1_site_characteristics.csv")
    if os.path.exists(s1_path):
        s1_raw = read_csv("tables/supporting/table_S1_site_characteristics.csv")
    else:
        s1_raw = []
        for sid in paired_sites:
            m = plot_meta[sid]
            s1_raw.append({
                "Site_ID": sid,
                "Species_group": "Beech" if m["spp_abb"] == "BE" else "Oak",
                "Latitude_N": m["latitude"],
                "Longitude_E": m["longitude"],
                "Elevation_m_asl": m["altitude"],
                "Recorded_stand_age_years": m["age"],
                "Slope_deg": m["slope"],
                "Aspect_deg": m["aspect"],
            })

    s1_sites = sorted({r["Site_ID"] for r in s1_raw}, key=int)
    assert s1_sites == paired_sites, f"Mismatch S1 vs paired: {s1_sites} != {paired_sites}"
    assert len(s1_raw) == 30, f"Expected 30 plots, got {len(s1_raw)}"
    sp_counts = Counter(r["Species_group"] for r in s1_raw)
    assert sp_counts == {"Beech": 16, "Oak": 14}, f"Unexpected species counts: {sp_counts}"

    qa2_sos_counts = Counter(r["Site"] for r in qa2 if r["phase"] == "SOS")
    qa2_eos_counts = Counter(r["Site"] for r in qa2 if r["phase"] == "EOS")
    assert len(qa2_sos_counts) == 30
    assert len(qa2_eos_counts) == 29
    assert qa2_eos_counts.get("67", 0) == 0

    csv_fields = [
        "Site_ID", "Species_group", "Latitude_N", "Longitude_E",
        "Elevation_m_asl", "Recorded_stand_age_years", "Slope_deg", "Aspect_deg",
        "GPS_status_flag", "SOS_QA2_years", "EOS_QA2_years",
    ]
    csv_rows = []
    tbl_rows = []
    for r in sorted(s1_raw, key=lambda x: int(x["Site_ID"])):
        sid = r["Site_ID"]
        meta = plot_meta[sid]
        gps = meta["GPS_status"].strip()
        gps_flag = "Missing" if gps == "" else gps
        sos_n = qa2_sos_counts.get(sid, 0)
        eos_n = qa2_eos_counts.get(sid, 0)
        lat = round(float(r["Latitude_N"]), 4)
        lon = round(float(r["Longitude_E"]), 4)
        elev = round(float(r["Elevation_m_asl"]), 1)
        age = int(float(r["Recorded_stand_age_years"]))
        slope = round(float(r["Slope_deg"]), 1)
        aspect = round(float(r["Aspect_deg"]), 1)

        csv_rows.append({
            "Site_ID": sid,
            "Species_group": r["Species_group"],
            "Latitude_N": f"{lat:.4f}",
            "Longitude_E": f"{lon:.4f}",
            "Elevation_m_asl": f"{elev:.1f}",
            "Recorded_stand_age_years": age,
            "Slope_deg": f"{slope:.1f}",
            "Aspect_deg": f"{aspect:.1f}",
            "GPS_status_flag": gps_flag,
            "SOS_QA2_years": sos_n,
            "EOS_QA2_years": eos_n,
        })
        site_disp = f"{sid}*" if gps_flag == "Missing" else (f"{sid}†" if gps_flag == "Float" else sid)
        tbl_rows.append([
            site_disp,
            r["Species_group"],
            f"{lat:.4f}",
            f"{lon:.4f}",
            f"{elev:.1f}",
            str(age),
            f"{slope:.1f}",
            f"{aspect:.1f}",
            str(sos_n),
            str(eos_n),
        ])

    block = TableBlock(
        headers=[
            "Site ID", "Species group", "Latitude (°N)", "Longitude (°E)",
            "Elevation (m a.s.l.)", "Stand age (yr)", "Slope (°)", "Aspect (°)",
            "SOS QA2 (yr)", "EOS QA2 (yr)",
        ],
        rows=tbl_rows,
        col_widths_in=[0.56, 0.72, 0.78, 0.78, 0.76, 0.68, 0.56, 0.62, 0.62, 0.62],
        alignments=["center", "left", "right", "right", "right", "right", "right", "right", "center", "center"],
    )

    return TableSpec(
        table_id="Table S1",
        section_label="S1. Study sites, signal reconstruction and quality assessment",
        title="Geographical and stand characteristics of the 30 DendroNetwork study plots",
        csv_filename="Table_S1_site_characteristics.csv",
        docx_filename="Table_S1_site_characteristics.docx",
        sheet_name="Table S1",
        landscape=False,
        caption=(
            "Table S1. Geographical and stand characteristics of the 30 DendroNetwork forest monitoring plots "
            "contributing paired HLS EVI and below-canopy PAR observations (2023–2025; 16 Beech, 14 Oak)."
        ),
        notes=[
            "Plot inclusion: Of the 33 PAR-equipped DendroNetwork plots monitored for below-canopy radiation, Sites 81 and 83 lacked usable below-canopy PAR series during 2023–2025 and Site 85 (European larch, Larix decidua) was excluded by broadleaf species eligibility, leaving 30 plots (85 paired site-years; Table 1). All 30 plots contribute to SOS joint QA2 analyses (n = 76 site-years); Site 67 (Oak) contributes no EOS joint QA2 observations (EOS joint QA2 n = 66 across 29 sites).",
            "Taxonomy note: Species group labels reflect DendroNetwork stand classification (Beech: Fagus sylvatica L.; Oak: Quercus spp.). Oak plots are not assumed to represent Quercus robur exclusively.",
            "Stand age note: Recorded stand ages derive from heterogeneous plot inventory tables and expert estimates without a uniform reference measurement year.",
            "Coordinate metadata flags: * indicates missing GPS_status metadata (Sites 27, 31, 64, 72, 80, 90); † indicates GPS_status recorded as 'Float' (Sites 75, 76).",
        ],
        csv_fields=csv_fields,
        csv_rows=csv_rows,
        blocks=[block],
    )


def build_table_s2() -> TableSpec:
    # Verify key parameter manifest constants directly
    manifest_rel = (
        "parameter_manifest.csv"
        if os.path.exists(os.path.join(ROOT, "parameter_manifest.csv"))
        else "documentation/PARAMETER_MANIFEST.csv"
    )
    manifest = {r["parameter_name"]: r["value"] for r in read_csv(manifest_rel)}
    assert manifest["CSI_THRESHOLD"] == "0.20"
    assert manifest["LONGTERM_WHITTAKER_LAMBDA"] == "10000"
    assert manifest["TARGET_WHITTAKER_LAMBDA / WHITTAKER_D"] == "1000 / 2"
    assert manifest["RMSE_WINDOW_DAYS"] == "45"

    rows_data = [
        # Block A
        ("A", "HLS EVI preprocessing and reconstruction", "Satellite collections & bands", "NASA HLS v2.0 (HLSS30 B8A [865 nm], HLSL30 B5); 30 m nominal pixel over 30 x 30 m plots; EVI = 2.5*(NIR - Red)/(NIR + 6*Red - 7.5*Blue + 1)"),
        ("A", "HLS EVI preprocessing and reconstruction", "Fmask quality exclusions", "Exclude bits 1 (cloud), 3 (cloud shadow), 4 (snow/ice), and 5 (water); bits 0 (cirrus), 2 (adjacent cloud/shadow), and 6–7 (aerosol) unmasked"),
        ("A", "HLS EVI preprocessing and reconstruction", "Multiyear screening reference (2017–2022)", "Used solely for outlier screening (not primary extraction): 0 <= EVI <= 1, circular triple-year extension (±366 d), raw Hampel filter (k = min[10, max(3, floor[n/10])], t0 = 2 for n >= 7), daily averaging, weighted 2nd-order Whittaker (lambda = 10,000)"),
        ("A", "HLS EVI preprocessing and reconstruction", "2D Minkowski screening envelope", "Circular elliptical envelope around 2017–2022 reference with temporal semi-axis ±18 d and EVI semi-axis ±0.15"),
        ("A", "HLS EVI preprocessing and reconstruction", "Annual extraction window & aggregation", "Extended temporal extraction window from 1 November (year - 1) to 31 March (year + 1) on continuous DOY; same-day observations averaged"),
        ("A", "HLS EVI preprocessing and reconstruction", "Sequential annual observation filters", "(1) Multiyear Minkowski envelope; (2) local Hampel filter (k = 5 observations half-window, t0 = 2 robust SDs, when n >= 10); (3) local-neighbor spike filter removing extrema > 0.10 EVI from neighbor linear secant over triplet spans <= 35 d"),
        ("A", "HLS EVI preprocessing and reconstruction", "Annual Whittaker reconstruction", "Weighted 2nd-order Whittaker smoother (lambda = 1,000, d = 2) spanning the first to last retained observation within the extended temporal extraction window; w = 1 on retained observation days, w = 0 on missing days; minimum 15 retained observation days"),
        # Block B
        ("B", "Annual EVI reference & phenodate extraction (primary)", "Primary amplitude reference principle", "Year-specific common spring amplitude applied symmetrically to SOS and EOS (independent of 2017–2022 outlier-screening reference)"),
        ("B", "Annual EVI reference & phenodate extraction (primary)", "Pre-spring dormant baseline (B_spring)", "Median fitted EVI within DOY [-30, 75] within ±7 d of a retained observation; fallback window DOY [-60, 90] if < 2 observations in primary window (support count evaluated over DOY [-60, 95])"),
        ("B", "Annual EVI reference & phenodate extraction (primary)", "Early-season vegetation plateau (P_vegetation)", "Median fitted EVI within DOY [145, 195] within ±14 d of a retained observation (support count evaluated on DOY [120, 215]); fallback to full [145, 195] fitted median if < 5 supported days"),
        ("B", "Annual EVI reference & phenodate extraction (primary)", "Annual amplitude & support validity", "P_vegetation - B_spring >= 0.10 EVI; >= 1 pre-spring observation and >= 2 plateau-window observations required for both SOS and EOS"),
        ("B", "Annual EVI reference & phenodate extraction (primary)", "50% threshold & crossing extraction", "Common threshold theta_EVI,50 = B_spring + 0.50 * (P_vegetation - B_spring); SOS: first upward crossing in DOY 60–180; EOS: first downward crossing in DOY 230–330 via linear interpolation between adjacent daily fitted values"),
        # Block C
        ("C", "Below-canopy PAR preprocessing & reconstruction", "DLI integration", "30-min PPFD (umol m^-2 s^-1); internal daily gaps linearly interpolated when >= 2 valid readings/day (leading/trailing gaps unfilled); mean PPFD integrated over 24 h (x 86,400 / 10^6) to DLI (mol m^-2 d^-1)"),
        ("C", "Below-canopy PAR preprocessing & reconstruction", "Incident radiation normalization", "I_incident = all-sky GHI (Wh m^-2 d^-1, CAMS) x 0.0036 x 0.48 x 4.57 (mol m^-2 d^-1); inverted transmission 1 - T_PAR = 1 - DLI / I_incident"),
        ("C", "Below-canopy PAR preprocessing & reconstruction", "Clear-sky index (CSI) & CAMS QC", "CSI = all-sky GHI / clear-sky GHI; days with CSI < 0.20 excluded from smoothing and fitting (CAMS sky-condition reliability flags retained as metadata without filtering)"),
        ("C", "Below-canopy PAR preprocessing & reconstruction", "Rolling median smoothing", "Centered 5-d rolling median requiring >= 3 valid CSI days per window, applied uniformly across the full year"),
        ("C", "Below-canopy PAR preprocessing & reconstruction", "Double-logistic optimization & plausibility", "Minimum 100 smoothed daily points; nonlinear least-squares Levenberg–Marquardt optimization (maxiter = 300), 1 deterministic + 50 uniform random starts (seed = 42), minimum RSS among plausible fits (finite parameters and predictions, t1 < t2, k1,k2 > 0, A1 > 0, A2 < 0, and maximum fitted value <= maximum smoothed fitting observation + 1 signal unit)"),
        ("C", "Below-canopy PAR preprocessing & reconstruction", "Parameter initialization & bounds", "Deterministic start: A1 = ampl, A2 = −ampl, k1 = 0.15 d⁻¹, k2 = 0.15 d⁻¹, t1 = 110, t2 = 280, offset = start_offset (median DOY < 60, fallback 5th percentile); ampl = max − start_offset; bounds: A1 in [0.25, 1.50]*ampl, A2 in [-1.50, -0.25]*ampl, k1,k2 in [0.05, 1.0] d⁻¹, t1 in [50, 180], t2 in [200, 365], offset in start_offset ± 0.20"),
        ("C", "Below-canopy PAR preprocessing & reconstruction", "Seasonal reference & crossing extraction", "Fitted curve evaluated on DOY 1–366 at 0.005 d steps; common P_vegetation = max at t_peak; B_spring = min[1, t_peak], B_autumn = min[t_peak, 366]; season-specific 50% crossing interpolated linearly (fallback to t1/t2)"),
        # Block D
        ("D", "Phenodate quality assessment (QA0–QA2)", "EVI local observation support (point QA)", "Assessed within ±25 d of crossing: >= 1 retained obs both before and after = 2; one side only = 1; none = 0"),
        ("D", "Phenodate quality assessment (QA0–QA2)", "EVI local curve RMSE & tier assignment", "RMSE between retained obs and fitted EVI within ±45 d (min >= 1 obs): <= 0.08 = 2, > 0.08 and <= 0.12 = 1, > 0.12 or missing = 0; final EVI QA = min(point QA, curve QA); fit failure -> 0"),
        ("D", "Phenodate quality assessment (QA0–QA2)", "PAR local observation coverage", "Requires >= 3 CSI-valid daily observations in [t - 30, t) and >= 3 in (t, t + 30] for QA >= 1"),
        ("D", "Phenodate quality assessment (QA0–QA2)", "PAR local curve RMSE (halved window)", "RMSE against unsmoothed CSI-valid (1 - T_PAR) within ±22.5 d (45 d window parameter halved; min >= 3 obs): <= 0.10 = 2, > 0.10 and <= 0.15 = 1, > 0.15 or missing = 0"),
        ("D", "Phenodate quality assessment (QA0–QA2)", "PAR parameter-bound penalties", "Within 2% of permitted parameter range: t1/t2 near bound demotes QA to 0; k1/k2 near bound caps maximum QA at 1; fit failure -> 0"),
    ]

    csv_fields = ["Block", "Processing_component", "Parameter_or_criterion", "Value_or_decision_rule"]
    csv_rows = [
        {
            "Block": b,
            "Processing_component": comp,
            "Parameter_or_criterion": param,
            "Value_or_decision_rule": rule,
        }
        for b, comp, param, rule in rows_data
    ]

    block_titles = {
        "A": "Panel A. HLS EVI preprocessing and reconstruction",
        "B": "Panel B. Annual EVI reference estimation and phenodate extraction (common spring amplitude)",
        "C": "Panel C. Below-canopy PAR preprocessing and reconstruction",
        "D": "Panel D. Phenodate quality assessment (QA0–QA2)",
    }
    blocks = []
    for b_key in ["A", "B", "C", "D"]:
        b_rows = [[comp, param, rule] for b, comp, param, rule in rows_data if b == b_key]
        blocks.append(
            TableBlock(
                panel_title=block_titles[b_key],
                headers=["Processing component", "Parameter or criterion", "Value or decision rule"],
                rows=b_rows,
                col_widths_in=[1.65, 1.75, 3.29],
                alignments=["left", "left", "left"],
            )
        )

    return TableSpec(
        table_id="Table S2",
        section_label="S1. Study sites, signal reconstruction and quality assessment",
        title="Parameters used for signal reconstruction, phenodate extraction and quality assessment",
        csv_filename="Table_S2_methodological_parameters.csv",
        docx_filename="Table_S2_methodological_parameters.docx",
        sheet_name="Table S2",
        landscape=False,
        page_break_before=True,
        caption=(
            "Table S2. Methodological parameters and decision rules for primary HLS EVI (common spring amplitude) "
            "and below-canopy PAR signal reconstruction, 50% amplitude phenodate extraction, and quality assessment (QA0–QA2)."
        ),
        notes=[
            "Screening vs. primary extraction reference: The 2017–2022 HLS EVI multiyear reference is used solely to build the Minkowski outlier-screening envelope (Panel A) and does not set the primary annual phenodate thresholds (Panel B).",
            "Local RMSE windows and ancillary inputs: (1) A 45 d local RMSE window parameter is applied unhalved (±45 d, minimum 1 retained observation) in EVI QA and halved (±22.5 d, minimum 3 CSI-valid observations) in PAR QA. (2) CAMS daily all-sky GHI is used for incident PAR conversion (I_incident) and the CSI numerator, whereas clear-sky GHI serves solely as the CSI denominator; CAMS sky-condition reliability flags are retained without filtering. (3) Pre-spring EVI support counts check DOY [−60, 95] and spring plateau support uses a ±14 d radius around retained observations.",
            "Abbreviations: CSI, clear-sky index; DLI, daily light integral; DOY, day of year; EOS, end of season; EVI, Enhanced Vegetation Index; GHI, global horizontal irradiation; HLS, Harmonized Landsat Sentinel-2; PAR, photosynthetically active radiation; PPFD, photosynthetic photon flux density; QA, quality assessment; RMSE, root mean square error; SOS, start of season.",
        ],
        csv_fields=csv_fields,
        csv_rows=csv_rows,
        blocks=blocks,
    )


def build_table_s3() -> TableSpec:
    defs = read_csv("data/calibration/nested_loso_cv/supplementary/candidate_model_definitions.csv")
    freqs = read_csv("data/calibration/nested_loso_cv/main/selected_model_frequency_qa2.csv")

    freq_map = {(r["phase"], r["selected_model"]): int(r["n_outer_folds"]) for r in freqs}
    assert freq_map[("SOS", "M3")] == 25
    assert freq_map[("EOS", "M3")] == 27
    assert sum(v for (ph, _), v in freq_map.items() if ph == "SOS") == 30
    assert sum(v for (ph, _), v in freq_map.items() if ph == "EOS") == 29

    explicit_structures = {
        "M0": "EVI_c",
        "M1": "EVI_c + Species",
        "M2": "EVI_c + Species + EVI_c x Species",
        "M3": "EVI_c + Elevation_s",
        "M4": "EVI_c + Elevation_s + EVI_c x Elevation_s",
        "M5": "EVI_c + Species + Elevation_s",
        "M6": "EVI_c + Species + Elevation_s + EVI_c x Species",
        "M7": "EVI_c + Species + Elevation_s + Species x Elevation_s",
        "M8": "EVI_c + Species + Elevation_s + EVI_c x Species + EVI_c x Elevation_s + Species x Elevation_s + EVI_c x Species x Elevation_s",
    }

    csv_fields = [
        "Model", "R_formula", "Fixed_effect_structure", "Fixed_effect_coefficients",
        "SOS_selected_folds", "SOS_total_folds", "SOS_pct",
        "EOS_selected_folds", "EOS_total_folds", "EOS_pct",
    ]
    csv_rows = []
    tbl_rows = []
    bold_rows = set()
    for idx, d in enumerate(sorted(defs, key=lambda x: int(x["model_index"]))):
        m = d["model"]
        p_coef = int(d["complexity"])
        sos_n = freq_map[("SOS", m)]
        eos_n = freq_map[("EOS", m)]
        sos_pct = 100.0 * sos_n / 30.0
        eos_pct = 100.0 * eos_n / 29.0
        struct = explicit_structures[m]
        csv_rows.append({
            "Model": m,
            "R_formula": d["formula_text"],
            "Fixed_effect_structure": struct,
            "Fixed_effect_coefficients": p_coef,
            "SOS_selected_folds": sos_n,
            "SOS_total_folds": 30,
            "SOS_pct": f"{sos_pct:.1f}",
            "EOS_selected_folds": eos_n,
            "EOS_total_folds": 29,
            "EOS_pct": f"{eos_pct:.1f}",
        })
        tbl_rows.append([
            m,
            struct,
            str(p_coef),
            f"{sos_n}/30 ({sos_pct:.1f}%)",
            f"{eos_n}/29 ({eos_pct:.1f}%)",
        ])
        if m == "M3":
            bold_rows.add(idx)

    block = TableBlock(
        headers=[
            "Model", "Fixed-effect structure", "Coefficients (p)",
            "Spring (SOS) frequency", "Autumn (EOS) frequency",
        ],
        rows=tbl_rows,
        col_widths_in=[0.65, 3.24, 0.85, 0.98, 0.97],
        alignments=["center", "left", "center", "center", "center"],
        bold_rows=bold_rows,
    )

    return TableSpec(
        table_id="Table S3",
        section_label="S2. Supporting statistical analyses",
        title="Candidate linear mixed-effects models and nested LOSO selection frequencies",
        csv_filename="Table_S3_candidate_models_selection.csv",
        docx_filename="Table_S3_candidate_models_selection.docx",
        sheet_name="Table S3",
        landscape=False,
        page_break_before=True,
        caption=(
            "Table S3. Candidate linear mixed-effects models (M0–M8) for translating HLS EVI50 to below-canopy PAR "
            "phenodates and outer-fold selection frequencies under nested leave-one-site-out (LOSO) cross-validation (joint QA2)."
        ),
        notes=[
            "Model specification: All models include PAR phenodate (y_PAR) as the response and a random site intercept (1 | Site). Additive terms (+) denote main effects; product terms (x) denote interaction terms alongside all lower-order constituent terms. Fixed-effect coefficient count (p) includes the intercept.",
            "Training-fold standardization: Within each inner and outer training fold, EVI_c is mean-centered and Elevation_s is z-standardized using parameters estimated exclusively from the corresponding training observations. Predictions for withheld sites use fixed effects only (random site intercepts set to zero).",
            "Selection rule: Within each outer fold (30 sites for SOS, 29 sites for EOS), candidates achieving complete inner-fold prediction coverage across all training sites and observations (finite inner-CV RMSE with zero failed inner-fold fits; singular random-effect boundary estimates permitted) were fitted by maximum likelihood and ranked by pooled inner RMSE. Among eligible candidates within +0.10 d of the minimum inner RMSE, the candidate with the fewest fixed-effect coefficients (p) was selected (tie-breaking by RMSE, MAE, and model index), then refitted to the full outer training set by REML. Bold rows highlight the modal structure M3 (25/30 SOS, 27/29 EOS).",
        ],
        csv_fields=csv_fields,
        csv_rows=csv_rows,
        blocks=[block],
    )


def build_table_s4() -> TableSpec:
    metrics = read_csv("data/calibration/final_model_transfer/final_model_metrics.csv")
    with open(os.path.join(SCRIPTS_DIR, "table_S4_bootstrap_ci_B2000.csv"), encoding="utf-8-sig", newline="") as f:
        boot_rows = list(csv.DictReader(f))
    pairwise = read_csv("data/calibration/final_model_transfer/final_model_pairwise.csv")

    boot_map = {(r["phase"], r["method"]): r for r in boot_rows}
    method_labels = {
        "RAW_EVI50": "Base EVI (unadjusted EVI50)",
        "GLOBAL_OFFSET": "Global temporal offset (GTO)",
        "SPECIES_OFFSET": "Species-specific offset",
        "NESTED_SELECTED": "Nested LOSO",
        "FINAL_FIXED": "Fixed M3 (conditional)",
    }
    method_order = ["RAW_EVI50", "GLOBAL_OFFSET", "SPECIES_OFFSET", "NESTED_SELECTED", "FINAL_FIXED"]
    metrics_map = {(r["phase"], r["method"]): r for r in metrics}

    csv_fields = [
        "Panel", "Season", "Approach_or_Comparison", "N", "N_sites",
        "RMSE_d", "RMSE_CI_low_d", "RMSE_CI_high_d", "MAE_d", "Bias_d", "R2", "CCC",
        "Delta_RMSE_improvement_d", "Delta_RMSE_CI_low_d", "Delta_RMSE_CI_high_d", "CI_provenance",
    ]
    csv_rows = []
    panel_a_rows = []
    for ph in ["SOS", "EOS"]:
        ph_disp = "Spring (SOS)" if ph == "SOS" else "Autumn (EOS)"
        for m in method_order:
            r = metrics_map[(ph, m)]
            br = boot_map[(ph, m)]
            assert abs(float(br["RMSE"]) - float(r["RMSE"])) < 1e-8
            lo, hi = br["RMSE_ci_low"], br["RMSE_ci_high"]
            ci_str = f"[{fmt_num(lo, 2)}, {fmt_num(hi, 2)}]"
            seed_str = br["bootstrap_seed"]
            prov = f"Common site-block bootstrap B={br['bootstrap_reps']} (seed={seed_str})"
            csv_rows.append({
                "Panel": "A_Performance",
                "Season": ph,
                "Approach_or_Comparison": method_labels[m],
                "N": r["N"],
                "N_sites": r["N_sites"],
                "RMSE_d": fmt_num(r["RMSE"], 2),
                "RMSE_CI_low_d": fmt_num(lo, 2),
                "RMSE_CI_high_d": fmt_num(hi, 2),
                "MAE_d": fmt_num(r["MAE"], 2),
                "Bias_d": fmt_num(r["Bias"], 2, signed=True),
                "R2": fmt_num(r["R2"], 3),
                "CCC": fmt_num(r["CCC"], 3),
                "Delta_RMSE_improvement_d": "",
                "Delta_RMSE_CI_low_d": "",
                "Delta_RMSE_CI_high_d": "",
                "CI_provenance": prov,
            })
            panel_a_rows.append([
                ph_disp if m == method_order[0] else "",
                method_labels[m],
                f"{r['N']} ({r['N_sites']})",
                fmt_num(r["RMSE"], 2),
                ci_str,
                fmt_num(r["MAE"], 2),
                fmt_num(r["Bias"], 2, signed=True),
                fmt_num(r["R2"], 3),
                fmt_num(r["CCC"], 3),
            ])

    pw_map = {(r["phase"], r["Comparison"]): r for r in pairwise}
    comp_specs = [
        ("RAW_EVI50 -> GLOBAL_OFFSET", "Base EVI vs. GTO"),
        ("GLOBAL_OFFSET -> SPECIES_OFFSET", "GTO vs. Species-specific offset"),
        ("GLOBAL_OFFSET -> NESTED_SELECTED", "GTO vs. Nested LOSO"),
        ("GLOBAL_OFFSET -> FINAL_FIXED", "GTO vs. Fixed M3 (conditional)"),
    ]
    panel_b_rows = []
    for ph in ["SOS", "EOS"]:
        ph_disp = "Spring (SOS)" if ph == "SOS" else "Autumn (EOS)"
        for comp_key, comp_label in comp_specs:
            r = pw_map[(ph, comp_key)]
            csv_rows.append({
                "Panel": "B_Paired_Contrasts",
                "Season": ph,
                "Approach_or_Comparison": comp_label,
                "N": r["N"],
                "N_sites": r["N_sites"],
                "RMSE_d": "",
                "RMSE_CI_low_d": "",
                "RMSE_CI_high_d": "",
                "MAE_d": "",
                "Bias_d": "",
                "R2": "",
                "CCC": "",
                "Delta_RMSE_improvement_d": fmt_num(r["d_RMSE"], 2, signed=True),
                "Delta_RMSE_CI_low_d": fmt_num(r["d_RMSE_low"], 2, signed=True),
                "Delta_RMSE_CI_high_d": fmt_num(r["d_RMSE_high"], 2, signed=True),
                "CI_provenance": f"Paired site-block bootstrap B={r['bootstrap_reps']} (seed={r['bootstrap_seed']})",
            })
            panel_b_rows.append([
                ph_disp if comp_key == comp_specs[0][0] else "",
                comp_label,
                f"{r['N']} ({r['N_sites']})",
                fmt_num(r["d_RMSE"], 2, signed=True),
                f"[{fmt_num(r['d_RMSE_low'], 2, signed=True)}, {fmt_num(r['d_RMSE_high'], 2, signed=True)}]",
            ])

    block_a = TableBlock(
        panel_title="Panel A. Out-of-site predictive performance across identical outer-fold site-years",
        headers=["Season", "Approach", "n (sites)", "RMSE (d)", "RMSE 95% CI (d)", "MAE (d)", "Bias (d)", "R²", "CCC"],
        rows=panel_a_rows,
        col_widths_in=[1.05, 2.15, 0.85, 0.80, 1.45, 0.80, 0.85, 0.70, 0.70],
        alignments=["left", "left", "center", "right", "center", "right", "right", "right", "right"],
    )
    block_b = TableBlock(
        panel_title="Panel B. Selected paired RMSE improvements (positive values indicate RMSE reduction by the alternative approach)",
        headers=["Season", "Comparison (Reference vs. Alternative)", "n (sites)", "RMSE improvement (d)", "Paired 95% Bootstrap CI (d)"],
        rows=panel_b_rows,
        col_widths_in=[1.25, 3.05, 1.00, 1.75, 2.30],
        alignments=["left", "left", "center", "right", "center"],
    )

    return TableSpec(
        table_id="Table S4",
        section_label="S2. Supporting statistical analyses",
        title="Out-of-site predictive performance and paired RMSE comparisons",
        csv_filename="Table_S4_out_of_site_performance.csv",
        docx_filename="Table_S4_out_of_site_performance.docx",
        sheet_name="Table S4",
        landscape=True,
        caption=(
            "Table S4. Out-of-site predictive performance (Panel A) and paired RMSE improvements (Panel B) "
            "for translating HLS EVI50 to below-canopy PAR phenodates across identical outer-fold joint-QA2 site-years (2023–2025)."
        ),
        notes=[
            "Evaluation design: Nested LOSO evaluates the complete inner-fold model-selection procedure independently of the withheld site. Fixed M3 (conditional) refits the network-wide modal structure M3 (EVI_c + Elevation_s + [1 | Site]) to each outer training fold and therefore represents a conditional evaluation of that fixed structure rather than independent per-fold selection.",
            "Metric definitions: Bias is defined as predicted minus observed PAR phenodate (opposite in sign to Eq. 7 PAR − EVI). R² is the squared Pearson correlation between observed and predicted PAR phenodates; CCC is Lin's concordance correlation coefficient. In Panel B, RMSE improvement equals RMSE_Reference − RMSE_Alternative (positive values favor the alternative approach).",
            "Uncertainty estimation (standalone vs. paired intervals): Panel A standalone RMSE 95% confidence intervals quantify out-of-site error uncertainty for each individual approach using the Main Figures 3–4 whole-site cluster percentile bootstrap (B = 2,000 replicates, seeds 20260819 [SOS] and 20261819 [EOS]; all five approaches, including the species-specific offset, are evaluated on the exact same site-bootstrap draws). Panel B paired contrast intervals quantify uncertainty in between-approach RMSE reductions using paired whole-site cluster percentile bootstrapping (B = 100,000 replicates, seeds 20260822 [SOS] and 20260823 [EOS]), accounting for positive shared-site correlation when comparing models on identical outer-fold site-years.",
        ],
        csv_fields=csv_fields,
        csv_rows=csv_rows,
        blocks=[block_a, block_b],
    )


def build_table_s5() -> TableSpec:
    sp_c = read_csv("tables/supporting/formal_species_contrasts.csv")
    seas_c = read_csv("tables/supporting/paired_season_contrasts.csv")
    qa2 = read_csv("data/analysis/qa2_records.csv")

    n_sos = sum(1 for r in qa2 if r["phase"] == "SOS")
    s_sos = len({r["Site"] for r in qa2 if r["phase"] == "SOS"})
    n_eos = sum(1 for r in qa2 if r["phase"] == "EOS")
    s_eos = len({r["Site"] for r in qa2 if r["phase"] == "EOS"})
    assert (n_sos, s_sos, n_eos, s_eos) == (76, 30, 66, 29)

    mod_labels = {
        "primary": "Primary within–between LMM",
        "year_controlled": "+ Common year (+ Year)",
        "elevation_controlled": "+ Elevation (+ elev_z)",
    }

    csv_fields = [
        "Panel", "Season_or_Contrast", "Group_or_Model", "N", "Sites",
        "Slope_contrast", "CI_low", "CI_high", "Unadjusted_p", "Holm_adjusted_p", "Method_note",
    ]
    csv_rows = []
    panel_a_rows = []
    for ph in ["SOS", "EOS"]:
        n_val, s_val = (n_sos, s_sos) if ph == "SOS" else (n_eos, s_eos)
        ph_disp = "Spring (SOS)" if ph == "SOS" else "Autumn (EOS)"
        for mod in ["primary", "year_controlled", "elevation_controlled"]:
            r = next(x for x in sp_c if x["phase"] == ph and x["model"] == mod)
            csv_rows.append({
                "Panel": "A_Species_Slope_Contrast",
                "Season_or_Contrast": ph,
                "Group_or_Model": mod_labels[mod],
                "N": n_val,
                "Sites": s_val,
                "Slope_contrast": fmt_num(r["estimate"], 3, signed=True),
                "CI_low": fmt_num(r["lo"], 3, signed=True),
                "CI_high": fmt_num(r["hi"], 3, signed=True),
                "Unadjusted_p": fmt_num(r["p"], 3),
                "Holm_adjusted_p": fmt_num(r["p_holm"], 3),
                "Method_note": "Satterthwaite t CI; Holm across 2 seasons per model",
            })
            panel_a_rows.append([
                ph_disp if mod == "primary" else "",
                mod_labels[mod],
                f"{n_val} ({s_val})",
                fmt_num(r["estimate"], 3, signed=True),
                f"[{fmt_num(r['lo'], 3, signed=True)}, {fmt_num(r['hi'], 3, signed=True)}]",
                fmt_p(r["p"]),
                fmt_p(r["p_holm"]),
            ])

    sp_labels = {"All": "All sites", "BE": "Beech", "OK": "Oak"}
    panel_b_rows = []
    for sp in ["All", "BE", "OK"]:
        r = next(x for x in seas_c if x["species"] == sp)
        csv_rows.append({
            "Panel": "B_Paired_Seasonal_Slope_Contrast",
            "Season_or_Contrast": "EOS minus SOS",
            "Group_or_Model": sp_labels[sp],
            "N": r["n"],
            "Sites": r["sites"],
            "Slope_contrast": fmt_num(r["estimate"], 3, signed=True),
            "CI_low": fmt_num(r["lo"], 3, signed=True),
            "CI_high": fmt_num(r["hi"], 3, signed=True),
            "Unadjusted_p": "",
            "Holm_adjusted_p": "",
            "Method_note": "Paired site-block bootstrap (B=10,000, seed=20261110)",
        })
        panel_b_rows.append([
            sp_labels[sp],
            r["n"],
            r["sites"],
            fmt_num(r["estimate"], 3, signed=True),
            f"[{fmt_num(r['lo'], 3, signed=True)}, {fmt_num(r['hi'], 3, signed=True)}]",
        ])

    block_a = TableBlock(
        panel_title="Panel A. Species differences in within-site slopes (Oak minus Beech, speciesOK:xanom)",
        headers=["Season", "Model specification", "n (sites)", "Slope contrast (d d⁻¹)", "Nominal 95% Satterthwaite CI", "p", "Holm p"],
        rows=panel_a_rows,
        col_widths_in=[0.95, 1.80, 0.72, 0.90, 1.22, 0.55, 0.55],
        alignments=["left", "left", "center", "right", "center", "right", "right"],
    )
    block_b = TableBlock(
        panel_title="Panel B. Paired seasonal differences in within-site OLS slopes (EOS minus SOS on common multi-year sites)",
        headers=["Species group", "Matched site-years (n)", "Sites", "Slope contrast (d d⁻¹)", "Paired 95% Bootstrap CI"],
        rows=panel_b_rows,
        col_widths_in=[1.40, 1.35, 0.70, 1.45, 1.79],
        alignments=["left", "center", "center", "right", "center"],
    )

    return TableSpec(
        table_id="Table S5",
        section_label="S2. Supporting statistical analyses",
        title="Contextual species contrasts and paired seasonal differences in within-site slopes",
        csv_filename="Table_S5_contextual_seasonal_contrasts.csv",
        docx_filename="Table_S5_contextual_seasonal_contrasts.docx",
        sheet_name="Table S5",
        landscape=False,
        caption=(
            "Table S5. Mixed-effects species contrasts (Oak minus Beech within-site slope; Panel A) and "
            "paired seasonal differences in within-site OLS slopes (EOS minus SOS; Panel B) under joint QA2 (2023–2025)."
        ),
        notes=[
            "Panel A models: Fitted via REML on all joint-QA2 observations using y_PAR ~ species * (xmean + xanom) + (1 | Site) ('Primary'), plus categorical Year ('+ Common year') or standardized elevation ('+ Elevation'). Reported 95% confidence intervals are nominal (unadjusted) two-sided Satterthwaite intervals, whereas p-values are reported both unadjusted and Holm-adjusted across the two seasons within each model specification.",
            "Panel B common-year restriction: Evaluates the difference between autumn and spring within-site OLS slopes (PAR anomaly ~ EVI anomaly, in days per day — not differences in Pearson r) restricted to site-years achieving joint QA2 in both seasons with >= 2 common years per site (n = 57 across 25 sites; Beech n = 27/13, Oak n = 30/12). Uncertainty uses paired site-block percentile bootstrap (B = 10,000, seed 20261110).",
            "Interpretation note: Non-significant species contrasts (e.g., autumn Oak minus Beech Holm p = 0.360) indicate insufficient evidence to establish a slope difference in this 3-year sample and should not be interpreted as evidence of equivalence.",
        ],
        csv_fields=csv_fields,
        csv_rows=csv_rows,
        blocks=[block_a, block_b],
    )


def build_table_s6() -> TableSpec:
    ga = read_csv("tables/supporting/ground_anomaly_correspondence.csv")
    row_order = [("SOS", "Beech"), ("SOS", "Oak"), ("EOS", "Beech"), ("EOS", "Oak")]

    csv_fields = [
        "Comparison", "Species", "Matched_site_years_n", "Geographical_coordinates",
        "Pearson_r", "CI_low", "CI_high",
    ]
    csv_rows = []
    tbl_rows = []
    for ph, sp in row_order:
        r = next(x for x in ga if x["phase"] == ph and x["species"] == sp)
        comp = "EVI SOS vs. LU50" if ph == "SOS" else "EVI EOS vs. LF50*"
        csv_rows.append({
            "Comparison": comp,
            "Species": sp,
            "Matched_site_years_n": r["n"],
            "Geographical_coordinates": r["sites"],
            "Pearson_r": fmt_num(r["r"], 3),
            "CI_low": fmt_num(r["lo"], 3),
            "CI_high": fmt_num(r["hi"], 3),
        })
        tbl_rows.append([
            comp,
            sp,
            r["n"],
            r["sites"],
            fmt_num(r["r"], 3),
            f"[{fmt_num(r['lo'], 3)}, {fmt_num(r['hi'], 3)}]",
        ])

    block = TableBlock(
        headers=[
            "Comparison", "Species", "Matched site-years (n)",
            "Geographical coordinates", "Pearson r", "95% Coordinate-cluster CI",
        ],
        rows=tbl_rows,
        col_widths_in=[1.45, 0.80, 1.15, 1.15, 0.80, 1.34],
        alignments=["left", "left", "center", "center", "right", "center"],
    )

    return TableSpec(
        table_id="Table S6",
        section_label="S3. Independent ground phenology",
        title="Interannual correspondence between unadjusted EVI and independent ground phenology",
        csv_filename="Table_S6_ground_anomaly_correspondence.csv",
        docx_filename="Table_S6_ground_anomaly_correspondence.docx",
        sheet_name="Table S6",
        landscape=False,
        caption=(
            "Table S6. Within-coordinate interannual anomaly correspondence (Pearson r) between unadjusted HLS EVI50 "
            "and independent CHMI visual ground phenology records across 2017–2025 (EVI QA >= 1)."
        ),
        notes=[
            "Derived midpoint definition: LF50* = (LF10 + LF100) / 2 denotes the temporal midpoint of the observed leaf-fall interval (calculated only when both endpoints are available and LF10 <= LF100); it is not a directly observed 50% foliage-loss phenophase.",
            "Clustering and bootstrap: Anomalies were centered within each geographical coordinate x species unit with >= 2 matched years. Confidence intervals use nonparametric percentile bootstrap resampling clustered by physical geographical coordinate (B = 5,000 replicates, seed 20261110) so shared beech/oak stations are not treated as independent.",
            "Scope note: CHMI ground stations are spatially independent of the DendroNetwork PAR plots; these results characterize the ecological tracking of unadjusted EVI transitions and do not constitute validation of below-canopy PAR phenodates.",
        ],
        csv_fields=csv_fields,
        csv_rows=csv_rows,
        blocks=[block],
    )


def build_table_s7() -> TableSpec:
    all_rows = read_csv("diagnostics/evi_amplitude_reference_assessment/tables/correspondence_summary_all_samples.csv")
    sub = [r for r in all_rows if r["sample_mode"] == "common_all_qa2" and r["phase"] == "EOS"]

    variants = [
        ("V0", "Separate seasonal plateaus & baselines (P_sp/P_au, B_sp/B_au)"),
        ("V1", "Common plateau, separate winter baselines (P_sp, B_sp/B_au)"),
        ("V2", "Separate seasonal plateaus, common spring baseline (P_sp/P_au, B_sp)"),
        ("V3", "Common spring amplitude — current primary (P_sp, B_sp)"),
        ("V4", "Annual extrema (max / min of fitted trajectory)"),
        ("V5", "Summer 90th-percentile plateau, separate winter baselines (Q90, B_sp/B_au)"),
    ]

    csv_fields = [
        "Species_group", "Variant", "Definition", "Matched_n", "Sites",
        "Within_n", "Within_sites",
        "Mean_PAR_minus_EVI_d", "Gap_CI_low", "Gap_CI_high",
        "Between_site_r", "Between_CI_low", "Between_CI_high",
        "Within_site_r", "Within_CI_low", "Within_CI_high",
        "Year_controlled_r", "YC_CI_low", "YC_CI_high",
    ]
    csv_rows = []
    sp_labels = {"All": "All sites", "BE": "Beech", "OK": "Oak"}

    all_sites_rows = []
    bold_all = set()
    by_sp = {}
    for sp in ["All", "BE", "OK"]:
        for v_code, v_desc in variants:
            d = {r["level"]: r for r in sub if r["species"] == sp and r["variant"] == v_code}
            p, b, w, y = d["pooled"], d["between"], d["within"], d["within_year"]
            by_sp[(sp, v_code)] = (p, b, w, y)
            csv_rows.append({
                "Species_group": sp_labels[sp],
                "Variant": v_code,
                "Definition": v_desc,
                "Matched_n": p["n"],
                "Sites": p["sites"],
                "Within_n": w["n"],
                "Within_sites": w["sites"],
                "Mean_PAR_minus_EVI_d": fmt_num(p["mean_PAR_minus_EVI"], 2, signed=True),
                "Gap_CI_low": fmt_num(p["gap_lo"], 2, signed=True),
                "Gap_CI_high": fmt_num(p["gap_hi"], 2, signed=True),
                "Between_site_r": fmt_num(b["r"], 3),
                "Between_CI_low": fmt_num(b["r_lo"], 3),
                "Between_CI_high": fmt_num(b["r_hi"], 3),
                "Within_site_r": fmt_num(w["r"], 3),
                "Within_CI_low": fmt_num(w["r_lo"], 3),
                "Within_CI_high": fmt_num(w["r_hi"], 3),
                "Year_controlled_r": fmt_num(y["r"], 3),
                "YC_CI_low": fmt_num(y["r_lo"], 3),
                "YC_CI_high": fmt_num(y["r_hi"], 3),
            })
            if sp == "All":
                if v_code == "V3":
                    bold_all.add(len(all_sites_rows))
                all_sites_rows.append([
                    v_code,
                    v_desc,
                    fmt_ci(p["mean_PAR_minus_EVI"], p["gap_lo"], p["gap_hi"], 2, signed=True),
                    fmt_ci(b["r"], b["r_lo"], b["r_hi"], 3),
                    fmt_ci(w["r"], w["r_lo"], w["r_hi"], 3),
                    fmt_ci(y["r"], y["r_lo"], y["r_hi"], 3),
                ])

    block_all = TableBlock(
        panel_title="Combined All-sites common autumn sample (n = 60 across 29 sites; within-site n = 56 across 25 sites)",
        headers=["Variant", "Reference definition", "PAR − EVI (d) [95% CI]", "Between-site r [95% CI]", "Within-site r [95% CI]", "Year-controlled r [95% CI]"],
        rows=all_sites_rows,
        col_widths_in=[0.62, 1.92, 1.08, 1.02, 1.02, 1.03],
        alignments=["center", "left", "center", "center", "center", "center"],
        bold_rows=bold_all,
    )

    be_v0, be_v2, be_v3 = by_sp[("BE", "V0")], by_sp[("BE", "V2")], by_sp[("BE", "V3")]
    ok_v0, ok_v2, ok_v3 = by_sp[("OK", "V0")], by_sp[("OK", "V2")], by_sp[("OK", "V3")]
    species_tradeoff_note = (
        f"Species-specific trade-offs (full results in machine-readable CSV): In Beech (common n = 31/16 sites, within n = 28/13), "
        f"applying the common spring amplitude (V3) improves within-site r ({fmt_num(be_v3[2]['r'], 3)} vs. {fmt_num(be_v0[2]['r'], 3)} in V0 and {fmt_num(be_v2[2]['r'], 3)} in V2) "
        f"and year-controlled r ({fmt_num(be_v3[3]['r'], 3)} vs. {fmt_num(be_v0[3]['r'], 3)} in V0 and {fmt_num(be_v2[3]['r'], 3)} in V2), "
        f"but lowers between-site r ({fmt_num(be_v3[1]['r'], 3)} vs. {fmt_num(be_v0[1]['r'], 3)} in V0 and {fmt_num(be_v2[1]['r'], 3)} in V2) "
        f"and shifts EVI EOS earlier (mean PAR − EVI {fmt_num(be_v3[0]['mean_PAR_minus_EVI'], 2, signed=True)} vs. {fmt_num(be_v0[0]['mean_PAR_minus_EVI'], 2, signed=True)} and {fmt_num(be_v2[0]['mean_PAR_minus_EVI'], 2, signed=True)} d). "
        f"In Oak (n = 29/13 sites, within n = 28/12), V3 preserves high within-site ({fmt_num(ok_v3[2]['r'], 3)}) and between-site ({fmt_num(ok_v3[1]['r'], 3)}) correlations "
        f"and attains the highest year-controlled r ({fmt_num(ok_v3[3]['r'], 3)} vs. {fmt_num(ok_v0[3]['r'], 3)} in V0 and {fmt_num(ok_v2[3]['r'], 3)} in V2), "
        f"while likewise shifting EVI EOS earlier ({fmt_num(ok_v3[0]['mean_PAR_minus_EVI'], 2, signed=True)} vs. {fmt_num(ok_v0[0]['mean_PAR_minus_EVI'], 2, signed=True)} and {fmt_num(ok_v2[0]['mean_PAR_minus_EVI'], 2, signed=True)} d)."
    )

    return TableSpec(
        table_id="Table S7",
        section_label="S4. Methodological sensitivity",
        title="Comparative assessment of EVI amplitude reference definitions (V0–V5) for autumn EOS",
        csv_filename="Table_S7_evi_amplitude_reference_assessment.csv",
        docx_filename="Table_S7_evi_amplitude_reference_assessment.docx",
        sheet_name="Table S7",
        landscape=False,
        page_break_before=True,
        caption=(
            "Table S7. Comparative assessment of six annual EVI amplitude reference definitions (V0–V5) "
            "evaluated on the combined All-sites common joint-QA2 autumn (EOS) sample (2023–2025)."
        ),
        notes=[
            "Common-sample restriction: Metrics are computed strictly on the common subset of site-years attaining joint QA2 across all six EVI definitions simultaneously (All sites: n = 60 across 29 sites, within-site n = 56 across 25 sites; full-sample primary EOS counts are n = 66/29, within n = 63/26). Variants V0–V3 share identical pre-spring baseline (DOY [−30, 75]) and spring plateau (DOY [145, 195]) definitions, yielding identical spring SOS phenodates (n = 76/30 sites, within-site r = 0.924 [0.865, 0.967]).",
            "Common spring amplitude rationale and interpretation: Variant V3 (bold) applies one common annual spring amplitude (B_sp, P_sp) symmetrically to both seasonal transitions, avoiding dependence on noisy post-autumn baseline estimates (B_au) and late-summer plateau shifts (P_au). Crucially, this common-threshold definition does not remove actual late-summer EVI decline from the reconstructed trajectory; rather, evaluating the autumn downward crossing against the spring plateau places EVI EOS earlier (+16.65 d PAR − EVI vs. +14.16 d in V0 and +12.95 d in V2). V3 was not selected solely to maximize agreement with PAR and was not independently validated against an external reference; no single definition is optimal across every metric.",
            species_tradeoff_note,
            "Uncertainty and abbreviations: Positive PAR − EVI indicates earlier EVI EOS. All 95% confidence intervals are whole-site cluster percentile bootstrap intervals (B = 10,000, seed 20261110). B_sp, pre-spring baseline; B_au, post-autumn baseline; P_sp, spring plateau; P_au, autumn plateau; Q90, summer 90th-percentile plateau (DOY 120–250).",
        ],
        csv_fields=csv_fields,
        csv_rows=csv_rows,
        blocks=[block_all],
    )


def build_table_s8() -> TableSpec:
    f7 = read_csv("diagnostics/figure_7_sensitivity/tables/figure_7_sensitivity_summary.csv")
    spar = read_csv("tables/supporting/sensitivity_PAR.csv")
    tab2 = read_csv("tables/main/table_2_timing_correspondence.csv")

    f7_keep = [
        r for r in f7
        if r["evaluation_mode"] in ("strict_dual_qa2", "sample_inclusion_contrast")
    ]
    f7_map = {(r["phase"], r["alt_key"], r["species"]): r for r in f7_keep}
    spar_map = {(r["phase"], r["species"]): r for r in spar}
    tab2_map = {(r["phase"], r["species"], r["level"]): r for r in tab2}

    # Omit redundant SOS V1/V2 rows (identical spring extraction) and move SZA k2 >= 0.05 to Table S9
    alt_specs = [
        ("Temporal reference", "fixed", "Fixed 2023–2025 reference (EVI & PAR)", True, True),
        ("Temporal reference", "clim_evi", "Climatological 2017–2022 EVI reference", True, True),
        ("Amplitude definition", "v1_common_plat", "Separate winter baselines (V1: B_autumn)", False, True),
        ("Amplitude definition", "v2_common_win", "Separate vegetation plateaus (V2: P_autumn)", False, True),
        ("Transition definition", "inflect_evi", "EVI derivative inflection point", True, True),
        ("Transition definition", "par_t1t2", "PAR logistic transition center (t1/t2)*", True, True),
        ("PAR transformation", "optdepth_par", "PAR optical depth (-ln T_PAR, k2 >= 0.05)", True, True),
        ("PAR transformation", "sza_par", "SZA-adjusted optical depth (k2 >= 0.025)†", True, True),
        ("Quality screening", "qa1_vs_qa2", "Joint QA >= 1 vs. Joint QA2 (sample contrast)‡", True, True),
    ]

    sp_order = ["All", "BE", "OK"]
    sp_labels = {"All": "All sites", "BE": "Beech", "OK": "Oak"}

    csv_fields = [
        "Season", "Category", "Alternative_key", "Alternative_label", "Species",
        "Primary_n", "Primary_sites", "Alternative_n", "Alternative_sites",
        "Primary_within_n", "Primary_within_sites", "Alternative_within_n", "Alternative_within_sites",
        "Primary_PAR_minus_EVI_d", "Primary_gap_lo", "Primary_gap_hi",
        "Alternative_PAR_minus_EVI_d", "Alternative_gap_lo", "Alternative_gap_hi",
        "Primary_within_r", "Primary_r_lo", "Primary_r_hi",
        "Alternative_within_r", "Alternative_r_lo", "Alternative_r_hi",
        "Status_or_note",
    ]
    csv_rows = []

    def build_season_panel(ph: str) -> list[list[str]]:
        t_rows = []
        for cat, key, lbl, sos_app, eos_app in alt_specs:
            applicable = sos_app if ph == "SOS" else eos_app
            if not applicable:
                continue

            if key == "par_t1t2":
                for sp in sp_order:
                    sr = spar_map[(ph, sp)]
                    shift_str = fmt_ci(sr["alternative_minus_primary"], sr["shift_lo"], sr["shift_hi"], 2, signed=True)
                    csv_rows.append({
                        "Season": ph, "Category": cat, "Alternative_key": key, "Alternative_label": lbl,
                        "Species": sp_labels[sp],
                        "Primary_n": sr["primary_QA2"], "Primary_sites": sr["sites"],
                        "Alternative_n": sr["matched_n"], "Alternative_sites": sr["sites"],
                        "Primary_within_n": sr["within_n"], "Primary_within_sites": sr["within_sites"],
                        "Alternative_within_n": sr["within_n"], "Alternative_within_sites": sr["within_sites"],
                        "Primary_PAR_minus_EVI_d": fmt_num(sr["primary_gap"], 2, signed=True),
                        "Alternative_PAR_minus_EVI_d": fmt_num(sr["alternative_gap"], 2, signed=True),
                        "Primary_within_r": fmt_num(sr["primary_within_r"], 3),
                        "Alternative_within_r": fmt_num(sr["within_r"], 3),
                        "Status_or_note": f"Supplementary PAR inflection; paired shift = {shift_str} d (standalone CIs not stored)",
                    })
                    t_rows.append([
                        cat if sp == "All" else "",
                        lbl if sp == "All" else "",
                        sp_labels[sp],
                        f"{sr['matched_n']} ({sr['sites']})",
                        f"{sr['within_n']} ({sr['within_sites']})",
                        fmt_num(sr["primary_gap"], 2, signed=True),
                        fmt_num(sr["alternative_gap"], 2, signed=True),
                        fmt_num(sr["primary_within_r"], 3),
                        fmt_num(sr["within_r"], 3),
                    ])
                continue

            for sp in sp_order:
                r = f7_map[(ph, key, sp)]
                if key == "qa1_vs_qa2":
                    p_pool = tab2_map[(ph, sp, "pooled")]
                    p_win = tab2_map[(ph, sp, "within")]
                    p_n, p_sites = p_pool["n"], p_pool["sites"]
                    a_n, a_sites = r["alternative_n"], r["sites"]
                    pw_n, pw_sites = p_win["n"], p_win["sites"]
                    aw_n, aw_sites = r["within_n"], r["within_sites"]
                    m_str = f"{p_n} ({p_sites}) / {a_n} ({a_sites})"
                    w_str = f"{pw_n} ({pw_sites}) / {aw_n} ({aw_sites})"
                else:
                    p_n, p_sites = r["primary_n"], r["sites"]
                    a_n, a_sites = r["alternative_n"], r["sites"]
                    pw_n, pw_sites = r["within_n"], r["within_sites"]
                    aw_n, aw_sites = r["within_n"], r["within_sites"]
                    m_str = f"{r['alternative_n']} ({r['sites']})"
                    w_str = f"{r['within_n']} ({r['within_sites']})"

                csv_rows.append({
                    "Season": ph, "Category": cat, "Alternative_key": key, "Alternative_label": lbl,
                    "Species": sp_labels[sp],
                    "Primary_n": p_n, "Primary_sites": p_sites,
                    "Alternative_n": a_n, "Alternative_sites": a_sites,
                    "Primary_within_n": pw_n, "Primary_within_sites": pw_sites,
                    "Alternative_within_n": aw_n, "Alternative_within_sites": aw_sites,
                    "Primary_PAR_minus_EVI_d": fmt_num(r["primary_gap"], 2, signed=True),
                    "Primary_gap_lo": fmt_num(r["primary_gap_lo"], 2, signed=True),
                    "Primary_gap_hi": fmt_num(r["primary_gap_hi"], 2, signed=True),
                    "Alternative_PAR_minus_EVI_d": fmt_num(r["alternative_gap"], 2, signed=True),
                    "Alternative_gap_lo": fmt_num(r["alternative_gap_lo"], 2, signed=True),
                    "Alternative_gap_hi": fmt_num(r["alternative_gap_hi"], 2, signed=True),
                    "Primary_within_r": fmt_num(r["primary_within_r"], 3),
                    "Primary_r_lo": fmt_num(r["primary_within_r_lo"], 3),
                    "Primary_r_hi": fmt_num(r["primary_within_r_hi"], 3),
                    "Alternative_within_r": fmt_num(r["alternative_within_r"], 3),
                    "Alternative_r_lo": fmt_num(r["alternative_within_r_lo"], 3),
                    "Alternative_r_hi": fmt_num(r["alternative_within_r_hi"], 3),
                    "Status_or_note": r["qa_note"],
                })
                t_rows.append([
                    cat if sp == "All" else "",
                    lbl if sp == "All" else "",
                    sp_labels[sp],
                    m_str,
                    w_str,
                    fmt_ci(r["primary_gap"], r["primary_gap_lo"], r["primary_gap_hi"], 2, signed=True),
                    fmt_ci(r["alternative_gap"], r["alternative_gap_lo"], r["alternative_gap_hi"], 2, signed=True),
                    fmt_ci(r["primary_within_r"], r["primary_within_r_lo"], r["primary_within_r_hi"], 3),
                    fmt_ci(r["alternative_within_r"], r["alternative_within_r_lo"], r["alternative_within_r_hi"], 3),
                ])
        return t_rows

    sos_rows = build_season_panel("SOS")
    eos_rows = build_season_panel("EOS")

    headers = [
        "Category", "Alternative", "Group", "n (sites)", "Within n (sites)",
        "Primary PAR − EVI (d)", "Alternative PAR − EVI (d)",
        "Primary within r", "Alternative within r",
    ]
    widths = [0.90, 1.38, 0.60, 0.96, 0.95, 1.20, 1.20, 1.12, 1.12]
    aligns = ["left", "left", "left", "center", "center", "center", "center", "center", "center"]

    block_sos = TableBlock(
        panel_title="Panel A. Spring (SOS) sensitivity comparisons",
        headers=headers, rows=sos_rows, col_widths_in=widths, alignments=aligns,
    )
    block_eos = TableBlock(
        panel_title="Panel B. Autumn (EOS) sensitivity comparisons",
        headers=headers, rows=eos_rows, col_widths_in=widths, alignments=aligns,
        page_break_before=True,
    )

    return TableSpec(
        table_id="Table S8",
        section_label="S4. Methodological sensitivity",
        title="Detailed sensitivity of timing differences and within-site correspondence (supporting Figure 7)",
        csv_filename="Table_S8_detailed_sensitivity.csv",
        docx_filename="Table_S8_detailed_sensitivity.docx",
        sheet_name="Table S8",
        landscape=True,
        caption=(
            "Table S8. Numerical sensitivity of mean PAR − EVI timing differences and within-site Pearson correlations "
            "across alternative temporal references, EVI amplitude definitions, transition criteria, PAR signal transformations, "
            "and quality-screening rules (supporting main Figure 7; 2023–2025)."
        ),
        notes=[
            "Matched baseline convention: All rows except 'Joint QA >= 1 vs. Joint QA2' compare primary and alternative metrics on the identical matched subset of site-years achieving joint QA2 under both methods; positive PAR − EVI differences indicate earlier EVI transitions. Confidence intervals are 95% whole-site cluster percentile bootstrap intervals (B = 10,000, seed 20261110). Spring rows for alternative winter baselines (V1) and alternative vegetation plateaus (V2) are omitted from Panel A because both variants share identical pre-spring baseline and spring plateau definitions with the primary extraction, yielding unchanged spring phenodates.",
            "*PAR logistic transition center (t1/t2): Supplementary comparison inheriting primary PAR QA2 without re-extracting standalone gap/r CIs; paired PAR shifts (t1/t2 minus 50% crossing) with 95% CIs are +0.0002 [+0.0000, +0.0006] d in SOS and +0.08 [+0.01, +0.19] d in EOS (Beech +0.002 [0.000, +0.007] d, Oak +0.16 [+0.03, +0.38] d).",
            "†Exploratory SZA-adjusted optical depth: Uses daylight-weighted cos(theta_eff) (Spencer, 1971) purely as an exploratory sensitivity test, not a physically validated radiative correction. Panel A/B show the relaxed slope bound (k2 >= 0.025); original-bound (k2 >= 0.05) SZA diagnostics and matched-subset comparisons appear in Table S9.",
            "‡Quality-screening contrast: Compares distinct sample compositions formatted as Primary / Alternative in both n (sites) and Within n (sites) — full primary joint-QA2 (SOS 76 [30] / within 76 [30]; EOS 66 [29] / within 63 [26]) versus expanded joint QA >= 1 (81 [30] in both seasons and within-site sets; Beech 43 [16], Oak 38 [14]) without altering phenodate definitions.",
        ],
        csv_fields=csv_fields,
        csv_rows=csv_rows,
        blocks=[block_sos, block_eos],
    )


def build_table_s9() -> TableSpec:
    paired = read_csv("data/analysis/all_paired_records.csv")
    qa2 = read_csv("data/analysis/qa2_records.csv")
    par_pheno = read_csv("data/PAR/calibration/phenology/phenology_all.csv")
    par_params = read_csv("data/PAR/calibration/phenology/parameters_all.csv")
    audit = read_csv("diagnostics/figure_7_sensitivity/tables/figure_7_par_transformation_qa_audit.csv")
    f7 = read_csv("diagnostics/figure_7_sensitivity/tables/figure_7_sensitivity_summary.csv")

    paired_sy = {(r["Site"], r["Year"]) for r in paired if r["phase"] == "EOS"}
    qa2_eos_sy = {(r["Site"], r["Year"]) for r in qa2 if r["phase"] == "EOS"}
    qa2_sos_sy = {(r["Site"], r["Year"]) for r in qa2 if r["phase"] == "SOS"}
    assert len(paired_sy) == 85
    assert len(qa2_eos_sy) == 66
    assert len(qa2_sos_sy) == 76

    pa_map = {(r["Site"], r["Year"]): r for r in par_params}

    def compute_primary_stats(target_sy: set[tuple[str, str]]):
        sub_ph = [r for r in par_pheno if (r["Site"], r["Year"]) in target_sy]
        n_tot = len(sub_ph)
        ff = sum(1 for r in sub_ph if r["fit_failed"].upper() == "TRUE")
        qa2_e = sum(1 for r in sub_ph if r["EOS_QA"] == "2")
        qa1_e = sum(1 for r in sub_ph if r["EOS_QA"] == "1")
        qa0_e = sum(1 for r in sub_ph if r["EOS_QA"] == "0")
        qa2_s = sum(1 for r in sub_ph if r["SOS_QA"] == "2")
        t2_b = k2_m = k2_f = 0
        for r in sub_ph:
            pa = pa_map.get((r["Site"], r["Year"]))
            if not pa:
                continue
            t2 = float(pa["t2"]); k2 = float(pa["k2"])
            if t2 <= 200 + 0.02 * 165 or t2 >= 365 - 0.02 * 165:
                t2_b += 1
            if k2 <= 0.05 + 0.02 * 0.95 or k2 >= 1.0 - 0.02 * 0.95:
                k2_m += 1
            if k2 <= 0.05 + 0.001:
                k2_f += 1
        return {
            "n": n_tot, "ff": ff, "eos_qa2": qa2_e, "eos_qa1": qa1_e, "eos_qa0": qa0_e,
            "sos_qa2": qa2_s, "t2_b": t2_b, "k2_m": k2_m, "k2_f": k2_f,
        }

    prim_85 = compute_primary_stats(paired_sy)
    prim_66 = compute_primary_stats(qa2_eos_sy)
    prim_76 = compute_primary_stats(qa2_sos_sy)

    audit_map = {(r["scope"], r["spec_id"], r["phase"]): r for r in audit}
    f7_sza05 = {(r["phase"], r["species"]): r for r in f7 if r["alt_key"] == "sza_par_05" and r["evaluation_mode"] == "strict_dual_qa2"}

    rep_specs = [
        ("prim", "Primary inverted transmission (1 − T_PAR)", "0.05", "Abs. <= 0.10 / 0.15"),
        ("opt", "PAR optical depth (−ln T_PAR)", "0.05", "Rel. <= 16.7% / 25.0% |A1|"),
        ("sza_05", "SZA-adjusted optical depth (original bound)*", "0.05", "Rel. <= 16.7% / 25.0% |A1|"),
        ("sza_025", "SZA-adjusted optical depth (relaxed bound)*", "0.025", "Rel. <= 16.7% / 25.0% |A1|"),
    ]

    csv_fields = [
        "Panel", "PAR_representation_or_Group", "Season", "k2_lower_bound", "Local_RMSE_QA_rule",
        "SOS_denominator", "SOS_QA2_n", "SOS_QA2_pct",
        "EOS_denominator", "Fit_failures_or_Matched_n", "Within_n_sites",
        "EOS_QA2_n", "EOS_QA2_pct", "EOS_QA1_n", "EOS_QA0_n",
        "EOS_t2_bound_hits", "EOS_k2_margin_hits", "EOS_k2_exact_floor_hits",
        "Matched_primary_PAR_minus_EVI_d", "Alternative_PAR_minus_EVI_d",
        "Matched_primary_within_r", "Alternative_within_r",
    ]
    csv_rows = []

    def get_qa_stats(scope_key: str, spec_id: str):
        if spec_id == "prim":
            st = prim_85 if scope_key == "All paired BE/OK site-years (n=85)" else prim_66
            sos_ref = prim_85 if scope_key == "All paired BE/OK site-years (n=85)" else prim_76
            return {
                "ff": st["ff"], "sos_n": sos_ref["sos_qa2"], "sos_den": sos_ref["n"],
                "eos_n": st["eos_qa2"], "eos_den": st["n"], "eq1": st["eos_qa1"], "eq0": st["eos_qa0"],
                "t2b": st["t2_b"], "k2m": st["k2_m"], "k2f": st["k2_f"],
            }
        ae = audit_map[(scope_key, spec_id, "EOS")]
        as_ = audit_map[(scope_key, spec_id, "SOS")]
        return {
            "ff": int(ae["fit_failed_n"]), "sos_n": int(as_["QA2_n"]), "sos_den": int(as_["total_site_years"]),
            "eos_n": int(ae["QA2_n"]), "eos_den": int(ae["total_site_years"]),
            "eq1": int(ae["QA1_n"]), "eq0": int(ae["QA0_n"]),
            "t2b": int(ae["timing_bound_hits"]), "k2m": int(ae["slope_bound_hits"]), "k2f": int(ae["k2_floor_hits"]),
        }

    # Panel A: PAR-only QA on n = 85 paired BE/OK site-years
    rows_a = []
    for spec_id, label, k2_b_str, rmse_rule in rep_specs:
        st = get_qa_stats("All paired BE/OK site-years (n=85)", spec_id)
        sq2_pct = 100.0 * st["sos_n"] / st["sos_den"]
        eq2_pct = 100.0 * st["eos_n"] / st["eos_den"]
        csv_rows.append({
            "Panel": "A_PAR_only_all_paired_n85", "PAR_representation_or_Group": label, "Season": "SOS & EOS",
            "k2_lower_bound": k2_b_str, "Local_RMSE_QA_rule": rmse_rule,
            "SOS_denominator": st["sos_den"], "SOS_QA2_n": st["sos_n"], "SOS_QA2_pct": f"{sq2_pct:.1f}",
            "EOS_denominator": st["eos_den"], "Fit_failures_or_Matched_n": st["ff"],
            "EOS_QA2_n": st["eos_n"], "EOS_QA2_pct": f"{eq2_pct:.1f}",
            "EOS_QA1_n": st["eq1"], "EOS_QA0_n": st["eq0"],
            "EOS_t2_bound_hits": st["t2b"], "EOS_k2_margin_hits": st["k2m"], "EOS_k2_exact_floor_hits": st["k2f"],
        })
        rows_a.append([
            label, k2_b_str, rmse_rule, str(st["ff"]),
            f"{st['sos_n']}/{st['sos_den']} ({sq2_pct:.1f}%)",
            f"{st['eos_n']}/{st['eos_den']} ({eq2_pct:.1f}%)",
            f"{st['eq1']} / {st['eq0']}", str(st["t2b"]), f"{st['k2m']} ({st['k2f']})",
        ])

    # Panel B: Retention within primary joint-QA2 subsets (SOS n = 76, EOS n = 66)
    rows_b = []
    for spec_id, label, k2_b_str, rmse_rule in rep_specs:
        st = get_qa_stats("Primary Joint-QA2 site-years", spec_id)
        sq2_pct = 100.0 * st["sos_n"] / st["sos_den"]
        eq2_pct = 100.0 * st["eos_n"] / st["eos_den"]
        csv_rows.append({
            "Panel": "B_Retention_in_primary_JointQA2", "PAR_representation_or_Group": label, "Season": "SOS (76) & EOS (66)",
            "k2_lower_bound": k2_b_str, "Local_RMSE_QA_rule": rmse_rule,
            "SOS_denominator": st["sos_den"], "SOS_QA2_n": st["sos_n"], "SOS_QA2_pct": f"{sq2_pct:.1f}",
            "EOS_denominator": st["eos_den"], "Fit_failures_or_Matched_n": st["ff"],
            "EOS_QA2_n": st["eos_n"], "EOS_QA2_pct": f"{eq2_pct:.1f}",
            "EOS_QA1_n": st["eq1"], "EOS_QA0_n": st["eq0"],
            "EOS_t2_bound_hits": st["t2b"], "EOS_k2_margin_hits": st["k2m"], "EOS_k2_exact_floor_hits": st["k2f"],
        })
        rows_b.append([
            label, k2_b_str, rmse_rule,
            f"{st['sos_n']}/{st['sos_den']} ({sq2_pct:.1f}%)",
            f"{st['eos_n']}/{st['eos_den']} ({eq2_pct:.1f}%)",
            f"{st['eq1']} / {st['eq0']}", str(st["t2b"]), f"{st['k2m']} ({st['k2f']})",
        ])

    # Panel C: Original-bound SZA (k2 >= 0.05) matched-subset sensitivity (moved from Table S8)
    rows_c = []
    sp_labels = {"All": "All sites", "BE": "Beech", "OK": "Oak"}
    for ph, sp in [("SOS", "All"), ("SOS", "BE"), ("SOS", "OK"), ("EOS", "All")]:
        r = f7_sza05[(ph, sp)]
        ph_disp = "Spring (SOS)" if ph == "SOS" else "Autumn (EOS)"
        if r["reporting_status"] == "Reported":
            grp_disp = sp_labels[sp]
            m_str = f"{r['alternative_n']} ({r['sites']})"
            w_str = f"{r['within_n']} ({r['within_sites']})"
            p_gap = fmt_ci(r["primary_gap"], r["primary_gap_lo"], r["primary_gap_hi"], 2, signed=True)
            a_gap = fmt_ci(r["alternative_gap"], r["alternative_gap_lo"], r["alternative_gap_hi"], 2, signed=True)
            p_r = fmt_ci(r["primary_within_r"], r["primary_within_r_lo"], r["primary_within_r_hi"], 3)
            a_r = fmt_ci(r["alternative_within_r"], r["alternative_within_r_lo"], r["alternative_within_r_hi"], 3)
        else:
            grp_disp = "All (BE 1 / OK 1)"
            m_str = f"{r['alternative_n']}/66 ({r['sites']} sites)"
            w_str = "0 (0)"
            p_gap = r["reporting_status"]
            a_gap = "—"
            p_r = "—"
            a_r = "—"

        csv_rows.append({
            "Panel": "C_SZA_k2_005_matched_comparison", "PAR_representation_or_Group": grp_disp,
            "Season": ph, "k2_lower_bound": "0.05", "Local_RMSE_QA_rule": "Rel. <= 16.7% / 25.0% |A1|",
            "SOS_denominator": "76" if ph == "SOS" else "", "EOS_denominator": "66" if ph == "EOS" else "",
            "Fit_failures_or_Matched_n": m_str, "Within_n_sites": w_str,
            "Matched_primary_PAR_minus_EVI_d": p_gap, "Alternative_PAR_minus_EVI_d": a_gap,
            "Matched_primary_within_r": p_r, "Alternative_within_r": a_r,
        })
        rows_c.append([
            ph_disp if (ph == "EOS" or sp == "All") else "",
            grp_disp, m_str, w_str, p_gap, a_gap, p_r, a_r,
        ])

    block_a = TableBlock(
        panel_title="Panel A. PAR-only reconstruction convergence and QA outcomes across all eligible paired site-years (n = 85 across 30 sites)",
        headers=[
            "PAR representation", "k₂ min (d⁻¹)", "Local RMSE QA rule", "Fail (n)",
            "SOS QA2 (n/85)", "EOS QA2 (n/85)", "EOS QA1 / QA0", "EOS t₂ hits", "EOS k₂ margin (floor)",
        ],
        rows=rows_a,
        col_widths_in=[2.35, 0.72, 1.50, 0.56, 1.05, 1.05, 0.90, 0.75, 1.25],
        alignments=["left", "center", "left", "center", "center", "center", "center", "center", "center"],
    )
    block_b = TableBlock(
        panel_title="Panel B. Joint EVI–PAR retention within the primary joint-QA2 samples (Spring denominator n = 76 [30 sites]; Autumn denominator n = 66 [29 sites])",
        headers=[
            "PAR representation", "k₂ min (d⁻¹)", "Local RMSE QA rule",
            "Spring retention (n/76)", "Autumn retention (n/66)", "EOS QA1 / QA0", "EOS t₂ hits", "EOS k₂ margin (floor)",
        ],
        rows=rows_b,
        col_widths_in=[2.45, 0.75, 1.55, 1.25, 1.25, 0.90, 0.73, 1.25],
        alignments=["left", "center", "left", "center", "center", "center", "center", "center"],
    )
    block_c = TableBlock(
        panel_title="Panel C. Original-bound SZA-adjusted optical depth (k₂ >= 0.05) comparisons against matched primary joint-QA2 subsets (moved from Table S8)",
        headers=[
            "Season", "Group", "Matched n (sites)", "Within n (sites)",
            "Matched primary PAR − EVI (d)", "SZA (k₂ >= 0.05) PAR − EVI (d)",
            "Matched primary within r", "SZA (k₂ >= 0.05) within r",
        ],
        rows=rows_c,
        col_widths_in=[1.05, 1.15, 1.20, 0.95, 1.48, 1.48, 1.41, 1.41],
        alignments=["left", "left", "center", "center", "center", "center", "center", "center"],
    )

    return TableSpec(
        table_id="Table S9",
        section_label="S4. Methodological sensitivity",
        title="Quality retention and parameter-bound sensitivity of PAR transformations",
        csv_filename="Table_S9_par_transformation_qa.csv",
        docx_filename="Table_S9_par_transformation_qa.docx",
        sheet_name="Table S9",
        landscape=True,
        page_break_before=True,
        caption=(
            "Table S9. PAR-only reconstruction convergence and quality tier outcomes across all paired site-years (Panel A), "
            "retention within primary joint-QA2 spring and autumn samples (Panel B), and matched original-bound SZA sensitivity comparisons (Panel C; 2023–2025)."
        ),
        notes=[
            "Denominators and QA distinction: Panel A evaluates PAR-only double-logistic convergence and QA outcomes across all 85 eligible paired Beech/Oak site-years (30 sites; Primary SOS PAR-only QA2 = 80/85 [94.1%], EOS = 73/85 [85.9%]). Panel B evaluates joint EVI–PAR QA2 retention separately within the primary Spring (n = 76 across 30 sites) and Autumn (n = 66 across 29 sites) analytical denominators (0 fit failures occur inside either primary joint-QA2 subset).",
            "Local RMSE rules and parameter-bound checks: Primary inverted transmission (1 − T_PAR) uses absolute RMSE thresholds of <= 0.10 (QA2) and <= 0.15 (QA1) over ±22.5 d; optical depth (−ln T_PAR) and SZA-adjusted optical depth use amplitude-relative thresholds of <= 16.7% (QA2) and <= 25.0% (QA1) of |A1|. Transition timing hits (t2 within 2% of [200, 365] d) demote QA to 0; slope hits (k2 within 2% of [k2_min, 1.0], i.e. <= 0.069 for k2_min = 0.05 and <= 0.0445 for k2_min = 0.025) cap QA at 1. Exact floor hits indicate k2 <= k2_min + 0.001.",
            "Matched primary comparisons (Panel C): Compares original-bound SZA-adjusted optical depth (k2 >= 0.05) against the primary method on the identical matched dual-QA2 subset (Spring n = 72/30 sites, within n = 69/27; Autumn n = 2/66 QA2 [1 Beech, 1 Oak], 0 multi-year sites, precluding within-site estimation). CIs are 95% whole-site cluster bootstrap intervals (B = 10,000, seed 20261110).",
            "*Exploratory status: SZA-adjusted optical depth uses daylight-weighted cos(theta_eff) (Spencer, 1971) purely as a sensitivity test; daily below-canopy PAR integrates direct and diffuse radiation under heterogeneous canopies and is not a physically validated radiative correction.",
        ],
        csv_fields=csv_fields,
        csv_rows=csv_rows,
        blocks=[block_a, block_b, block_c],
    )


# ---------------------------------------------------------------------------
# DOCX Builder (Clean Booktabs Formatting Using Template Styles/Font)
# ---------------------------------------------------------------------------
def _make_r(text: str, bold: bool = False, italic: bool = False, sz: int = 18, color: str | None = None):
    r = etree.Element(f"{W}r")
    rPr = etree.SubElement(r, f"{W}rPr")
    rf = etree.SubElement(rPr, f"{W}rFonts")
    rf.set(f"{W}ascii", "Bitter")
    rf.set(f"{W}hAnsi", "Bitter")
    rf.set(f"{W}cs", "Bitter")
    if bold:
        etree.SubElement(rPr, f"{W}b")
        etree.SubElement(rPr, f"{W}bCs")
    if italic:
        etree.SubElement(rPr, f"{W}i")
        etree.SubElement(rPr, f"{W}iCs")
    if color:
        c = etree.SubElement(rPr, f"{W}color")
        c.set(f"{W}val", color)
    s = etree.SubElement(rPr, f"{W}sz")
    s.set(f"{W}val", str(sz))
    scs = etree.SubElement(rPr, f"{W}szCs")
    scs.set(f"{W}val", str(sz))
    t = etree.SubElement(r, f"{W}t")
    if text.startswith(" ") or text.endswith(" ") or "  " in text:
        t.set(f"{XML}space", "preserve")
    t.text = text
    return r


def _make_p(runs: list, jc: str = "left", before: int = 0, after: int = 80, line: int = 240, keep_next: bool = False, page_break_before: bool = False, pStyle: str | None = None):
    p = etree.Element(f"{W}p")
    pPr = etree.SubElement(p, f"{W}pPr")
    if pStyle:
        ps = etree.SubElement(pPr, f"{W}pStyle")
        ps.set(f"{W}val", pStyle)
    if keep_next:
        etree.SubElement(pPr, f"{W}keepNext")
    if page_break_before:
        etree.SubElement(pPr, f"{W}pageBreakBefore")
    sp = etree.SubElement(pPr, f"{W}spacing")
    sp.set(f"{W}before", str(before))
    sp.set(f"{W}after", str(after))
    sp.set(f"{W}line", str(line))
    sp.set(f"{W}lineRule", "auto")
    j = etree.SubElement(pPr, f"{W}jc")
    j.set(f"{W}val", jc)
    for r in runs:
        p.append(r)
    return p


def _set_cell_borders(tcPr, top=None, bottom=None):
    tcBorders = etree.SubElement(tcPr, f"{W}tcBorders")
    for side_name, sz in [("top", top), ("bottom", bottom), ("left", None), ("right", None)]:
        el = etree.SubElement(tcBorders, f"{W}{side_name}")
        if sz:
            el.set(f"{W}val", "single")
            el.set(f"{W}sz", str(sz))
            el.set(f"{W}space", "0")
            el.set(f"{W}color", "222222")
        else:
            el.set(f"{W}val", "none")


def build_docx_table_el(block: TableBlock, font_sz: int = 17) -> etree._Element:
    tbl = etree.Element(f"{W}tbl")
    total_twips = int(round(sum(block.col_widths_in) * 1440))

    tblPr = etree.SubElement(tbl, f"{W}tblPr")
    tblW = etree.SubElement(tblPr, f"{W}tblW")
    tblW.set(f"{W}w", str(total_twips))
    tblW.set(f"{W}type", "dxa")
    tblLay = etree.SubElement(tblPr, f"{W}tblLayout")
    tblLay.set(f"{W}type", "fixed")
    # Zero vertical rules on table level
    tblBorders = etree.SubElement(tblPr, f"{W}tblBorders")
    for bname in ["top", "left", "bottom", "right", "insideH", "insideV"]:
        b = etree.SubElement(tblBorders, f"{W}{bname}")
        b.set(f"{W}val", "none")
    cellMar = etree.SubElement(tblPr, f"{W}tblCellMar")
    for mname, val in [("top", 45), ("bottom", 45), ("left", 65), ("right", 65)]:
        m = etree.SubElement(cellMar, f"{W}{mname}")
        m.set(f"{W}w", str(val))
        m.set(f"{W}type", "dxa")

    tblGrid = etree.SubElement(tbl, f"{W}tblGrid")
    col_twips = [int(round(w * 1440)) for w in block.col_widths_in]
    for cw in col_twips:
        gc = etree.SubElement(tblGrid, f"{W}gridCol")
        gc.set(f"{W}w", str(cw))

    # Header row
    tr_h = etree.SubElement(tbl, f"{W}tr")
    trPr_h = etree.SubElement(tr_h, f"{W}trPr")
    etree.SubElement(trPr_h, f"{W}tblHeader")
    etree.SubElement(trPr_h, f"{W}cantSplit")
    for j, h_txt in enumerate(block.headers):
        tc = etree.SubElement(tr_h, f"{W}tc")
        tcPr = etree.SubElement(tc, f"{W}tcPr")
        tcW = etree.SubElement(tcPr, f"{W}tcW")
        tcW.set(f"{W}w", str(col_twips[j]))
        tcW.set(f"{W}type", "dxa")
        va = etree.SubElement(tcPr, f"{W}vAlign")
        va.set(f"{W}val", "center")
        _set_cell_borders(tcPr, top=12, bottom=6)
        tc.append(_make_p([_make_r(h_txt, bold=True, sz=font_sz)], jc=block.alignments[j], before=10, after=10, line=220))

    # Data rows
    n_rows = len(block.rows)
    for i, row in enumerate(block.rows):
        tr = etree.SubElement(tbl, f"{W}tr")
        trPr = etree.SubElement(tr, f"{W}trPr")
        etree.SubElement(trPr, f"{W}cantSplit")
        is_bold = i in block.bold_rows
        is_last = (i == n_rows - 1)
        for j, val in enumerate(row):
            tc = etree.SubElement(tr, f"{W}tc")
            tcPr = etree.SubElement(tc, f"{W}tcPr")
            tcW = etree.SubElement(tcPr, f"{W}tcW")
            tcW.set(f"{W}w", str(col_twips[j]))
            tcW.set(f"{W}type", "dxa")
            va = etree.SubElement(tcPr, f"{W}vAlign")
            va.set(f"{W}val", "center")
            _set_cell_borders(tcPr, top=None, bottom=12 if is_last else None)
            tc.append(_make_p([_make_r(str(val), bold=is_bold, sz=font_sz)], jc=block.alignments[j], before=5, after=5, line=220))

    return tbl


def _sect_pr(landscape: bool) -> etree._Element:
    sp = etree.Element(f"{W}sectPr")
    pgSz = etree.SubElement(sp, f"{W}pgSz")
    if landscape:
        pgSz.set(f"{W}w", "16838")
        pgSz.set(f"{W}h", "11906")
        pgSz.set(f"{W}orient", "landscape")
    else:
        pgSz.set(f"{W}w", "11906")
        pgSz.set(f"{W}h", "16838")
    pgMar = etree.SubElement(sp, f"{W}pgMar")
    # 0.78 in margins -> usable width: Portrait 6.70 in, Landscape 10.13 in
    for k, v in [("top", "1133"), ("right", "1133"), ("bottom", "1133"), ("left", "1133"), ("header", "720"), ("footer", "720"), ("gutter", "0")]:
        pgMar.set(f"{W}{k}", v)
    return sp


def _render_table_spec_into_body(body: etree._Element, spec: TableSpec, add_section_heading: bool = False, page_break_before: bool = False):
    if add_section_heading:
        body.append(
            _make_p(
                [_make_r(spec.section_label, bold=True, sz=22, color="1E293B")],
                jc="left", before=100, after=80, keep_next=True, page_break_before=page_break_before,
            )
        )
        page_break_before = False

    # Caption: bold "Table S#." followed by regular caption text
    prefix = f"{spec.table_id}."
    rest = spec.caption[len(prefix):] if spec.caption.startswith(prefix) else " " + spec.caption
    body.append(
        _make_p(
            [_make_r(prefix, bold=True, sz=19), _make_r(rest, bold=False, sz=19)],
            jc="left", before=80, after=60, line=240, keep_next=True, page_break_before=page_break_before,
        )
    )

    font_sz = 15 if spec.landscape else 17  # 7.5 pt landscape / 8.5 pt portrait
    for b_idx, blk in enumerate(spec.blocks):
        if blk.panel_title:
            body.append(
                _make_p(
                    [_make_r(blk.panel_title, bold=True, italic=False, sz=17)],
                    jc="left", before=60 if b_idx > 0 else 20, after=35, line=230, keep_next=True,
                    page_break_before=blk.page_break_before,
                )
            )
        body.append(build_docx_table_el(blk, font_sz=font_sz))

    # Notes below table
    for n_idx, note in enumerate(spec.notes):
        body.append(
            _make_p(
                [_make_r(note, sz=15, color="333333")],
                jc="left", before=55 if n_idx == 0 else 25, after=25, line=220,
            )
        )


def write_docx_from_template(out_path: str, specs: list[TableSpec], is_combined: bool = False):
    with zipfile.ZipFile(TEMPLATE_DOCX, "r") as zin:
        items = [(info, zin.read(info.filename)) for info in zin.infolist()]
        doc_xml = zin.read("word/document.xml")

    parser = etree.XMLParser(remove_blank_text=False)
    root = etree.fromstring(doc_xml, parser=parser)
    body = root.find(f"{W}body")
    for ch in list(body):
        body.remove(ch)

    if is_combined:
        body.append(
            _make_p(
                [_make_r("Supplementary Tables (S1–S9)", bold=True, sz=26)],
                jc="left", before=0, after=60,
            )
        )
        body.append(
            _make_p(
                [
                    _make_r(
                        "Seasonal divergence in forest phenology derived from satellite optical greenness and below-canopy light transmission (ISPRS Open Journal of Photogrammetry and Remote Sensing)",
                        italic=True, sz=18, color="444444",
                    )
                ],
                jc="left", before=0, after=120,
            )
        )

    seen_sections = set()
    for idx, spec in enumerate(specs):
        add_sec = is_combined and (spec.section_label not in seen_sections)
        seen_sections.add(spec.section_label)

        same_orient_prev = (idx > 0) and (specs[idx - 1].landscape == spec.landscape)
        pb_before = bool(is_combined and same_orient_prev and spec.page_break_before)

        _render_table_spec_into_body(
            body, spec,
            add_section_heading=add_sec,
            page_break_before=pb_before,
        )

        # Insert Word section break ONLY when page orientation changes (Portrait <-> Landscape)
        if is_combined and idx < len(specs) - 1 and (spec.landscape != specs[idx + 1].landscape):
            p_brk = etree.Element(f"{W}p")
            pPr = etree.SubElement(p_brk, f"{W}pPr")
            pPr.append(_sect_pr(spec.landscape))
            body.append(p_brk)

    body.append(_sect_pr(specs[-1].landscape))

    new_doc_xml = etree.tostring(root, xml_declaration=True, encoding="UTF-8", standalone=True)
    with zipfile.ZipFile(out_path, "w", compression=zipfile.ZIP_DEFLATED) as zout:
        for info, data in items:
            if info.filename == "word/document.xml":
                zout.writestr(info, new_doc_xml)
            else:
                zout.writestr(info, data)


# ---------------------------------------------------------------------------
# XLSX Workbook Builder
# ---------------------------------------------------------------------------
def write_xlsx(out_path: str, specs: list[TableSpec]):
    wb = openpyxl.Workbook()
    wb.remove(wb.active)

    thin = Side(style="thin", color="444444")
    med = Side(style="medium", color="222222")
    font_cap = Font(name="Bitter", size=10, bold=True)
    font_panel = Font(name="Bitter", size=9.5, bold=True)
    font_hdr = Font(name="Bitter", size=9, bold=True)
    font_body = Font(name="Bitter", size=9, bold=False)
    font_bold = Font(name="Bitter", size=9, bold=True)
    font_note = Font(name="Bitter", size=8.5, italic=False, color="333333")

    for spec in specs:
        ws = wb.create_sheet(title=spec.sheet_name)
        ws.views.sheetView[0].showGridLines = True
        max_cols = max(len(b.headers) for b in spec.blocks)

        r_ptr = 1
        ws.cell(r_ptr, 1, spec.caption).font = font_cap
        ws.merge_cells(start_row=r_ptr, start_column=1, end_row=r_ptr, end_column=max_cols)
        ws.cell(r_ptr, 1).alignment = Alignment(wrap_text=True, vertical="center")
        ws.row_dimensions[r_ptr].height = 28
        r_ptr += 2

        for blk in spec.blocks:
            n_cols = len(blk.headers)
            if blk.panel_title:
                ws.cell(r_ptr, 1, blk.panel_title).font = font_panel
                ws.merge_cells(start_row=r_ptr, start_column=1, end_row=r_ptr, end_column=n_cols)
                r_ptr += 1

            for j, h in enumerate(blk.headers, start=1):
                c = ws.cell(r_ptr, j, h)
                c.font = font_hdr
                c.border = Border(top=med, bottom=thin)
                c.alignment = Alignment(horizontal=blk.alignments[j - 1], vertical="center", wrap_text=True)
            ws.row_dimensions[r_ptr].height = 24
            r_ptr += 1

            for i, row in enumerate(blk.rows):
                is_last = (i == len(blk.rows) - 1)
                is_bold = i in blk.bold_rows
                for j, val in enumerate(row, start=1):
                    c = ws.cell(r_ptr, j, val)
                    c.font = font_bold if is_bold else font_body
                    c.border = Border(bottom=med if is_last else None)
                    c.alignment = Alignment(horizontal=blk.alignments[j - 1], vertical="center", wrap_text=True)
                r_ptr += 1
            r_ptr += 1

        for note in spec.notes:
            c = ws.cell(r_ptr, 1, note)
            c.font = font_note
            ws.merge_cells(start_row=r_ptr, start_column=1, end_row=r_ptr, end_column=max_cols)
            c.alignment = Alignment(wrap_text=True, vertical="top")
            ws.row_dimensions[r_ptr].height = 26
            r_ptr += 1

        # Set generous column widths from DOCX widths
        col_max_w = {}
        for blk in spec.blocks:
            for j, w_in in enumerate(blk.col_widths_in, start=1):
                col_max_w[j] = max(col_max_w.get(j, 12), round(w_in * 13.5, 1))
        for j, w_ch in col_max_w.items():
            ws.column_dimensions[get_column_letter(j)].width = max(12, w_ch)

    wb.save(out_path)


def main():
    global ROOT, OUT_DIR, TABLES_DIR, SCRIPTS_DIR, TEMPLATE_DOCX
    ap = argparse.ArgumentParser(description="Build supplementary tables S1-S9 (CSV, XLSX, optional DOCX)")
    ap.add_argument("--root", default=ROOT, help="Workflow working directory root")
    ap.add_argument("--template-docx", default=TEMPLATE_DOCX, help="Optional reference DOCX template for Word export")
    args, _ = ap.parse_known_args()
    ROOT = os.path.abspath(args.root)
    OUT_DIR = os.path.join(ROOT, "supplementary_publication")
    TABLES_DIR = os.path.join(OUT_DIR, "tables")
    SCRIPTS_DIR = os.path.join(OUT_DIR, "scripts")
    TEMPLATE_DOCX = args.template_docx
    os.makedirs(TABLES_DIR, exist_ok=True)
    specs = [
        build_table_s1(), build_table_s2(), build_table_s3(),
        build_table_s4(), build_table_s5(), build_table_s6(),
        build_table_s7(), build_table_s8(), build_table_s9(),
    ]
    has_tpl = bool(TEMPLATE_DOCX and os.path.exists(TEMPLATE_DOCX))
    for spec in specs:
        csv_p = write_csv(spec.csv_filename, spec.csv_fields, spec.csv_rows)
        if has_tpl:
            docx_p = os.path.join(TABLES_DIR, spec.docx_filename)
            write_docx_from_template(docx_p, [spec], is_combined=False)
        print(f"Built {spec.table_id}: {os.path.basename(csv_p)} ({len(spec.csv_rows)} rows)")
    if has_tpl:
        comb_docx = os.path.join(TABLES_DIR, "Supplementary_Tables_S1_to_S9.docx")
        write_docx_from_template(comb_docx, specs, is_combined=True)
        print("Built combined DOCX:", comb_docx)
    else:
        print("[INFO] No --template-docx supplied; exported CSV and XLSX only.")
    comb_xlsx = os.path.join(TABLES_DIR, "Supplementary_Tables_S1_to_S9.xlsx")
    write_xlsx(comb_xlsx, specs)
    print("Built combined XLSX:", comb_xlsx)


if __name__ == "__main__":
    main()
