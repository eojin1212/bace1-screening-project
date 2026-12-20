"""Comprehensive distribution analysis of all 52 base ADMET-AI endpoints across 7 cohorts:
  1. DrugBank Approved (n=2,845)
  2. CNS Approved (ATC N, n=388)
  3. BACE1 2-of-3 Consensus Candidates (n=419,865)
  4. ADMET Passed Combined (Tier 1 + Tier 2, n=21,724)
  5. Tier 1 Candidates (n=4,367)
  6. Final Option C Candidates (n=185)
  7. Core Tier C1 Candidates (n=43)

Outputs (in experiment/admet_52_distribution_analysis/):
  - admet_52_descriptive_stats_7cohorts.tsv (364 rows: 52 endpoints x 7 cohorts)
  - admet_52_filtering_shifts_and_boundaries.tsv (52 rows: stage shifts, KS proximity to CNS, bimodality, valleys, outlier rates)
  - admet_52_analysis_summary.json
  - figures/: 7 domain Hist+KDE plates, 7 domain 7-cohort Boxplot plates, and 3 publication summary/spotlight plates (300 DPI).

Read-only on all original datasets; zero modification of existing candidates or raw files.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, ks_2samp, kurtosis, skew

ROOT = Path(__file__).resolve().parents[2]
EXP = ROOT / "experiment"
OUT_DIR = EXP / "admet_52_distribution_analysis"
FIG_DIR = OUT_DIR / "figures"

DRUGBANK_CSV = ROOT / "admet-gpu-env/Lib/site-packages/admet_ai/resources/data/drugbank_approved.csv"
FULL_419K_TSV = EXP / "bace_admet_full_predictions.tsv.gz"
TIER1_TSV = EXP / "bace_admet_tier1_candidates.tsv.gz"
TIER2_TSV = EXP / "bace_admet_tier2_candidates.tsv.gz"
FINAL185_TSV = EXP / "final_candidates_optionC/final_candidates_optionC_185.tsv.gz"
CORE43_TSV = EXP / "final_candidates_optionC/final_tierC1_core_43.tsv.gz"

SEED = 20261213

# ---------------------------------------------------------------------------
# Metadata for all 52 base ADMET-AI endpoints
# (endpoint, domain_key, domain_name, etype, unit, fav_dir, role, thresholds)
# thresholds: list of (value, label, style_kind) where style_kind in {"hard", "tier1", "aux", "warn"}
# ---------------------------------------------------------------------------
ENDPOINTS_52: list[dict[str, Any]] = [
    # G1: Physicochemical (8)
    {"col": "molecular_weight", "grp": "G1_physicochemical", "grp_title": "G1. Physicochemical Properties (8)", "type": "reg", "unit": "Da", "fav": "lower (<=500)", "role": "Mandatory", "thrs": [(500.0, "Mand <=500", "hard")]},
    {"col": "logP", "grp": "G1_physicochemical", "grp_title": "G1. Physicochemical Properties (8)", "type": "reg", "unit": "logP", "fav": "moderate (<=5)", "role": "Mandatory", "thrs": [(5.0, "Mand <=5.0", "hard")]},
    {"col": "tpsa", "grp": "G1_physicochemical", "grp_title": "G1. Physicochemical Properties (8)", "type": "reg", "unit": "A^2", "fav": "lower (<=90)", "role": "Mandatory", "thrs": [(90.0, "Mand <=90", "hard")]},
    {"col": "hydrogen_bond_donors", "grp": "G1_physicochemical", "grp_title": "G1. Physicochemical Properties (8)", "type": "int", "unit": "count", "fav": "lower (<=3)", "role": "Mandatory", "thrs": [(3.0, "Mand <=3", "hard")]},
    {"col": "hydrogen_bond_acceptors", "grp": "G1_physicochemical", "grp_title": "G1. Physicochemical Properties (8)", "type": "int", "unit": "count", "fav": "moderate (<=10)", "role": "Descriptive", "thrs": [(10.0, "Ro5 <=10", "aux")]},
    {"col": "QED", "grp": "G1_physicochemical", "grp_title": "G1. Physicochemical Properties (8)", "type": "reg", "unit": "score [0-1]", "fav": "higher (>=0.5)", "role": "Tier 1", "thrs": [(0.50, "Tier1 >=0.50", "tier1")]},
    {"col": "Lipinski", "grp": "G1_physicochemical", "grp_title": "G1. Physicochemical Properties (8)", "type": "int", "unit": "rules (0-4)", "fav": "higher (>=3)", "role": "Pre-filter", "thrs": [(3.0, "Pre >=3", "aux")]},
    {"col": "stereo_centers", "grp": "G1_physicochemical", "grp_title": "G1. Physicochemical Properties (8)", "type": "int", "unit": "count", "fav": "moderate", "role": "Descriptive", "thrs": []},

    # G2: Structural Alerts & Physical Solubility/Lipophilicity (6)
    {"col": "PAINS_alert", "grp": "G2_alerts_solubility", "grp_title": "G2. Structural Alerts & Solubility/Lipophilicity (6)", "type": "int", "unit": "count", "fav": "0", "role": "Mandatory", "thrs": [(0.0, "Mand =0", "hard")]},
    {"col": "BRENK_alert", "grp": "G2_alerts_solubility", "grp_title": "G2. Structural Alerts & Solubility/Lipophilicity (6)", "type": "int", "unit": "count", "fav": "0", "role": "Tier 1", "thrs": [(0.0, "Tier1 =0", "tier1")]},
    {"col": "NIH_alert", "grp": "G2_alerts_solubility", "grp_title": "G2. Structural Alerts & Solubility/Lipophilicity (6)", "type": "int", "unit": "count", "fav": "0", "role": "Mandatory", "thrs": [(0.0, "Mand =0", "hard")]},
    {"col": "Solubility_AqSolDB", "grp": "G2_alerts_solubility", "grp_title": "G2. Structural Alerts & Solubility/Lipophilicity (6)", "type": "reg", "unit": "log(mol/L)", "fav": "higher (>=-5)", "role": "Mandatory", "thrs": [(-5.0, "Mand >=-5.0", "hard")]},
    {"col": "Lipophilicity_AstraZeneca", "grp": "G2_alerts_solubility", "grp_title": "G2. Structural Alerts & Solubility/Lipophilicity (6)", "type": "reg", "unit": "logD7.4", "fav": "moderate (1-4)", "role": "Auxiliary", "thrs": []},
    {"col": "HydrationFreeEnergy_FreeSolv", "grp": "G2_alerts_solubility", "grp_title": "G2. Structural Alerts & Solubility/Lipophilicity (6)", "type": "reg", "unit": "kcal/mol", "fav": "context", "role": "Auxiliary", "thrs": []},

    # G3: Absorption & CNS Entry (6)
    {"col": "BBB_Martins", "grp": "G3_absorption_bbb", "grp_title": "G3. Absorption & Blood-Brain Barrier Penetration (6)", "type": "clf", "unit": "prob", "fav": "higher", "role": "Mandatory (Ext)", "thrs": [(0.7518613934516907, "Mand >=0.752", "hard"), (0.50, "Def 0.5", "aux")]},
    {"col": "Caco2_Wang", "grp": "G3_absorption_bbb", "grp_title": "G3. Absorption & Blood-Brain Barrier Penetration (6)", "type": "reg", "unit": "log10(cm/s)", "fav": "higher (>=-5.15)", "role": "Tier 1", "thrs": [(-5.15, "Tier1 >=-5.15", "tier1")]},
    {"col": "HIA_Hou", "grp": "G3_absorption_bbb", "grp_title": "G3. Absorption & Blood-Brain Barrier Penetration (6)", "type": "clf", "unit": "prob", "fav": "higher", "role": "Auxiliary (Demoted)", "thrs": [(0.50, "Aux 0.50", "aux")]},
    {"col": "Bioavailability_Ma", "grp": "G3_absorption_bbb", "grp_title": "G3. Absorption & Blood-Brain Barrier Penetration (6)", "type": "clf", "unit": "prob", "fav": "higher", "role": "Auxiliary", "thrs": [(0.50, "Ref 0.50", "aux")]},
    {"col": "PAMPA_NCATS", "grp": "G3_absorption_bbb", "grp_title": "G3. Absorption & Blood-Brain Barrier Penetration (6)", "type": "clf", "unit": "prob", "fav": "higher", "role": "Auxiliary", "thrs": [(0.50, "Ref 0.50", "aux")]},
    {"col": "Pgp_Broccatelli", "grp": "G3_absorption_bbb", "grp_title": "G3. Absorption & Blood-Brain Barrier Penetration (6)", "type": "clf", "unit": "prob (inhib)", "fav": "lower", "role": "Auxiliary", "thrs": [(0.50, "Ref 0.50", "aux")]},

    # G4: Distribution & Excretion (5)
    {"col": "PPBR_AZ", "grp": "G4_dist_excretion", "grp_title": "G4. Distribution & Excretion / PK (5)", "type": "reg", "unit": "% bound", "fav": "lower (<95%)", "role": "Auxiliary", "thrs": [(90.0, "Ref 90%", "aux")]},
    {"col": "VDss_Lombardo", "grp": "G4_dist_excretion", "grp_title": "G4. Distribution & Excretion / PK (5)", "type": "reg", "unit": "L/kg", "fav": "moderate", "role": "Warning (Low R2)", "thrs": []},
    {"col": "Half_Life_Obach", "grp": "G4_dist_excretion", "grp_title": "G4. Distribution & Excretion / PK (5)", "type": "reg", "unit": "hr", "fav": "moderate", "role": "Warning (Low R2)", "thrs": []},
    {"col": "Clearance_Hepatocyte_AZ", "grp": "G4_dist_excretion", "grp_title": "G4. Distribution & Excretion / PK (5)", "type": "reg", "unit": "uL/min/1e6", "fav": "lower", "role": "Warning (Low R2)", "thrs": []},
    {"col": "Clearance_Microsome_AZ", "grp": "G4_dist_excretion", "grp_title": "G4. Distribution & Excretion / PK (5)", "type": "reg", "unit": "mL/min/g", "fav": "lower", "role": "Warning (Low R2)", "thrs": []},

    # G5: Metabolism - CYP Inhibitors & Substrates (8)
    {"col": "CYP1A2_Veith", "grp": "G5_metabolism_cyp", "grp_title": "G5. Metabolism — CYP450 Inhibitors & Substrates (8)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning (CYP)", "thrs": [(0.50, "Warn 0.50", "warn")]},
    {"col": "CYP2C19_Veith", "grp": "G5_metabolism_cyp", "grp_title": "G5. Metabolism — CYP450 Inhibitors & Substrates (8)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning (CYP)", "thrs": [(0.50, "Warn 0.50", "warn")]},
    {"col": "CYP2C9_Veith", "grp": "G5_metabolism_cyp", "grp_title": "G5. Metabolism — CYP450 Inhibitors & Substrates (8)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning (CYP)", "thrs": [(0.50, "Warn 0.50", "warn")]},
    {"col": "CYP2D6_Veith", "grp": "G5_metabolism_cyp", "grp_title": "G5. Metabolism — CYP450 Inhibitors & Substrates (8)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning (CYP)", "thrs": [(0.50, "Warn 0.50", "warn")]},
    {"col": "CYP3A4_Veith", "grp": "G5_metabolism_cyp", "grp_title": "G5. Metabolism — CYP450 Inhibitors & Substrates (8)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning (CYP)", "thrs": [(0.50, "Warn 0.50", "warn")]},
    {"col": "CYP2C9_Substrate_CarbonMangels", "grp": "G5_metabolism_cyp", "grp_title": "G5. Metabolism — CYP450 Inhibitors & Substrates (8)", "type": "clf", "unit": "prob", "fav": "context", "role": "Auxiliary", "thrs": [(0.50, "Ref 0.50", "aux")]},
    {"col": "CYP2D6_Substrate_CarbonMangels", "grp": "G5_metabolism_cyp", "grp_title": "G5. Metabolism — CYP450 Inhibitors & Substrates (8)", "type": "clf", "unit": "prob", "fav": "context", "role": "Auxiliary", "thrs": [(0.50, "Ref 0.50", "aux")]},
    {"col": "CYP3A4_Substrate_CarbonMangels", "grp": "G5_metabolism_cyp", "grp_title": "G5. Metabolism — CYP450 Inhibitors & Substrates (8)", "type": "clf", "unit": "prob", "fav": "context", "role": "Auxiliary", "thrs": [(0.50, "Ref 0.50", "aux")]},

    # G6: Core Toxicity (7)
    {"col": "AMES", "grp": "G6_core_toxicity", "grp_title": "G6. Core Toxicity Endpoints (7)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Mandatory (Ext)", "thrs": [(0.48056650161743164, "Mand <0.481", "hard")]},
    {"col": "hERG", "grp": "G6_core_toxicity", "grp_title": "G6. Core Toxicity Endpoints (7)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Tier 1 (Ext)", "thrs": [(0.7394779920578003, "Tier1 <0.739", "tier1"), (0.50, "Low <0.50", "aux")]},
    {"col": "DILI", "grp": "G6_core_toxicity", "grp_title": "G6. Core Toxicity Endpoints (7)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning Only", "thrs": [(0.50, "Warn 0.50", "warn")]},
    {"col": "ClinTox", "grp": "G6_core_toxicity", "grp_title": "G6. Core Toxicity Endpoints (7)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Auxiliary (Demoted)", "thrs": [(0.50, "Aux 0.50", "aux")]},
    {"col": "Carcinogens_Lagunin", "grp": "G6_core_toxicity", "grp_title": "G6. Core Toxicity Endpoints (7)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Auxiliary", "thrs": [(0.50, "Ref 0.50", "aux")]},
    {"col": "Skin_Reaction", "grp": "G6_core_toxicity", "grp_title": "G6. Core Toxicity Endpoints (7)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Auxiliary", "thrs": [(0.50, "Ref 0.50", "aux")]},
    {"col": "LD50_Zhu", "grp": "G6_core_toxicity", "grp_title": "G6. Core Toxicity Endpoints (7)", "type": "reg", "unit": "log(1/(mol/kg))", "fav": "lower", "role": "Auxiliary", "thrs": []},

    # G7: Tox21 NR & SR (12)
    {"col": "NR-AR", "grp": "G7_tox21", "grp_title": "G7. Tox21 Nuclear Receptor & Stress Response (12)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning (Tox21)", "thrs": [(0.50, "Warn 0.50", "warn")]},
    {"col": "NR-AR-LBD", "grp": "G7_tox21", "grp_title": "G7. Tox21 Nuclear Receptor & Stress Response (12)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning (Tox21)", "thrs": [(0.50, "Warn 0.50", "warn")]},
    {"col": "NR-AhR", "grp": "G7_tox21", "grp_title": "G7. Tox21 Nuclear Receptor & Stress Response (12)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning (Tox21)", "thrs": [(0.50, "Warn 0.50", "warn")]},
    {"col": "NR-Aromatase", "grp": "G7_tox21", "grp_title": "G7. Tox21 Nuclear Receptor & Stress Response (12)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning (Tox21)", "thrs": [(0.50, "Warn 0.50", "warn")]},
    {"col": "NR-ER", "grp": "G7_tox21", "grp_title": "G7. Tox21 Nuclear Receptor & Stress Response (12)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning (Tox21)", "thrs": [(0.50, "Warn 0.50", "warn")]},
    {"col": "NR-ER-LBD", "grp": "G7_tox21", "grp_title": "G7. Tox21 Nuclear Receptor & Stress Response (12)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning (Tox21)", "thrs": [(0.50, "Warn 0.50", "warn")]},
    {"col": "NR-PPAR-gamma", "grp": "G7_tox21", "grp_title": "G7. Tox21 Nuclear Receptor & Stress Response (12)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning (Tox21)", "thrs": [(0.50, "Warn 0.50", "warn")]},
    {"col": "SR-ARE", "grp": "G7_tox21", "grp_title": "G7. Tox21 Nuclear Receptor & Stress Response (12)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning (Tox21)", "thrs": [(0.50, "Warn 0.50", "warn")]},
    {"col": "SR-ATAD5", "grp": "G7_tox21", "grp_title": "G7. Tox21 Nuclear Receptor & Stress Response (12)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning (Tox21)", "thrs": [(0.50, "Warn 0.50", "warn")]},
    {"col": "SR-HSE", "grp": "G7_tox21", "grp_title": "G7. Tox21 Nuclear Receptor & Stress Response (12)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning (Tox21)", "thrs": [(0.50, "Warn 0.50", "warn")]},
    {"col": "SR-MMP", "grp": "G7_tox21", "grp_title": "G7. Tox21 Nuclear Receptor & Stress Response (12)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning (Tox21)", "thrs": [(0.50, "Warn 0.50", "warn")]},
    {"col": "SR-p53", "grp": "G7_tox21", "grp_title": "G7. Tox21 Nuclear Receptor & Stress Response (12)", "type": "clf", "unit": "prob", "fav": "lower", "role": "Warning (Tox21)", "thrs": [(0.50, "Warn 0.50", "warn")]},
]
assert len(ENDPOINTS_52) == 52

COHORT_SPECS = [
    ("DrugBank_2845", "DrugBank Approved (2,845)", "#64748B", "--", 1.3),
    ("CNS_388", "CNS Approved (388)", "#0F766E", "-", 1.8),
    ("BACE1_419865", "BACE1 Pool (419,865)", "#94A3B8", ":", 1.3),
    ("ADMET_21724", "ADMET Pass (21,724)", "#2563EB", "-.", 1.4),
    ("Tier1_4367", "Tier 1 (4,367)", "#7C3AED", "-", 1.5),
    ("Final_185", "Final Option C (185)", "#EA580C", "-", 1.8),
    ("Core_43", "Core Tier C1 (43)", "#DC2626", "-", 2.1),
]


def detect_kde_valley(vals: np.ndarray, lo: float, hi: float, etype: str) -> dict[str, Any]:
    """Estimate Sarle's bimodality coefficient and check for a genuine internal KDE valley."""
    n = len(vals)
    if n < 30 or float(np.std(vals)) < 1e-9 or etype == "int":
        return {"sarle_bc": float("nan"), "is_bimodal_valley": False, "valley_x": None, "valley_depth_ratio": None}
    sk = float(skew(vals))
    ku = float(kurtosis(vals, fisher=True))  # excess kurtosis
    bc = (sk * sk + 1.0) / (ku + 3.0) if (ku + 3.0) > 0 else float("nan")

    rng = np.random.default_rng(SEED)
    sub = rng.choice(vals, size=min(n, 20000), replace=False)
    sub = sub[(sub >= lo) & (sub <= hi)]
    if len(sub) < 50 or float(np.std(sub)) < 1e-9:
        return {"sarle_bc": round(bc, 4), "is_bimodal_valley": False, "valley_x": None, "valley_depth_ratio": None}

    grid = np.linspace(lo, hi, 250)
    try:
        dens = gaussian_kde(sub)(grid)
    except Exception:
        return {"sarle_bc": round(bc, 4), "is_bimodal_valley": False, "valley_x": None, "valley_depth_ratio": None}

    # Find local maxima & minima
    peaks = [i for i in range(2, len(grid) - 2) if dens[i] > dens[i - 1] and dens[i] >= dens[i + 1] and dens[i] > 0.05 * dens.max()]
    if len(peaks) < 2:
        return {"sarle_bc": round(bc, 4), "is_bimodal_valley": False, "valley_x": None, "valley_depth_ratio": None}

    # Take two tallest well-separated peaks (at least 10% of range apart)
    peaks_sorted = sorted(peaks, key=lambda i: dens[i], reverse=True)
    p1 = peaks_sorted[0]
    p2 = None
    for cand in peaks_sorted[1:]:
        if abs(cand - p1) >= 25:
            p2 = cand
            break
    if p2 is None:
        return {"sarle_bc": round(bc, 4), "is_bimodal_valley": False, "valley_x": None, "valley_depth_ratio": None}

    i_lo, i_hi = min(p1, p2), max(p1, p2)
    v_rel = int(np.argmin(dens[i_lo : i_hi + 1]))
    v_idx = i_lo + v_rel
    smaller_peak = min(dens[i_lo], dens[i_hi])
    depth_ratio = float(1.0 - dens[v_idx] / smaller_peak) if smaller_peak > 0 else 0.0
    is_real_valley = depth_ratio >= 0.15
    return {
        "sarle_bc": round(bc, 4),
        "is_bimodal_valley": bool(is_real_valley),
        "valley_x": round(float(grid[v_idx]), 4) if is_real_valley else None,
        "valley_depth_ratio": round(depth_ratio, 3) if is_real_valley else None,
        "peak1_x": round(float(grid[i_lo]), 4),
        "peak2_x": round(float(grid[i_hi]), 4),
    }


def draw_threshold_lines(ax, thrs: list[tuple[float, str, str]], orientation: str = "v") -> None:
    style_map = {
        "hard": ("#B91C1C", "-", 1.5),
        "tier1": ("#7C3AED", "-", 1.4),
        "aux": ("#475569", "--", 1.1),
        "warn": ("#D97706", ":", 1.2),
    }
    for val, lbl, skind in thrs:
        col, ls, lw = style_map[skind]
        if orientation == "v":
            ax.axvline(val, color=col, ls=ls, lw=lw, alpha=0.9)
        else:
            ax.axhline(val, color=col, ls=ls, lw=lw, alpha=0.9)


def get_display_bounds(cohorts: dict[str, pd.DataFrame], col: str, etype: str) -> tuple[float, float]:
    if etype == "clf":
        return 0.0, 1.0
    all_v = np.concatenate([
        cohorts["DrugBank_2845"][col].dropna().to_numpy(dtype=float),
        cohorts["BACE1_419865"][col].dropna().to_numpy(dtype=float),
    ])
    if etype == "int":
        lo = float(np.percentile(all_v, 0.2))
        hi = float(np.percentile(all_v, 99.5))
        return math.floor(lo) - 0.5, math.ceil(hi) + 0.5
    lo = float(np.percentile(all_v, 0.5))
    hi = float(np.percentile(all_v, 99.5))
    if hi <= lo:
        hi = lo + 1.0
    pad = 0.04 * (hi - lo)
    return lo - pad, hi + pad


def plot_single_hist_kde(ax, cohorts: dict[str, pd.DataFrame], meta: dict[str, Any], valley_info: dict[str, Any], rng: np.random.Generator) -> None:
    col = meta["col"]
    etype = meta["type"]
    lo, hi = get_display_bounds(cohorts, col, etype)

    if etype == "int":
        # Clean discrete PMF lines/markers for integer endpoints
        xs = np.arange(max(0, int(math.ceil(lo))), int(math.floor(hi)) + 1)
        if len(xs) > 16:
            xs = np.arange(0, 16)
        b_vals = cohorts["BACE1_419865"][col].dropna().to_numpy(dtype=float)
        b_pmf = np.array([(b_vals == x).mean() for x in xs])
        ax.bar(xs, b_pmf, width=0.68, color="#CBD5E1", alpha=0.55, edgecolor="#94A3B8", lw=0.5)
        for ckey, _, color, ls, lw in COHORT_SPECS:
            if ckey == "BACE1_419865":
                continue
            vv = cohorts[ckey][col].dropna().to_numpy(dtype=float)
            pmf = np.array([(vv == x).mean() for x in xs])
            ax.plot(xs, pmf, color=color, ls=ls, lw=lw, marker="o", markersize=2.8, alpha=0.92)
        ax.set_xlim(xs[0] - 0.6, xs[-1] + 0.6)
        ax.set_ylabel("Proportion", fontsize=7.5)
    else:
        b_vals = cohorts["BACE1_419865"][col].dropna().to_numpy(dtype=float)
        b_clip = b_vals[(b_vals >= lo) & (b_vals <= hi)]
        ax.hist(b_clip, bins=40, range=(lo, hi), density=True, color="#CBD5E1", alpha=0.45, edgecolor="none")
        grid = np.linspace(lo, hi, 200)
        for ckey, _, color, ls, lw in COHORT_SPECS:
            vv = cohorts[ckey][col].dropna().to_numpy(dtype=float)
            vv = vv[(vv >= lo) & (vv <= hi)]
            if len(vv) < 5 or float(np.std(vv)) < 1e-7:
                continue
            if len(vv) > 25000:
                vv = rng.choice(vv, size=25000, replace=False)
            try:
                dens = gaussian_kde(vv)(grid)
                ax.plot(grid, dens, color=color, ls=ls, lw=lw, alpha=0.92)
            except Exception:
                pass
        ax.set_xlim(lo, hi)
        ax.set_ylabel("Density", fontsize=7.5)

    draw_threshold_lines(ax, meta["thrs"], orientation="v")
    if valley_info.get("is_bimodal_valley") and valley_info.get("valley_x") is not None:
        vx = valley_info["valley_x"]
        if lo <= vx <= hi:
            ax.axvline(vx, color="#0D9488", ls=":", lw=1.1, alpha=0.8)

    # Annotate threshold text compactly at top
    thr_txt = ", ".join(lbl for _, lbl, _ in meta["thrs"][:2])
    title_str = f"{col} [{meta['unit']}]"
    ax.set_title(title_str, fontsize=8.8, fontweight="bold", pad=3)
    if thr_txt:
        ax.text(0.98, 0.96, thr_txt, transform=ax.transAxes, ha="right", va="top",
                fontsize=6.5, color="#7F1D1D",
                bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="#E2E8F0", alpha=0.85))
    ax.tick_params(labelsize=7)
    ax.grid(alpha=0.22)


def plot_single_boxplot(ax, cohorts: dict[str, pd.DataFrame], meta: dict[str, Any]) -> None:
    col = meta["col"]
    etype = meta["type"]
    lo, hi = get_display_bounds(cohorts, col, etype)
    data = [cohorts[ckey][col].dropna().to_numpy(dtype=float) for ckey, *_ in COHORT_SPECS]
    colors = [c[2] for c in COHORT_SPECS]
    short_labels = ["DB (2,845)", "CNS (388)", "BACE1 (420k)", "ADMET (21.7k)", "Tier1 (4,367)", "Final (185)", "Core (43)"]

    bp = ax.boxplot(
        data, orientation="horizontal", patch_artist=True, showfliers=False, whis=(5, 95),
        widths=0.62, medianprops=dict(color="black", lw=1.4),
        whiskerprops=dict(color="#475569", lw=0.9), capprops=dict(color="#475569", lw=0.9),
    )
    for patch, col_c in zip(bp["boxes"], colors):
        patch.set_facecolor(col_c)
        patch.set_alpha(0.68)
        patch.set_edgecolor("#1E293B")
        patch.set_linewidth(0.7)

    draw_threshold_lines(ax, meta["thrs"], orientation="v")
    ax.set_xlim(lo, hi)
    ax.set_yticks(range(1, len(short_labels) + 1))
    ax.set_yticklabels(short_labels, fontsize=6.8)
    ax.invert_yaxis()
    ax.set_title(f"{col} [{meta['unit']}] ({meta['role']})", fontsize=8.3, fontweight="bold", pad=3)
    ax.tick_params(axis="x", labelsize=7)
    ax.grid(axis="x", alpha=0.22)


def main() -> None:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    base_cols = [m["col"] for m in ENDPOINTS_52]

    print("[1/5] Loading all 7 cohorts (read-only)...", flush=True)
    db_df = pd.read_csv(DRUGBANK_CSV, usecols=["id", "atc", "atc_name_1"] + base_cols)
    cns_mask = db_df["atc_name_1"].fillna("").str.contains("NERVOUS SYSTEM", case=False)
    cns_df = db_df[cns_mask].copy().reset_index(drop=True)

    bace_df = pd.read_csv(FULL_419K_TSV, sep="\t", usecols=base_cols)
    t1_df = pd.read_csv(TIER1_TSV, sep="\t", usecols=base_cols)
    t2_df = pd.read_csv(TIER2_TSV, sep="\t", usecols=base_cols)
    admet_pass_df = pd.concat([t1_df, t2_df], ignore_index=True)
    final185_df = pd.read_csv(FINAL185_TSV, sep="\t", usecols=base_cols)
    core43_df = pd.read_csv(CORE43_TSV, sep="\t", usecols=base_cols)

    cohorts: dict[str, pd.DataFrame] = {
        "DrugBank_2845": db_df,
        "CNS_388": cns_df,
        "BACE1_419865": bace_df,
        "ADMET_21724": admet_pass_df,
        "Tier1_4367": t1_df,
        "Final_185": final185_df,
        "Core_43": core43_df,
    }
    expected_n = {
        "DrugBank_2845": 2845, "CNS_388": 388, "BACE1_419865": 419865,
        "ADMET_21724": 21724, "Tier1_4367": 4367, "Final_185": 185, "Core_43": 43,
    }
    for k, exp_n in expected_n.items():
        assert len(cohorts[k]) == exp_n, f"Cohort {k} mismatch: {len(cohorts[k])} != {exp_n}"
    print(f"  -> Verified all 7 cohorts exact sizes in {time.perf_counter()-t0:.1f}s", flush=True)

    # -------------------------------------------------------------------------
    # 2. Descriptive Statistics (52 x 7 = 364 rows) & Filtering Shifts/Boundaries
    # -------------------------------------------------------------------------
    print("[2/5] Computing descriptive statistics, filtering shifts, KS proximity, bimodality & outliers...", flush=True)
    desc_rows: list[dict[str, Any]] = []
    shift_rows: list[dict[str, Any]] = []
    valley_by_col: dict[str, dict[str, Any]] = {}

    for meta in ENDPOINTS_52:
        col = meta["col"]
        etype = meta["type"]
        thr_note = "; ".join(lbl for _, lbl, _ in meta["thrs"]) if meta["thrs"] else "none"

        meds: dict[str, float] = {}
        iqrs: dict[str, float] = {}
        out15_pcts: dict[str, float] = {}
        out30_pcts: dict[str, float] = {}
        cns_p10, cns_p90 = np.nan, np.nan

        for ckey, clabel, *_ in COHORT_SPECS:
            s = cohorts[ckey][col]
            n_miss = int(s.isna().sum())
            v = s.dropna().to_numpy(dtype=float)
            q05, q10, q25, q50, q75, q90, q95 = np.percentile(v, [5, 10, 25, 50, 75, 90, 95])
            iqr = float(q75 - q25)
            o15 = int(((v < q25 - 1.5 * iqr) | (v > q75 + 1.5 * iqr)).sum()) if iqr > 0 else 0
            o30 = int(((v < q25 - 3.0 * iqr) | (v > q75 + 3.0 * iqr)).sum()) if iqr > 0 else 0
            sk_val = float(skew(v)) if float(np.std(v)) > 1e-12 else 0.0
            ku_val = float(kurtosis(v, fisher=True)) if float(np.std(v)) > 1e-12 else 0.0

            meds[ckey] = float(q50)
            iqrs[ckey] = iqr
            out15_pcts[ckey] = round(100.0 * o15 / len(v), 2)
            out30_pcts[ckey] = round(100.0 * o30 / len(v), 2)
            if ckey == "CNS_388":
                cns_p10, cns_p90 = float(q10), float(q90)

            desc_rows.append({
                "endpoint": col,
                "domain": meta["grp"],
                "type": etype,
                "unit": meta["unit"],
                "favorable_dir": meta["fav"],
                "role": meta["role"],
                "threshold_note": thr_note,
                "cohort": ckey,
                "cohort_label": clabel,
                "n": int(len(v)),
                "missing": n_miss,
                "mean": round(float(np.mean(v)), 4),
                "std": round(float(np.std(v)), 4),
                "min": round(float(np.min(v)), 4),
                "p05": round(float(q05), 4),
                "p10": round(float(q10), 4),
                "p25": round(float(q25), 4),
                "median": round(float(q50), 4),
                "p75": round(float(q75), 4),
                "p90": round(float(q90), 4),
                "p95": round(float(q95), 4),
                "max": round(float(np.max(v)), 4),
                "iqr": round(iqr, 4),
                "skew": round(sk_val, 3),
                "excess_kurtosis": round(ku_val, 3),
                "outlier_iqr15_n": o15,
                "outlier_iqr15_pct": out15_pcts[ckey],
                "outlier_iqr30_n": o30,
                "outlier_iqr30_pct": out30_pcts[ckey],
            })

        # Filtering stage shifts & KS statistics (exact on full arrays!)
        v_db = cohorts["DrugBank_2845"][col].dropna().to_numpy(dtype=float)
        v_cns = cohorts["CNS_388"][col].dropna().to_numpy(dtype=float)
        v_bace = cohorts["BACE1_419865"][col].dropna().to_numpy(dtype=float)
        v_admet = cohorts["ADMET_21724"][col].dropna().to_numpy(dtype=float)
        v_t1 = cohorts["Tier1_4367"][col].dropna().to_numpy(dtype=float)
        v_f185 = cohorts["Final_185"][col].dropna().to_numpy(dtype=float)
        v_c43 = cohorts["Core_43"][col].dropna().to_numpy(dtype=float)

        ks_bace_cns = float(ks_2samp(v_bace, v_cns).statistic)
        ks_admet_cns = float(ks_2samp(v_admet, v_cns).statistic)
        ks_t1_cns = float(ks_2samp(v_t1, v_cns).statistic)
        ks_f185_cns = float(ks_2samp(v_f185, v_cns).statistic)
        ks_c43_cns = float(ks_2samp(v_c43, v_cns).statistic)
        ks_bace_f185 = float(ks_2samp(v_bace, v_f185).statistic)
        ks_bace_c43 = float(ks_2samp(v_bace, v_c43).statistic)

        denom = iqrs["BACE1_419865"] if iqrs["BACE1_419865"] > 1e-6 else (float(np.std(v_bace)) if float(np.std(v_bace)) > 1e-6 else 1.0)
        lo_v, hi_v = get_display_bounds(cohorts, col, etype)
        v_info_bace = detect_kde_valley(v_bace, lo_v, hi_v, etype)
        v_info_db = detect_kde_valley(v_db, lo_v, hi_v, etype)
        valley_by_col[col] = v_info_bace

        in_cns_p10_p90_f185 = round(100.0 * float(((v_f185 >= cns_p10) & (v_f185 <= cns_p90)).mean()), 1)
        in_cns_p10_p90_c43 = round(100.0 * float(((v_c43 >= cns_p10) & (v_c43 <= cns_p90)).mean()), 1)

        shift_rows.append({
            "endpoint": col,
            "domain": meta["grp"],
            "type": etype,
            "unit": meta["unit"],
            "role": meta["role"],
            "threshold_note": thr_note,
            "med_DrugBank": round(meds["DrugBank_2845"], 4),
            "med_CNS388": round(meds["CNS_388"], 4),
            "med_BACE1": round(meds["BACE1_419865"], 4),
            "med_ADMET": round(meds["ADMET_21724"], 4),
            "med_Tier1": round(meds["Tier1_4367"], 4),
            "med_Final185": round(meds["Final_185"], 4),
            "med_Core43": round(meds["Core_43"], 4),
            "delta_BACE1_to_ADMET": round(meds["ADMET_21724"] - meds["BACE1_419865"], 4),
            "delta_ADMET_to_Tier1": round(meds["Tier1_4367"] - meds["ADMET_21724"], 4),
            "delta_Tier1_to_Final185": round(meds["Final_185"] - meds["Tier1_4367"], 4),
            "delta_Final185_to_Core43": round(meds["Core_43"] - meds["Final_185"], 4),
            "delta_BACE1_to_Core43": round(meds["Core_43"] - meds["BACE1_419865"], 4),
            "std_shift_BACE1_to_ADMET": round((meds["ADMET_21724"] - meds["BACE1_419865"]) / denom, 3),
            "std_shift_ADMET_to_Tier1": round((meds["Tier1_4367"] - meds["ADMET_21724"]) / denom, 3),
            "std_shift_Tier1_to_Final185": round((meds["Final_185"] - meds["Tier1_4367"]) / denom, 3),
            "std_shift_Final185_to_Core43": round((meds["Core_43"] - meds["Final_185"]) / denom, 3),
            "std_shift_BACE1_to_Core43": round((meds["Core_43"] - meds["BACE1_419865"]) / denom, 3),
            "KS_BACE1_vs_Final185": round(ks_bace_f185, 4),
            "KS_BACE1_vs_Core43": round(ks_bace_c43, 4),
            "KS_BACE1_vs_CNS388": round(ks_bace_cns, 4),
            "KS_ADMET_vs_CNS388": round(ks_admet_cns, 4),
            "KS_Tier1_vs_CNS388": round(ks_t1_cns, 4),
            "KS_Final185_vs_CNS388": round(ks_f185_cns, 4),
            "KS_Core43_vs_CNS388": round(ks_c43_cns, 4),
            "KS_CNS_improvement_BACE1_to_Final185": round(ks_bace_cns - ks_f185_cns, 4),
            "KS_CNS_improvement_BACE1_to_Core43": round(ks_bace_cns - ks_c43_cns, 4),
            "CNS_P10": round(cns_p10, 4),
            "CNS_P90": round(cns_p90, 4),
            "Final185_in_CNS_P10_P90_pct": in_cns_p10_p90_f185,
            "Core43_in_CNS_P10_P90_pct": in_cns_p10_p90_c43,
            "BACE1_sarle_BC": v_info_bace["sarle_bc"],
            "BACE1_bimodal_valley": v_info_bace["is_bimodal_valley"],
            "BACE1_valley_x": v_info_bace["valley_x"],
            "BACE1_valley_depth": v_info_bace["valley_depth_ratio"],
            "DrugBank_bimodal_valley": v_info_db["is_bimodal_valley"],
            "DrugBank_valley_x": v_info_db["valley_x"],
            "outlier15_BACE1_pct": out15_pcts["BACE1_419865"],
            "outlier15_CNS388_pct": out15_pcts["CNS_388"],
            "outlier15_Tier1_pct": out15_pcts["Tier1_4367"],
            "outlier15_Final185_pct": out15_pcts["Final_185"],
            "outlier15_Core43_pct": out15_pcts["Core_43"],
            "outlier30_BACE1_pct": out30_pcts["BACE1_419865"],
            "outlier30_Final185_pct": out30_pcts["Final_185"],
            "outlier30_Core43_pct": out30_pcts["Core_43"],
        })

    desc_df = pd.DataFrame(desc_rows)
    shift_df = pd.DataFrame(shift_rows)
    desc_df.to_csv(OUT_DIR / "admet_52_descriptive_stats_7cohorts.tsv", sep="\t", index=False, lineterminator="\n")
    shift_df.to_csv(OUT_DIR / "admet_52_filtering_shifts_and_boundaries.tsv", sep="\t", index=False, lineterminator="\n")
    print(f"  -> Saved 364-row descriptive stats & 52-row shift/boundary tables ({time.perf_counter()-t0:.1f}s)", flush=True)

    # -------------------------------------------------------------------------
    # 3. Generate 7 Domain Histogram+KDE Plates & 7 Domain Boxplot Plates (300 DPI)
    # -------------------------------------------------------------------------
    print("[3/5] Rendering 14 domain-grouped 300 DPI Hist+KDE & Boxplot figures...", flush=True)
    rng = np.random.default_rng(SEED)
    groups_order = list(dict.fromkeys(m["grp"] for m in ENDPOINTS_52))

    cohort_legend = [
        Line2D([0], [0], color=col_c, ls=ls, lw=lw + 0.3, label=lbl)
        for _, lbl, col_c, ls, lw in COHORT_SPECS
    ] + [
        Line2D([0], [0], color="#B91C1C", ls="-", lw=1.5, label="Mandatory Cutoff"),
        Line2D([0], [0], color="#7C3AED", ls="-", lw=1.4, label="Tier 1 Cutoff"),
        Line2D([0], [0], color="#475569", ls="--", lw=1.1, label="Auxiliary / Ref"),
        Line2D([0], [0], color="#D97706", ls=":", lw=1.2, label="Warning Ref"),
        Line2D([0], [0], color="#0D9488", ls=":", lw=1.2, label="KDE Natural Valley"),
    ]

    for grp in groups_order:
        metas = [m for m in ENDPOINTS_52 if m["grp"] == grp]
        gtitle = metas[0]["grp_title"]
        n_ep = len(metas)
        ncols = 3 if n_ep >= 6 else (3 if n_ep == 5 else 2)
        nrows = math.ceil(n_ep / ncols)

        # (A) Hist + KDE plate
        fig, axes = plt.subplots(nrows, ncols, figsize=(5.4 * ncols, 3.35 * nrows + 0.9), dpi=300, facecolor="white")
        axes_flat = np.atleast_1d(axes).ravel()
        for idx, meta in enumerate(metas):
            plot_single_hist_kde(axes_flat[idx], cohorts, meta, valley_by_col[meta["col"]], rng)
        for idx in range(n_ep, len(axes_flat)):
            axes_flat[idx].axis("off")
        fig.legend(handles=cohort_legend, loc="upper center", bbox_to_anchor=(0.5, 0.995),
                   ncol=4, fontsize=7.6, frameon=True, facecolor="#F8FAFC")
        fig.suptitle(f"ADMET-AI Distribution (Hist + KDE): {gtitle}", fontsize=12, fontweight="bold", y=1.035)
        fig.tight_layout(rect=[0, 0, 1, 0.91])
        fig.savefig(FIG_DIR / f"fig_hist_kde_{grp}.png", dpi=300, bbox_inches="tight")
        plt.close(fig)

        # (B) 7-Cohort Boxplot plate
        fig, axes = plt.subplots(nrows, ncols, figsize=(5.6 * ncols, 3.2 * nrows + 0.6), dpi=300, facecolor="white")
        axes_flat = np.atleast_1d(axes).ravel()
        for idx, meta in enumerate(metas):
            plot_single_boxplot(axes_flat[idx], cohorts, meta)
        for idx in range(n_ep, len(axes_flat)):
            axes_flat[idx].axis("off")
        fig.suptitle(f"ADMET-AI 7-Cohort Boxplots (5-95% Whiskers): {gtitle}", fontsize=12, fontweight="bold", y=1.015)
        fig.tight_layout(rect=[0, 0, 1, 0.97])
        fig.savefig(FIG_DIR / f"fig_boxplot_{grp}.png", dpi=300, bbox_inches="tight")
        plt.close(fig)

    # -------------------------------------------------------------------------
    # 4. Generate 3 High-Impact Publication Summary / Spotlight Figures
    # -------------------------------------------------------------------------
    print("[4/5] Rendering 3 publication summary/spotlight figures...", flush=True)
    meta_by_col = {m["col"]: m for m in ENDPOINTS_52}

    # S1: Spotlight on 8 Key Decision/Warning Endpoints (Hist+KDE top, Boxplot bottom per endpoint — 4x4 layout -> cleaner: 4 rows x 4 cols: 2 endpoints per row, Hist+KDE left & Boxplot right!)
    spotlight_8 = ["BBB_Martins", "AMES", "hERG", "DILI", "Caco2_Wang", "Solubility_AqSolDB", "QED", "tpsa"]
    fig, axes = plt.subplots(4, 4, figsize=(18.5, 13.5), dpi=300, facecolor="white")
    for idx, col in enumerate(spotlight_8):
        r = idx // 2
        c0 = (idx % 2) * 2
        plot_single_hist_kde(axes[r, c0], cohorts, meta_by_col[col], valley_by_col[col], rng)
        plot_single_boxplot(axes[r, c0 + 1], cohorts, meta_by_col[col])
    fig.legend(handles=cohort_legend[:11], loc="upper center", bbox_to_anchor=(0.5, 0.992),
               ncol=6, fontsize=8.0, frameon=True, facecolor="#F8FAFC")
    fig.suptitle("Core ADMET-AI Endpoints Spotlight: 7-Cohort Hist+KDE & Boxplot Comparison with Applied Thresholds",
                 fontsize=13.5, fontweight="bold", y=1.015)
    fig.tight_layout(rect=[0, 0, 1, 0.945])
    fig.savefig(FIG_DIR / "fig_S1_core_admet_spotlight.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # S2: 52-Endpoint Filtering Shift & CNS-Alignment Dual Heatmap
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16.8, 16.5), dpi=300, facecolor="white", gridspec_kw={"width_ratios": [1.15, 1.0], "wspace": 0.24})
    shift_cols = ["std_shift_BACE1_to_ADMET", "std_shift_ADMET_to_Tier1", "std_shift_Tier1_to_Final185", "std_shift_Final185_to_Core43", "std_shift_BACE1_to_Core43"]
    mat1 = np.clip(shift_df[shift_cols].to_numpy(dtype=float), -2.5, 2.5)
    im1 = ax1.imshow(mat1, aspect="auto", cmap="RdBu_r", vmin=-2.0, vmax=2.0)
    ax1.set_yticks(range(52))
    ax1.set_yticklabels([f"{r['endpoint']} ({r['role']})" for r in shift_df.to_dict(orient="records")], fontsize=7.6)
    ax1.set_xticks(range(5))
    ax1.set_xticklabels(["BACE1->ADMET", "ADMET->Tier1", "Tier1->Final185", "Final185->Core43", "Total\n(BACE1->Core43)"], fontsize=8.3, rotation=20, ha="right")
    ax1.set_title("A. Standardized Median Shift (Delta / BACE1 IQR)", fontsize=10.5, fontweight="bold", pad=8)
    for i in range(52):
        for j in range(5):
            val = shift_df.loc[i, shift_cols[j]]
            tc = "white" if abs(val) > 1.1 else "#0F172A"
            ax1.text(j, i, f"{val:+.2f}", ha="center", va="center", fontsize=6.1, color=tc)
    cbar1 = fig.colorbar(im1, ax=ax1, fraction=0.032, pad=0.02)
    cbar1.set_label("Standardized Median Shift (clipped +/-2)", fontsize=8)

    ks_cols = ["KS_BACE1_vs_CNS388", "KS_ADMET_vs_CNS388", "KS_Tier1_vs_CNS388", "KS_Final185_vs_CNS388", "KS_Core43_vs_CNS388"]
    mat2 = shift_df[ks_cols].to_numpy(dtype=float)
    im2 = ax2.imshow(mat2, aspect="auto", cmap="YlOrRd", vmin=0.0, vmax=0.80)
    ax2.set_yticks(range(52))
    ax2.set_yticklabels([])
    ax2.set_xticks(range(5))
    ax2.set_xticklabels(["BACE1 (420k)", "ADMET (21.7k)", "Tier 1 (4,367)", "Final (185)", "Core (43)"], fontsize=8.3, rotation=20, ha="right")
    ax2.set_title("B. KS Distance to Approved CNS Drugs (388) — Lower = Closer", fontsize=10.5, fontweight="bold", pad=8)
    for i in range(52):
        for j in range(5):
            val = mat2[i, j]
            tc = "white" if val > 0.48 else "#0F172A"
            ax2.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=6.2, color=tc)
    cbar2 = fig.colorbar(im2, ax=ax2, fraction=0.032, pad=0.02)
    cbar2.set_label("Two-Sample KS Statistic vs CNS Approved (388)", fontsize=8)
    fig.suptitle("52 ADMET-AI Endpoints: Filtering Stage Shifts & Convergence Toward Approved CNS Drugs",
                 fontsize=13, fontweight="bold", y=0.995)
    fig.savefig(FIG_DIR / "fig_S2_filtering_shift_and_cns_alignment.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # S3: Bimodality / Natural Valleys & Outlier Rates Diagnostic
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16.0, 6.8), dpi=300, facecolor="white")

    # Panel A: Bimodality Coefficient across non-integer endpoints
    cont_df = shift_df[shift_df["type"] != "int"].copy().sort_values("BACE1_sarle_BC", ascending=False).reset_index(drop=True)
    top_bc = cont_df.head(22)
    bar_cols = ["#0D9488" if b else "#94A3B8" for b in top_bc["BACE1_bimodal_valley"]]
    ax1.barh(range(len(top_bc)), top_bc["BACE1_sarle_BC"], color=bar_cols, alpha=0.88)
    ax1.axvline(0.555, color="#DC2626", ls="--", lw=1.2, label="Sarle Bimodality Ref (0.555)")
    ax1.set_yticks(range(len(top_bc)))
    ax1.set_yticklabels(top_bc["endpoint"], fontsize=8.0)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 1.24)
    for idx, r in top_bc.iterrows():
        vtxt = f"valley={r['BACE1_valley_x']:.2f}" if r["BACE1_bimodal_valley"] and pd.notna(r["BACE1_valley_x"]) else "unimodal/skewed"
        ax1.text(r["BACE1_sarle_BC"] + 0.012, idx, f"{r['BACE1_sarle_BC']:.2f} ({vtxt})", va="center", fontsize=6.8)
    ax1.set_xlabel("Sarle's Bimodality Coefficient (BACE1 419,865)", fontsize=9)
    ax1.set_title("A. Top 22 Endpoints by Bimodality & Detected KDE Valleys", fontsize=10.5, fontweight="bold")
    legend_a = [
        Line2D([0], [0], color="#0D9488", lw=6, label="Genuine KDE Valley (depth>=15%)"),
        Line2D([0], [0], color="#94A3B8", lw=6, label="Unimodal / Boundary-Saturated"),
        Line2D([0], [0], color="#DC2626", ls="--", lw=1.2, label="Sarle BC = 0.555"),
    ]
    ax1.legend(handles=legend_a, loc="upper center", bbox_to_anchor=(0.48, -0.11), ncol=2, fontsize=7.5, frameon=True)
    ax1.grid(axis="x", alpha=0.25)

    # Panel B: Top 20 Endpoints by Tukey 1.5xIQR Outlier Rate (BACE1 vs CNS388 vs Final185 vs Core43)
    out_top = shift_df.sort_values("outlier15_BACE1_pct", ascending=False).head(20).reset_index(drop=True)
    y = np.arange(len(out_top))
    h = 0.21
    ax2.barh(y - 1.5 * h, out_top["outlier15_CNS388_pct"], height=h, color="#0F766E", alpha=0.85, label="CNS Approved (388)")
    ax2.barh(y - 0.5 * h, out_top["outlier15_BACE1_pct"], height=h, color="#94A3B8", alpha=0.85, label="BACE1 Pool (420k)")
    ax2.barh(y + 0.5 * h, out_top["outlier15_Final185_pct"], height=h, color="#EA580C", alpha=0.85, label="Final Option C (185)")
    ax2.barh(y + 1.5 * h, out_top["outlier15_Core43_pct"], height=h, color="#DC2626", alpha=0.85, label="Core Tier C1 (43)")
    ax2.set_yticks(y)
    ax2.set_yticklabels(out_top["endpoint"], fontsize=8.0)
    ax2.invert_yaxis()
    ax2.set_xlabel("Tukey 1.5xIQR Outlier Rate (%)", fontsize=9)
    ax2.set_title("B. Top 20 Endpoints by Tukey 1.5xIQR Outlier Rate", fontsize=10.5, fontweight="bold")
    ax2.legend(loc="lower right", fontsize=7.8)
    ax2.grid(axis="x", alpha=0.25)

    fig.suptitle("Natural Distribution Boundaries (Bimodality / Valleys) & Outlier Diagnostics Across 52 Endpoints",
                 fontsize=12.5, fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig_S3_bimodality_valleys_and_outliers.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # -------------------------------------------------------------------------
    # 5. Compact Structured Summary JSON for Report
    # -------------------------------------------------------------------------
    print("[5/5] Writing summary JSON...", flush=True)
    n_closer_f185 = int((shift_df["KS_CNS_improvement_BACE1_to_Final185"] > 0).sum())
    n_closer_c43 = int((shift_df["KS_CNS_improvement_BACE1_to_Core43"] > 0).sum())
    mean_ks_by_stage = {
        "BACE1_419865": round(float(shift_df["KS_BACE1_vs_CNS388"].mean()), 4),
        "ADMET_21724": round(float(shift_df["KS_ADMET_vs_CNS388"].mean()), 4),
        "Tier1_4367": round(float(shift_df["KS_Tier1_vs_CNS388"].mean()), 4),
        "Final_185": round(float(shift_df["KS_Final185_vs_CNS388"].mean()), 4),
        "Core_43": round(float(shift_df["KS_Core43_vs_CNS388"].mean()), 4),
    }
    bimodal_bace = shift_df[shift_df["BACE1_bimodal_valley"] == True][
        ["endpoint", "role", "BACE1_sarle_BC", "BACE1_valley_x", "BACE1_valley_depth", "DrugBank_valley_x", "threshold_note"]
    ].to_dict(orient="records")
    top_shifts = shift_df.reindex(shift_df["KS_BACE1_vs_Final185"].abs().sort_values(ascending=False).index).head(15)[
        ["endpoint", "role", "med_CNS388", "med_BACE1", "med_ADMET", "med_Tier1", "med_Final185", "med_Core43",
         "KS_BACE1_vs_Final185", "KS_BACE1_vs_CNS388", "KS_Final185_vs_CNS388", "Final185_in_CNS_P10_P90_pct"]
    ].to_dict(orient="records")
    top_diverged = shift_df.sort_values("KS_Final185_vs_CNS388", ascending=False).head(12)[
        ["endpoint", "role", "med_CNS388", "med_BACE1", "med_Final185", "med_Core43", "KS_BACE1_vs_CNS388", "KS_Final185_vs_CNS388", "Final185_in_CNS_P10_P90_pct"]
    ].to_dict(orient="records")
    top_outliers_f185 = shift_df.sort_values("outlier15_Final185_pct", ascending=False).head(12)[
        ["endpoint", "role", "outlier15_CNS388_pct", "outlier15_BACE1_pct", "outlier15_Tier1_pct", "outlier15_Final185_pct", "outlier15_Core43_pct", "outlier30_Final185_pct"]
    ].to_dict(orient="records")

    summary = {
        "cohort_counts_verified": expected_n,
        "n_endpoints": 52,
        "runtime_seconds": round(time.perf_counter() - t0, 2),
        "cns_alignment_overview": {
            "mean_KS_vs_CNS388_across_52_endpoints": mean_ks_by_stage,
            "endpoints_closer_to_CNS388_in_Final185_vs_BACE1": n_closer_f185,
            "endpoints_closer_to_CNS388_in_Core43_vs_BACE1": n_closer_c43,
            "median_pct_Final185_inside_CNS_P10_P90": round(float(shift_df["Final185_in_CNS_P10_P90_pct"].median()), 1),
            "median_pct_Core43_inside_CNS_P10_P90": round(float(shift_df["Core43_in_CNS_P10_P90_pct"].median()), 1),
        },
        "bimodal_valleys_detected_in_BACE1": bimodal_bace,
        "top_15_endpoints_by_filtering_KS_shift": top_shifts,
        "top_12_endpoints_largest_KS_vs_CNS388_in_Final185": top_diverged,
        "top_12_endpoints_by_Final185_outlier_rate": top_outliers_f185,
        "generated_figures": sorted(p.name for p in FIG_DIR.glob("*.png")),
    }
    (OUT_DIR / "admet_52_analysis_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[DONE] All 52 endpoints & {len(summary['generated_figures'])} figures completed in {summary['runtime_seconds']}s!", flush=True)
    print(json.dumps(summary["cns_alignment_overview"], indent=2))


if __name__ == "__main__":
    main()
