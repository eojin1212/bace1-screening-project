"""Read-only sensitivity and filtering-design analysis on the 419,865 BACE1+ADMET predictions.

- Verifies exact mathematical equivalence between raw full-precision thresholds and
  Platt-calibrated probability thresholds fitted on external calibration splits.
- Computes DrugBank All (N=2,845) and CNS ATC-N (N=388) reference quantiles for all 52 base columns.
- Evaluates individual pass counts, cumulative step-by-step funnels, scaffold retention,
  and one-at-a-time / multi-tier threshold sensitivity across all 419,865 compounds.
- Does NOT modify any existing data files and does NOT export or finalize a candidate list.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.linear_model import LogisticRegression

rdBase.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiment"
PRED_GZ = EXP / "bace_admet_full_predictions.tsv.gz"
RO5_TSV = EXP / "chembl_ro5_unique.tsv"
EXT_SUMMARY = EXP / "admet_external_validation" / "admet_external_validation_summary.json"
EXT_CURATED = EXP / "admet_external_validation" / "curated"
OUT_JSON = EXP / "admet_filtering_sensitivity_summary.json"

DRUGBANK_CSV = (
    ROOT
    / "admet-gpu-env"
    / "Lib"
    / "site-packages"
    / "admet_ai"
    / "resources"
    / "data"
    / "drugbank_approved.csv"
)
ADMET_INFO_CSV = (
    ROOT
    / "admet-gpu-env"
    / "Lib"
    / "site-packages"
    / "admet_ai"
    / "resources"
    / "data"
    / "admet.csv"
)


def fit_platt_mapping(endpoint: str, raw_thresholds: dict[str, float]) -> dict[str, Any]:
    """Fit Platt scaling strictly on the external Calibration split and map raw thresholds."""
    tsv = EXT_CURATED / f"external_{endpoint.lower()}_predictions.tsv"
    df = pd.read_csv(tsv, sep="\t")
    cal = df[df["split"] == "calibration"]
    y_cal = cal["label"].to_numpy(dtype=int)
    p_cal = cal["admet_ai_prob"].to_numpy(dtype=float)

    eps = 1e-6
    p_clip = np.clip(p_cal, eps, 1.0 - eps)
    logit_cal = np.log(p_clip / (1.0 - p_clip)).reshape(-1, 1)
    lr = LogisticRegression(alpha=1e-6, solver="lbfgs")
    lr.fit(logit_cal, y_cal)
    slope = float(lr.coef_[0, 0])
    intercept = float(lr.intercept_[0])

    def map_prob(p: np.ndarray | float) -> np.ndarray | float:
        pc = np.clip(p, eps, 1.0 - eps)
        lg = np.log(pc / (1.0 - pc))
        z = slope * lg + intercept
        return 1.0 / (1.0 + np.exp(-z))

    mapped = {k: float(map_prob(v)) for k, v in raw_thresholds.items()}
    return {
        "endpoint": endpoint,
        "platt_slope_a": slope,
        "platt_intercept_b": intercept,
        "strictly_monotonic_increasing": slope > 0,
        "raw_thresholds_full_precision": raw_thresholds,
        "equivalent_platt_calibrated_thresholds": mapped,
    }


def compute_drugbank_cns_reference() -> dict[str, Any]:
    db = pd.read_csv(DRUGBANK_CSV)
    info = pd.read_csv(ADMET_INFO_CSV)
    cns_mask = db["atc_name_1"].fillna("").str.contains("nervous system", case=False)
    ref = {}
    for row in info.to_dict(orient="records"):
        col = row["id"]
        s_all = db[col].dropna().to_numpy(dtype=float)
        s_cns = db.loc[cns_mask, col].dropna().to_numpy(dtype=float)
        q_all = np.percentile(s_all, [5, 10, 25, 50, 75, 90, 95])
        q_cns = np.percentile(s_cns, [5, 10, 25, 50, 75, 90, 95])
        ref[col] = {
            "category": row["category"],
            "task_type": row["task_type"],
            "units": row["units"],
            "tdc_size": None if pd.isna(row["size"]) else int(row["size"]),
            "tdc_auroc": None if pd.isna(row["AUROC"]) else round(float(row["AUROC"]), 4),
            "tdc_auprc": None if pd.isna(row["AUPRC"]) else round(float(row["AUPRC"]), 4),
            "tdc_r2": None if pd.isna(row["R^2"]) else round(float(row["R^2"]), 4),
            "drugbank_all_q": {
                k: round(float(v), 4) for k, v in zip(["p05", "p10", "p25", "p50", "p75", "p90", "p95"], q_all)
            },
            "drugbank_cns_q": {
                k: round(float(v), 4) for k, v in zip(["p05", "p10", "p25", "p50", "p75", "p90", "p95"], q_cns)
            },
        }
        if row["task_type"] == "classification":
            ref[col]["drugbank_all_ge_0_5"] = round(float(np.mean(s_all >= 0.5)), 4)
            ref[col]["drugbank_cns_ge_0_5"] = round(float(np.mean(s_cns >= 0.5)), 4)
    return {
        "drugbank_all_n": int(len(db)),
        "drugbank_cns_atc_n": int(cns_mask.sum()),
        "properties": ref,
    }


def load_murcko_map(chembl_ids: set[str]) -> dict[str, str]:
    """Read murcko_scaffold from existing chembl_ro5_unique.tsv (read-only) for fast scaffold counting."""
    mapping: dict[str, str] = {}
    with RO5_TSV.open("r", encoding="utf-8") as f:
        header = f.readline().rstrip("\n").split("\t")
        idx_id = header.index("chembl_id")
        idx_scaf = header.index("murcko_scaffold")
        for line in f:
            parts = line.rstrip("\n").split("\t")
            cid = parts[idx_id]
            if cid in chembl_ids:
                mapping[cid] = parts[idx_scaf]
    return mapping


def count_scaffolds(scaf_series: pd.Series, mask: np.ndarray) -> int:
    sub = scaf_series[mask]
    return int(sub[sub != "ACYCLIC"].nunique())


def compute_cns_mpo_5(df: pd.DataFrame) -> np.ndarray:
    """5-parameter CNS MPO (0..5) adapted from Wager et al. (2010, ACS Chem. Neurosci.)
    using MW, cLogP, logD7.4 (Lipophilicity_AstraZeneca), TPSA, and HBD."""
    mw = df["molecular_weight"].to_numpy(dtype=float)
    logp = df["logP"].to_numpy(dtype=float)
    logd = df["Lipophilicity_AstraZeneca"].to_numpy(dtype=float)
    tpsa = df["tpsa"].to_numpy(dtype=float)
    hbd = df["hydrogen_bond_donors"].to_numpy(dtype=float)

    def ramp_down(x: np.ndarray, lo: float, hi: float) -> np.ndarray:
        return np.clip((hi - x) / (hi - lo), 0.0, 1.0)

    s_mw = ramp_down(mw, 360.0, 500.0)
    s_logp = ramp_down(logp, 3.0, 5.0)
    s_logd = ramp_down(logd, 2.0, 4.0)
    # TPSA hump: 0 at <=20, ramp to 1 at 40, plateau 1 on [40, 90], ramp to 0 at 120, 0 at >=120
    s_tpsa = np.where(
        tpsa <= 20.0,
        0.0,
        np.where(
            tpsa < 40.0,
            (tpsa - 20.0) / 20.0,
            np.where(
                tpsa <= 90.0,
                1.0,
                np.where(tpsa < 120.0, (120.0 - tpsa) / 30.0, 0.0),
            ),
        ),
    )
    # HBD step: 0->1.0, 1->0.75, 2->0.5, 3->0.25, >=4->0.0
    s_hbd = np.clip(1.0 - 0.25 * hbd, 0.0, 1.0)
    return s_mw + s_logp + s_logd + s_tpsa + s_hbd


def main() -> None:
    ext = json.loads(EXT_SUMMARY.read_text(encoding="utf-8"))

    # Exact full-precision thresholds from external validation
    t_bbb_youden = float(ext["endpoints"]["BBB_Martins"]["selected_thresholds"]["youden_j"])
    t_bbb_spec85 = float(ext["endpoints"]["BBB_Martins"]["selected_thresholds"]["safety_focused"])
    t_bbb_sens85 = float(ext["endpoints"]["BBB_Martins"]["selected_thresholds"]["sens_ge_0.85"])

    t_ames_sens85 = float(ext["endpoints"]["AMES"]["selected_thresholds"]["safety_focused"])
    t_ames_youden = float(ext["endpoints"]["AMES"]["selected_thresholds"]["youden_j"])
    t_ames_sens90 = float(ext["endpoints"]["AMES"]["selected_thresholds"]["sens_ge_0.90"])

    t_herg_sens85 = float(ext["endpoints"]["hERG"]["selected_thresholds"]["safety_focused"])
    t_herg_youden = float(ext["endpoints"]["hERG"]["selected_thresholds"]["youden_j"])
    t_herg_sens90 = float(ext["endpoints"]["hERG"]["selected_thresholds"]["sens_ge_0.90"])

    t_dili_youden = float(ext["endpoints"]["DILI"]["selected_thresholds"]["youden_j"])
    t_dili_sens85 = float(ext["endpoints"]["DILI"]["selected_thresholds"]["safety_focused"])

    # 1. Platt calibration mappings
    platt_mappings = {
        "BBB_Martins": fit_platt_mapping(
            "BBB_Martins",
            {"default_0.5": 0.5, "sens_ge_0.85": t_bbb_sens85, "youden_j": t_bbb_youden, "spec_ge_0.85": t_bbb_spec85},
        ),
        "AMES": fit_platt_mapping(
            "AMES",
            {"sens_ge_0.90": t_ames_sens90, "safety_sens_ge_0.85": t_ames_sens85, "default_0.5": 0.5, "youden_j": t_ames_youden},
        ),
        "hERG": fit_platt_mapping(
            "hERG",
            {"default_0.5": 0.5, "sens_ge_0.90": t_herg_sens90, "safety_sens_ge_0.85": t_herg_sens85, "youden_j": t_herg_youden},
        ),
        "DILI": fit_platt_mapping(
            "DILI",
            {"youden_j": t_dili_youden, "safety_sens_ge_0.85": t_dili_sens85, "default_0.5": 0.5},
        ),
    }

    # 2. DrugBank All & CNS reference
    db_ref = compute_drugbank_cns_reference()

    # 3. Load 419,865 predictions (read-only)
    usecols = [
        "chembl_id", "gat_active", "positive_model_votes",
        "gcn_sigmoid_score", "gat_sigmoid_score", "attentivefp_sigmoid_score",
        "molecular_weight", "logP", "hydrogen_bond_acceptors", "hydrogen_bond_donors",
        "Lipinski", "QED", "stereo_centers", "tpsa",
        "PAINS_alert", "BRENK_alert", "NIH_alert",
        "BBB_Martins", "AMES", "hERG", "DILI", "ClinTox", "Carcinogens_Lagunin",
        "HIA_Hou", "Bioavailability_Ma", "PAMPA_NCATS", "Pgp_Broccatelli",
        "Solubility_AqSolDB", "Lipophilicity_AstraZeneca", "Caco2_Wang", "PPBR_AZ", "LD50_Zhu",
        "CYP1A2_Veith", "CYP2C19_Veith", "CYP2C9_Veith", "CYP2D6_Veith", "CYP3A4_Veith",
        "NR-AR", "NR-AR-LBD", "NR-AhR", "NR-Aromatase", "NR-ER", "NR-ER-LBD", "NR-PPAR-gamma",
        "SR-ARE", "SR-ATAD5", "SR-HSE", "SR-MMP", "SR-p53",
    ]
    df = pd.read_csv(PRED_GZ, sep="\t", usecols=usecols)
    n_total = len(df)
    assert n_total == 419_865

    scaf_map = load_murcko_map(set(df["chembl_id"]))
    scaf_series = df["chembl_id"].map(scaf_map).fillna("ACYCLIC")
    total_scaf = int(scaf_series[scaf_series != "ACYCLIC"].nunique())

    # Verify exact raw vs Platt equivalence on all 419,865 compounds
    def check_raw_vs_platt_equiv(col: str, t_raw: float, op: str) -> dict[str, Any]:
        pm = platt_mappings[col]
        a, b = pm["platt_slope_a"], pm["platt_intercept_b"]
        eps = 1e-6
        vals = df[col].to_numpy(dtype=float)
        vc = np.clip(vals, eps, 1.0 - eps)
        p_platt = 1.0 / (1.0 + np.exp(-(a * np.log(vc / (1.0 - vc)) + b)))
        tc = float(np.clip(t_raw, eps, 1.0 - eps))
        t_platt = float(1.0 / (1.0 + np.exp(-(a * np.log(tc / (1.0 - tc)) + b))))
        if op == ">=":
            m_raw = vals >= t_raw
            m_platt = p_platt >= t_platt
        else:
            m_raw = vals < t_raw
            m_platt = p_platt < t_platt
        mismatches = int(np.sum(m_raw != m_platt))
        return {
            "raw_threshold": t_raw,
            "platt_threshold": t_platt,
            "pass_raw": int(m_raw.sum()),
            "pass_platt": int(m_platt.sum()),
            "discrepancy_count": mismatches,
        }

    raw_vs_platt_checks = {
        "BBB_Martins_youden_ge": check_raw_vs_platt_equiv("BBB_Martins", t_bbb_youden, ">="),
        "BBB_Martins_spec85_ge": check_raw_vs_platt_equiv("BBB_Martins", t_bbb_spec85, ">="),
        "AMES_sens85_lt": check_raw_vs_platt_equiv("AMES", t_ames_sens85, "<"),
        "AMES_youden_lt": check_raw_vs_platt_equiv("AMES", t_ames_youden, "<"),
        "hERG_sens85_lt": check_raw_vs_platt_equiv("hERG", t_herg_sens85, "<"),
        "hERG_youden_lt": check_raw_vs_platt_equiv("hERG", t_herg_youden, "<"),
    }

    # Precompute composite auxiliary features
    df["cns_mpo_5"] = compute_cns_mpo_5(df)
    cyp_cols = ["CYP1A2_Veith", "CYP2C19_Veith", "CYP2C9_Veith", "CYP2D6_Veith", "CYP3A4_Veith"]
    df["cyp_inh_ge05_count"] = (df[cyp_cols] >= 0.5).sum(axis=1)
    tox21_cols = [
        "NR-AR", "NR-AR-LBD", "NR-AhR", "NR-Aromatase", "NR-ER", "NR-ER-LBD", "NR-PPAR-gamma",
        "SR-ARE", "SR-ATAD5", "SR-HSE", "SR-MMP", "SR-p53",
    ]
    df["tox21_ge05_count"] = (df[tox21_cols] >= 0.5).sum(axis=1)

    def summarize_mask(mask: np.ndarray) -> dict[str, Any]:
        cnt = int(mask.sum())
        return {
            "count": cnt,
            "pct_of_419865": round(100.0 * cnt / n_total, 3),
            "unique_cyclic_scaffolds": count_scaffolds(scaf_series, mask) if cnt > 0 else 0,
            "gat_active_count": int((mask & (df["gat_active"].to_numpy() == 1)).sum()),
            "votes_3_of_3_count": int((mask & (df["positive_model_votes"].to_numpy() == 3)).sum()),
        }

    # 4. Individual pass counts across all 419,865
    individual_conditions: dict[str, np.ndarray] = {
        # External-validated mandatory candidates
        "BBB >= 0.751861 (Youden J)": df["BBB_Martins"].to_numpy() >= t_bbb_youden,
        "BBB >= 0.843920 (Spec>=0.85)": df["BBB_Martins"].to_numpy() >= t_bbb_spec85,
        "BBB >= 0.500 (default ref)": df["BBB_Martins"].to_numpy() >= 0.5,
        "AMES < 0.480567 (Safety Sens>=0.85)": df["AMES"].to_numpy() < t_ames_sens85,
        "AMES < 0.610927 (Youden J)": df["AMES"].to_numpy() < t_ames_youden,
        "AMES < 0.359338 (Sens>=0.90)": df["AMES"].to_numpy() < t_ames_sens90,
        # Structural alerts
        "PAINS_alert == 0": df["PAINS_alert"].to_numpy() == 0,
        "NIH_alert == 0": df["NIH_alert"].to_numpy() == 0,
        "BRENK_alert == 0": df["BRENK_alert"].to_numpy() == 0,
        "BRENK_alert <= 1": df["BRENK_alert"].to_numpy() <= 1,
        # High-reliability ADMET mandatory candidates
        "ClinTox < 0.5": df["ClinTox"].to_numpy() < 0.5,
        "ClinTox < 0.3": df["ClinTox"].to_numpy() < 0.3,
        "HIA_Hou >= 0.5": df["HIA_Hou"].to_numpy() >= 0.5,
        "Solubility_AqSolDB >= -6.0": df["Solubility_AqSolDB"].to_numpy() >= -6.0,
        "Solubility_AqSolDB >= -5.0": df["Solubility_AqSolDB"].to_numpy() >= -5.0,
        "Solubility_AqSolDB >= -4.0": df["Solubility_AqSolDB"].to_numpy() >= -4.0,
        # CNS physicochemical mandatory candidates
        "MW <= 500 Da": df["molecular_weight"].to_numpy() <= 500.0,
        "MW <= 450 Da": df["molecular_weight"].to_numpy() <= 450.0,
        "TPSA <= 120 A^2": df["tpsa"].to_numpy() <= 120.0,
        "TPSA <= 90 A^2": df["tpsa"].to_numpy() <= 90.0,
        "HBD <= 3": df["hydrogen_bond_donors"].to_numpy() <= 3,
        "HBD <= 2": df["hydrogen_bond_donors"].to_numpy() <= 2,
        "logP <= 5.0": df["logP"].to_numpy() <= 5.0,
        "0 <= logP <= 5.0": (df["logP"].to_numpy() >= 0.0) & (df["logP"].to_numpy() <= 5.0),
        "1 <= logP <= 4.5": (df["logP"].to_numpy() >= 1.0) & (df["logP"].to_numpy() <= 4.5),
        "Lipinski == 4": df["Lipinski"].to_numpy() == 4,
        # Auxiliary / Secondary evaluation benchmarks (not mandatory)
        "hERG < 0.878229 (Youden J, aux)": df["hERG"].to_numpy() < t_herg_youden,
        "hERG < 0.739478 (Sens>=0.85, aux)": df["hERG"].to_numpy() < t_herg_sens85,
        "hERG < 0.500 (default ref, aux)": df["hERG"].to_numpy() < 0.5,
        "Caco2_Wang >= -5.15 (aux)": df["Caco2_Wang"].to_numpy() >= -5.15,
        "QED >= 0.50 (aux)": df["QED"].to_numpy() >= 0.5,
        "CNS_MPO_5 >= 3.0 (aux)": df["cns_mpo_5"].to_numpy() >= 3.0,
        "CNS_MPO_5 >= 3.5 (aux)": df["cns_mpo_5"].to_numpy() >= 3.5,
        "PPBR_AZ <= 95% (aux)": df["PPBR_AZ"].to_numpy() <= 95.0,
        "CYP_inh_ge05 <= 2 (aux)": df["cyp_inh_ge05_count"].to_numpy() <= 2,
        "DILI < 0.5 (warning only)": df["DILI"].to_numpy() < 0.5,
    }
    individual_summary = {k: summarize_mask(v) for k, v in individual_conditions.items()}

    # 5. Proposed Mandatory Funnel (Sequential Cumulative)
    # Proposed Balanced Mandatory Set (Option A - Recommended):
    #  1) BBB >= 0.751861 (Youden J)
    #  2) AMES < 0.480567 (Safety Sens>=0.85)
    #  3) PAINS == 0 AND NIH == 0 (deterministic structural alerts)
    #  4) ClinTox < 0.5 (TDC AUROC 0.928 clinical toxicity)
    #  5) HIA_Hou >= 0.5 (TDC AUROC 0.994 oral absorption)
    #  6) Solubility_AqSolDB >= -5.0 (TDC R^2 0.817, avoiding poorly soluble <-5)
    #  7) CNS Physchem Core: MW <= 500, TPSA <= 90, HBD <= 3, logP <= 5.0
    funnel_steps = [
        ("0. Starting ADMET-AI pool (2-of-3, non-benchmark)", np.ones(n_total, dtype=bool)),
        ("1. + BBB_Martins >= 0.751861 (Youden J)", df["BBB_Martins"].to_numpy() >= t_bbb_youden),
        ("2. + AMES < 0.480567 (Safety Sens>=0.85)", df["AMES"].to_numpy() < t_ames_sens85),
        ("3. + PAINS_alert == 0 & NIH_alert == 0", (df["PAINS_alert"].to_numpy() == 0) & (df["NIH_alert"].to_numpy() == 0)),
        ("4. + ClinTox < 0.500", df["ClinTox"].to_numpy() < 0.5),
        ("5. + HIA_Hou >= 0.500", df["HIA_Hou"].to_numpy() >= 0.5),
        ("6. + Solubility_AqSolDB >= -5.0", df["Solubility_AqSolDB"].to_numpy() >= -5.0),
        ("7. + CNS Physchem (MW<=500, TPSA<=90, HBD<=3, logP<=5)", (df["molecular_weight"].to_numpy() <= 500.0) & (df["tpsa"].to_numpy() <= 90.0) & (df["hydrogen_bond_donors"].to_numpy() <= 3) & (df["logP"].to_numpy() <= 5.0)),
    ]

    cumulative_funnel = []
    cur = np.ones(n_total, dtype=bool)
    for step_name, cond in funnel_steps:
        prev_cnt = int(cur.sum())
        cur = cur & cond
        s = summarize_mask(cur)
        s["step"] = step_name
        s["step_retention_pct"] = round(100.0 * s["count"] / prev_cnt, 2) if prev_cnt else 0.0
        s["individual_count"] = int(cond.sum())
        s["individual_pct"] = round(100.0 * int(cond.sum()) / n_total, 2)
        cumulative_funnel.append(s)

    base_mandatory = cur.copy()

    # 6. One-at-a-time Threshold Sensitivity Analysis around the Proposed Mandatory Baseline
    def make_mandatory(
        bbb_t: float = t_bbb_youden,
        ames_t: float = t_ames_sens85,
        pains_nih: bool = True,
        brenk_max: int | None = None,
        clintox_t: float | None = 0.5,
        hia_t: float = 0.5,
        sol_t: float | None = -5.0,
        mw_max: float | None = 500.0,
        tpsa_max: float | None = 90.0,
        hbd_max: int | None = 3,
        logp_max: float | None = 5.0,
        herg_t: float | None = None,
        caco2_t: float | None = None,
        qed_t: float | None = None,
        votes_min: int = 2,
    ) -> np.ndarray:
        m = (df["BBB_Martins"].to_numpy() >= bbb_t) & (df["AMES"].to_numpy() < ames_t)
        if pains_nih:
            m &= (df["PAINS_alert"].to_numpy() == 0) & (df["NIH_alert"].to_numpy() == 0)
        if brenk_max is not None:
            m &= df["BRENK_alert"].to_numpy() <= brenk_max
        if clintox_t is not None:
            m &= df["ClinTox"].to_numpy() < clintox_t
        if hia_t is not None:
            m &= df["HIA_Hou"].to_numpy() >= hia_t
        if sol_t is not None:
            m &= df["Solubility_AqSolDB"].to_numpy() >= sol_t
        if mw_max is not None:
            m &= df["molecular_weight"].to_numpy() <= mw_max
        if tpsa_max is not None:
            m &= df["tpsa"].to_numpy() <= tpsa_max
        if hbd_max is not None:
            m &= df["hydrogen_bond_donors"].to_numpy() <= hbd_max
        if logp_max is not None:
            m &= df["logP"].to_numpy() <= logp_max
        if herg_t is not None:
            m &= df["hERG"].to_numpy() < herg_t
        if caco2_t is not None:
            m &= df["Caco2_Wang"].to_numpy() >= caco2_t
        if qed_t is not None:
            m &= df["QED"].to_numpy() >= qed_t
        if votes_min > 2:
            m &= df["positive_model_votes"].to_numpy() >= votes_min
        return m

    sensitivity = {
        "BBB_Martins": {
            "0.500 (default)": summarize_mask(make_mandatory(bbb_t=0.5)),
            "0.712233 (Sens>=0.85)": summarize_mask(make_mandatory(bbb_t=t_bbb_sens85)),
            "0.751861 (Youden J, baseline)": summarize_mask(make_mandatory(bbb_t=t_bbb_youden)),
            "0.843920 (Spec>=0.85)": summarize_mask(make_mandatory(bbb_t=t_bbb_spec85)),
        },
        "AMES": {
            "0.610927 (Youden J)": summarize_mask(make_mandatory(ames_t=t_ames_youden)),
            "0.500 (default)": summarize_mask(make_mandatory(ames_t=0.5)),
            "0.480567 (Safety Sens>=0.85, baseline)": summarize_mask(make_mandatory(ames_t=t_ames_sens85)),
            "0.359338 (Strict Sens>=0.90)": summarize_mask(make_mandatory(ames_t=t_ames_sens90)),
        },
        "MW_max": {
            "none (Ro5 3/4 only)": summarize_mask(make_mandatory(mw_max=None)),
            "<= 500 Da (baseline)": summarize_mask(make_mandatory(mw_max=500.0)),
            "<= 450 Da (strict CNS)": summarize_mask(make_mandatory(mw_max=450.0)),
            "<= 400 Da (very strict CNS)": summarize_mask(make_mandatory(mw_max=400.0)),
        },
        "TPSA_max": {
            "none": summarize_mask(make_mandatory(tpsa_max=None)),
            "<= 120 A^2 (CNS MPO limit)": summarize_mask(make_mandatory(tpsa_max=120.0)),
            "<= 90 A^2 (baseline CNS optimal)": summarize_mask(make_mandatory(tpsa_max=90.0)),
            "<= 75 A^2 (strict CNS)": summarize_mask(make_mandatory(tpsa_max=75.0)),
        },
        "HBD_max": {
            "<= 5 (Lipinski)": summarize_mask(make_mandatory(hbd_max=5)),
            "<= 3 (baseline CNS)": summarize_mask(make_mandatory(hbd_max=3)),
            "<= 2 (strict CNS)": summarize_mask(make_mandatory(hbd_max=2)),
        },
        "Solubility_AqSolDB": {
            "none": summarize_mask(make_mandatory(sol_t=None)),
            ">= -6.0 (avoid insoluble)": summarize_mask(make_mandatory(sol_t=-6.0)),
            ">= -5.0 (baseline)": summarize_mask(make_mandatory(sol_t=-5.0)),
            ">= -4.0 (good solubility)": summarize_mask(make_mandatory(sol_t=-4.0)),
        },
        "ClinTox": {
            "none": summarize_mask(make_mandatory(clintox_t=None)),
            "< 0.70 (ADMETlab high-risk)": summarize_mask(make_mandatory(clintox_t=0.7)),
            "< 0.50 (baseline)": summarize_mask(make_mandatory(clintox_t=0.5)),
            "< 0.30 (ADMETlab low-risk)": summarize_mask(make_mandatory(clintox_t=0.3)),
        },
        "BRENK_alert": {
            "none (baseline: secondary)": summarize_mask(make_mandatory(brenk_max=None)),
            "<= 1": summarize_mask(make_mandatory(brenk_max=1)),
            "== 0": summarize_mask(make_mandatory(brenk_max=0)),
        },
        "hERG_auxiliary_impact": {
            "none (baseline: auxiliary only)": summarize_mask(make_mandatory(herg_t=None)),
            "< 0.878229 (Youden J)": summarize_mask(make_mandatory(herg_t=t_herg_youden)),
            "< 0.739478 (Safety Sens>=0.85)": summarize_mask(make_mandatory(herg_t=t_herg_sens85)),
            "< 0.500 (default - overly strict)": summarize_mask(make_mandatory(herg_t=0.5)),
        },
        "Additional_auxiliary_axes_on_baseline": {
            "+ Caco2_Wang >= -5.15": summarize_mask(make_mandatory(caco2_t=-5.15)),
            "+ QED >= 0.50": summarize_mask(make_mandatory(qed_t=0.5)),
            "+ BACE1 3-of-3 consensus": summarize_mask(make_mandatory(votes_min=3)),
            "+ DILI < 0.50 (for reference only - not recommended)": summarize_mask(base_mandatory & (df["DILI"].to_numpy() < 0.5)),
        },
    }

    # 7. Compare 3 Complete Non-Top-N Filtering Proposals (Relaxed / Balanced [Recommended] / Strict CNS)
    def profile_summary(name: str, mask: np.ndarray, desc: str) -> dict[str, Any]:
        s = summarize_mask(mask)
        sub = df[mask]
        s["name"] = name
        s["description"] = desc
        if len(sub) > 0:
            s["medians"] = {
                "gat_sigmoid_score": round(float(sub["gat_sigmoid_score"].median()), 4),
                "BBB_Martins": round(float(sub["BBB_Martins"].median()), 4),
                "AMES": round(float(sub["AMES"].median()), 4),
                "hERG": round(float(sub["hERG"].median()), 4),
                "ClinTox": round(float(sub["ClinTox"].median()), 4),
                "DILI": round(float(sub["DILI"].median()), 4),
                "MW": round(float(sub["molecular_weight"].median()), 1),
                "TPSA": round(float(sub["tpsa"].median()), 1),
                "logP": round(float(sub["logP"].median()), 2),
                "Solubility_AqSolDB": round(float(sub["Solubility_AqSolDB"].median()), 2),
                "QED": round(float(sub["QED"].median()), 3),
                "CNS_MPO_5": round(float(sub["cns_mpo_5"].median()), 2),
            }
            s["warning_flag_rates"] = {
                "hERG_ge_0.739": round(float((sub["hERG"] >= t_herg_sens85).mean()), 4),
                "hERG_ge_0.878": round(float((sub["hERG"] >= t_herg_youden).mean()), 4),
                "DILI_ge_0.50": round(float((sub["DILI"] >= 0.5).mean()), 4),
                "BRENK_gt_0": round(float((sub["BRENK_alert"] > 0).mean()), 4),
                "CYP_inh_ge3_of_5": round(float((sub["cyp_inh_ge05_count"] >= 3).mean()), 4),
                "Tox21_ge2_of_12": round(float((sub["tox21_ge05_count"] >= 2).mean()), 4),
            }
        return s

    proposals = {
        "Proposal_1_Relaxed_Broad": profile_summary(
            "Proposal 1 (Relaxed Mandatory)",
            make_mandatory(bbb_t=t_bbb_youden, ames_t=t_ames_sens85, pains_nih=True, clintox_t=0.5, hia_t=0.5, sol_t=-6.0, mw_max=500.0, tpsa_max=120.0, hbd_max=3, logp_max=5.0),
            "BBB>=0.751861, AMES<0.480567, PAINS=0 & NIH=0, ClinTox<0.5, HIA>=0.5, Sol>=-6.0, MW<=500, TPSA<=120, HBD<=3, logP<=5",
        ),
        "Proposal_2_Balanced_Recommended": profile_summary(
            "Proposal 2 (Balanced CNS Mandatory - Recommended)",
            base_mandatory,
            "BBB>=0.751861, AMES<0.480567, PAINS=0 & NIH=0, ClinTox<0.5, HIA>=0.5, Sol>=-5.0, MW<=500, TPSA<=90, HBD<=3, logP<=5",
        ),
        "Proposal_2b_Balanced_Plus_Secondary_HighConfidence": profile_summary(
            "Proposal 2b (Balanced Mandatory + High-Priority Secondary Tier)",
            base_mandatory & (df["BRENK_alert"].to_numpy() == 0) & (df["hERG"].to_numpy() < t_herg_sens85) & (df["QED"].to_numpy() >= 0.5) & (df["Caco2_Wang"].to_numpy() >= -5.15) & (df["cns_mpo_5"].to_numpy() >= 3.5),
            "Proposal 2 + Secondary Tier (BRENK=0, hERG<0.739478, QED>=0.5, Caco2>=-5.15, CNS_MPO_5>=3.5)",
        ),
        "Proposal_3_Strict_CNS": profile_summary(
            "Proposal 3 (Strict CNS Mandatory)",
            make_mandatory(bbb_t=t_bbb_spec85, ames_t=t_ames_sens85, pains_nih=True, brenk_max=0, clintox_t=0.3, hia_t=0.5, sol_t=-4.0, mw_max=450.0, tpsa_max=90.0, hbd_max=2, logp_max=4.5),
            "BBB>=0.843920 (Spec>=0.85), AMES<0.480567, PAINS/NIH/BRENK=0, ClinTox<0.3, HIA>=0.5, Sol>=-4.0, MW<=450, TPSA<=90, HBD<=2, logP<=4.5",
        ),
    }

    output = {
        "source_predictions": str(PRED_GZ),
        "total_input_compounds": n_total,
        "total_unique_cyclic_scaffolds": total_scaf,
        "final_candidates_locked": False,
        "existing_data_modified": False,
        "platt_calibration_mappings": platt_mappings,
        "raw_vs_platt_equivalence_on_419865": raw_vs_platt_checks,
        "drugbank_reference": db_ref,
        "individual_condition_pass_counts": individual_summary,
        "cumulative_funnel_proposed_balanced": cumulative_funnel,
        "sensitivity_analysis": sensitivity,
        "filtering_proposals_comparison": proposals,
    }
    OUT_JSON.write_text(json.dumps(output, indent=2, ensure_ascii=False), encoding="utf-8")

    # Print concise stdout summary
    print("=== Raw vs Platt Equivalence on 419,865 ===")
    for k, v in raw_vs_platt_checks.items():
        print(f"  {k}: raw_t={v['raw_threshold']:.6f} <-> platt_t={v['platt_threshold']:.6f} | pass={v['pass_raw']:,} | diff={v['discrepancy_count']}")
    print("\n=== Cumulative Funnel (Proposed Balanced) ===")
    for st in cumulative_funnel:
        print(f"  {st['step']}: {st['count']:,} ({st['pct_of_419865']:.2f}%, scaf={st['unique_cyclic_scaffolds']:,}, step_ret={st['step_retention_pct']:.1f}%, indiv={st['individual_count']:,})")
    print("\n=== Proposals Comparison ===")
    for k, p in proposals.items():
        print(f"  {p['name']}: {p['count']:,} ({p['pct_of_419865']:.2f}%, scaf={p['unique_cyclic_scaffolds']:,}, 3of3={p['votes_3_of_3_count']:,})")


if __name__ == "__main__":
    main()
