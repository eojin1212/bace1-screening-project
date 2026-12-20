"""Final 2-Tier candidate selection and export (Tier 1 & Tier 2 disjoint split).

Revisions applied after strict evidence audit:
  - Demoted ClinTox (<0.5), HIA_Hou (>=0.5), and CNS_MPO_5 (>=3.5) to auxiliary
    evaluation columns because they lacked external calibration or direct literature
    hard-cutoff justification.
  - Corrected Caco2_Wang unit annotation to log10(cm/s) (ADMET-AI admet.csv writes
    'log(10^-6 cm/s)' despite values around -5.5 to -4.1 matching Wang et al. 2016
    and ADMETlab optimal cutoff log10(Papp [cm/s]) > -5.15).
  - Kept all original source files completely unmodified; no docking is executed.
"""
from __future__ import annotations

import hashlib
import json
import os
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiment"
SOURCE_GZ = EXP / "bace_admet_full_predictions.tsv.gz"
RO5_TSV = EXP / "chembl_ro5_unique.tsv"
EXT_SUMMARY = EXP / "admet_external_validation" / "admet_external_validation_summary.json"
SENS_SUMMARY = EXP / "admet_filtering_sensitivity_summary.json"

TIER1_GZ = EXP / "bace_admet_tier1_candidates.tsv.gz"
TIER2_GZ = EXP / "bace_admet_tier2_candidates.tsv.gz"
OUT_SUMMARY_JSON = EXP / "bace_admet_tier_selection_summary.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def load_murcko_map(chembl_ids: set[str]) -> dict[str, str]:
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


def apply_platt(p: np.ndarray, slope: float, intercept: float) -> np.ndarray:
    eps = 1e-6
    pc = np.clip(p.astype(np.float64), eps, 1.0 - eps)
    z = slope * np.log(pc / (1.0 - pc)) + intercept
    return 1.0 / (1.0 + np.exp(-z))


def compute_cns_mpo_5(df: pd.DataFrame) -> np.ndarray:
    mw = df["molecular_weight"].to_numpy(dtype=np.float64)
    logp = df["logP"].to_numpy(dtype=np.float64)
    logd = df["Lipophilicity_AstraZeneca"].to_numpy(dtype=np.float64)
    tpsa = df["tpsa"].to_numpy(dtype=np.float64)
    hbd = df["hydrogen_bond_donors"].to_numpy(dtype=np.float64)

    s_mw = np.clip((500.0 - mw) / 140.0, 0.0, 1.0)
    s_logp = np.clip((5.0 - logp) / 2.0, 0.0, 1.0)
    s_logd = np.clip((4.0 - logd) / 2.0, 0.0, 1.0)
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
    s_hbd = np.clip(1.0 - 0.25 * hbd, 0.0, 1.0)
    return s_mw + s_logp + s_logd + s_tpsa + s_hbd


def summarize_subset(df: pd.DataFrame, scaf_col: str = "murcko_scaffold") -> dict[str, Any]:
    n = len(df)
    cyclic = df.loc[df[scaf_col] != "ACYCLIC", scaf_col]
    acyclic_n = int((df[scaf_col] == "ACYCLIC").sum())
    scaf_counts = cyclic.value_counts()
    top10_share = float(scaf_counts.head(10).sum() / len(cyclic)) if len(cyclic) else 0.0
    singleton_frac = float((scaf_counts == 1).sum() / len(scaf_counts)) if len(scaf_counts) else 0.0

    med_cols = [
        "gcn_sigmoid_score", "gat_sigmoid_score", "attentivefp_sigmoid_score",
        "BBB_Martins", "BBB_Martins_platt_prob",
        "AMES", "AMES_platt_prob",
        "hERG", "hERG_platt_prob",
        "ClinTox", "HIA_Hou", "DILI",
        "molecular_weight", "logP", "tpsa", "hydrogen_bond_donors", "hydrogen_bond_acceptors",
        "Solubility_AqSolDB", "Lipophilicity_AstraZeneca", "Caco2_Wang", "QED", "cns_mpo_5",
    ]
    return {
        "n_compounds": int(n),
        "n_cyclic_compounds": int(len(cyclic)),
        "n_acyclic_compounds": acyclic_n,
        "unique_cyclic_scaffolds": int(len(scaf_counts)),
        "scaffold_singleton_fraction": round(singleton_frac, 4),
        "top10_scaffold_fraction": round(top10_share, 4),
        "gat_active_count": int((df["gat_active"] == 1).sum()),
        "votes_3_of_3_count": int((df["positive_model_votes"] == 3).sum()),
        "votes_2_of_3_count": int((df["positive_model_votes"] == 2).sum()),
        "medians": {c: round(float(df[c].median()), 4) for c in med_cols},
        "auxiliary_and_warning_rates": {
            "clintox_ge_0_5_rate": round(float((df["ClinTox"] >= 0.5).mean()), 4),
            "clintox_ge_0_7_rate": round(float((df["ClinTox"] >= 0.7).mean()), 4),
            "hia_lt_0_5_rate": round(float((df["HIA_Hou"] < 0.5).mean()), 4),
            "cns_mpo_5_ge_3_333_rate": round(float((df["cns_mpo_5"] >= 10.0 / 3.0).mean()), 4),
            "cns_mpo_5_ge_3_5_rate": round(float((df["cns_mpo_5"] >= 3.5).mean()), 4),
            "herg_ge_0_739_rate": round(float((df["hERG"] >= 0.7394779920578003).mean()), 4),
            "herg_ge_0_878_rate": round(float((df["hERG"] >= 0.8782287836074829).mean()), 4),
            "brenk_gt_0_rate": round(float((df["BRENK_alert"] > 0).mean()), 4),
            "cyp_inh_ge_3_of_5_rate": round(float((df["cyp_inh_ge05_count"] >= 3).mean()), 4),
            "warning_dili_ge_0_5_rate": round(float((df["warning_dili_ge_0_5"] == 1).mean()), 4),
            "warning_tox21_ge_2_of_12_rate": round(float((df["warning_tox21_ge05_count"] >= 2).mean()), 4),
            "warning_reg_extrapolation_rate": round(float((df["warning_unreliable_reg_extrapolation"] == 1).mean()), 4),
        },
    }


def main() -> None:
    t0 = time.perf_counter()
    ext = json.loads(EXT_SUMMARY.read_text(encoding="utf-8"))
    sens = json.loads(SENS_SUMMARY.read_text(encoding="utf-8"))

    # Exact full-precision thresholds from external validation
    t_bbb = float(ext["endpoints"]["BBB_Martins"]["selected_thresholds"]["youden_j"])
    t_ames = float(ext["endpoints"]["AMES"]["selected_thresholds"]["safety_focused"])
    t_herg_safety = float(ext["endpoints"]["hERG"]["selected_thresholds"]["safety_focused"])
    t_herg_youden = float(ext["endpoints"]["hERG"]["selected_thresholds"]["youden_j"])

    pm = sens["platt_calibration_mappings"]

    print(f"Loading {SOURCE_GZ.name} (read-only)...", flush=True)
    df = pd.read_csv(SOURCE_GZ, sep="\t", low_memory=False)
    n_total = len(df)
    assert n_total == 419_865
    assert len(df.columns) == 119

    # Attach murcko_scaffold from chembl_ro5_unique.tsv (read-only)
    scaf_map = load_murcko_map(set(df["chembl_id"]))
    assert len(scaf_map) == n_total, f"Expected {n_total} scaffold matches, got {len(scaf_map)}"
    df["murcko_scaffold"] = df["chembl_id"].map(scaf_map)
    assert int(df["murcko_scaffold"].isna().sum()) == 0

    # Compute Platt-calibrated probabilities (for multi-endpoint interpretation)
    df["BBB_Martins_platt_prob"] = apply_platt(
        df["BBB_Martins"].to_numpy(), pm["BBB_Martins"]["platt_slope_a"], pm["BBB_Martins"]["platt_intercept_b"]
    )
    df["AMES_platt_prob"] = apply_platt(
        df["AMES"].to_numpy(), pm["AMES"]["platt_slope_a"], pm["AMES"]["platt_intercept_b"]
    )
    df["hERG_platt_prob"] = apply_platt(
        df["hERG"].to_numpy(), pm["hERG"]["platt_slope_a"], pm["hERG"]["platt_intercept_b"]
    )

    # Compute auxiliary & warning annotations
    df["cns_mpo_5"] = compute_cns_mpo_5(df)

    cyp_cols = ["CYP1A2_Veith", "CYP2C19_Veith", "CYP2C9_Veith", "CYP2D6_Veith", "CYP3A4_Veith"]
    df["cyp_inh_ge05_count"] = (df[cyp_cols] >= 0.5).sum(axis=1).astype(int)

    tox21_cols = [
        "NR-AR", "NR-AR-LBD", "NR-AhR", "NR-Aromatase", "NR-ER", "NR-ER-LBD", "NR-PPAR-gamma",
        "SR-ARE", "SR-ATAD5", "SR-HSE", "SR-MMP", "SR-p53",
    ]
    df["warning_tox21_ge05_count"] = (df[tox21_cols] >= 0.5).sum(axis=1).astype(int)
    df["warning_dili_ge_0_5"] = (df["DILI"] >= 0.5).astype(int)
    df["warning_unreliable_reg_extrapolation"] = (
        (df["PPBR_AZ"] > 100.0)
        | (df["PPBR_AZ"] < 0.0)
        | (df["VDss_Lombardo"] < 0.0)
        | (df["Half_Life_Obach"] < 0.0)
        | (df["Clearance_Hepatocyte_AZ"] < 0.0)
        | (df["Clearance_Microsome_AZ"] < 0.0)
    ).astype(int)

    df["clintox_tier"] = np.where(
        df["ClinTox"] < 0.3,
        "low_<0.3",
        np.where(df["ClinTox"] < 0.7, "mid_0.3_0.7", "high_>=0.7"),
    )
    df["clintox_flag_ge_0_5"] = (df["ClinTox"] >= 0.5).astype(int)
    df["hia_flag_lt_0_5"] = (df["HIA_Hou"] < 0.5).astype(int)
    df["herg_risk_tier"] = np.where(
        df["hERG"] < t_herg_safety,
        "low_<0.739",
        np.where(df["hERG"] < t_herg_youden, "moderate_0.739_0.878", "high_>=0.878"),
    )

    # --- Before vs After Revision Comparison ---
    old_mandatory = (
        (df["BBB_Martins"] >= t_bbb)
        & (df["AMES"] < t_ames)
        & (df["PAINS_alert"] == 0)
        & (df["NIH_alert"] == 0)
        & (df["ClinTox"] < 0.5)
        & (df["HIA_Hou"] >= 0.5)
        & (df["Solubility_AqSolDB"] >= -5.0)
        & (df["molecular_weight"] <= 500.0)
        & (df["tpsa"] <= 90.0)
        & (df["hydrogen_bond_donors"] <= 3)
        & (df["logP"] <= 5.0)
    )
    old_tier1 = (
        old_mandatory
        & (df["hERG"] < t_herg_safety)
        & (df["BRENK_alert"] == 0)
        & (df["QED"] >= 0.50)
        & (df["Caco2_Wang"] >= -5.15)
        & (df["cns_mpo_5"] >= 3.5)
    )
    old_tier2_only = old_mandatory & (~old_tier1)

    # --- FINAL REVISED CRITERIA ---
    # Mandatory (All Qualified = Tier 1 + Tier 2):
    #   1) BBB_Martins >= 0.7518613934516907 (external B3DB Calibration Youden J)
    #   2) AMES < 0.48056650161743164 (external OECD Ames Calibration Safety Sens>=0.85)
    #   3) PAINS_alert == 0 & NIH_alert == 0 (deterministic RDKit structural alerts)
    #   4) Solubility_AqSolDB >= -5.0 (log(mol/L), TDC R^2=0.817, CNS 92.8% pass)
    #   5) CNS Physchem: MW <= 500, TPSA <= 90, HBD <= 3, logP <= 5.0 (Wager CNS MPO)
    funnel_defs = [
        ("0. Starting ADMET-AI pool (2-of-3, non-benchmark)", np.ones(n_total, dtype=bool)),
        ("1. + BBB_Martins >= 0.7518613934516907 (external Youden J)", df["BBB_Martins"].to_numpy() >= t_bbb),
        ("2. + AMES < 0.48056650161743164 (external Safety Sens>=0.85)", df["AMES"].to_numpy() < t_ames),
        ("3. + PAINS_alert == 0 & NIH_alert == 0", (df["PAINS_alert"].to_numpy() == 0) & (df["NIH_alert"].to_numpy() == 0)),
        ("4. + Solubility_AqSolDB >= -5.0", df["Solubility_AqSolDB"].to_numpy() >= -5.0),
        (
            "5. + CNS Physchem (MW<=500, TPSA<=90, HBD<=3, logP<=5.0)",
            (df["molecular_weight"].to_numpy() <= 500.0)
            & (df["tpsa"].to_numpy() <= 90.0)
            & (df["hydrogen_bond_donors"].to_numpy() <= 3)
            & (df["logP"].to_numpy() <= 5.0),
        ),
    ]
    funnel = []
    cur = np.ones(n_total, dtype=bool)
    for label, cond in funnel_defs:
        prev = int(cur.sum())
        cur = cur & cond
        sub_scaf = df.loc[cur, "murcko_scaffold"]
        funnel.append(
            {
                "step": label,
                "individual_count": int(cond.sum()),
                "individual_pct": round(100.0 * int(cond.sum()) / n_total, 2),
                "cumulative_count": int(cur.sum()),
                "cumulative_pct": round(100.0 * int(cur.sum()) / n_total, 2),
                "step_retention_pct": round(100.0 * int(cur.sum()) / prev, 2) if prev else 0.0,
                "unique_cyclic_scaffolds": int(sub_scaf[sub_scaf != "ACYCLIC"].nunique()),
                "gat_active_count": int((cur & (df["gat_active"].to_numpy() == 1)).sum()),
                "votes_3_of_3_count": int((cur & (df["positive_model_votes"].to_numpy() == 3)).sum()),
            }
        )

    final_qualified = cur.copy()

    # Tier 1 Auxiliary Excellence Criteria (all 4 evidence-backed):
    #   1) hERG < 0.7394779920578003 (external ChEMBL Calibration Safety Sens>=0.85)
    #   2) BRENK_alert == 0 (deterministic RDKit Brenk filter)
    #   3) QED >= 0.50 (Bickerton et al. 2012 broadly drug-like lower bound)
    #   4) Caco2_Wang >= -5.15 (Wang et al. 2016 / ADMETlab log10(cm/s) optimal permeability)
    c_herg = df["hERG"].to_numpy() < t_herg_safety
    c_brenk = df["BRENK_alert"].to_numpy() == 0
    c_qed = df["QED"].to_numpy() >= 0.50
    c_caco2 = df["Caco2_Wang"].to_numpy() >= -5.15

    final_tier1_mask = final_qualified & c_herg & c_brenk & c_qed & c_caco2
    final_tier2_mask = final_qualified & (~final_tier1_mask)

    assert int(final_tier1_mask.sum()) + int(final_tier2_mask.sum()) == int(final_qualified.sum())
    assert int((final_tier1_mask & final_tier2_mask).sum()) == 0

    # Build qualified DataFrame with tier labels, failed-tier1 reasons, and warning summary
    qual_df = df.loc[final_qualified].copy().reset_index(drop=True)
    is_t1 = (
        (qual_df["hERG"].to_numpy() < t_herg_safety)
        & (qual_df["BRENK_alert"].to_numpy() == 0)
        & (qual_df["QED"].to_numpy() >= 0.50)
        & (qual_df["Caco2_Wang"].to_numpy() >= -5.15)
    )
    qual_df["candidate_tier"] = np.where(is_t1, "Tier1", "Tier2")

    failed_reasons = []
    warn_summaries = []
    herg_arr = qual_df["hERG"].to_numpy()
    brenk_arr = qual_df["BRENK_alert"].to_numpy()
    qed_arr = qual_df["QED"].to_numpy()
    caco2_arr = qual_df["Caco2_Wang"].to_numpy()
    dili_flag = qual_df["warning_dili_ge_0_5"].to_numpy()
    clintox_flag = qual_df["clintox_flag_ge_0_5"].to_numpy()
    cyp_cnt = qual_df["cyp_inh_ge05_count"].to_numpy()
    tox21_cnt = qual_df["warning_tox21_ge05_count"].to_numpy()
    extrap_flag = qual_df["warning_unreliable_reg_extrapolation"].to_numpy()

    for i in range(len(qual_df)):
        fr = []
        if herg_arr[i] >= t_herg_safety:
            fr.append("hERG>=0.739478")
        if brenk_arr[i] > 0:
            fr.append(f"BRENK={int(brenk_arr[i])}")
        if qed_arr[i] < 0.50:
            fr.append("QED<0.50")
        if caco2_arr[i] < -5.15:
            fr.append("Caco2<-5.15")
        failed_reasons.append(";".join(fr) if fr else "NONE")

        ws = []
        if dili_flag[i] == 1:
            ws.append("DILI>=0.5")
        if clintox_flag[i] == 1:
            ws.append("ClinTox>=0.5")
        if cyp_cnt[i] >= 3:
            ws.append(f"CYP_inh={int(cyp_cnt[i])}/5")
        if tox21_cnt[i] >= 2:
            ws.append(f"Tox21={int(tox21_cnt[i])}/12")
        if extrap_flag[i] == 1:
            ws.append("RegExtrap")
        warn_summaries.append(";".join(ws) if ws else "NONE")

    qual_df["tier1_failed_criteria"] = failed_reasons
    qual_df["warning_summary"] = warn_summaries

    t1_df = qual_df[qual_df["candidate_tier"] == "Tier1"].reset_index(drop=True)
    t2_df = qual_df[qual_df["candidate_tier"] == "Tier2"].reset_index(drop=True)

    # Atomic write Tier 1 & Tier 2 gzip TSVs
    for out_path, sub_df in [(TIER1_GZ, t1_df), (TIER2_GZ, t2_df)]:
        tmp = out_path.with_suffix(".gz.tmp")
        sub_df.to_csv(tmp, sep="\t", index=False, compression="gzip", lineterminator="\n")
        os.replace(tmp, out_path)

    # Read-back verification
    t1_check = pd.read_csv(TIER1_GZ, sep="\t", low_memory=False)
    t2_check = pd.read_csv(TIER2_GZ, sep="\t", low_memory=False)
    assert len(t1_check) == len(t1_df)
    assert len(t2_check) == len(t2_df)
    assert list(t1_check.columns) == list(t2_check.columns)
    assert len(set(t1_check["chembl_id"]) & set(t2_check["chembl_id"])) == 0
    assert int(t1_check.isna().sum().sum()) == 0
    assert int(t2_check.isna().sum().sum()) == 0

    # Tier 2 single-criterion failure breakdown
    t2_fail_breakdown = {
        "hERG_ge_0_739478": int((t2_df["hERG"] >= t_herg_safety).sum()),
        "BRENK_gt_0": int((t2_df["BRENK_alert"] > 0).sum()),
        "QED_lt_0_50": int((t2_df["QED"] < 0.50).sum()),
        "Caco2_lt_minus_5_15": int((t2_df["Caco2_Wang"] < -5.15).sum()),
    }

    # Before vs After revision table
    def scaf_n(mask: np.ndarray) -> int:
        s = df.loc[mask, "murcko_scaffold"]
        return int(s[s != "ACYCLIC"].nunique())

    revision_comparison = {
        "before_revision_proposal2": {
            "total_qualified_tier1_plus_tier2": int(old_mandatory.sum()),
            "total_qualified_scaffolds": scaf_n(old_mandatory.to_numpy()),
            "tier1_count": int(old_tier1.sum()),
            "tier1_scaffolds": scaf_n(old_tier1.to_numpy()),
            "tier2_only_count": int(old_tier2_only.sum()),
            "tier2_only_scaffolds": scaf_n(old_tier2_only.to_numpy()),
            "criteria_notes": "Included uncalibrated ClinTox<0.5 & HIA>=0.5 in Mandatory; included proxy CNS_MPO_5>=3.5 in Tier 1",
        },
        "after_revision_final": {
            "total_qualified_tier1_plus_tier2": int(final_qualified.sum()),
            "total_qualified_scaffolds": scaf_n(final_qualified),
            "tier1_count": int(len(t1_df)),
            "tier1_scaffolds": scaf_n(final_tier1_mask),
            "tier2_only_count": int(len(t2_df)),
            "tier2_only_scaffolds": scaf_n(final_tier2_mask),
            "criteria_notes": "ClinTox, HIA_Hou, and CNS_MPO_5 demoted to auxiliary annotations; Caco2_Wang unit corrected to log10(cm/s)",
        },
        "stepwise_demotion_effect": {
            "demote_HIA_ge_0_5_alone_delta_qualified": int((final_qualified & (df["HIA_Hou"].to_numpy() < 0.5)).sum()),
            "demote_ClinTox_lt_0_5_delta_qualified": int(final_qualified.sum()) - int(old_mandatory.sum()),
            "tier1_after_demoting_ClinTox_HIA_keeping_MPO5_ge_3_5": int((final_qualified & c_herg & c_brenk & c_qed & c_caco2 & (df["cns_mpo_5"].to_numpy() >= 3.5)).sum()),
            "tier1_after_demoting_MPO5_ge_3_5_final": int(len(t1_df)),
        },
    }

    summary = {
        "completed_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source_file": {
            "path": str(SOURCE_GZ),
            "sha256": sha256_file(SOURCE_GZ),
            "rows": n_total,
            "unmodified": True,
        },
        "docking_executed": False,
        "criteria_final": {
            "mandatory_all_qualified": {
                "BBB_Martins_min_exact": t_bbb,
                "AMES_max_exclusive_exact": t_ames,
                "PAINS_alert_eq": 0,
                "NIH_alert_eq": 0,
                "Solubility_AqSolDB_min": -5.0,
                "molecular_weight_max": 500.0,
                "tpsa_max": 90.0,
                "hydrogen_bond_donors_max": 3,
                "logP_max": 5.0,
            },
            "tier1_additional_criteria": {
                "hERG_max_exclusive_exact": t_herg_safety,
                "BRENK_alert_eq": 0,
                "QED_min": 0.50,
                "Caco2_Wang_min_log10_cm_per_s": -5.15,
            },
            "demoted_to_auxiliary": [
                "ClinTox (unvalidated 0.5 cutoff; preserved as raw score, DrugBank percentile, and 0.3/0.7 tier)",
                "HIA_Hou (unvalidated 0.5 cutoff & 0 compounds fail after mandatory CNS filter; preserved as auxiliary)",
                "CNS_MPO_5 (5-parameter proxy missing pKa, designed as continuous score not hard cutoff; preserved as cns_mpo_5)",
            ],
            "warning_only_excluded_from_filtering": [
                "DILI (Lockbox ROC-AUC 0.579 [95% CI 0.518-0.644], PR-AUC 0.701 [0.640-0.775] overlapping prevalence 0.650, default 0.5 & safety 0.118 Youden J/MCC 95% CIs include 0)",
                "VDss_Lombardo (TDC R^2=-1.211), Half_Life_Obach (TDC R^2=-2.386), Clearance_Hepatocyte_AZ (0.264), Clearance_Microsome_AZ (0.277)",
                "Tox21 12 endpoints (annotated as warning_tox21_ge05_count)",
            ],
        },
        "revision_comparison": revision_comparison,
        "mandatory_funnel": funnel,
        "outputs": {
            "tier1_gzip_tsv": {
                "path": str(TIER1_GZ),
                "bytes": TIER1_GZ.stat().st_size,
                "sha256": sha256_file(TIER1_GZ),
                "rows": int(len(t1_df)),
                "columns": int(t1_df.shape[1]),
                "missing_cells": 0,
            },
            "tier2_gzip_tsv": {
                "path": str(TIER2_GZ),
                "bytes": TIER2_GZ.stat().st_size,
                "sha256": sha256_file(TIER2_GZ),
                "rows": int(len(t2_df)),
                "columns": int(t2_df.shape[1]),
                "missing_cells": 0,
            },
            "disjoint_verified": True,
            "total_columns_preserved": int(t1_df.shape[1]),
            "column_breakdown": {
                "bace1_columns": 15,
                "admet_ai_columns": 104,
                "scaffold_column": 1,
                "tier_platt_auxiliary_warning_columns": int(t1_df.shape[1]) - 120,
            },
        },
        "tier1_profile": summarize_subset(t1_df),
        "tier2_profile": summarize_subset(t2_df),
        "tier2_failure_reason_counts": t2_fail_breakdown,
        "all_qualified_profile": summarize_subset(qual_df),
        "elapsed_seconds": round(time.perf_counter() - t0, 2),
    }

    tmp_js = OUT_SUMMARY_JSON.with_suffix(".json.tmp")
    tmp_js.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp_js, OUT_SUMMARY_JSON)

    print(f"\nDONE in {summary['elapsed_seconds']}s:")
    print(f"  All Qualified (Tier 1 + Tier 2): {len(qual_df):,} rows (scaffolds={summary['all_qualified_profile']['unique_cyclic_scaffolds']:,})")
    print(f"  Tier 1 saved: {TIER1_GZ.name} -> {len(t1_df):,} rows x {t1_df.shape[1]} cols ({TIER1_GZ.stat().st_size/1e6:.2f} MB, scaffolds={summary['tier1_profile']['unique_cyclic_scaffolds']:,}, 3of3={summary['tier1_profile']['votes_3_of_3_count']:,})")
    print(f"  Tier 2 saved: {TIER2_GZ.name} -> {len(t2_df):,} rows x {t2_df.shape[1]} cols ({TIER2_GZ.stat().st_size/1e6:.2f} MB, scaffolds={summary['tier2_profile']['unique_cyclic_scaffolds']:,}, 3of3={summary['tier2_profile']['votes_3_of_3_count']:,})")
    print(f"  Tier 2 failure reasons: {t2_fail_breakdown}")


if __name__ == "__main__":
    main()
