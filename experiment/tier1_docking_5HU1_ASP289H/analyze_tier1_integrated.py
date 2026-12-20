"""Integrated multi-modal analysis of all 4,367 Tier 1 BACE1 candidates
(2D GNN + ADMET-AI + 3D GNINA 5HU1_ASP93m_ASP289H docking), strictly separating
Gate 3 Selection vs Held-out Lockbox threshold evaluation, without any arbitrary weights,
Top-N truncation, final candidate lock-in, or additional docking.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score

rdBase.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[2]
EXP = ROOT / "experiment"
PREP = EXP / "docking_prep"
DOCK_DIR = EXP / "tier1_docking_5HU1_ASP289H"

SEED = 20261213


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def mol_descriptors(smi: str) -> dict[str, Any]:
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return {"n_heavy": np.nan, "n_rings": np.nan, "n_sat_rings": np.nan, "n_spiro": np.nan, "n_bridgehead": np.nan, "fsp3": np.nan}
    ri = m.GetRingInfo()
    n_sat = sum(1 for r in ri.AtomRings() if not all(m.GetAtomWithIdx(i).GetIsAromatic() for i in r))
    return {
        "n_heavy": int(m.GetNumHeavyAtoms()),
        "n_rings": int(rdMolDescriptors.CalcNumRings(m)),
        "n_sat_rings": int(n_sat),
        "n_spiro": int(rdMolDescriptors.CalcNumSpiroAtoms(m)),
        "n_bridgehead": int(rdMolDescriptors.CalcNumBridgeheadAtoms(m)),
        "fsp3": round(float(rdMolDescriptors.CalcFractionCSP3(m)), 4),
    }


WARHEAD_SMARTS = [
    ("amidine_guanidine", Chem.MolFromSmarts("[NX3,NX2][CX3](=[NX2,NX3+])[NX3,NX2,SX2,OX2]")),
    ("aliphatic_amine", Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N=*);!$(n)]")),
    ("amide_urea", Chem.MolFromSmarts("[NX3][CX3](=[OX1])")),
    ("hydroxyl_alcohol", Chem.MolFromSmarts("[OX2H][CX4]")),
    ("aromatic_n_het", Chem.MolFromSmarts("[nX2]")),
]


def classify_warhead(smi: str) -> str:
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return "other"
    for name, pat in WARHEAD_SMARTS:
        if pat is not None and m.HasSubstructMatch(pat):
            return name
    return "other"


def aggregate_gate3_cnnaff_primary(base_tsv: Path, inst_tsv: Path) -> pd.DataFrame:
    """Re-aggregate Gate 3 Selection or Lockbox from per_instance.tsv using the EXACT
    CNNaffinity-primary aggregation rule used for Tier 1."""
    base = pd.read_csv(base_tsv, sep="\t")
    inst = pd.read_csv(inst_tsv, sep="\t")

    rows = []
    inst_by_cmp = {cid: grp for cid, grp in inst.groupby("compound_id", sort=False)}
    for r in base.to_dict(orient="records"):
        cid = str(r["chembl_id"])
        grp = inst_by_cmp.get(cid)
        valid = grp.dropna(subset=["top1_CNNaffinity"]) if grp is not None else pd.DataFrame()
        desc = mol_descriptors(r["parent_smiles"])
        if valid.empty:
            rows.append({**r, **desc, "CNNaffinity": np.nan})
            continue
        best = valid.loc[valid["top1_CNNaffinity"].idxmax()]
        d93 = float(best["top1_ASP93_dist_A"])
        d289 = float(best["top1_ASP289_dist_A"])
        nh = desc["n_heavy"]
        ca = float(best["top1_CNNaffinity"])
        vina = float(best["top1_minimizedAffinity"])
        rows.append({
            **r,
            **desc,
            "CNNaffinity": ca,
            "CNNscore_at_best_CNNaff": float(best["top1_CNNscore"]),
            "CNN_VS_at_best_CNNaff": float(best["top1_CNN_VS"]),
            "Vina_at_best_CNNaff": vina,
            "min_Vina": float(valid["best_minimizedAffinity"].min()),
            "ASP93_dist_A": d93,
            "ASP289_dist_A": d289,
            "ASP_min_dist_A": min(d93, d289),
            "asp_any_le_3_5A": int(min(d93, d289) <= 3.5),
            "asp_any_le_4_0A": int(min(d93, d289) <= 4.0),
            "asp_dual_le_3_5A": int(d93 <= 3.5 and d289 <= 3.5),
            "LE_CNN": ca / nh,
            "LE_kcal": 1.364 * ca / nh,
            "LLE_CNN": ca - float(r["logp"]),
            "LE_Vina": (-vina) / nh,
        })
    return pd.DataFrame(rows)


def boot_auc_ci(df: pd.DataFrame, col: str, higher_better: bool = True, n_boot: int = 1000) -> dict[str, Any]:
    sub = df.dropna(subset=[col]).copy()
    y = sub["label"].to_numpy(dtype=int)
    s = sub[col].to_numpy(dtype=float) * (1.0 if higher_better else -1.0)
    roc = float(roc_auc_score(y, s))
    pr = float(average_precision_score(y, s))
    rho, pval = spearmanr(s, sub["pic50"].to_numpy(dtype=float))

    rng = np.random.default_rng(SEED)
    scafs = sub["murcko_scaffold"].unique()
    scaf_idx = {sc: np.where(sub["murcko_scaffold"].to_numpy() == sc)[0] for sc in scafs}
    broc, bpr = [], []
    for _ in range(n_boot):
        ch = rng.choice(scafs, size=len(scafs), replace=True)
        idx = np.concatenate([scaf_idx[sc] for sc in ch])
        yb = y[idx]
        if yb.sum() == 0 or yb.sum() == len(yb):
            continue
        sb = s[idx]
        broc.append(float(roc_auc_score(yb, sb)))
        bpr.append(float(average_precision_score(yb, sb)))
    return {
        "roc_auc": round(roc, 4),
        "roc_ci95": [round(float(np.percentile(broc, 2.5)), 4), round(float(np.percentile(broc, 97.5)), 4)],
        "pr_auc": round(pr, 4),
        "pr_ci95": [round(float(np.percentile(bpr, 2.5)), 4), round(float(np.percentile(bpr, 97.5)), 4)],
        "spearman_pic50": round(float(rho), 4),
        "spearman_p": float(f"{pval:.3e}"),
    }


def eval_binary_rule(df: pd.DataFrame, mask: np.ndarray, n_boot: int = 1000) -> dict[str, Any]:
    y = df["label"].to_numpy(dtype=int)
    pred = mask.astype(int)
    tp = int(((pred == 1) & (y == 1)).sum())
    fp = int(((pred == 1) & (y == 0)).sum())
    tn = int(((pred == 0) & (y == 0)).sum())
    fn = int(((pred == 0) & (y == 1)).sum())
    n_pass = tp + fp
    prec = tp / n_pass if n_pass > 0 else float("nan")
    rec = tp / (tp + fn) if (tp + fn) > 0 else float("nan")
    spec = tn / (tn + fp) if (tn + fp) > 0 else float("nan")
    bal_acc = 0.5 * (rec + spec)
    youden_j = rec + spec - 1.0
    f1 = (2 * prec * rec / (prec + rec)) if (n_pass > 0 and (prec + rec) > 0) else 0.0
    or_val, p_fish = fisher_exact([[tp, fp], [fn, tn]])

    # Scaffold-cluster bootstrap 95% CI for precision & recall
    rng = np.random.default_rng(SEED)
    scafs = df["murcko_scaffold"].unique()
    scaf_idx = {sc: np.where(df["murcko_scaffold"].to_numpy() == sc)[0] for sc in scafs}
    bprec, brec, bbal = [], [], []
    for _ in range(n_boot):
        ch = rng.choice(scafs, size=len(scafs), replace=True)
        idx = np.concatenate([scaf_idx[sc] for sc in ch])
        yb, pb = y[idx], pred[idx]
        tpb = int(((pb == 1) & (yb == 1)).sum())
        fpb = int(((pb == 1) & (yb == 0)).sum())
        tnb = int(((pb == 0) & (yb == 0)).sum())
        fnb = int(((pb == 0) & (yb == 1)).sum())
        if tpb + fpb > 0:
            bprec.append(tpb / (tpb + fpb))
        if tpb + fnb > 0 and tnb + fpb > 0:
            rb = tpb / (tpb + fnb)
            sb = tnb / (tnb + fpb)
            brec.append(rb)
            bbal.append(0.5 * (rb + sb))

    return {
        "n_pass": n_pass,
        "pass_rate_pct": round(100.0 * n_pass / len(df), 1),
        "tp": tp, "fp": fp, "tn": tn, "fn": fn,
        "precision": round(prec, 4) if not math.isnan(prec) else None,
        "precision_ci95": [round(float(np.percentile(bprec, 2.5)), 4), round(float(np.percentile(bprec, 97.5)), 4)] if bprec else None,
        "recall_tpr": round(rec, 4),
        "recall_ci95": [round(float(np.percentile(brec, 2.5)), 4), round(float(np.percentile(brec, 97.5)), 4)] if brec else None,
        "specificity_tnr": round(spec, 4),
        "balanced_accuracy": round(bal_acc, 4),
        "balanced_acc_ci95": [round(float(np.percentile(bbal, 2.5)), 4), round(float(np.percentile(bbal, 97.5)), 4)] if bbal else None,
        "youden_j": round(youden_j, 4),
        "f1": round(f1, 4),
        "odds_ratio": round(float(or_val), 3) if math.isfinite(or_val) else "inf",
        "fisher_p": float(f"{p_fish:.3e}"),
    }


def pareto_fronts(values: np.ndarray, max_fronts: int = 5) -> np.ndarray:
    """Compute non-dominated Pareto front ranks (1 = Pareto optimal, higher = dominated).
    All columns in `values` are MAXIMIZED."""
    n = values.shape[0]
    ranks = np.zeros(n, dtype=int)
    remaining = np.arange(n)
    front = 1
    while len(remaining) > 0 and front <= max_fronts:
        sub = values[remaining]
        # A point i is dominated iff exists j != i: all(sub[j] >= sub[i]) and any(sub[j] > sub[i])
        dominated = np.zeros(len(remaining), dtype=bool)
        # Vectorized chunked dominance check
        chunk = 512
        for s in range(0, len(remaining), chunk):
            e = min(len(remaining), s + chunk)
            # compare sub[s:e] (m, d) against all sub (k, d)
            ge = (sub[None, :, :] >= sub[s:e, None, :]).all(axis=2)
            gt = (sub[None, :, :] > sub[s:e, None, :]).any(axis=2)
            dominated[s:e] = (ge & gt).any(axis=1)
        front_idx = remaining[~dominated]
        ranks[front_idx] = front
        remaining = remaining[dominated]
        front += 1
    return ranks


def main() -> None:
    summary: dict[str, Any] = {}

    # =========================================================================
    # 1. GATE 3 SELECTION vs HELD-OUT LOCKBOX CALIBRATION & EVALUATION
    # =========================================================================
    sel = aggregate_gate3_cnnaff_primary(
        PREP / "gate3_controls" / "selection_set_120.tsv",
        PREP / "gate3_results" / "sel_5HU1_ASP289H_default_per_instance.tsv",
    )
    val = aggregate_gate3_cnnaff_primary(
        PREP / "gate3_controls" / "validation_lockbox_120.tsv",
        PREP / "gate3_results" / "val_lockbox_5HU1_ASP289H_default_per_instance.tsv",
    )

    metric_auc_comp = {}
    for col, hb in [
        ("CNNaffinity", True),
        ("LE_CNN", True),
        ("LLE_CNN", True),
        ("LE_Vina", True),
        ("Vina_at_best_CNNaff", False),
        ("min_Vina", False),
        ("CNNscore_at_best_CNNaff", True),
        ("ASP_min_dist_A", False),
    ]:
        metric_auc_comp[col] = {
            "selection": boot_auc_ci(sel, col, higher_better=hb),
            "lockbox": boot_auc_ci(val, col, higher_better=hb),
        }

    # Fit CNNaffinity thresholds ONLY on Selection Set
    s_vals = np.sort(sel["CNNaffinity"].unique())
    best_j, thr_youden = -2.0, float(s_vals[0])
    best_f05, thr_f05 = -1.0, float(s_vals[0])
    best_sens75_spec, thr_sens75 = -1.0, float(s_vals[0])
    best_spec75_sens, thr_spec75 = -1.0, float(s_vals[0])

    y_sel = sel["label"].to_numpy(dtype=int)
    ca_sel = sel["CNNaffinity"].to_numpy(dtype=float)

    for thr in s_vals:
        pred = (ca_sel >= thr).astype(int)
        tp = int(((pred == 1) & (y_sel == 1)).sum())
        fp = int(((pred == 1) & (y_sel == 0)).sum())
        tn = int(((pred == 0) & (y_sel == 0)).sum())
        fn = int(((pred == 0) & (y_sel == 1)).sum())
        if tp + fp == 0:
            continue
        prec = tp / (tp + fp)
        rec = tp / (tp + fn)
        spec = tn / (tn + fp)
        j = rec + spec - 1.0
        f05 = (1.25 * prec * rec) / (0.25 * prec + rec) if (0.25 * prec + rec) > 0 else 0.0
        if j > best_j:
            best_j, thr_youden = j, float(thr)
        if f05 > best_f05 and tp + fp >= 15:
            best_f05, thr_f05 = f05, float(thr)
        if rec >= 0.75 and spec > best_sens75_spec:
            best_sens75_spec, thr_sens75 = spec, float(thr)
        if spec >= 0.75 and rec > best_spec75_sens:
            best_spec75_sens, thr_spec75 = rec, float(thr)

    calibrated_thresholds = {
        "youden_J_selection": round(thr_youden, 4),
        "f05_precision_selection": round(thr_f05, 4),
        "high_sensitivity_TPR_ge_075_selection": round(thr_sens75, 4),
        "high_specificity_TNR_ge_075_selection": round(thr_spec75, 4),
    }

    # Evaluate calibrated + reference thresholds on BOTH Selection and Lockbox
    threshold_eval = {}
    eval_list = [
        ("sel_Youden_J", thr_youden),
        ("sel_HighSens_TPR75", thr_sens75),
        ("sel_HighSpec_TNR75", thr_spec75),
        ("sel_F05_Prec", thr_f05),
        ("ref_6.50", 6.50),
        ("ref_6.75", 6.75),
        ("ref_6.85", 6.85),
        ("ref_7.00", 7.00),
        ("ref_7.15", 7.15),
        ("ref_7.25", 7.25),
        ("ref_7.50", 7.50),
    ]
    for name, thr in eval_list:
        threshold_eval[name] = {
            "threshold": round(thr, 4),
            "selection": eval_binary_rule(sel, sel["CNNaffinity"].to_numpy() >= thr),
            "lockbox": eval_binary_rule(val, val["CNNaffinity"].to_numpy() >= thr),
        }

    # Evaluate structural & efficiency gates on Selection & Lockbox (individually and combined with Youden / 7.0)
    gate_tests = {
        "Vina_lt_0 (clash_free)": lambda d: d["Vina_at_best_CNNaff"].to_numpy() < 0.0,
        "Vina_le_-7.0": lambda d: d["Vina_at_best_CNNaff"].to_numpy() <= -7.0,
        "CNNscore_ge_0.50": lambda d: d["CNNscore_at_best_CNNaff"].to_numpy() >= 0.50,
        "any_Asp_le_3.5A": lambda d: d["asp_any_le_3_5A"].to_numpy() == 1,
        "any_Asp_le_4.0A": lambda d: d["asp_any_le_4_0A"].to_numpy() == 1,
        "dual_Asp_le_3.5A": lambda d: d["asp_dual_le_3_5A"].to_numpy() == 1,
        "LE_CNN_ge_0.22 (0.30 kcal/HA)": lambda d: d["LE_CNN"].to_numpy() >= 0.22,
        "LLE_CNN_ge_3.0": lambda d: d["LLE_CNN"].to_numpy() >= 3.0,
        "CNNaff_Youden + Vina_lt_0": lambda d: (d["CNNaffinity"].to_numpy() >= thr_youden) & (d["Vina_at_best_CNNaff"].to_numpy() < 0.0),
        "CNNaff_Youden + Vina_le_-7": lambda d: (d["CNNaffinity"].to_numpy() >= thr_youden) & (d["Vina_at_best_CNNaff"].to_numpy() <= -7.0),
        "CNNaff_Youden + CNNscore_ge_0.5": lambda d: (d["CNNaffinity"].to_numpy() >= thr_youden) & (d["CNNscore_at_best_CNNaff"].to_numpy() >= 0.50),
        "CNNaff_Youden + Vina_le_-7 + CNNscore_ge_0.5": lambda d: (d["CNNaffinity"].to_numpy() >= thr_youden) & (d["Vina_at_best_CNNaff"].to_numpy() <= -7.0) & (d["CNNscore_at_best_CNNaff"].to_numpy() >= 0.50),
        "CNNaff_Youden + any_Asp_le_3.5A": lambda d: (d["CNNaffinity"].to_numpy() >= thr_youden) & (d["asp_any_le_3_5A"].to_numpy() == 1),
        "CNNaff_ge_7.0 + Vina_le_-7 + CNNscore_ge_0.5": lambda d: (d["CNNaffinity"].to_numpy() >= 7.0) & (d["Vina_at_best_CNNaff"].to_numpy() <= -7.0) & (d["CNNscore_at_best_CNNaff"].to_numpy() >= 0.50),
        "CNNaff_ge_7.0 + any_Asp_le_3.5A": lambda d: (d["CNNaffinity"].to_numpy() >= 7.0) & (d["asp_any_le_3_5A"].to_numpy() == 1),
    }
    structural_gate_eval = {
        gname: {
            "selection": eval_binary_rule(sel, fn(sel)),
            "lockbox": eval_binary_rule(val, fn(val)),
        }
        for gname, fn in gate_tests.items()
    }

    summary["module1_external_validation"] = {
        "metric_roc_pr_auc": metric_auc_comp,
        "selection_calibrated_thresholds": calibrated_thresholds,
        "cnnaffinity_threshold_evaluation": threshold_eval,
        "structural_and_combined_gate_evaluation": structural_gate_eval,
    }

    # =========================================================================
    # LOAD TIER 1 (4,367) + PER-ISOMER (5,502) + COMPUTE ENRICHED FEATURES
    # =========================================================================
    t1 = pd.read_csv(EXP / "bace_admet_tier1_docking_5HU1_ASP289H.tsv.gz", sep="\t")
    iso = pd.read_csv(DOCK_DIR / "tier1_5HU1_ASP289H_per_isomer.tsv.gz", sep="\t")

    desc_df = pd.DataFrame([mol_descriptors(s) for s in t1["canonical_smiles"].tolist()])
    t1 = pd.concat([t1, desc_df], axis=1)
    t1["warhead_class"] = [classify_warhead(s) for s in t1["canonical_smiles"].tolist()]
    t1["LE_CNN"] = t1["docking_CNNaffinity"] / t1["n_heavy"]
    t1["LE_kcal"] = 1.364 * t1["LE_CNN"]
    t1["LLE_CNN"] = t1["docking_CNNaffinity"] - t1["logP"]
    t1["LE_Vina"] = (-t1["docking_minimizedAffinity_at_best_CNNaff"]) / t1["n_heavy"]
    t1["ASP_min_dist_A"] = np.minimum(t1["docking_ASP93_dist_A"], t1["docking_ASP289_dist_A"])
    t1["gnn_mean_prob"] = t1[["gcn_sigmoid_score", "gat_sigmoid_score", "attentivefp_sigmoid_score"]].mean(axis=1)
    t1["gnn_min_prob"] = t1[["gcn_sigmoid_score", "gat_sigmoid_score", "attentivefp_sigmoid_score"]].min(axis=1)
    t1["gnn_3of3"] = (t1["positive_model_votes"] == 3).astype(int)

    # Stereoisomer uncertainty features aggregated from per_isomer
    iso_agg = iso.groupby("compound_id").agg(
        iso_min_CNNaffinity=("CNNaffinity", "min"),
        iso_mean_CNNaffinity=("CNNaffinity", "mean"),
        iso_max_CNNaffinity=("CNNaffinity", "max"),
        iso_min_CNNscore=("CNNscore_at_best_CNNaff", "min"),
        iso_worst_Vina=("minimizedAffinity_at_best_CNNaff", "max"),
    ).reset_index().rename(columns={"compound_id": "chembl_id"})
    t1 = t1.merge(iso_agg, on="chembl_id", how="left")

    # =========================================================================
    # 2. CLINICAL BACE1 INHIBITORS COMPARISON
    # =========================================================================
    clin_5hu1 = pd.read_csv(PREP / "gate2_clinical" / "results_5HU1_ASP93m_ASP289H_default_per_drug.tsv", sep="\t")
    clin_4djv = pd.read_csv(PREP / "gate2_clinical" / "results_4DJV_ASP93H_ASP289m_default_per_drug.tsv", sep="\t").set_index("drug_name")
    clin_rows = []
    for r in clin_5hu1.to_dict(orient="records"):
        m = Chem.MolFromSmiles(r["smiles"])
        nh = int(m.GetNumHeavyAtoms())
        mw = round(float(Descriptors.MolWt(m)), 1)
        logp = round(float(Crippen.MolLogP(m)), 2)
        tpsa = round(float(rdMolDescriptors.CalcTPSA(m)), 1)
        ca = float(r["CNNaffinity"])
        le = ca / nh
        lle = ca - logp
        pct_ca = round(100.0 * float((t1["docking_CNNaffinity"] <= ca).mean()), 1)
        pct_le = round(100.0 * float((t1["LE_CNN"] <= le).mean()), 1)
        pct_lle = round(100.0 * float((t1["LLE_CNN"] <= lle).mean()), 1)
        c4 = clin_4djv.loc[r["drug_name"]]
        clin_rows.append({
            "drug_name": r["drug_name"],
            "phase": r["clinical_phase"],
            "mw": mw, "n_heavy": nh, "logP": logp, "tpsa": tpsa,
            "5HU1_ASP289H_CNNaffinity": round(ca, 3),
            "5HU1_ASP289H_CNNscore": round(float(r["CNNscore"]), 3),
            "5HU1_ASP289H_Vina": round(float(r["minimizedAffinity"]), 2),
            "5HU1_ASP289H_ASP93_A": round(float(r["ASP93_dist_A"]), 2),
            "5HU1_ASP289H_ASP289_A": round(float(r["ASP289_dist_A"]), 2),
            "LE_CNN_pK_per_HA": round(le, 4),
            "LE_kcal_per_HA": round(1.364 * le, 4),
            "LLE_CNN": round(lle, 3),
            "tier1_percentile_CNNaff": pct_ca,
            "tier1_percentile_LE": pct_le,
            "tier1_percentile_LLE": pct_lle,
            "4DJV_CNNaffinity": round(float(c4["CNNaffinity"]), 3),
            "4DJV_CNNscore": round(float(c4["CNNscore"]), 3),
        })
    summary["module2_clinical_comparison"] = {
        "clinical_drugs": clin_rows,
        "clinical_5HU1_summary": {
            "CNNaffinity_min_median_max": [round(float(clin_5hu1["CNNaffinity"].min()), 3), round(float(clin_5hu1["CNNaffinity"].median()), 3), round(float(clin_5hu1["CNNaffinity"].max()), 3)],
            "LE_CNN_min_median_max": [round(min(x["LE_CNN_pK_per_HA"] for x in clin_rows), 4), round(float(np.median([x["LE_CNN_pK_per_HA"] for x in clin_rows])), 4), round(max(x["LE_CNN_pK_per_HA"] for x in clin_rows), 4)],
            "LLE_CNN_min_median_max": [round(min(x["LLE_CNN"] for x in clin_rows), 3), round(float(np.median([x["LLE_CNN"] for x in clin_rows])), 3), round(max(x["LLE_CNN"] for x in clin_rows), 3)],
        },
        "tier1_matching_clinical_median_or_better": {
            "CNNaffinity_ge_clinical_median_7_195": int((t1["docking_CNNaffinity"] >= 7.195).sum()),
            "LE_CNN_ge_clinical_median_0_243": int((t1["LE_CNN"] >= float(np.median([x["LE_CNN_pK_per_HA"] for x in clin_rows]))).sum()),
            "LLE_CNN_ge_clinical_median": int((t1["LLE_CNN"] >= float(np.median([x["LLE_CNN"] for x in clin_rows]))).sum()),
        },
    }

    # =========================================================================
    # 3. CATALYTIC ASP INTERACTION ANALYSIS
    # =========================================================================
    wh_stats = []
    for wh, grp in t1.groupby("warhead_class"):
        wh_stats.append({
            "warhead_class": wh,
            "n": int(len(grp)),
            "pct_of_tier1": round(100.0 * len(grp) / len(t1), 2),
            "any_asp_le_3_5A_pct": round(100.0 * grp["docking_asp_any_contact_le_3_5A"].mean(), 1),
            "dual_asp_le_3_5A_pct": round(100.0 * grp["docking_asp_dual_contact_le_3_5A"].mean(), 1),
            "CNNaffinity_median": round(float(grp["docking_CNNaffinity"].median()), 3),
            "CNNscore_median": round(float(grp["docking_CNNscore_at_best_CNNaff"].median()), 3),
            "gnn_3of3_pct": round(100.0 * grp["gnn_3of3"].mean(), 1),
        })
    wh_stats.sort(key=lambda x: x["n"], reverse=True)

    asp_yes = t1[t1["docking_asp_any_contact_le_3_5A"] == 1]
    asp_no = t1[t1["docking_asp_any_contact_le_3_5A"] == 0]
    asp_dual = t1[t1["docking_asp_dual_contact_le_3_5A"] == 1]
    _, p_asp_ca = mannwhitneyu(asp_yes["docking_CNNaffinity"], asp_no["docking_CNNaffinity"])
    _, p_asp_cs = mannwhitneyu(asp_yes["docking_CNNscore_at_best_CNNaff"], asp_no["docking_CNNscore_at_best_CNNaff"])
    _, p_asp_afp = mannwhitneyu(asp_yes["attentivefp_sigmoid_score"], asp_no["attentivefp_sigmoid_score"])

    summary["module3_catalytic_asp"] = {
        "tier1_asp_counts": {
            "asp93_le_3_5A": int(t1["docking_asp93_contact_le_3_5A"].sum()),
            "asp289_le_3_5A": int(t1["docking_asp289_contact_le_3_5A"].sum()),
            "any_asp_le_3_5A": int(len(asp_yes)),
            "any_asp_le_4_0A": int((t1["ASP_min_dist_A"] <= 4.0).sum()),
            "dual_asp_le_3_5A": int(len(asp_dual)),
        },
        "asp_contact_vs_no_contact_tier1": {
            "any_asp_CNNaff_median": round(float(asp_yes["docking_CNNaffinity"].median()), 4),
            "no_asp_CNNaff_median": round(float(asp_no["docking_CNNaffinity"].median()), 4),
            "dual_asp_CNNaff_median": round(float(asp_dual["docking_CNNaffinity"].median()), 4),
            "mwu_p_CNNaff": float(f"{p_asp_ca:.3e}"),
            "any_asp_CNNscore_median": round(float(asp_yes["docking_CNNscore_at_best_CNNaff"].median()), 4),
            "no_asp_CNNscore_median": round(float(asp_no["docking_CNNscore_at_best_CNNaff"].median()), 4),
            "dual_asp_CNNscore_median": round(float(asp_dual["docking_CNNscore_at_best_CNNaff"].median()), 4),
            "mwu_p_CNNscore": float(f"{p_asp_cs:.3e}"),
            "any_asp_AttentiveFP_median": round(float(asp_yes["attentivefp_sigmoid_score"].median()), 4),
            "no_asp_AttentiveFP_median": round(float(asp_no["attentivefp_sigmoid_score"].median()), 4),
            "mwu_p_AttentiveFP": float(f"{p_asp_afp:.3e}"),
        },
        "by_warhead_class": wh_stats,
    }

    # =========================================================================
    # 4. LIGAND EFFICIENCY (LE_CNN, LE_kcal, LLE_CNN, LE_Vina)
    # =========================================================================
    def qstats(s: pd.Series) -> dict[str, float]:
        return {
            "mean": round(float(s.mean()), 4),
            "std": round(float(s.std()), 4),
            "p10": round(float(s.quantile(0.10)), 4),
            "p25": round(float(s.quantile(0.25)), 4),
            "median": round(float(s.median()), 4),
            "p75": round(float(s.quantile(0.75)), 4),
            "p90": round(float(s.quantile(0.90)), 4),
            "max": round(float(s.max()), 4),
        }

    le_corrs = {}
    for xcol in ["docking_CNNaffinity", "LE_CNN", "LLE_CNN", "LE_Vina"]:
        le_corrs[xcol] = {}
        for ycol in ["molecular_weight", "n_heavy", "logP", "tpsa", "QED", "cns_mpo_5", "gnn_mean_prob", "attentivefp_sigmoid_score", "BBB_Martins", "hERG"]:
            rho, _ = spearmanr(t1[xcol], t1[ycol], nan_policy="omit")
            le_corrs[xcol][ycol] = round(float(rho), 4)

    summary["module4_ligand_efficiency"] = {
        "distributions": {
            "n_heavy": qstats(t1["n_heavy"]),
            "LE_CNN_pK_per_HA": qstats(t1["LE_CNN"]),
            "LE_kcal_per_HA": qstats(t1["LE_kcal"]),
            "LLE_CNN": qstats(t1["LLE_CNN"]),
            "LE_Vina": qstats(t1["LE_Vina"]),
        },
        "spearman_correlations": le_corrs,
        "threshold_counts": {
            "LE_CNN_ge_0.22 (LE_kcal>=0.30)": int((t1["LE_CNN"] >= 0.22).sum()),
            "LE_CNN_ge_0.24 (LE_kcal>=0.33)": int((t1["LE_CNN"] >= 0.24).sum()),
            "LE_CNN_ge_0.25 (LE_kcal>=0.34)": int((t1["LE_CNN"] >= 0.25).sum()),
            "LLE_CNN_ge_3.0": int((t1["LLE_CNN"] >= 3.0).sum()),
            "LLE_CNN_ge_3.5": int((t1["LLE_CNN"] >= 3.5).sum()),
            "LLE_CNN_ge_4.0": int((t1["LLE_CNN"] >= 4.0).sum()),
        },
    }

    # =========================================================================
    # 5. STEREOISOMER UNCERTAINTY ANALYSIS
    # =========================================================================
    def_stereo = t1[t1["n_isomers_enumerated"] == 1]
    unass_stereo = t1[t1["n_isomers_enumerated"] > 1]
    multi_dock = t1[t1["n_isomers_docked"] > 1]

    flip_analysis = {}
    for thr in [round(thr_youden, 4), 6.85, 7.00, 7.15]:
        n_max = int((multi_dock["iso_max_CNNaffinity"] >= thr).sum())
        n_mean = int((multi_dock["iso_mean_CNNaffinity"] >= thr).sum())
        n_min = int((multi_dock["iso_min_CNNaffinity"] >= thr).sum())
        flip_analysis[f"CNNaff_ge_{thr}"] = {
            "multi_isomer_pass_on_max_optimistic": n_max,
            "multi_isomer_pass_on_mean": n_mean,
            "multi_isomer_pass_on_min_worstcase": n_min,
            "pass_only_on_optimistic_isomer": n_max - n_min,
            "optimistic_flip_pct": round(100.0 * (n_max - n_min) / n_max, 1) if n_max > 0 else 0.0,
        }

    summary["module5_stereoisomer_uncertainty"] = {
        "defined_stereo_compounds (1 isomer)": int(len(def_stereo)),
        "unassigned_stereo_compounds (>1 enumerated)": int(len(unass_stereo)),
        "multi_isomer_docked_compounds (>1 docked)": int(len(multi_dock)),
        "defined_vs_unassigned_CNNaff_median": [
            round(float(def_stereo["docking_CNNaffinity"].median()), 4),
            round(float(unass_stereo["docking_CNNaffinity"].median()), 4),
        ],
        "spread_distribution_multi_docked": qstats(multi_dock["isomer_CNNaffinity_spread"]),
        "spread_ge_0_3_count": int((multi_dock["isomer_CNNaffinity_spread"] >= 0.3).sum()),
        "spread_ge_0_5_count": int((multi_dock["isomer_CNNaffinity_spread"] >= 0.5).sum()),
        "spread_ge_1_0_count": int((multi_dock["isomer_CNNaffinity_spread"] >= 1.0).sum()),
        "threshold_flip_sensitivity": flip_analysis,
    }

    # =========================================================================
    # 6. STERICS CLASH COHORT (93 COMPOUNDS) & 4DJV CROSS-VALIDATION ASSESSMENT
    # =========================================================================
    clash = t1[t1["docking_minimizedAffinity_at_best_CNNaff"] > 0.0]
    non_clash = t1[t1["docking_minimizedAffinity_at_best_CNNaff"] <= 0.0]

    # Also check Elenbecestat-like cohort: high GNN (3-of-3 & AttentiveFP >= 0.80) + poor closed-flap fit (CNNscore < 0.50) + bulky (MW >= 400 or n_rings >= 4)
    elen_like = t1[
        (t1["gnn_3of3"] == 1)
        & (t1["attentivefp_sigmoid_score"] >= 0.80)
        & (t1["docking_CNNscore_at_best_CNNaff"] < 0.50)
        & ((t1["molecular_weight"] >= 400.0) | (t1["n_rings"] >= 4))
    ]
    union_4djv_rescue = t1.index.isin(clash.index) | t1.index.isin(elen_like.index)
    n_inst_clash = int(clash["n_instances_docked"].sum())
    n_inst_union = int(t1.loc[union_4djv_rescue, "n_instances_docked"].sum())

    clash_comp = {}
    for col in ["molecular_weight", "n_heavy", "n_rings", "n_sat_rings", "n_spiro", "n_bridgehead", "fsp3", "logP", "tpsa",
                "docking_CNNaffinity", "docking_CNNscore_at_best_CNNaff", "docking_minimizedAffinity_at_best_CNNaff",
                "docking_min_minimizedAffinity", "gnn_mean_prob", "attentivefp_sigmoid_score", "BBB_Martins", "hERG"]:
        _, pval = mannwhitneyu(clash[col].dropna(), non_clash[col].dropna())
        clash_comp[col] = {
            "clash_93_median": round(float(clash[col].median()), 3),
            "non_clash_4274_median": round(float(non_clash[col].median()), 3),
            "mwu_p": float(f"{pval:.3e}"),
        }

    summary["module6_clash93_and_4djv_need"] = {
        "clash_count": int(len(clash)),
        "clash_pct_of_tier1": round(100.0 * len(clash) / len(t1), 2),
        "clash_unique_scaffolds": int(clash["murcko_scaffold"].nunique()),
        "clash_has_other_clean_5HU1_pose_minVina_le_-7": int((clash["docking_min_minimizedAffinity"] <= -7.0).sum()),
        "clash_has_other_clean_5HU1_pose_minVina_lt_0": int((clash["docking_min_minimizedAffinity"] < 0.0).sum()),
        "clash_all_poses_positive_Vina": int((clash["docking_min_minimizedAffinity"] >= 0.0).sum()),
        "clash_with_high_CNNaff_ge_7_0": int((clash["docking_CNNaffinity"] >= 7.0).sum()),
        "clash_with_gnn_3of3": int((clash["gnn_3of3"] == 1).sum()),
        "clash_with_CNNscore_ge_0_5": int((clash["docking_CNNscore_at_best_CNNaff"] >= 0.5).sum()),
        "clash_vs_non_clash_feature_medians": clash_comp,
        "elenbecestat_like_bulky_highGNN_lowCNNscore_count": int(len(elen_like)),
        "union_clash_or_elenbecestat_like_count": int(union_4djv_rescue.sum()),
        "estimated_4djv_gpu_minutes_at_2_2s_per_inst": {
            "clash_93_only": {"compounds": int(len(clash)), "instances": n_inst_clash, "minutes": round(n_inst_clash * 2.2 / 60.0, 1)},
            "union_clash_and_elenbecestat_like": {"compounds": int(union_4djv_rescue.sum()), "instances": n_inst_union, "minutes": round(n_inst_union * 2.2 / 60.0, 1)},
            "full_tier1_4367": {"compounds": int(len(t1)), "instances": int(t1["n_instances_docked"].sum()), "hours": round(int(t1["n_instances_docked"].sum()) * 2.2 / 3600.0, 2)},
        },
    }

    # =========================================================================
    # 7. SCAFFOLD DIVERSITY, PARETO OPTIMIZATION & CONDITION SENSITIVITY
    # =========================================================================
    def subset_profile(mask: np.ndarray) -> dict[str, Any]:
        sub = t1[mask]
        n = int(len(sub))
        if n == 0:
            return {"n": 0}
        n_scaf = int(sub["murcko_scaffold"].nunique())
        scaf_counts = sub["murcko_scaffold"].value_counts()
        return {
            "n": n,
            "pct_of_tier1": round(100.0 * n / len(t1), 2),
            "unique_scaffolds": n_scaf,
            "scaffold_ratio": round(n_scaf / n, 3),
            "singleton_scaffolds": int((scaf_counts == 1).sum()),
            "max_scaffold_size": int(scaf_counts.iloc[0]),
            "CNNaff_median": round(float(sub["docking_CNNaffinity"].median()), 3),
            "LE_CNN_median": round(float(sub["LE_CNN"].median()), 4),
            "LLE_CNN_median": round(float(sub["LLE_CNN"].median()), 3),
            "CNNscore_median": round(float(sub["docking_CNNscore_at_best_CNNaff"].median()), 3),
            "Vina_median": round(float(sub["docking_minimizedAffinity_at_best_CNNaff"].median()), 2),
            "any_asp_le_3_5A_pct": round(100.0 * sub["docking_asp_any_contact_le_3_5A"].mean(), 1),
            "dual_asp_le_3_5A_pct": round(100.0 * sub["docking_asp_dual_contact_le_3_5A"].mean(), 1),
            "gnn_3of3_pct": round(100.0 * sub["gnn_3of3"].mean(), 1),
            "gnn_mean_median": round(float(sub["gnn_mean_prob"].median()), 3),
            "BBB_median": round(float(sub["BBB_Martins"].median()), 3),
            "hERG_lt_0_5_pct": round(100.0 * (sub["hERG"] < 0.5).mean(), 1),
            "DILI_warn_pct": round(100.0 * sub["warning_dili_ge_0_5"].mean(), 1),
            "defined_stereo_pct": round(100.0 * (sub["n_isomers_enumerated"] == 1).mean(), 1),
            "high_stereo_spread_ge_0_5_count": int((sub["isomer_CNNaffinity_spread"] >= 0.5).sum()),
        }

    # Individual condition counts across all 4,367 Tier 1
    indiv_conditions = {
        "All Tier 1": np.ones(len(t1), dtype=bool),
        "Vina < 0 (no steric clash)": (t1["docking_minimizedAffinity_at_best_CNNaff"] < 0.0).to_numpy(),
        "Vina <= -7.0": (t1["docking_minimizedAffinity_at_best_CNNaff"] <= -7.0).to_numpy(),
        "Vina <= -7.5": (t1["docking_minimizedAffinity_at_best_CNNaff"] <= -7.5).to_numpy(),
        "CNNscore >= 0.40": (t1["docking_CNNscore_at_best_CNNaff"] >= 0.40).to_numpy(),
        "CNNscore >= 0.50": (t1["docking_CNNscore_at_best_CNNaff"] >= 0.50).to_numpy(),
        "CNNscore >= 0.60": (t1["docking_CNNscore_at_best_CNNaff"] >= 0.60).to_numpy(),
        "CNNscore >= 0.70": (t1["docking_CNNscore_at_best_CNNaff"] >= 0.70).to_numpy(),
        f"CNNaffinity >= Youden ({thr_youden:.4f})": (t1["docking_CNNaffinity"] >= thr_youden).to_numpy(),
        "CNNaffinity >= 6.75": (t1["docking_CNNaffinity"] >= 6.75).to_numpy(),
        "CNNaffinity >= 6.85": (t1["docking_CNNaffinity"] >= 6.85).to_numpy(),
        "CNNaffinity >= 7.00": (t1["docking_CNNaffinity"] >= 7.00).to_numpy(),
        "CNNaffinity >= 7.15": (t1["docking_CNNaffinity"] >= 7.15).to_numpy(),
        "CNNaffinity >= 7.25": (t1["docking_CNNaffinity"] >= 7.25).to_numpy(),
        "CNNaffinity >= 7.50": (t1["docking_CNNaffinity"] >= 7.50).to_numpy(),
        "LE_CNN >= 0.22 (0.30 kcal/HA)": (t1["LE_CNN"] >= 0.22).to_numpy(),
        "LE_CNN >= 0.24 (0.33 kcal/HA)": (t1["LE_CNN"] >= 0.24).to_numpy(),
        "LLE_CNN >= 3.0": (t1["LLE_CNN"] >= 3.0).to_numpy(),
        "LLE_CNN >= 3.5": (t1["LLE_CNN"] >= 3.5).to_numpy(),
        "any Asp <= 3.5A": (t1["docking_asp_any_contact_le_3_5A"] == 1).to_numpy(),
        "any Asp <= 4.0A": (t1["ASP_min_dist_A"] <= 4.0).to_numpy(),
        "dual Asp <= 3.5A": (t1["docking_asp_dual_contact_le_3_5A"] == 1).to_numpy(),
        "GNN 3-of-3 active": (t1["gnn_3of3"] == 1).to_numpy(),
        "hERG < 0.50 (low risk)": (t1["hERG"] < 0.50).to_numpy(),
        "hERG < 0.70 (non-high)": (t1["hERG"] < 0.70).to_numpy(),
        "No DILI warning (<0.5)": (t1["warning_dili_ge_0_5"] == 0).to_numpy(),
        "ClinTox < 0.5": (t1["clintox_flag_ge_0_5"] == 0).to_numpy(),
        "CNS_MPO_5 >= 3.5": (t1["cns_mpo_5"] >= 3.5).to_numpy(),
        "Defined stereochemistry (1 isomer)": (t1["n_isomers_enumerated"] == 1).to_numpy(),
    }
    indiv_counts = {k: subset_profile(v) for k, v in indiv_conditions.items()}

    # Pareto Fronts (Weight-free multi-objective dominance!)
    # Base physically valid pose pool (no steric clash, pose confidence >= 0.50, Vina <= -7.0)
    phys_valid = (
        (t1["docking_minimizedAffinity_at_best_CNNaff"] <= -7.0)
        & (t1["docking_CNNscore_at_best_CNNaff"] >= 0.50)
    ).to_numpy()

    pareto_results: dict[str, Any] = {}
    pareto_specs = [
        (
            "Pareto_3D_Core_AllTier1 (GNN_mean, CNNaffinity, LE_CNN)",
            np.ones(len(t1), dtype=bool),
            np.column_stack([t1["gnn_mean_prob"], t1["docking_CNNaffinity"], t1["LE_CNN"]]),
        ),
        (
            "Pareto_3D_Core_PhysValid (GNN_mean, CNNaffinity, LE_CNN | Vina<=-7, CNNscore>=0.5)",
            phys_valid,
            np.column_stack([t1["gnn_mean_prob"], t1["docking_CNNaffinity"], t1["LE_CNN"]]),
        ),
        (
            "Pareto_3D_Modality_PhysValid (GNN_mean, CNNaffinity, BBB_Martins | Vina<=-7, CNNscore>=0.5)",
            phys_valid,
            np.column_stack([t1["gnn_mean_prob"], t1["docking_CNNaffinity"], t1["BBB_Martins"]]),
        ),
        (
            "Pareto_4D_Full_PhysValid (GNN_mean, CNNaffinity, LE_CNN, -hERG | Vina<=-7, CNNscore>=0.5)",
            phys_valid,
            np.column_stack([t1["gnn_mean_prob"], t1["docking_CNNaffinity"], t1["LE_CNN"], -t1["hERG"]]),
        ),
        (
            "Pareto_3D_AspContact (GNN_mean, CNNaffinity, LE_CNN | Vina<=-7, CNNscore>=0.5, any_Asp<=3.5A)",
            phys_valid & (t1["docking_asp_any_contact_le_3_5A"].to_numpy() == 1),
            np.column_stack([t1["gnn_mean_prob"], t1["docking_CNNaffinity"], t1["LE_CNN"]]),
        ),
    ]

    for pname, pool_mask, mat in pareto_specs:
        pool_idx = np.where(pool_mask)[0]
        ranks_sub = pareto_fronts(mat[pool_idx], max_fronts=5)
        full_ranks = np.zeros(len(t1), dtype=int)
        full_ranks[pool_idx] = ranks_sub
        pareto_results[pname] = {
            "pool_size": int(len(pool_idx)),
            "front_1": subset_profile(full_ranks == 1),
            "front_1_2": subset_profile((full_ranks >= 1) & (full_ranks <= 2)),
            "front_1_3": subset_profile((full_ranks >= 1) & (full_ranks <= 3)),
        }

    # Evidence-based Selection Schemes (Proposals Only — Zero Arbitrary Weights, Zero Top-N!)
    # Cumulative funnel for Proposal 1 (Balanced Evidence-Gated) and Proposal 2 (Strict Mechanistic)
    m_phys = (t1["docking_minimizedAffinity_at_best_CNNaff"] <= -7.0).to_numpy()
    m_pose = (t1["docking_CNNscore_at_best_CNNaff"] >= 0.50).to_numpy()
    m_aff_y = (t1["docking_CNNaffinity"] >= thr_youden).to_numpy()
    m_aff_70 = (t1["docking_CNNaffinity"] >= 7.00).to_numpy()
    m_le22 = (t1["LE_CNN"] >= 0.22).to_numpy()
    m_lle30 = (t1["LLE_CNN"] >= 3.0).to_numpy()
    m_asp35 = (t1["docking_asp_any_contact_le_3_5A"] == 1).to_numpy()
    m_asp40 = (t1["ASP_min_dist_A"] <= 4.0).to_numpy()
    m_gnn3 = (t1["gnn_3of3"] == 1).to_numpy()
    m_herg_nonhigh = (t1["hERG"] < 0.70).to_numpy()
    m_herg_low = (t1["hERG"] < 0.50).to_numpy()

    # Check clinical recall (of the 6 clinical drugs in 5HU1_ASP289H) for structural criteria
    c_df = pd.DataFrame(clin_rows)
    def clin_pass_count(aff_thr: float, vina_thr: float, cs_thr: float, le_thr: float, asp_thr: float | None) -> int:
        cm = (
            (c_df["5HU1_ASP289H_CNNaffinity"] >= aff_thr)
            & (c_df["5HU1_ASP289H_Vina"] <= vina_thr)
            & (c_df["5HU1_ASP289H_CNNscore"] >= cs_thr)
            & (c_df["LE_CNN_pK_per_HA"] >= le_thr)
        )
        if asp_thr is not None:
            cm = cm & (np.minimum(c_df["5HU1_ASP289H_ASP93_A"], c_df["5HU1_ASP289H_ASP289_A"]) <= asp_thr)
        return int(cm.sum())

    proposals = {
        "Proposal_A_Broad_Evidence_Gated (Vina<=-7 & CNNscore>=0.5 & CNNaff>=Youden)": {
            "profile": subset_profile(m_phys & m_pose & m_aff_y),
            "clinical_6_recall_in_5HU1": clin_pass_count(thr_youden, -7.0, 0.50, 0.0, None),
            "lockbox_eval": eval_binary_rule(val, (val["Vina_at_best_CNNaff"] <= -7.0).to_numpy() & (val["CNNscore_at_best_CNNaff"] >= 0.50).to_numpy() & (val["CNNaffinity"] >= thr_youden).to_numpy()),
        },
        "Proposal_B_Balanced_MultiModal (GNN 3-of-3 & Vina<=-7 & CNNscore>=0.5 & CNNaff>=Youden & LE>=0.22)": {
            "profile": subset_profile(m_gnn3 & m_phys & m_pose & m_aff_y & m_le22),
            "clinical_6_recall_in_5HU1": clin_pass_count(thr_youden, -7.0, 0.50, 0.22, None),
            "lockbox_eval": eval_binary_rule(val, (val["Vina_at_best_CNNaff"] <= -7.0).to_numpy() & (val["CNNscore_at_best_CNNaff"] >= 0.50).to_numpy() & (val["CNNaffinity"] >= thr_youden).to_numpy() & (val["LE_CNN"] >= 0.22).to_numpy()),
        },
        "Proposal_B2_Balanced_with_Asp35 (Proposal B + any Asp<=3.5A)": {
            "profile": subset_profile(m_gnn3 & m_phys & m_pose & m_aff_y & m_le22 & m_asp35),
            "clinical_6_recall_in_5HU1": clin_pass_count(thr_youden, -7.0, 0.50, 0.22, 3.5),
            "lockbox_eval": eval_binary_rule(val, (val["Vina_at_best_CNNaff"] <= -7.0).to_numpy() & (val["CNNscore_at_best_CNNaff"] >= 0.50).to_numpy() & (val["CNNaffinity"] >= thr_youden).to_numpy() & (val["LE_CNN"] >= 0.22).to_numpy() & (val["asp_any_le_3_5A"] == 1).to_numpy()),
        },
        "Proposal_C_Strict_HighPotency_Mechanistic (GNN 3-of-3 & Vina<=-7 & CNNscore>=0.5 & CNNaff>=7.0 & LE>=0.22 & any Asp<=3.5A)": {
            "profile": subset_profile(m_gnn3 & m_phys & m_pose & m_aff_70 & m_le22 & m_asp35),
            "clinical_6_recall_in_5HU1": clin_pass_count(7.0, -7.0, 0.50, 0.22, 3.5),
            "lockbox_eval": eval_binary_rule(val, (val["Vina_at_best_CNNaff"] <= -7.0).to_numpy() & (val["CNNscore_at_best_CNNaff"] >= 0.50).to_numpy() & (val["CNNaffinity"] >= 7.0).to_numpy() & (val["LE_CNN"] >= 0.22).to_numpy() & (val["asp_any_le_3_5A"] == 1).to_numpy()),
        },
        "Proposal_C_plus_hERG_lt_0.7 (Proposal C + hERG<0.7)": {
            "profile": subset_profile(m_gnn3 & m_phys & m_pose & m_aff_70 & m_le22 & m_asp35 & m_herg_nonhigh),
            "clinical_6_recall_in_5HU1": clin_pass_count(7.0, -7.0, 0.50, 0.22, 3.5),
        },
        "Proposal_C_plus_hERG_lt_0.5 (Proposal C + hERG<0.5)": {
            "profile": subset_profile(m_gnn3 & m_phys & m_pose & m_aff_70 & m_le22 & m_asp35 & m_herg_low),
            "clinical_6_recall_in_5HU1": clin_pass_count(7.0, -7.0, 0.50, 0.22, 3.5),
        },
    }

    # Cumulative funnel table (step-by-step)
    funnel_steps = [
        ("0. Tier 1 전체 (BACE1 2/3 + ADMET 필수)", np.ones(len(t1), dtype=bool)),
        ("1. + 물리적 타당 포즈 (Vina <= -7.0 kcal/mol)", m_phys),
        ("2. + 포즈 신뢰도 (CNNscore >= 0.50)", m_phys & m_pose),
        (f"3. + 외부검증 Youden J (CNNaffinity >= {thr_youden:.4f})", m_phys & m_pose & m_aff_y),
        ("4. + 리간드 효율 (LE_CNN >= 0.22 pK/HA, ~0.30 kcal/HA)", m_phys & m_pose & m_aff_y & m_le22),
        ("5. + 2D GNN 만장일치 (3-of-3 active)", m_phys & m_pose & m_aff_y & m_le22 & m_gnn3),
        ("6a. + 촉매 Asp 접촉 (any Asp <= 3.5 A)", m_phys & m_pose & m_aff_y & m_le22 & m_gnn3 & m_asp35),
        ("6b. + 고친화도 기준 (CNNaffinity >= 7.00 & any Asp <= 3.5 A)", m_phys & m_pose & m_aff_70 & m_le22 & m_gnn3 & m_asp35),
    ]
    cumulative_funnel = [{"step": sname, **subset_profile(smask)} for sname, smask in funnel_steps]

    # 2D sensitivity grid: CNNaffinity threshold x structural gate
    sens_grid = []
    for aff_t in [round(thr_youden, 4), 6.75, 6.85, 7.00, 7.15, 7.25]:
        ma = (t1["docking_CNNaffinity"] >= aff_t).to_numpy()
        sens_grid.append({
            "CNNaffinity_ge": aff_t,
            "raw_count": int(ma.sum()),
            "plus_Vina_le_-7_CNNscore_ge_0.5": int((ma & m_phys & m_pose).sum()),
            "plus_LE_ge_0.22": int((ma & m_phys & m_pose & m_le22).sum()),
            "plus_GNN_3of3": int((ma & m_phys & m_pose & m_le22 & m_gnn3).sum()),
            "plus_any_Asp_le_3.5A": int((ma & m_phys & m_pose & m_le22 & m_gnn3 & m_asp35).sum()),
            "plus_any_Asp_le_4.0A": int((ma & m_phys & m_pose & m_le22 & m_gnn3 & m_asp40).sum()),
            "plus_LLE_ge_3.0": int((ma & m_phys & m_pose & m_le22 & m_gnn3 & m_asp35 & m_lle30).sum()),
            "scaffolds_at_Asp35": int(t1.loc[ma & m_phys & m_pose & m_le22 & m_gnn3 & m_asp35, "murcko_scaffold"].nunique()),
        })

    summary["module7_pareto_and_proposals"] = {
        "individual_conditions": indiv_counts,
        "cumulative_funnel": cumulative_funnel,
        "sensitivity_grid": sens_grid,
        "pareto_frontiers": pareto_results,
        "evidence_based_proposals": proposals,
    }

    out_path = DOCK_DIR / "tier1_integrated_analysis_summary.json"
    out_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[SAVED] {out_path}")


if __name__ == "__main__":
    main()
