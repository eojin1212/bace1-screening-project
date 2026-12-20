"""Build external experimental validation sets for BBB, hERG, DILI, and AMES,
deduplicate against exact TDC training sets by standardized parent SMILES,
run ADMET-AI (GPU), and perform Murcko-scaffold calibration/lockbox threshold
selection and evaluation.

Does NOT filter the 419,865 BACE1 candidate library.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import random
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    confusion_matrix,
    f1_score,
    log_loss,
    matthews_corrcoef,
    precision_score,
    recall_score,
    roc_auc_score,
)

rdBase.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiment"))

VAL_DIR = ROOT / "experiment" / "admet_external_validation"
RAW_DIR = VAL_DIR / "raw"
CURATED_DIR = VAL_DIR / "curated"
SUMMARY_JSON = VAL_DIR / "admet_external_validation_summary.json"

SPLIT_SEED = 20261213
BOOTSTRAP_N = 1000
MIN_TOTAL_FOR_CAL = 400
MIN_CLASS_PER_SPLIT = 50
MIN_SCAFFOLDS_FOR_CAL = 100


# --- Standardization & Scaffold Utilities ---

_UNCHARGER = rdMolStandardize.Uncharger()


def canonical_parent(smiles: str | None) -> str | None:
    if not smiles or not isinstance(smiles, str):
        return None
    s = smiles.strip()
    if not s:
        return None
    mol = Chem.MolFromSmiles(s)
    if mol is None:
        return None
    try:
        mol = rdMolStandardize.Cleanup(mol)
        mol = rdMolStandardize.FragmentParent(mol)
        mol = _UNCHARGER.uncharge(mol)
        smi = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        # Ensure clean RDKit round-trip for downstream Chemprop featurization
        rt = Chem.MolFromSmiles(smi)
        if rt is None or rt.GetNumAtoms() == 0:
            return None
        return smi
    except Exception:
        return None


def murcko_scaffold_key(parent_smiles: str) -> tuple[str, bool]:
    """Return (scaffold_key, is_cyclic). Acyclic molecules get unique singleton keys."""
    mol = Chem.MolFromSmiles(parent_smiles)
    if mol is None:
        return f"INVALID:{parent_smiles}", False
    scaf = MurckoScaffold.GetScaffoldForMol(mol)
    if scaf.GetNumAtoms() == 0:
        return f"ACYCLIC:{parent_smiles}", False
    return Chem.MolToSmiles(scaf, canonical=True, isomericSmiles=True), True


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


# --- Load TDC Training Parent Sets ---

def load_tdc_parent_sets() -> tuple[dict[str, set[str]], dict[str, dict[str, Any]]]:
    files = {
        "BBB_Martins": RAW_DIR / "tdc_bbb_martins.tab",
        "hERG": RAW_DIR / "tdc_herg.tab",
        "DILI": RAW_DIR / "tdc_dili.tab",
        "AMES": RAW_DIR / "tdc_ames.tab",
    }
    parent_sets: dict[str, set[str]] = {}
    meta: dict[str, dict[str, Any]] = {}
    for task, path in files.items():
        df = pd.read_csv(path, sep="\t")
        parents: set[str] = set()
        invalid = 0
        for s in df["Drug"].tolist():
            p = canonical_parent(s)
            if p is None:
                invalid += 1
            else:
                parents.add(p)
        y = df["Y"].astype(int)
        parent_sets[task] = parents
        meta[task] = {
            "file": str(path),
            "sha256": sha256_file(path),
            "raw_rows": int(len(df)),
            "positive_rows": int((y == 1).sum()),
            "negative_rows": int((y == 0).sum()),
            "positive_rate": round(float(y.mean()), 4),
            "invalid_smiles": invalid,
            "unique_standardized_parents": len(parents),
        }
    return parent_sets, meta


# --- Endpoint Curators ---

def curate_bbb(tdc_parents: set[str]) -> tuple[pd.DataFrame, dict[str, Any]]:
    path = RAW_DIR / "b3db_classification.tsv"
    df = pd.read_csv(path, sep="\t")
    counts = Counter()
    counts["raw_records"] = len(df)
    by_parent: dict[str, list[dict[str, Any]]] = defaultdict(list)

    for row in df.to_dict(orient="records"):
        grp = str(row.get("group", "")).strip()
        if grp == "D":
            counts["excluded_group_D_ambiguous"] += 1
            continue
        lbl_str = str(row.get("BBB+/BBB-", "")).strip()
        if lbl_str == "BBB+":
            lbl = 1
        elif lbl_str == "BBB-":
            lbl = 0
        else:
            counts["excluded_missing_label"] += 1
            continue
        parent = canonical_parent(row.get("SMILES"))
        if parent is None:
            counts["excluded_invalid_smiles"] += 1
            continue
        if parent in tdc_parents:
            counts["excluded_tdc_parent_duplicate"] += 1
            continue
        by_parent[parent].append(
            {
                "label": lbl,
                "group": grp,
                "logBB": row.get("logBB"),
                "source_id": str(row.get("NO.", "")),
                "name": str(row.get("compound_name", "")),
                "reference": str(row.get("reference", "")),
            }
        )

    curated_rows = []
    for parent, recs in sorted(by_parent.items()):
        labels = {r["label"] for r in recs}
        if len(labels) > 1:
            counts["excluded_label_conflict_parents"] += 1
            continue
        if len(recs) > 1:
            counts["collapsed_duplicate_records"] += len(recs) - 1
        lbl = recs[0]["label"]
        groups = sorted({r["group"] for r in recs})
        logbbs = [float(r["logBB"]) for r in recs if pd.notna(r["logBB"])]
        scaf, is_cyclic = murcko_scaffold_key(parent)
        curated_rows.append(
            {
                "endpoint": "BBB_Martins",
                "parent_smiles": parent,
                "label": int(lbl),
                "murcko_scaffold": scaf,
                "is_cyclic": int(is_cyclic),
                "n_records": len(recs),
                "source_detail": f"B3DB_group={'|'.join(groups)}",
                "aux_value": round(float(np.median(logbbs)), 4) if logbbs else None,
            }
        )

    out_df = pd.DataFrame(curated_rows)
    counts["final_unique_parents"] = len(out_df)
    counts["final_positive"] = int((out_df["label"] == 1).sum())
    counts["final_negative"] = int((out_df["label"] == 0).sum())
    counts["final_unique_cyclic_scaffolds"] = int(
        out_df.loc[out_df["is_cyclic"] == 1, "murcko_scaffold"].nunique()
    )
    return out_df, {
        "source_name": "B3DB (Meng et al., 2021, Scientific Data 8:289; groups A, B, C)",
        "source_file": str(path),
        "source_sha256": sha256_file(path),
        "label_definition": "BBB+ (1) vs BBB- (0); groups A & B use logBB >= -1.0 (matching TDC BBB_Martins), group C uses curated literature BBB class; group D (ambiguous) excluded.",
        "curation_counts": dict(counts),
    }


def curate_herg(tdc_parents: set[str]) -> tuple[pd.DataFrame, dict[str, Any]]:
    path = RAW_DIR / "chembl_herg_ic50_raw.jsonl"
    counts = Counter()
    by_parent: dict[str, list[dict[str, Any]]] = defaultdict(list)

    with path.open("r", encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            counts["raw_api_records"] += 1
            r = json.loads(line)
            if r.get("target_organism") != "Homo sapiens":
                counts["excluded_non_human"] += 1
                continue
            if r.get("assay_type") not in {"B", "F"}:
                counts["excluded_assay_type"] += 1
                continue
            if r.get("standard_relation") != "=":
                counts["excluded_non_exact_relation"] += 1
                continue
            if r.get("standard_units") != "nM":
                counts["excluded_non_nM_units"] += 1
                continue
            if r.get("data_validity_comment") is not None:
                counts["excluded_validity_flag"] += 1
                continue
            val = r.get("standard_value")
            try:
                ic50_nm = float(val)
            except (TypeError, ValueError):
                counts["excluded_invalid_value"] += 1
                continue
            if not (math.isfinite(ic50_nm) and ic50_nm > 0):
                counts["excluded_invalid_value"] += 1
                continue
            parent = canonical_parent(r.get("canonical_smiles"))
            if parent is None:
                counts["excluded_invalid_smiles"] += 1
                continue
            if parent in tdc_parents:
                counts["excluded_tdc_parent_duplicate"] += 1
                continue
            # TDC hERG binary definition: IC50 <= 10 uM (10,000 nM, pIC50 >= 5.0) = blocker (1)
            pic50 = 9.0 - math.log10(ic50_nm)
            lbl = 1 if ic50_nm <= 10_000.0 else 0
            by_parent[parent].append(
                {
                    "label": lbl,
                    "ic50_nm": ic50_nm,
                    "pic50": pic50,
                    "assay_type": r.get("assay_type"),
                    "chembl_id": r.get("molecule_chembl_id"),
                    "year": r.get("document_year"),
                }
            )

    curated_rows = []
    for parent, recs in sorted(by_parent.items()):
        labels = {r["label"] for r in recs}
        if len(labels) > 1:
            counts["excluded_label_conflict_parents"] += 1
            continue
        if len(recs) > 1:
            counts["collapsed_duplicate_records"] += len(recs) - 1
        lbl = recs[0]["label"]
        med_pic50 = float(np.median([r["pic50"] for r in recs]))
        atypes = sorted({str(r["assay_type"]) for r in recs})
        scaf, is_cyclic = murcko_scaffold_key(parent)
        curated_rows.append(
            {
                "endpoint": "hERG",
                "parent_smiles": parent,
                "label": int(lbl),
                "murcko_scaffold": scaf,
                "is_cyclic": int(is_cyclic),
                "n_records": len(recs),
                "source_detail": f"ChEMBL37_CHEMBL240_assay={'|'.join(atypes)}",
                "aux_value": round(med_pic50, 4),
            }
        )

    out_df = pd.DataFrame(curated_rows)
    counts["final_unique_parents"] = len(out_df)
    counts["final_positive"] = int((out_df["label"] == 1).sum())
    counts["final_negative"] = int((out_df["label"] == 0).sum())
    counts["final_unique_cyclic_scaffolds"] = int(
        out_df.loc[out_df["is_cyclic"] == 1, "murcko_scaffold"].nunique()
    )
    return out_df, {
        "source_name": "ChEMBL 37 human hERG (CHEMBL240) exact IC50 (assay_type B/F, nM, no validity flags)",
        "source_file": str(path),
        "source_sha256": sha256_file(path),
        "label_definition": "Blocker (1): IC50 <= 10 uM (10,000 nM, pIC50 >= 5.0); Non-blocker (0): IC50 > 10 uM (pIC50 < 5.0), matching TDC hERG / Karim et al. (2021) 10 uM cutoff. Parents with measurements straddling 10 uM excluded.",
        "curation_counts": dict(counts),
    }


def curate_dili(tdc_parents: set[str]) -> tuple[pd.DataFrame, dict[str, Any]]:
    path = RAW_DIR / "dilist_cleaned.csv"
    df = pd.read_csv(path)
    counts = Counter()
    counts["raw_records"] = len(df)
    by_parent: dict[str, list[dict[str, Any]]] = defaultdict(list)

    for row in df.to_dict(orient="records"):
        lbl_raw = row.get("label")
        if pd.isna(lbl_raw) or int(lbl_raw) not in {0, 1}:
            counts["excluded_missing_label"] += 1
            continue
        smi = row.get("smiles")
        if pd.isna(smi) or not str(smi).strip():
            smi = row.get("smiles_std")
        parent = canonical_parent(smi)
        if parent is None:
            counts["excluded_invalid_smiles"] += 1
            continue
        if parent in tdc_parents:
            counts["excluded_tdc_parent_duplicate"] += 1
            continue
        by_parent[parent].append(
            {
                "label": int(lbl_raw),
                "dilist_id": str(row.get("DILIST_ID", "")),
                "name": str(row.get("name", "")),
            }
        )

    curated_rows = []
    for parent, recs in sorted(by_parent.items()):
        labels = {r["label"] for r in recs}
        if len(labels) > 1:
            counts["excluded_label_conflict_parents"] += 1
            continue
        if len(recs) > 1:
            counts["collapsed_duplicate_records"] += len(recs) - 1
        lbl = recs[0]["label"]
        scaf, is_cyclic = murcko_scaffold_key(parent)
        curated_rows.append(
            {
                "endpoint": "DILI",
                "parent_smiles": parent,
                "label": int(lbl),
                "murcko_scaffold": scaf,
                "is_cyclic": int(is_cyclic),
                "n_records": len(recs),
                "source_detail": f"FDA_DILIst:{recs[0]['name']}",
                "aux_value": None,
            }
        )

    # Cross-check against Seal et al. DILI_Goldstandard_1111.csv for label concordance
    gs_path = RAW_DIR / "dili_goldstandard_1111.csv"
    gs_df = pd.read_csv(gs_path)
    gs_map: dict[str, set[int]] = defaultdict(set)
    for row in gs_df.to_dict(orient="records"):
        p = canonical_parent(row.get("smiles_r"))
        if p is not None and pd.notna(row.get("TOXICITY")):
            gs_map[p].add(int(row["TOXICITY"]))

    out_df = pd.DataFrame(curated_rows)
    overlap_gs = 0
    agree_gs = 0
    for row in out_df.to_dict(orient="records"):
        p = row["parent_smiles"]
        if p in gs_map and len(gs_map[p]) == 1:
            overlap_gs += 1
            if next(iter(gs_map[p])) == row["label"]:
                agree_gs += 1

    counts["final_unique_parents"] = len(out_df)
    counts["final_positive"] = int((out_df["label"] == 1).sum())
    counts["final_negative"] = int((out_df["label"] == 0).sum())
    counts["final_unique_cyclic_scaffolds"] = int(
        out_df.loc[out_df["is_cyclic"] == 1, "murcko_scaffold"].nunique()
    )
    return out_df, {
        "source_name": "FDA DILIst (Thakkar et al., 2020, Drug Discov. Today; curated SMILES via tlee23-ic/GNN_DILI)",
        "source_file": str(path),
        "source_sha256": sha256_file(path),
        "cross_check_goldstandard_1111": {
            "overlap_parents": overlap_gs,
            "label_agreement": agree_gs,
            "agreement_rate": round(agree_gs / overlap_gs, 4) if overlap_gs else None,
        },
        "label_definition": "DILI-positive (1) vs DILI-negative (0) binary human hepatotoxicity classification from FDA NCTR DILIst.",
        "curation_counts": dict(counts),
    }


def curate_ames(tdc_parents: set[str]) -> tuple[pd.DataFrame, dict[str, Any]]:
    sources = [
        ("ISSSTY", RAW_DIR / "gmtames_ISSSTY.csv"),
        ("MHLW", RAW_DIR / "gmtames_MHLW.csv"),
        ("EFSAP", RAW_DIR / "gmtames_EFSAP.csv"),
        ("OASIS", RAW_DIR / "gmtames_OASIS.csv"),
    ]
    counts = Counter()
    # parent -> strain -> set of {'Positive', 'Negative'}
    parent_strain_calls: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    parent_sources: dict[str, set[str]] = defaultdict(set)
    parent_ambiguous: set[str] = set()
    parent_record_count: Counter = Counter()

    for src_name, path in sources:
        df = pd.read_csv(path, sep="\t", encoding="utf-16", low_memory=False)
        counts[f"raw_records_{src_name}"] = len(df)
        counts["raw_records_total"] += len(df)

        has_overall = "OVERALL" in df.columns
        for row in df.to_dict(orient="records"):
            org = str(row.get("Test organisms (species)", "")).strip()
            if org != "Salmonella typhimurium":
                counts["excluded_non_salmonella"] += 1
                continue
            smi = row.get("SMILES")
            parent = canonical_parent(smi)
            if parent is None:
                counts["excluded_invalid_smiles"] += 1
                continue
            if parent in tdc_parents:
                counts["excluded_tdc_parent_duplicate"] += 1
                continue

            if has_overall:
                ov = str(row.get("OVERALL", "")).strip()
                if ov in {"Equivocal", "Inconclusive"}:
                    parent_ambiguous.add(parent)
                    counts["flagged_ambiguous_overall_records"] += 1
                    continue

            val = str(row.get("Value.MeanValue", "")).strip()
            if val in {"Equivocal", "Inconclusive"}:
                parent_ambiguous.add(parent)
                counts["flagged_ambiguous_value_records"] += 1
                continue
            if val not in {"Positive", "Negative"}:
                counts["excluded_missing_or_other_value"] += 1
                continue

            strain = str(row.get("Strain", "")).strip().upper().replace(" ", "")
            if not strain or strain == "NAN":
                counts["excluded_missing_strain"] += 1
                continue

            parent_strain_calls[parent][strain].add(val)
            parent_sources[parent].add(src_name)
            parent_record_count[parent] += 1

    curated_rows = []
    for parent, strain_map in sorted(parent_strain_calls.items()):
        if parent in parent_ambiguous:
            counts["excluded_ambiguous_parents"] += 1
            continue
        # Check same-strain conflict
        if any(len(calls) > 1 for calls in strain_map.values()):
            counts["excluded_same_strain_conflict_parents"] += 1
            continue
        pos_strains = [st for st, calls in strain_map.items() if "Positive" in calls]
        neg_strains = [st for st, calls in strain_map.items() if "Negative" in calls]
        if pos_strains:
            lbl = 1
        else:
            # OECD TG 471 safeguard: require >= 2 distinct negative Salmonella strains
            if len(neg_strains) < 2:
                counts["excluded_single_strain_negative_only"] += 1
                continue
            lbl = 0

        scaf, is_cyclic = murcko_scaffold_key(parent)
        curated_rows.append(
            {
                "endpoint": "AMES",
                "parent_smiles": parent,
                "label": int(lbl),
                "murcko_scaffold": scaf,
                "is_cyclic": int(is_cyclic),
                "n_records": int(parent_record_count[parent]),
                "source_detail": "|".join(sorted(parent_sources[parent])),
                "aux_value": len(strain_map),
            }
        )

    out_df = pd.DataFrame(curated_rows)
    counts["final_unique_parents"] = len(out_df)
    counts["final_positive"] = int((out_df["label"] == 1).sum())
    counts["final_negative"] = int((out_df["label"] == 0).sum())
    counts["final_unique_cyclic_scaffolds"] = int(
        out_df.loc[out_df["is_cyclic"] == 1, "murcko_scaffold"].nunique()
    )
    return out_df, {
        "source_name": "OECD QSAR Toolbox Regulatory Ames Databases (ISSSTY, MHLW, EFSAP, OASIS; curated in Lui et al., 2023, Chem. Res. Toxicol.)",
        "source_files": {name: str(p) for name, p in sources},
        "source_sha256": {name: sha256_file(p) for name, p in sources},
        "label_definition": "OECD TG 471 Salmonella typhimurium aggregation: Positive (1) if >=1 strain clearly Positive with no same-strain conflict; Negative (0) if 0 positive strains AND >=2 distinct Salmonella strains clearly Negative; Equivocal/Inconclusive and same-strain conflicts excluded.",
        "curation_counts": dict(counts),
    }


# --- Scaffold Split (0 scaffold overlap, balanced size & prevalence) ---

def scaffold_calibration_lockbox_split(df: pd.DataFrame, seed: int = SPLIT_SEED) -> pd.Series:
    rng = random.Random(seed)
    groups: dict[str, list[int]] = defaultdict(list)
    for idx, scaf in enumerate(df["murcko_scaffold"].tolist()):
        groups[scaf].append(idx)

    # Shuffle ties deterministically, then sort by group size descending
    scaf_items = list(groups.items())
    rng.shuffle(scaf_items)
    scaf_items.sort(key=lambda kv: len(kv[1]), reverse=True)

    y = df["label"].to_numpy(dtype=int)
    n_cal, n_lock = 0, 0
    p_cal, p_lock = 0, 0
    split = np.empty(len(df), dtype=object)

    for _, indices in scaf_items:
        g_n = len(indices)
        g_p = int(y[indices].sum())
        # Choose side minimizing weighted size + positive imbalance
        cost_cal = abs((n_cal + g_n) - n_lock) + 1.5 * abs((p_cal + g_p) - p_lock)
        cost_lock = abs(n_cal - (n_lock + g_n)) + 1.5 * abs(p_cal - (p_lock + g_p))
        if cost_cal <= cost_lock:
            split[indices] = "calibration"
            n_cal += g_n
            p_cal += g_p
        else:
            split[indices] = "lockbox"
            n_lock += g_n
            p_lock += g_p

    # Verify zero cyclic scaffold overlap
    cal_scaf = set(df.loc[(split == "calibration") & (df["is_cyclic"] == 1), "murcko_scaffold"])
    lock_scaf = set(df.loc[(split == "lockbox") & (df["is_cyclic"] == 1), "murcko_scaffold"])
    assert len(cal_scaf & lock_scaf) == 0, "Scaffold overlap detected!"
    return pd.Series(split, index=df.index)


# --- Metrics, Calibration, Thresholds & Scaffold-Cluster Bootstrap ---

def compute_ece(y: np.ndarray, p: np.ndarray, n_bins: int = 10) -> float:
    bins = np.linspace(0.0, 1.0, n_bins + 1)
    ece = 0.0
    n = len(y)
    for i in range(n_bins):
        lo, hi = bins[i], bins[i + 1]
        if i == n_bins - 1:
            mask = (p >= lo) & (p <= hi)
        else:
            mask = (p >= lo) & (p < hi)
        cnt = int(mask.sum())
        if cnt > 0:
            ece += (cnt / n) * abs(float(y[mask].mean()) - float(p[mask].mean()))
    return float(ece)


def eval_at_threshold(y: np.ndarray, p: np.ndarray, threshold: float) -> dict[str, Any]:
    yh = (p >= threshold).astype(int)
    tn, fp, fn, tp = confusion_matrix(y, yh, labels=[0, 1]).ravel()
    sens = tp / (tp + fn) if (tp + fn) else float("nan")
    spec = tn / (tn + fp) if (tn + fp) else float("nan")
    ppv = tp / (tp + fp) if (tp + fp) else float("nan")
    npv = tn / (tn + fn) if (tn + fn) else float("nan")
    return {
        "threshold": float(threshold),
        "accuracy": float(accuracy_score(y, yh)),
        "balanced_accuracy": float(balanced_accuracy_score(y, yh)),
        "sensitivity": float(sens),
        "specificity": float(spec),
        "youden_j": float(sens + spec - 1.0),
        "ppv_precision": float(ppv),
        "npv": float(npv),
        "f1": float(f1_score(y, yh, zero_division=0)),
        "mcc": float(matthews_corrcoef(y, yh)) if (tp + fp > 0 and tn + fn > 0 and tp + fn > 0 and tn + fp > 0) else 0.0,
        "predicted_positive_rate": float(yh.mean()),
        "tn_fp_fn_tp": [int(tn), int(fp), int(fn), int(tp)],
    }


def select_youden_threshold(y: np.ndarray, p: np.ndarray) -> float:
    uniq = np.unique(p)
    best_j = -2.0
    best_t = 0.5
    for t in uniq:
        yh = p >= t
        tp = int(((y == 1) & yh).sum())
        fn = int(((y == 1) & (~yh)).sum())
        tn = int(((y == 0) & (~yh)).sum())
        fp = int(((y == 0) & yh).sum())
        j = (tp / (tp + fn)) + (tn / (tn + fp)) - 1.0
        if j > best_j or (j == best_j and abs(t - 0.5) < abs(best_t - 0.5)):
            best_j = j
            best_t = float(t)
    return best_t


def select_constrained_threshold(
    y: np.ndarray,
    p: np.ndarray,
    mode: str,
    target_rate: float = 0.85,
) -> float:
    """
    mode == 'min_sensitivity': highest threshold achieving sensitivity >= target_rate
                               (maximizes specificity; used for toxicity safety screening).
    mode == 'min_specificity': lowest threshold achieving specificity >= target_rate
                               (maximizes sensitivity; used for conservative BBB+ confidence).
    """
    uniq = np.unique(p)
    best_t = None
    best_secondary = -1.0
    for t in uniq:
        yh = p >= t
        tp = int(((y == 1) & yh).sum())
        fn = int(((y == 1) & (~yh)).sum())
        tn = int(((y == 0) & (~yh)).sum())
        fp = int(((y == 0) & yh).sum())
        sens = tp / (tp + fn)
        spec = tn / (tn + fp)
        if mode == "min_sensitivity" and sens >= target_rate:
            if spec > best_secondary or (spec == best_secondary and (best_t is None or t > best_t)):
                best_secondary = spec
                best_t = float(t)
        elif mode == "min_specificity" and spec >= target_rate:
            if sens > best_secondary or (sens == best_secondary and (best_t is None or t < best_t)):
                best_secondary = sens
                best_t = float(t)
    if best_t is None:
        return 0.0 if mode == "min_sensitivity" else 1.0
    return best_t


def scaffold_cluster_bootstrap_ci(
    df_lock: pd.DataFrame,
    score_col: str,
    thresholds: dict[str, float],
    n_boot: int = BOOTSTRAP_N,
    seed: int = SPLIT_SEED,
) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    scaf_groups = list(df_lock.groupby("murcko_scaffold").indices.values())
    n_clusters = len(scaf_groups)
    y_all = df_lock["label"].to_numpy(dtype=int)
    p_all = df_lock[score_col].to_numpy(dtype=float)

    aucs, aps, briers = [], [], []
    th_metrics: dict[str, dict[str, list[float]]] = {
        k: defaultdict(list) for k in thresholds
    }

    for _ in range(n_boot):
        picked = rng.integers(0, n_clusters, size=n_clusters)
        idx = np.concatenate([scaf_groups[c] for c in picked])
        yb = y_all[idx]
        if yb.min() == yb.max():
            continue
        pb = p_all[idx]
        aucs.append(float(roc_auc_score(yb, pb)))
        aps.append(float(average_precision_score(yb, pb)))
        briers.append(float(brier_score_loss(yb, pb)))
        for name, t in thresholds.items():
            m = eval_at_threshold(yb, pb, t)
            for mk in ("balanced_accuracy", "sensitivity", "specificity", "youden_j", "mcc"):
                th_metrics[name][mk].append(m[mk])

    def ci95(vals: list[float]) -> list[float]:
        lo, hi = np.percentile(vals, [2.5, 97.5])
        return [round(float(lo), 4), round(float(hi), 4)]

    return {
        "n_bootstrap_valid": len(aucs),
        "n_scaffold_clusters": n_clusters,
        "roc_auc_ci95": ci95(aucs),
        "pr_auc_ci95": ci95(aps),
        "brier_ci95": ci95(briers),
        "by_threshold_ci95": {
            name: {mk: ci95(vals) for mk, vals in md.items()}
            for name, md in th_metrics.items()
        },
    }


def predict_admet_gpu_scores(smiles_list: list[str], target_col: str) -> np.ndarray:
    """Run ADMET-AI exact 5-model classification ensemble on GPU for a list of SMILES."""
    import torch
    from admet_ai import ADMETModel
    from admet_ai.constants import DEFAULT_MODELS_DIR
    from chemprop.data import MoleculeDatapoint, MoleculeDataset
    from chemprop.data.dataloader import build_dataloader

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model = ADMETModel(
        models_dir=DEFAULT_MODELS_DIR,
        include_physchem=False,
        drugbank_path=None,
        num_workers=0,
    )
    # Locate the classification ensemble containing target_col
    target_ensemble = None
    target_idx = None
    for tasks, models in zip(model.task_lists, model.model_lists):
        if target_col in tasks:
            target_ensemble = models
            target_idx = tasks.index(target_col)
            break
    assert target_ensemble is not None and target_idx is not None

    mols = [Chem.MolFromSmiles(s) for s in smiles_list]
    dps = [MoleculeDatapoint(mol=m) for m in mols]
    ds = MoleculeDataset(data=dps)
    dl = build_dataloader(dataset=ds, batch_size=512, num_workers=0, shuffle=False)
    batches = list(dl)

    with torch.inference_mode():
        gpu_batches = []
        for b in batches:
            b.bmg.to(device)
            v_d = b.V_d.to(device) if b.V_d is not None else None
            x_d = b.X_d.to(device) if b.X_d is not None else None
            gpu_batches.append((b.bmg, v_d, x_d))

        outs = []
        for m in target_ensemble:
            m = m.to(device).eval()
            b_outs = [m(bmg, v_d, x_d).cpu() for (bmg, v_d, x_d) in gpu_batches]
            outs.append(torch.cat(b_outs, dim=0)[:, target_idx])
        mean_preds = torch.stack(outs, dim=0).mean(dim=0).numpy()
    return mean_preds


def evaluate_endpoint(
    endpoint: str,
    df: pd.DataFrame,
    curation_meta: dict[str, Any],
    all_tdc_parents: dict[str, set[str]],
) -> dict[str, Any]:
    t0 = time.perf_counter()
    print(f"\n=== Evaluating {endpoint} (n={len(df):,}) ===", flush=True)

    # Check multi-task cross-endpoint overlap with the OTHER 3 TDC tasks (for transparency)
    other_tdc = set().union(*[s for k, s in all_tdc_parents.items() if k != endpoint])
    df = df.copy()
    df["in_other_tdc_task_train"] = df["parent_smiles"].isin(other_tdc).astype(int)

    # Run ADMET-AI predictions
    preds = predict_admet_gpu_scores(df["parent_smiles"].tolist(), endpoint)
    df["admet_ai_prob"] = preds

    # Scaffold Calibration / Lockbox split
    df["split"] = scaffold_calibration_lockbox_split(df, seed=SPLIT_SEED)
    cal = df[df["split"] == "calibration"].reset_index(drop=True)
    lock = df[df["split"] == "lockbox"].reset_index(drop=True)

    n_total = len(df)
    n_scaf = int(df.loc[df["is_cyclic"] == 1, "murcko_scaffold"].nunique())
    cal_pos = int((cal["label"] == 1).sum())
    cal_neg = int((cal["label"] == 0).sum())
    lock_pos = int((lock["label"] == 1).sum())
    lock_neg = int((lock["label"] == 0).sum())

    sufficient = (
        n_total >= MIN_TOTAL_FOR_CAL
        and n_scaf >= MIN_SCAFFOLDS_FOR_CAL
        and cal_pos >= MIN_CLASS_PER_SPLIT
        and cal_neg >= MIN_CLASS_PER_SPLIT
        and lock_pos >= MIN_CLASS_PER_SPLIT
        and lock_neg >= MIN_CLASS_PER_SPLIT
    )

    y_cal = cal["label"].to_numpy(dtype=int)
    p_cal = cal["admet_ai_prob"].to_numpy(dtype=float)
    y_lock = lock["label"].to_numpy(dtype=int)
    p_lock = lock["admet_ai_prob"].to_numpy(dtype=float)

    # Select thresholds strictly on Calibration
    t_youden = select_youden_threshold(y_cal, p_cal)
    if endpoint == "BBB_Martins":
        # Conservative CNS penetration: minimize false BBB+ calls (Specificity >= 0.85)
        t_safety = select_constrained_threshold(y_cal, p_cal, mode="min_specificity", target_rate=0.85)
        safety_desc = "CNS-conservative high-specificity threshold (Calibration Specificity >= 0.85, max Sensitivity)"
        t_alt_80 = select_constrained_threshold(y_cal, p_cal, mode="min_specificity", target_rate=0.80)
        t_alt_sens85 = select_constrained_threshold(y_cal, p_cal, mode="min_sensitivity", target_rate=0.85)
        extra_thresholds = {"spec_ge_0.80": t_alt_80, "sens_ge_0.85": t_alt_sens85}
    else:
        # Toxicity safety screening: catch >= 85% of true toxicants (Sensitivity >= 0.85)
        t_safety = select_constrained_threshold(y_cal, p_cal, mode="min_sensitivity", target_rate=0.85)
        safety_desc = "Toxicity safety-focused high-sensitivity threshold (Calibration Sensitivity >= 0.85, max Specificity)"
        t_alt_80 = select_constrained_threshold(y_cal, p_cal, mode="min_sensitivity", target_rate=0.80)
        t_alt_90 = select_constrained_threshold(y_cal, p_cal, mode="min_sensitivity", target_rate=0.90)
        extra_thresholds = {"sens_ge_0.80": t_alt_80, "sens_ge_0.90": t_alt_90}

    thresholds = {
        "default_0.5": 0.5,
        "youden_j": t_youden,
        "safety_focused": t_safety,
        **extra_thresholds,
    }

    # Probability calibration check: Platt scaling fitted ONLY on calibration logits
    eps = 1e-6
    logit_cal = np.log(np.clip(p_cal, eps, 1 - eps) / (1 - np.clip(p_cal, eps, 1 - eps))).reshape(-1, 1)
    logit_lock = np.log(np.clip(p_lock, eps, 1 - eps) / (1 - np.clip(p_lock, eps, 1 - eps))).reshape(-1, 1)
    platt = LogisticRegression(alpha=1e-6, solver="lbfgs")
    platt.fit(logit_cal, y_cal)
    p_lock_platt = platt.predict_proba(logit_lock)[:, 1]

    # Extra subgroup sensitivity diagnostics (BBB groups A+B vs C; hERG clean margin <=1uM vs >10uM)
    subgroup_diagnostics: dict[str, Any] = {}
    if endpoint == "BBB_Martins":
        ab_mask = lock["source_detail"].str.contains(r"A|B", regex=True)
        c_mask = lock["source_detail"] == "B3DB_group=C"
        for sname, m in [("B3DB_groups_AB_explicit_logBB", ab_mask), ("B3DB_group_C_categorical", c_mask)]:
            sub = lock[m]
            if len(sub) > 20 and sub["label"].nunique() == 2:
                subgroup_diagnostics[sname] = {
                    "n": int(len(sub)),
                    "pos": int((sub["label"] == 1).sum()),
                    "neg": int((sub["label"] == 0).sum()),
                    "roc_auc": float(roc_auc_score(sub["label"], sub["admet_ai_prob"])),
                    "pr_auc_ap": float(average_precision_score(sub["label"], sub["admet_ai_prob"])),
                }
    elif endpoint == "hERG":
        # Clean margin: strong blocker pIC50 >= 6.0 (<=1 uM) vs non-blocker pIC50 < 5.0 (>10 uM)
        clean_mask = (lock["aux_value"] >= 6.0) | (lock["aux_value"] < 5.0)
        sub = lock[clean_mask]
        if len(sub) > 20 and sub["label"].nunique() == 2:
            subgroup_diagnostics["clean_margin_le1uM_vs_gt10uM"] = {
                "n": int(len(sub)),
                "pos": int((sub["label"] == 1).sum()),
                "neg": int((sub["label"] == 0).sum()),
                "roc_auc": float(roc_auc_score(sub["label"], sub["admet_ai_prob"])),
                "pr_auc_ap": float(average_precision_score(sub["label"], sub["admet_ai_prob"])),
            }

    # Sensitivity check: Lockbox excluding any compound that appeared in OTHER TDC tasks
    lock_strict = lock[lock["in_other_tdc_task_train"] == 0]
    strict_lock_auc = (
        float(roc_auc_score(lock_strict["label"], lock_strict["admet_ai_prob"]))
        if len(lock_strict) > 20 and lock_strict["label"].nunique() == 2
        else None
    )

    boot = scaffold_cluster_bootstrap_ci(
        lock,
        score_col="admet_ai_prob",
        thresholds={
            "default_0.5": 0.5,
            "youden_j": t_youden,
            "safety_focused": t_safety,
        },
        n_boot=BOOTSTRAP_N,
        seed=SPLIT_SEED,
    )

    # Save curated & predicted TSV
    CURATED_DIR.mkdir(parents=True, exist_ok=True)
    out_tsv = CURATED_DIR / f"external_{endpoint.lower()}_predictions.tsv"
    df["pred_default_0.5"] = (df["admet_ai_prob"] >= 0.5).astype(int)
    df["pred_youden_j"] = (df["admet_ai_prob"] >= t_youden).astype(int)
    df["pred_safety_focused"] = (df["admet_ai_prob"] >= t_safety).astype(int)
    df.to_csv(out_tsv, sep="\t", index=False, lineterminator="\n")

    res = {
        "endpoint": endpoint,
        "curation": curation_meta,
        "sufficiency_check": {
            "sufficient_for_threshold_calibration": sufficient,
            "criteria": {
                "min_total": MIN_TOTAL_FOR_CAL,
                "min_class_per_split": MIN_CLASS_PER_SPLIT,
                "min_cyclic_scaffolds": MIN_SCAFFOLDS_FOR_CAL,
            },
            "actual": {
                "total": n_total,
                "unique_cyclic_scaffolds": n_scaf,
                "calibration_total": len(cal),
                "calibration_pos": cal_pos,
                "calibration_neg": cal_neg,
                "calibration_prevalence": round(float(y_cal.mean()), 4),
                "lockbox_total": len(lock),
                "lockbox_pos": lock_pos,
                "lockbox_neg": lock_neg,
                "lockbox_prevalence": round(float(y_lock.mean()), 4),
                "in_other_tdc_task_train_count": int(df["in_other_tdc_task_train"].sum()),
            },
        },
        "calibration_metrics": {
            "roc_auc": float(roc_auc_score(y_cal, p_cal)),
            "pr_auc_ap": float(average_precision_score(y_cal, p_cal)),
            "prevalence_baseline": float(y_cal.mean()),
            "brier_raw": float(brier_score_loss(y_cal, p_cal)),
            "ece_10bin_raw": compute_ece(y_cal, p_cal),
            "mean_pred_prob": float(p_cal.mean()),
            "by_threshold": {k: eval_at_threshold(y_cal, p_cal, t) for k, t in thresholds.items()},
        },
        "lockbox_metrics": {
            "roc_auc": float(roc_auc_score(y_lock, p_lock)),
            "pr_auc_ap": float(average_precision_score(y_lock, p_lock)),
            "prevalence_baseline": float(y_lock.mean()),
            "brier_raw": float(brier_score_loss(y_lock, p_lock)),
            "log_loss_raw": float(log_loss(y_lock, np.clip(p_lock, eps, 1 - eps))),
            "ece_10bin_raw": compute_ece(y_lock, p_lock),
            "mean_pred_prob": float(p_lock.mean()),
            "brier_platt_calibrated": float(brier_score_loss(y_lock, p_lock_platt)),
            "ece_10bin_platt_calibrated": compute_ece(y_lock, p_lock_platt),
            "strict_no_other_tdc_lockbox_n": int(len(lock_strict)),
            "strict_no_other_tdc_lockbox_roc_auc": strict_lock_auc,
            "subgroup_diagnostics": subgroup_diagnostics,
            "by_threshold": {k: eval_at_threshold(y_lock, p_lock, t) for k, t in thresholds.items()},
            "bootstrap_95ci": boot,
        },
        "selected_thresholds": {
            "default_0.5": 0.5,
            "youden_j": t_youden,
            "safety_focused": t_safety,
            "safety_focused_rule": safety_desc,
            **extra_thresholds,
        },
        "predictions_tsv": str(out_tsv),
        "elapsed_seconds": round(time.perf_counter() - t0, 2),
    }

    print(
        f"[{endpoint}] sufficient={sufficient} | n={n_total} (cal={len(cal)}, lock={len(lock)}) | "
        f"Lockbox AUC={res['lockbox_metrics']['roc_auc']:.3f}, AP={res['lockbox_metrics']['pr_auc_ap']:.3f} | "
        f"t_youden={t_youden:.3f}, t_safety={t_safety:.3f}",
        flush=True,
    )
    return res


def main() -> None:
    tdc_parents, tdc_meta = load_tdc_parent_sets()
    print("Loaded TDC training sets:", {k: v["unique_standardized_parents"] for k, v in tdc_meta.items()}, flush=True)

    curators = [
        ("BBB_Martins", curate_bbb),
        ("hERG", curate_herg),
        ("DILI", curate_dili),
        ("AMES", curate_ames),
    ]

    curated_map = {}
    meta_map = {}
    for ep, fn in curators:
        df_ep, m_ep = fn(tdc_parents[ep])
        curated_map[ep] = df_ep
        meta_map[ep] = m_ep
        print(
            f"Curated {ep}: {len(df_ep):,} unique parents "
            f"(pos={(df_ep['label']==1).sum():,}, neg={(df_ep['label']==0).sum():,}, "
            f"cyclic_scaffolds={df_ep.loc[df_ep['is_cyclic']==1, 'murcko_scaffold'].nunique():,})",
            flush=True,
        )

    results = {}
    for ep, _ in curators:
        results[ep] = evaluate_endpoint(ep, curated_map[ep], meta_map[ep], tdc_parents)

    summary = {
        "completed_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "standardization": "RDKit Cleanup -> FragmentParent -> Uncharger -> canonical isomeric SMILES",
        "split_method": f"Murcko scaffold split (0 cyclic scaffold overlap, seed={SPLIT_SEED})",
        "bootstrap_iterations": BOOTSTRAP_N,
        "candidate_library_filtered": False,
        "tdc_training_sets": tdc_meta,
        "endpoints": results,
    }
    tmp = SUMMARY_JSON.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp, SUMMARY_JSON)
    print(f"\nSaved full validation summary to {SUMMARY_JSON}", flush=True)


if __name__ == "__main__":
    main()
