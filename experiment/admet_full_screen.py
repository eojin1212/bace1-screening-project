r"""Restartable GPU-accelerated ADMET-AI screening for all 419,865 BACE1 candidates.

Optimizations applied (verified against standard ADMETModel before full run):
  1. Pre-collated GPU inference (batch_size=512): featurizes each shard once
     instead of 10 times across the 2x5 Chemprop MPNN ensemble, then runs direct
     CUDA forward passes on RTX 4060.
  2. Parallel RDKit physchem calculation via a persistent ProcessPoolExecutor.
  3. Vectorized DrugBank percentile calculation matching scipy.stats.percentileofscore
     (kind='rank', nan_policy='propagate') exactly.

Usage:
  1. Validate optimized pipeline vs standard CPU & GPU outputs on 1,024 pilot:
       .\admet-gpu-env\Scripts\python.exe experiment\admet_full_screen.py --validate-pilot
  2. Run full 419,865 screening (restartable per 10,000-row shard):
       .\admet-gpu-env\Scripts\python.exe experiment\admet_full_screen.py --full
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import platform
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiment"
SOURCE_GZ = EXP / "bace_full_predictions.tsv.gz"
PILOT_INPUT = EXP / "admet_pilot_1024_input.tsv"
PILOT_CPU_REF = EXP / "admet_pilot_1024_cpu.tsv"
PILOT_GPU_REF = EXP / "admet_pilot_1024_gpu.tsv"
VALIDATION_JSON = EXP / "admet_optimization_validation.json"

OUT_DIR = EXP / "admet_full_prediction_batches"
MANIFEST_PATH = OUT_DIR / "manifest.json"
FINAL_GZ = EXP / "bace_admet_full_predictions.tsv.gz"
FINAL_SUMMARY_JSON = EXP / "bace_admet_full_prediction_summary.json"
COLUMN_STATS_TSV = EXP / "bace_admet_column_distributions.tsv"

EXPECTED_SOURCE_ROWS = 2_501_910
EXPECTED_TARGET_ROWS = 419_865
SHARD_ROWS = 10_000
INFER_BATCH = 512
DEFAULT_RDKIT_WORKERS = 12
PHYSCHEM_CHUNK = 128

BACE_FIELDS = [
    "source_row",
    "chembl_id",
    "canonical_smiles",
    "benchmark_exact_parent_duplicate",
    "gcn_raw_score",
    "gcn_sigmoid_score",
    "gcn_active",
    "gat_raw_score",
    "gat_sigmoid_score",
    "gat_active",
    "attentivefp_raw_score",
    "attentivefp_sigmoid_score",
    "attentivefp_active",
    "positive_model_votes",
    "consensus_2_of_3_active",
]

PHYSCHEM_COLS = [
    "molecular_weight",
    "logP",
    "hydrogen_bond_acceptors",
    "hydrogen_bond_donors",
    "Lipinski",
    "QED",
    "stereo_centers",
    "tpsa",
    "PAINS_alert",
    "BRENK_alert",
    "NIH_alert",
]


# --- Worker functions for parallel RDKit physchem (must be top-level for Windows spawn) ---

_WORKER_FUNCS = None


def _init_physchem_worker() -> None:
    """Initialize RDKit-only physchem functions matching admet_ai.physchem exactly
    without importing torch/lightning/chemprop in worker processes."""
    global _WORKER_FUNCS
    from rdkit import rdBase
    from rdkit.Chem.Crippen import MolLogP
    from rdkit.Chem.Descriptors import MolWt
    from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
    from rdkit.Chem.QED import qed
    from rdkit.Chem.rdMolDescriptors import (
        CalcNumAtomStereoCenters,
        CalcNumHBA,
        CalcNumHBD,
        CalcTPSA,
    )

    rdBase.DisableLog("rdApp.*")

    params_pains = FilterCatalogParams()
    params_pains.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    catalog_pains = FilterCatalog(params_pains)

    params_brenk = FilterCatalogParams()
    params_brenk.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
    catalog_brenk = FilterCatalog(params_brenk)

    params_nih = FilterCatalogParams()
    params_nih.AddCatalog(FilterCatalogParams.FilterCatalogs.NIH)
    catalog_nih = FilterCatalog(params_nih)

    def lipinski_ro5(mol) -> float:
        return float(
            sum(
                [
                    MolWt(mol) <= 500,
                    MolLogP(mol) <= 5,
                    CalcNumHBA(mol) <= 10,
                    CalcNumHBD(mol) <= 5,
                ]
            )
        )

    _WORKER_FUNCS = [
        ("molecular_weight", MolWt),
        ("logP", MolLogP),
        ("hydrogen_bond_acceptors", CalcNumHBA),
        ("hydrogen_bond_donors", CalcNumHBD),
        ("Lipinski", lipinski_ro5),
        ("QED", qed),
        ("stereo_centers", CalcNumAtomStereoCenters),
        ("tpsa", CalcTPSA),
        ("PAINS_alert", lambda mol: len(catalog_pains.GetMatches(mol))),
        ("BRENK_alert", lambda mol: len(catalog_brenk.GetMatches(mol))),
        ("NIH_alert", lambda mol: len(catalog_nih.GetMatches(mol))),
    ]


def _compute_physchem_chunk(smiles_chunk: list[str]) -> tuple[list[list[float]], int]:
    from rdkit import Chem

    rows: list[list[float]] = []
    n_invalid = 0
    for s in smiles_chunk:
        mol = Chem.MolFromSmiles(s)
        if mol is None:
            n_invalid += 1
            rows.append([float("nan")] * len(_WORKER_FUNCS))
        else:
            rows.append([fn(mol) for _, fn in _WORKER_FUNCS])
    return rows, n_invalid


def compute_physchem_parallel(
    smiles_list: list[str],
    executor: ProcessPoolExecutor,
    chunk_size: int = PHYSCHEM_CHUNK,
) -> tuple[pd.DataFrame, int]:
    chunks = [
        smiles_list[i : i + chunk_size]
        for i in range(0, len(smiles_list), chunk_size)
    ]
    all_rows: list[list[float]] = []
    total_invalid = 0
    for chunk_rows, n_inv in executor.map(_compute_physchem_chunk, chunks):
        all_rows.extend(chunk_rows)
        total_invalid += n_inv
    df = pd.DataFrame(all_rows, columns=PHYSCHEM_COLS)
    return df, total_invalid


# --- Utility helpers ---

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def atomic_write_json(path: Path, payload: dict[str, Any]) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp, path)


def prepare_drugbank_sorted(drugbank_df: pd.DataFrame, columns: list[str]) -> dict[str, tuple[np.ndarray | None, int]]:
    """Pre-sort DrugBank reference columns once for exact vectorized percentileofscore."""
    ref: dict[str, tuple[np.ndarray | None, int]] = {}
    for col in columns:
        arr = np.asarray(drugbank_df[col].values, dtype=np.float64)
        if arr.size == 0 or np.isnan(arr).any():
            # Matches scipy.stats.percentileofscore(..., nan_policy='propagate')
            ref[col] = (None, 0)
        else:
            ref[col] = (np.sort(arr), int(arr.size))
    return ref


def vectorized_drugbank_percentiles(
    preds_df: pd.DataFrame,
    sorted_ref: dict[str, tuple[np.ndarray | None, int]],
    suffix: str,
) -> pd.DataFrame:
    """Exact vectorized equivalent of scipy.stats.percentileofscore(a, x, kind='rank')."""
    out: dict[str, np.ndarray] = {}
    for col in preds_df.columns:
        sorted_a, n = sorted_ref[col]
        scores = np.asarray(preds_df[col].values, dtype=np.float64)
        if sorted_a is None or n == 0:
            pct = np.full(scores.shape, np.nan, dtype=np.float64)
        else:
            nan_mask = np.isnan(scores)
            left = np.searchsorted(sorted_a, scores, side="left")
            right = np.searchsorted(sorted_a, scores, side="right")
            plus1 = (left < right).astype(np.int64)
            pct = (left + right + plus1) * (50.0 / n)
            if nan_mask.any():
                pct = pct.astype(np.float64, copy=False)
                pct[nan_mask] = np.nan
        out[f"{col}_{suffix}"] = pct
    return pd.DataFrame(out)


class OptimizedADMETRunner:
    """Loads ADMET-AI Chemprop ensembles onto GPU once and predicts shards rapidly."""

    def __init__(self, infer_batch: int = INFER_BATCH) -> None:
        import torch
        from admet_ai import ADMETModel
        from admet_ai.constants import DEFAULT_DRUGBANK_PATH, DEFAULT_MODELS_DIR
        from admet_ai.utils import get_drugbank_suffix
        from rdkit import rdBase

        rdBase.DisableLog("rdApp.*")
        if not torch.cuda.is_available():
            raise RuntimeError("CUDA GPU is required for OptimizedADMETRunner.")

        self.device = torch.device("cuda")
        self.infer_batch = infer_batch
        self.model = ADMETModel(
            models_dir=DEFAULT_MODELS_DIR,
            include_physchem=True,
            drugbank_path=DEFAULT_DRUGBANK_PATH,
            atc_code=None,
            num_workers=0,
        )
        # Move all 10 Chemprop MPNN models to GPU once in eval mode
        for models in self.model.model_lists:
            for m in models:
                m.to(self.device)
                m.eval()

        self.task_lists = self.model.task_lists
        self.model_lists = self.model.model_lists
        self.admet_task_cols = [t for tasks in self.task_lists for t in tasks]
        self.base_cols = PHYSCHEM_COLS + self.admet_task_cols
        self.drugbank_suffix = get_drugbank_suffix(atc_code=None)
        self.percentile_cols = [f"{c}_{self.drugbank_suffix}" for c in self.base_cols]
        self.all_admet_cols = self.base_cols + self.percentile_cols
        self.sorted_drugbank = prepare_drugbank_sorted(
            self.model.drugbank_atc_filtered, self.base_cols
        )

        # Collect checkpoint & reference file hashes for provenance
        self.model_hashes: dict[str, str] = {}
        for p in sorted(Path(DEFAULT_MODELS_DIR).glob("**/*.pt")):
            rel = str(p.relative_to(DEFAULT_MODELS_DIR)).replace("\\", "/")
            self.model_hashes[rel] = sha256_file(p)
        self.drugbank_sha256 = sha256_file(Path(DEFAULT_DRUGBANK_PATH))

    def predict_shard(
        self,
        smiles_list: list[str],
        executor: ProcessPoolExecutor,
    ) -> tuple[pd.DataFrame, dict[str, float], int]:
        """Predict all 104 ADMET-AI columns for a shard of SMILES."""
        import torch
        from chemprop.data import MoleculeDatapoint, MoleculeDataset
        from chemprop.data.dataloader import build_dataloader
        from rdkit import Chem

        t_total0 = time.perf_counter()

        # Launch parallel RDKit physchem concurrently while main thread featurizes & runs GPU
        chunks = [
            smiles_list[i : i + PHYSCHEM_CHUNK]
            for i in range(0, len(smiles_list), PHYSCHEM_CHUNK)
        ]
        t_phys_submit = time.perf_counter()
        phys_futures = [executor.submit(_compute_physchem_chunk, ch) for ch in chunks]

        # Main thread: SMILES -> Mol + Chemprop pre-collated batches
        t_feat0 = time.perf_counter()
        valid_indices: list[int] = []
        data_points = []
        n_invalid_mol = 0
        for idx, s in enumerate(smiles_list):
            mol = Chem.MolFromSmiles(s)
            if mol is None:
                n_invalid_mol += 1
            else:
                valid_indices.append(idx)
                data_points.append(MoleculeDatapoint(mol=mol))

        if n_invalid_mol > 0:
            raise RuntimeError(f"Found {n_invalid_mol} invalid SMILES in shard.")

        dataset = MoleculeDataset(data=data_points)
        dl = build_dataloader(
            dataset=dataset,
            batch_size=self.infer_batch,
            num_workers=0,
            shuffle=False,
        )
        batches = list(dl)
        t_feat = time.perf_counter() - t_feat0

        # GPU 10-model forward pass on pre-collated batches
        torch.cuda.synchronize()
        t_gpu0 = time.perf_counter()
        task_to_preds: dict[str, np.ndarray] = {}
        with torch.inference_mode():
            # Pre-move each batch to GPU once? Safer on 8GB VRAM to move per batch
            # (512 mols per batch is tiny, ~20MB, so moving per batch inside 10 models is ~0.3s total)
            gpu_batches = []
            for b in batches:
                b.bmg.to(self.device)
                v_d = b.V_d.to(self.device) if b.V_d is not None else None
                x_d = b.X_d.to(self.device) if b.X_d is not None else None
                gpu_batches.append((b.bmg, v_d, x_d))

            for tasks, models in zip(self.task_lists, self.model_lists):
                ensemble_outs = []
                for m in models:
                    batch_outs = [m(bmg, v_d, x_d).cpu() for (bmg, v_d, x_d) in gpu_batches]
                    ensemble_outs.append(torch.cat(batch_outs, dim=0))
                mean_preds = torch.stack(ensemble_outs, dim=0).mean(dim=0).numpy()
                for i, task in enumerate(tasks):
                    task_to_preds[task] = mean_preds[:, i]

            del gpu_batches
        torch.cuda.synchronize()
        t_gpu = time.perf_counter() - t_gpu0

        # Collect concurrent RDKit physchem results
        t_wait0 = time.perf_counter()
        phys_rows: list[list[float]] = []
        n_invalid_phys = 0
        for fut in phys_futures:
            chunk_rows, n_inv = fut.result()
            phys_rows.extend(chunk_rows)
            n_invalid_phys += n_inv
        t_phys_wait = time.perf_counter() - t_wait0
        t_phys_wall = time.perf_counter() - t_phys_submit

        if n_invalid_phys > 0:
            raise RuntimeError(f"Found {n_invalid_phys} invalid SMILES in physchem workers.")

        physchem_df = pd.DataFrame(phys_rows, columns=PHYSCHEM_COLS)
        admet_df = pd.DataFrame(task_to_preds)
        base_df = pd.concat([physchem_df, admet_df], axis=1)

        # Vectorized DrugBank percentiles
        t_db0 = time.perf_counter()
        pct_df = vectorized_drugbank_percentiles(
            base_df, self.sorted_drugbank, self.drugbank_suffix
        )
        final_df = pd.concat([base_df, pct_df], axis=1)
        t_db = time.perf_counter() - t_db0
        t_total = time.perf_counter() - t_total0

        timings = {
            "feat_and_collate_s": round(t_feat, 3),
            "gpu_forward_s": round(t_gpu, 3),
            "physchem_extra_wait_s": round(t_phys_wait, 3),
            "physchem_wall_s": round(t_phys_wall, 3),
            "drugbank_vec_s": round(t_db, 3),
            "shard_compute_total_s": round(t_total, 3),
        }
        return final_df, timings, n_invalid_mol


# --- Step 1: Optimization Validation on 1,024 Pilot ---

def compare_dataframes(
    df_opt: pd.DataFrame,
    df_ref: pd.DataFrame,
    base_cols: list[str],
    pct_cols: list[str],
) -> dict[str, Any]:
    from admet_ai.admet_info import get_admet_info

    pred_cols = base_cols + pct_cols
    assert list(df_opt[pred_cols].columns) == list(df_ref[pred_cols].columns)

    max_phys = 0.0
    max_phys_col = None
    max_admet = 0.0
    max_admet_col = None
    max_pct = 0.0
    max_pct_col = None
    min_r = 1.0
    min_r_col = None
    nan_opt_total = 0

    admet_only_cols = [c for c in base_cols if c not in PHYSCHEM_COLS]

    for col in pred_cols:
        a = df_opt[col].to_numpy(dtype=np.float64)
        b = df_ref[col].to_numpy(dtype=np.float64)
        nan_opt_total += int(np.isnan(a).sum())
        mxd = float(np.nanmax(np.abs(a - b)))
        if np.nanstd(a) > 0 and np.nanstd(b) > 0:
            r = float(np.corrcoef(a, b)[0, 1])
        else:
            r = 1.0 if mxd == 0.0 else float("nan")

        if col in PHYSCHEM_COLS and mxd > max_phys:
            max_phys, max_phys_col = mxd, col
        if col in admet_only_cols and mxd > max_admet:
            max_admet, max_admet_col = mxd, col
        if col in pct_cols and mxd > max_pct:
            max_pct, max_pct_col = mxd, col
        if not math.isnan(r) and r < min_r:
            min_r, min_r_col = r, col

    info = get_admet_info()
    clf_cols = info.loc[info["task_type"] == "classification", "id"].tolist()
    flips = {}
    total_flips = 0
    for col in clf_cols:
        f = int(((df_opt[col] >= 0.5) != (df_ref[col] >= 0.5)).sum())
        if f > 0:
            flips[col] = f
        total_flips += f

    return {
        "nan_count_optimized": nan_opt_total,
        "max_abs_diff_physchem_11": max_phys,
        "max_abs_diff_physchem_col": max_phys_col,
        "max_abs_diff_admet_41": max_admet,
        "max_abs_diff_admet_col": max_admet_col,
        "max_abs_diff_drugbank_pct_52": max_pct,
        "max_abs_diff_drugbank_pct_col": max_pct_col,
        "min_pearson_r_all_104": min_r,
        "min_pearson_r_col": min_r_col,
        "classification_0_5_flips_total": total_flips,
        "classification_0_5_flips_by_col": flips,
    }


def validate_pilot(rdkit_workers: int) -> None:
    import torch

    df_in = pd.read_csv(PILOT_INPUT, sep="\t")
    smiles = df_in["canonical_smiles"].tolist()
    df_gpu_ref = pd.read_csv(PILOT_GPU_REF, sep="\t")
    df_cpu_ref = pd.read_csv(PILOT_CPU_REF, sep="\t")

    t0 = time.perf_counter()
    runner = OptimizedADMETRunner(infer_batch=INFER_BATCH)
    t_load = time.perf_counter() - t0

    with ProcessPoolExecutor(
        max_workers=rdkit_workers, initializer=_init_physchem_worker
    ) as ex:
        # Warm up all workers once (so timing reflects steady-state shard speed)
        _ = list(ex.map(_compute_physchem_chunk, [[smiles[i]] for i in range(rdkit_workers)]))
        torch.cuda.reset_peak_memory_stats()
        df_opt, timings, _ = runner.predict_shard(smiles, ex)

    peak_vram_mb = round(torch.cuda.max_memory_allocated() / (1024 * 1024), 2)

    # Verify column order matches standard ADMETModel exactly
    ref_cols = [c for c in df_gpu_ref.columns if c not in {"source_row", "chembl_id", "canonical_smiles"}]
    assert list(df_opt.columns) == ref_cols, "Column order mismatch vs standard ADMETModel!"

    # Verify vectorized DrugBank percentiles directly against scipy.stats.percentileofscore
    # on the EXACT same in-memory values (proving mathematical identity to <1e-12)
    from scipy.stats import percentileofscore

    db_df = runner.model.drugbank_atc_filtered
    exact_vec_pct_max_diff = 0.0
    for col in runner.base_cols:
        pcol = f"{col}_{runner.drugbank_suffix}"
        ref_arr = db_df[col]
        scipy_vals = np.array([percentileofscore(ref_arr, v) for v in df_opt[col].values], dtype=np.float64)
        vec_vals = df_opt[pcol].to_numpy(dtype=np.float64)
        d = float(np.max(np.abs(vec_vals - scipy_vals)))
        if d > exact_vec_pct_max_diff:
            exact_vec_pct_max_diff = d

    cmp_gpu = compare_dataframes(df_opt, df_gpu_ref, runner.base_cols, runner.percentile_cols)
    cmp_cpu = compare_dataframes(df_opt, df_cpu_ref, runner.base_cols, runner.percentile_cols)

    # Hard safety assertions before allowing full run
    assert cmp_gpu["nan_count_optimized"] == 0
    assert cmp_gpu["max_abs_diff_physchem_11"] == 0.0
    assert exact_vec_pct_max_diff < 1e-11
    assert cmp_gpu["max_abs_diff_admet_41"] < 1e-4
    assert cmp_cpu["max_abs_diff_admet_41"] < 1e-4
    assert cmp_gpu["classification_0_5_flips_total"] == 0
    assert cmp_cpu["classification_0_5_flips_total"] == 0

    result = {
        "pilot_n": len(smiles),
        "rdkit_workers": rdkit_workers,
        "infer_batch": INFER_BATCH,
        "column_order_exact_match": True,
        "n_admet_columns": len(df_opt.columns),
        "model_load_s": round(t_load, 3),
        "peak_vram_mb": peak_vram_mb,
        "steady_state_1024_timings": timings,
        "steady_state_throughput_mol_per_sec": round(
            len(smiles) / timings["shard_compute_total_s"], 1
        ),
        "extrapolated_419865_minutes_compute_only": round(
            (timings["shard_compute_total_s"] / len(smiles)) * EXPECTED_TARGET_ROWS / 60.0,
            2,
        ),
        "vectorized_drugbank_exact_max_diff_on_identical_inputs": exact_vec_pct_max_diff,
        "vs_standard_gpu_1024": cmp_gpu,
        "vs_standard_cpu_1024": cmp_cpu,
        "validation_passed": True,
    }
    atomic_write_json(VALIDATION_JSON, result)
    print(json.dumps(result, indent=2, ensure_ascii=False))


# --- Step 2: Full 419,865 Restartable Screening & Summary ---

def load_target_bace_rows() -> list[dict[str, str]]:
    """Stream bace_full_predictions.tsv.gz and extract the 419,865 target rows."""
    t0 = time.perf_counter()
    targets: list[dict[str, str]] = []
    total_rows = 0
    with gzip.open(SOURCE_GZ, "rt", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if reader.fieldnames != BACE_FIELDS:
            raise RuntimeError(f"Unexpected BACE columns: {reader.fieldnames}")
        for row in reader:
            total_rows += 1
            if (
                row["consensus_2_of_3_active"] == "1"
                and row["benchmark_exact_parent_duplicate"] == "0"
            ):
                targets.append(row)
    if total_rows != EXPECTED_SOURCE_ROWS:
        raise RuntimeError(f"Expected {EXPECTED_SOURCE_ROWS} source rows, got {total_rows}")
    if len(targets) != EXPECTED_TARGET_ROWS:
        raise RuntimeError(f"Expected {EXPECTED_TARGET_ROWS} target rows, got {len(targets)}")
    print(
        f"Loaded {len(targets):,} target rows from {total_rows:,} source rows in {time.perf_counter() - t0:.2f}s",
        flush=True,
    )
    return targets


def build_config(runner: OptimizedADMETRunner) -> dict[str, Any]:
    return {
        "source_gz": {
            "path": str(SOURCE_GZ),
            "sha256": sha256_file(SOURCE_GZ),
            "bytes": SOURCE_GZ.stat().st_size,
            "expected_source_rows": EXPECTED_SOURCE_ROWS,
            "expected_target_rows": EXPECTED_TARGET_ROWS,
            "filter_rule": "consensus_2_of_3_active == 1 AND benchmark_exact_parent_duplicate == 0",
        },
        "admet_models_sha256": runner.model_hashes,
        "drugbank_sha256": runner.drugbank_sha256,
        "shard_rows": SHARD_ROWS,
        "infer_batch": INFER_BATCH,
        "bace_columns": BACE_FIELDS,
        "admet_columns": runner.all_admet_cols,
        "device": "cuda",
    }


def load_or_init_manifest(config: dict[str, Any]) -> dict[str, Any]:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if MANIFEST_PATH.exists():
        manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
        if manifest.get("config") != config:
            raise RuntimeError(
                "Manifest config mismatch! Refusing to mix shards from different inputs/models."
            )
        return manifest
    manifest = {
        "config": config,
        "completed_batches": {},
    }
    atomic_write_json(MANIFEST_PATH, manifest)
    return manifest


def write_shard_tsv(
    path: Path,
    bace_rows: list[dict[str, str]],
    admet_df: pd.DataFrame,
    all_fields: list[str],
) -> None:
    tmp = path.with_suffix(".tsv.tmp")
    bace_df = pd.DataFrame(bace_rows, columns=BACE_FIELDS)
    merged = pd.concat([bace_df.reset_index(drop=True), admet_df.reset_index(drop=True)], axis=1)
    assert list(merged.columns) == all_fields
    merged.to_csv(tmp, sep="\t", index=False, lineterminator="\n")
    os.replace(tmp, path)


def merge_and_summarize(
    manifest: dict[str, Any],
    runner: OptimizedADMETRunner,
    n_shards: int,
    run_wall_s: float,
    rdkit_workers: int,
) -> None:
    import admet_ai
    import chemprop
    import rdkit
    import torch
    from admet_ai.admet_info import get_admet_info

    all_fields = BACE_FIELDS + runner.all_admet_cols
    print(f"Merging {n_shards} verified shards into {FINAL_GZ.name} ...", flush=True)
    t_merge0 = time.perf_counter()

    # Verify all shard hashes before merging and stream into gzip TSV
    tmp_gz = FINAL_GZ.with_suffix(".gz.tmp")
    merged_rows = 0
    with gzip.open(tmp_gz, "wt", encoding="utf-8", newline="") as gz_out:
        header_written = False
        for idx in range(n_shards):
            rec = manifest["completed_batches"].get(str(idx))
            if rec is None:
                raise RuntimeError(f"Missing completed shard {idx} in manifest.")
            shard_path = OUT_DIR / rec["file"]
            if not shard_path.exists():
                raise RuntimeError(f"Missing shard file {shard_path}")
            actual_hash = sha256_file(shard_path)
            if actual_hash != rec["sha256"]:
                raise RuntimeError(f"SHA-256 mismatch on {shard_path}")
            with shard_path.open("r", encoding="utf-8", newline="") as f_in:
                header = f_in.readline()
                expected_header = "\t".join(all_fields) + "\n"
                if header != expected_header:
                    raise RuntimeError(f"Header mismatch in {shard_path}")
                if not header_written:
                    gz_out.write(header)
                    header_written = True
                shard_count = 0
                for line in f_in:
                    gz_out.write(line)
                    shard_count += 1
                if shard_count != rec["rows"]:
                    raise RuntimeError(
                        f"Row count mismatch in {shard_path}: {shard_count} vs {rec['rows']}"
                    )
                merged_rows += shard_count
    os.replace(tmp_gz, FINAL_GZ)
    t_merge = time.perf_counter() - t_merge0

    if merged_rows != EXPECTED_TARGET_ROWS:
        raise RuntimeError(f"Merged rows {merged_rows} != expected {EXPECTED_TARGET_ROWS}")

    print(f"Merged {merged_rows:,} rows in {t_merge:.2f}s. Computing full column statistics...", flush=True)
    t_stats0 = time.perf_counter()

    # Read back final gzip TSV to verify readability and compute exact distributions for all 119 columns
    df = pd.read_csv(FINAL_GZ, sep="\t", low_memory=False)
    assert len(df) == EXPECTED_TARGET_ROWS
    assert list(df.columns) == all_fields
    assert int((df["consensus_2_of_3_active"] == 1).sum()) == EXPECTED_TARGET_ROWS
    assert int((df["benchmark_exact_parent_duplicate"] == 0).sum()) == EXPECTED_TARGET_ROWS

    info = get_admet_info().set_index("id")
    clf_set = set(info.index[info["task_type"] == "classification"])
    alert_set = {"PAINS_alert", "BRENK_alert", "NIH_alert"}

    col_stats_rows: list[dict[str, Any]] = []
    total_missing_cells = 0
    total_inf_cells = 0

    for col in all_fields:
        s = df[col]
        n_missing = int(s.isna().sum())
        total_missing_cells += n_missing
        is_string = col in {"chembl_id", "canonical_smiles"}

        if col in BACE_FIELDS:
            group = "BACE1_Prediction"
            task_type = "identifier" if is_string else "bace_metric"
            units = "-"
        elif col in info.index:
            group = str(info.loc[col, "category"])
            task_type = str(info.loc[col, "task_type"])
            units = str(info.loc[col, "units"])
        elif col.endswith(f"_{runner.drugbank_suffix}"):
            base_name = col[: -(len(runner.drugbank_suffix) + 1)]
            group = f"DrugBank_Percentile ({info.loc[base_name, 'category']})"
            task_type = "percentile"
            units = "% (0-100)"
        else:
            group = "Other"
            task_type = "unknown"
            units = "-"

        if is_string:
            rec_stat: dict[str, Any] = {
                "column": col,
                "group": group,
                "task_type": task_type,
                "units": units,
                "n_total": len(df),
                "n_non_null": len(df) - n_missing,
                "n_missing": n_missing,
                "n_unique": int(s.nunique(dropna=True)),
                "n_inf": 0,
                "mean": None,
                "std": None,
                "min": None,
                "p05": None,
                "p25": None,
                "p50": None,
                "p75": None,
                "p95": None,
                "max": None,
                "extra_note": f"unique={int(s.nunique(dropna=True))}",
            }
        else:
            arr = s.to_numpy(dtype=np.float64)
            n_inf = int(np.isinf(arr).sum())
            total_inf_cells += n_inf
            valid = arr[np.isfinite(arr)]
            qs = np.percentile(valid, [0, 5, 25, 50, 75, 95, 100])
            extra = ""
            if col in clf_set:
                extra = f"ge_0.5={float(np.mean(valid >= 0.5)):.4f}"
            elif col in alert_set:
                extra = f"eq_0={float(np.mean(valid == 0)):.4f}"
            elif col in {"gcn_active", "gat_active", "attentivefp_active", "consensus_2_of_3_active", "benchmark_exact_parent_duplicate"}:
                extra = f"eq_1={int(np.sum(valid == 1))}"
            elif col == "positive_model_votes":
                c2 = int(np.sum(valid == 2))
                c3 = int(np.sum(valid == 3))
                extra = f"votes_2={c2};votes_3={c3}"

            rec_stat = {
                "column": col,
                "group": group,
                "task_type": task_type,
                "units": units,
                "n_total": len(df),
                "n_non_null": int(valid.size),
                "n_missing": n_missing,
                "n_unique": None,
                "n_inf": n_inf,
                "mean": float(np.mean(valid)),
                "std": float(np.std(valid, ddof=1)),
                "min": float(qs[0]),
                "p05": float(qs[1]),
                "p25": float(qs[2]),
                "p50": float(qs[3]),
                "p75": float(qs[4]),
                "p95": float(qs[5]),
                "max": float(qs[6]),
                "extra_note": extra,
            }
        col_stats_rows.append(rec_stat)

    stats_df = pd.DataFrame(col_stats_rows)
    tmp_stats = COLUMN_STATS_TSV.with_suffix(".tsv.tmp")
    stats_df.to_csv(tmp_stats, sep="\t", index=False, lineterminator="\n")
    os.replace(tmp_stats, COLUMN_STATS_TSV)

    t_stats = time.perf_counter() - t_stats0
    final_gz_sha = sha256_file(FINAL_GZ)

    shard_seconds = [
        v["seconds"] for v in manifest["completed_batches"].values()
    ]
    summary = {
        "completed_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {
            "python": platform.python_version(),
            "torch": torch.__version__,
            "gpu_name": torch.cuda.get_device_name(0),
            "admet_ai": admet_ai.__version__,
            "chemprop": chemprop.__version__,
            "rdkit": rdkit.__version__,
            "rdkit_workers": rdkit_workers,
            "infer_batch": INFER_BATCH,
            "shard_rows": SHARD_ROWS,
        },
        "input": manifest["config"]["source_gz"],
        "output": {
            "merged_gzip_tsv": str(FINAL_GZ),
            "merged_gzip_bytes": FINAL_GZ.stat().st_size,
            "merged_gzip_sha256": final_gz_sha,
            "column_distributions_tsv": str(COLUMN_STATS_TSV),
            "batches_directory": str(OUT_DIR),
            "n_shards": n_shards,
            "rows": merged_rows,
            "total_columns": len(all_fields),
            "bace_columns": len(BACE_FIELDS),
            "admet_columns": len(runner.all_admet_cols),
        },
        "integrity": {
            "all_shards_verified_sha256": True,
            "unique_chembl_id": int(df["chembl_id"].nunique()),
            "unique_canonical_smiles": int(df["canonical_smiles"].nunique()),
            "all_consensus_2_of_3_active": True,
            "all_non_benchmark_duplicate": True,
            "total_missing_cells_across_all_columns": total_missing_cells,
            "total_inf_cells_across_all_columns": total_inf_cells,
            "additional_filtering_applied": False,
        },
        "timing_seconds": {
            "total_shard_compute_and_write_sum": round(sum(shard_seconds), 2),
            "run_wall_seconds": round(run_wall_s, 2),
            "merge_gzip_seconds": round(t_merge, 2),
            "stats_verification_seconds": round(t_stats, 2),
        },
        "column_distributions": col_stats_rows,
    }
    atomic_write_json(FINAL_SUMMARY_JSON, summary)
    print(
        f"ALL DONE: {merged_rows:,} rows x {len(all_fields)} cols | "
        f"missing={total_missing_cells}, inf={total_inf_cells} | "
        f"gzip={FINAL_GZ.stat().st_size / (1024*1024):.1f} MB | "
        f"stats={t_stats:.1f}s",
        flush=True,
    )


def run_full(rdkit_workers: int) -> None:
    t_wall0 = time.perf_counter()
    targets = load_target_bace_rows()
    runner = OptimizedADMETRunner(infer_batch=INFER_BATCH)
    config = build_config(runner)
    manifest = load_or_init_manifest(config)

    n_shards = math.ceil(len(targets) / SHARD_ROWS)
    all_fields = BACE_FIELDS + runner.all_admet_cols

    # Determine which shards still need processing (verify SHA-256 of completed ones)
    pending: list[int] = []
    for idx in range(n_shards):
        rec = manifest["completed_batches"].get(str(idx))
        if rec is not None:
            shard_path = OUT_DIR / rec["file"]
            if shard_path.exists() and sha256_file(shard_path) == rec["sha256"]:
                continue
            print(f"Shard {idx:04d} failed integrity check; scheduling re-run.", flush=True)
        pending.append(idx)

    print(
        f"Shards total={n_shards}, completed={n_shards - len(pending)}, pending={len(pending)}",
        flush=True,
    )

    if pending:
        done_now = 0
        t_loop0 = time.perf_counter()
        with ProcessPoolExecutor(
            max_workers=rdkit_workers, initializer=_init_physchem_worker
        ) as ex:
            for idx in pending:
                start = idx * SHARD_ROWS
                end = min(start + SHARD_ROWS, len(targets))
                bace_slice = targets[start:end]
                smiles_slice = [r["canonical_smiles"] for r in bace_slice]

                t_sh0 = time.perf_counter()
                admet_df, timings, _ = runner.predict_shard(smiles_slice, ex)
                shard_file = f"batch_{idx:04d}.tsv"
                shard_path = OUT_DIR / shard_file
                t_wr0 = time.perf_counter()
                write_shard_tsv(shard_path, bace_slice, admet_df, all_fields)
                t_wr = time.perf_counter() - t_wr0
                shard_sha = sha256_file(shard_path)
                t_sh = time.perf_counter() - t_sh0

                manifest["completed_batches"][str(idx)] = {
                    "rows": len(bace_slice),
                    "start_row_in_target": start,
                    "file": shard_file,
                    "seconds": round(t_sh, 3),
                    "write_seconds": round(t_wr, 3),
                    "timings": timings,
                    "sha256": shard_sha,
                    "committed_utc": datetime.now(timezone.utc).strftime(
                        "%Y-%m-%dT%H:%M:%SZ"
                    ),
                }
                atomic_write_json(MANIFEST_PATH, manifest)
                done_now += 1
                avg_s = (time.perf_counter() - t_loop0) / done_now
                eta_min = avg_s * (len(pending) - done_now) / 60.0
                print(
                    f"[{idx + 1:02d}/{n_shards:02d}] {shard_file} ({len(bace_slice):,} rows) "
                    f"in {t_sh:.2f}s (feat={timings['feat_and_collate_s']}s, "
                    f"gpu={timings['gpu_forward_s']}s, phys_wait={timings['physchem_extra_wait_s']}s, "
                    f"db={timings['drugbank_vec_s']}s, write={t_wr:.2f}s) | ETA {eta_min:.1f} min",
                    flush=True,
                )

    run_wall_s = time.perf_counter() - t_wall0
    merge_and_summarize(
        manifest=manifest,
        runner=runner,
        n_shards=n_shards,
        run_wall_s=run_wall_s,
        rdkit_workers=rdkit_workers,
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--validate-pilot", action="store_true")
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--rdkit-workers", type=int, default=DEFAULT_RDKIT_WORKERS)
    args = parser.parse_args()

    if args.validate_pilot:
        validate_pilot(rdkit_workers=args.rdkit_workers)
    if args.full:
        run_full(rdkit_workers=args.rdkit_workers)


if __name__ == "__main__":
    main()
