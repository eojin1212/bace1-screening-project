"""Benchmark ADMET-AI CPU vs GPU on 1,024 sampled BACE1 target compounds.

Usage:
  1. Prepare 1,024 deterministic sample from the 419,865 target pool:
       python experiment/admet_pilot_benchmark.py --prepare
  2. Run benchmark in a given Python environment (CPU or GPU):
       python experiment/admet_pilot_benchmark.py --run --tag cpu --num-workers 0
       python experiment/admet_pilot_benchmark.py --run --tag gpu_nw0 --num-workers 0
  3. Compare CPU and GPU prediction outputs and summarize extrapolations:
       python experiment/admet_pilot_benchmark.py --compare
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import platform
import random
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiment"
SOURCE_GZ = EXP / "bace_full_predictions.tsv.gz"
SAMPLE_INPUT = EXP / "admet_pilot_1024_input.tsv"
SUMMARY_JSON = EXP / "admet_pilot_benchmark_summary.json"

EXPECTED_TARGET_COUNT = 419_865
SAMPLE_N = 1024
SAMPLE_SEED = 20261213


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def prepare_sample() -> None:
    """Uniformly sample 1,024 rows from the 419,865 ADMET-AI target compounds."""
    rng = random.Random(SAMPLE_SEED)
    reservoir: list[dict[str, str]] = []
    target_count = 0
    total_rows = 0

    t0 = time.perf_counter()
    with gzip.open(SOURCE_GZ, "rt", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            total_rows += 1
            if (
                row["consensus_2_of_3_active"] == "1"
                and row["benchmark_exact_parent_duplicate"] == "0"
            ):
                target_count += 1
                if len(reservoir) < SAMPLE_N:
                    reservoir.append(row)
                else:
                    j = rng.randrange(target_count)
                    if j < SAMPLE_N:
                        reservoir[j] = row

    if target_count != EXPECTED_TARGET_COUNT:
        raise RuntimeError(
            f"Expected {EXPECTED_TARGET_COUNT} target compounds, found {target_count}"
        )

    reservoir.sort(key=lambda r: int(r["source_row"]))
    fieldnames = [
        "source_row",
        "chembl_id",
        "canonical_smiles",
        "gcn_sigmoid_score",
        "gat_sigmoid_score",
        "attentivefp_sigmoid_score",
        "positive_model_votes",
    ]
    with SAMPLE_INPUT.open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for r in reservoir:
            writer.writerow({k: r[k] for k in fieldnames})

    elapsed = time.perf_counter() - t0
    meta = {
        "source_file": str(SOURCE_GZ),
        "total_source_rows": total_rows,
        "target_pool_rows": target_count,
        "sample_n": len(reservoir),
        "sample_seed": SAMPLE_SEED,
        "sample_file": str(SAMPLE_INPUT),
        "sample_sha256": sha256(SAMPLE_INPUT),
        "unique_smiles": len({r["canonical_smiles"] for r in reservoir}),
        "prepare_seconds": round(elapsed, 3),
    }
    print(json.dumps(meta, indent=2, ensure_ascii=False))


def run_benchmark(
    tag: str,
    num_workers: int | None,
    include_drugbank: bool,
    batch_size: int,
    save_tsv: bool,
) -> None:
    """Run ADMET-AI on the 1,024 sample with detailed stage timing."""
    import admet_ai
    import chemprop
    import rdkit
    import torch
    from admet_ai import ADMETModel
    from admet_ai.constants import DEFAULT_DRUGBANK_PATH
    from admet_ai.physchem import compute_physicochemical_properties
    from chemprop.data import MoleculeDatapoint, MoleculeDataset
    from chemprop.data.dataloader import build_dataloader
    from rdkit import rdBase

    rdBase.DisableLog("rdApp.*")

    df_in = pd.read_csv(SAMPLE_INPUT, sep="\t")
    smiles_list = df_in["canonical_smiles"].tolist()
    assert len(smiles_list) == SAMPLE_N

    cuda_avail = torch.cuda.is_available()
    gpu_name = torch.cuda.get_device_name(0) if cuda_avail else None

    if cuda_avail:
        torch.cuda.reset_peak_memory_stats()

    t_load0 = time.perf_counter()
    model = ADMETModel(
        include_physchem=True,
        drugbank_path=DEFAULT_DRUGBANK_PATH if include_drugbank else None,
        num_workers=num_workers,
    )
    t_load = time.perf_counter() - t_load0

    # Stage 1: SMILES -> Mol
    t_mol0 = time.perf_counter()
    mols, valid_smiles = model._filter_valid_molecules(smiles=smiles_list)
    t_mol = time.perf_counter() - t_mol0

    # Stage 2: RDKit physchem properties
    t_phys0 = time.perf_counter()
    physchem_preds = compute_physicochemical_properties(all_smiles=valid_smiles, mols=mols)
    t_phys = time.perf_counter() - t_phys0

    # Stage 3: Build DataLoader (featurization + dataset)
    t_dl0 = time.perf_counter()
    data_points = [MoleculeDatapoint(mol=mol) for mol in mols]
    dataset = MoleculeDataset(data=data_points)
    data_loader = build_dataloader(
        dataset=dataset,
        batch_size=batch_size,
        num_workers=model.num_workers,
        shuffle=False,
    )
    t_dl = time.perf_counter() - t_dl0

    # Stage 4: Chemprop 2x5 ensemble neural network inference
    if cuda_avail:
        torch.cuda.synchronize()
    t_inf0 = time.perf_counter()
    task_to_preds = model._make_ensemble_predictions(data_loader=data_loader)
    if cuda_avail:
        torch.cuda.synchronize()
    t_inf = time.perf_counter() - t_inf0

    admet_preds = pd.DataFrame(task_to_preds, index=valid_smiles)
    preds = pd.concat((physchem_preds, admet_preds), axis=1)

    # Stage 5: DrugBank percentiles (optional)
    t_db0 = time.perf_counter()
    if include_drugbank:
        final_preds = model._add_drugbank_percentiles(preds=preds, smiles=valid_smiles)
    else:
        final_preds = preds
    t_db = time.perf_counter() - t_db0

    total_predict_s = t_mol + t_phys + t_dl + t_inf + t_db
    core_predict_s = t_mol + t_phys + t_dl + t_inf
    peak_vram_mb = (
        round(torch.cuda.max_memory_allocated() / (1024 * 1024), 2)
        if cuda_avail
        else None
    )

    out_tsv = None
    if save_tsv:
        out_tsv = EXP / f"admet_pilot_1024_{tag}.tsv"
        out_df = pd.concat(
            [
                df_in[["source_row", "chembl_id", "canonical_smiles"]].reset_index(drop=True),
                final_preds.reset_index(drop=True),
            ],
            axis=1,
        )
        out_df.to_csv(out_tsv, sep="\t", index=False)

    result = {
        "tag": tag,
        "python": platform.python_version(),
        "torch": torch.__version__,
        "cuda_available": cuda_avail,
        "gpu_name": gpu_name,
        "device_used": model.device,
        "admet_ai": admet_ai.__version__,
        "chemprop": chemprop.__version__,
        "rdkit": rdkit.__version__,
        "num_workers": model.num_workers,
        "batch_size": batch_size,
        "include_drugbank": include_drugbank,
        "n_valid": len(valid_smiles),
        "n_columns": int(final_preds.shape[1]),
        "peak_vram_mb": peak_vram_mb,
        "timing_seconds": {
            "model_load": round(t_load, 3),
            "smiles_to_mol": round(t_mol, 3),
            "physchem_rdkit": round(t_phys, 3),
            "dataloader_build": round(t_dl, 3),
            "ensemble_inference": round(t_inf, 3),
            "drugbank_percentiles": round(t_db, 3),
            "core_without_drugbank": round(core_predict_s, 3),
            "total_predict": round(total_predict_s, 3),
        },
        "throughput_mol_per_sec": {
            "total_predict": round(len(valid_smiles) / total_predict_s, 2),
            "core_without_drugbank": round(len(valid_smiles) / core_predict_s, 2),
            "ensemble_inference_only": round(len(valid_smiles) / t_inf, 2),
        },
        "extrapolated_419865_hours": {
            "total_predict": round((total_predict_s / len(valid_smiles)) * EXPECTED_TARGET_COUNT / 3600.0, 2),
            "core_without_drugbank": round((core_predict_s / len(valid_smiles)) * EXPECTED_TARGET_COUNT / 3600.0, 2),
            "ensemble_inference_only": round((t_inf / len(valid_smiles)) * EXPECTED_TARGET_COUNT / 3600.0, 2),
        },
        "output_tsv": str(out_tsv) if out_tsv else None,
    }

    run_json = EXP / f"admet_pilot_1024_{tag}_timing.json"
    run_json.write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(result, indent=2, ensure_ascii=False))


def compare_runs(cpu_tag: str, gpu_tag: str) -> None:
    """Compare numerical outputs between CPU and GPU prediction TSVs."""
    cpu_path = EXP / f"admet_pilot_1024_{cpu_tag}.tsv"
    gpu_path = EXP / f"admet_pilot_1024_{gpu_tag}.tsv"
    df_cpu = pd.read_csv(cpu_path, sep="\t")
    df_gpu = pd.read_csv(gpu_path, sep="\t")

    assert list(df_cpu.columns) == list(df_gpu.columns), "Column mismatch!"
    assert (df_cpu["chembl_id"] == df_gpu["chembl_id"]).all(), "chembl_id mismatch!"
    assert (df_cpu["canonical_smiles"] == df_gpu["canonical_smiles"]).all(), "SMILES mismatch!"

    meta_cols = {"source_row", "chembl_id", "canonical_smiles"}
    pred_cols = [c for c in df_cpu.columns if c not in meta_cols]
    base_cols = [c for c in pred_cols if not c.endswith("_drugbank_approved_percentile")]
    pct_cols = [c for c in pred_cols if c.endswith("_drugbank_approved_percentile")]

    per_col = {}
    max_abs_base = 0.0
    max_abs_base_col = None
    max_abs_pct = 0.0
    max_abs_pct_col = None
    min_pearson = 1.0
    min_pearson_col = None

    for col in pred_cols:
        a = df_cpu[col].to_numpy(dtype=np.float64)
        b = df_gpu[col].to_numpy(dtype=np.float64)
        nan_a = int(np.isnan(a).sum())
        nan_b = int(np.isnan(b).sum())
        diff = np.abs(a - b)
        mad = float(np.nanmean(diff))
        mxd = float(np.nanmax(diff))
        rmse = float(np.sqrt(np.nanmean((a - b) ** 2)))
        if np.nanstd(a) > 0 and np.nanstd(b) > 0:
            r = float(np.corrcoef(a, b)[0, 1])
        else:
            r = 1.0 if mxd == 0.0 else float("nan")
        per_col[col] = {
            "max_abs_diff": mxd,
            "mean_abs_diff": mad,
            "rmse": rmse,
            "pearson_r": r,
            "nan_cpu": nan_a,
            "nan_gpu": nan_b,
        }
        if col in base_cols and mxd > max_abs_base:
            max_abs_base = mxd
            max_abs_base_col = col
        if col in pct_cols and mxd > max_abs_pct:
            max_abs_pct = mxd
            max_abs_pct_col = col
        if not math.isnan(r) and r < min_pearson:
            min_pearson = r
            min_pearson_col = col

    # Check classification agreement at 0.5 threshold for [0,1] tasks
    from admet_ai.admet_info import get_admet_info

    info = get_admet_info()
    clf_cols = info.loc[info["task_type"] == "classification", "id"].tolist()
    clf_flips = {}
    total_flips = 0
    for col in clf_cols:
        if col in df_cpu.columns:
            flips = int(((df_cpu[col] >= 0.5) != (df_gpu[col] >= 0.5)).sum())
            if flips > 0:
                clf_flips[col] = flips
            total_flips += flips

    # Collect all timing JSONs
    timings = {}
    for p in sorted(EXP.glob("admet_pilot_1024_*_timing.json")):
        d = json.loads(p.read_text(encoding="utf-8"))
        timings[d["tag"]] = d

    top_diffs = sorted(
        [(col, per_col[col]["max_abs_diff"], per_col[col]["mean_abs_diff"], per_col[col]["pearson_r"]) for col in base_cols],
        key=lambda x: x[1],
        reverse=True,
    )[:10]

    summary = {
        "sample_input": str(SAMPLE_INPUT),
        "sample_n": len(df_cpu),
        "compared_runs": {"cpu": cpu_tag, "gpu": gpu_tag},
        "total_output_columns": len(pred_cols),
        "base_property_columns": len(base_cols),
        "drugbank_percentile_columns": len(pct_cols),
        "numerical_comparison": {
            "max_abs_diff_base_properties": max_abs_base,
            "max_abs_diff_base_column": max_abs_base_col,
            "max_abs_diff_percentiles": max_abs_pct,
            "max_abs_diff_percentile_column": max_abs_pct_col,
            "min_pearson_r_across_all_columns": min_pearson,
            "min_pearson_r_column": min_pearson_col,
            "classification_threshold_0.5_flips_total": total_flips,
            "classification_flips_by_column": clf_flips,
            "top_10_base_property_max_abs_diffs": [
                {"column": c, "max_abs_diff": mx, "mean_abs_diff": md, "pearson_r": r}
                for c, mx, md, r in top_diffs
            ],
        },
        "timings": timings,
    }
    SUMMARY_JSON.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--run", action="store_true")
    parser.add_argument("--compare", action="store_true")
    parser.add_argument("--tag", type=str, default="run")
    parser.add_argument("--num-workers", type=int, default=None)
    parser.add_argument("--no-drugbank", action="store_true")
    parser.add_argument("--batch-size", type=int, default=64)
    parser.add_argument("--save-tsv", action="store_true")
    parser.add_argument("--cpu-tag", type=str, default="cpu")
    parser.add_argument("--gpu-tag", type=str, default="gpu")
    args = parser.parse_args()

    if args.prepare:
        prepare_sample()
    if args.run:
        run_benchmark(
            tag=args.tag,
            num_workers=args.num_workers,
            include_drugbank=not args.no_drugbank,
            batch_size=args.batch_size,
            save_tsv=args.save_tsv,
        )
    if args.compare:
        compare_runs(cpu_tag=args.cpu_tag, gpu_tag=args.gpu_tag)


if __name__ == "__main__":
    main()
