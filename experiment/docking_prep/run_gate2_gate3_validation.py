"""Run Gate 2 (6 clinical BACE1 inhibitors cross-docking),
Gate 3A (Selection Set 120 config & score selection + GPU parallel scaling benchmark),
and Gate 3B (Frozen Held-out Lockbox Validation 120),
preserving per-instance, per-stereoisomer, and per-compound results.
"""
from __future__ import annotations

import json
import subprocess
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from scipy.stats import spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score

rdBase.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[2]
EXP = ROOT / "experiment"
PREP = EXP / "docking_prep"
G2_DIR = PREP / "gate2_clinical"
G3_DIR = PREP / "gate3_controls"
G3_RES = PREP / "gate3_results"

SEED = 20261213


def get_asp_coords(pdb_path: Path) -> dict[str, np.ndarray]:
    coords = {"ASP93": [], "ASP289": []}
    for line in pdb_path.read_text(encoding="utf-8").splitlines():
        if line.startswith("ATOM"):
            res = line[17:20].strip()
            resnum = int(line[22:26])
            aname = line[12:16].strip()
            if res == "ASP" and resnum == 93 and aname in ("OD1", "OD2"):
                coords["ASP93"].append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            elif res == "ASP" and resnum == 289 and aname in ("OD1", "OD2"):
                coords["ASP289"].append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return {k: np.array(v, dtype=float) for k, v in coords.items()}


def min_polar_dist(mol: Chem.Mol, target_coords: np.ndarray) -> float:
    conf = mol.GetConformer()
    pts = []
    for a in mol.GetAtoms():
        if a.GetAtomicNum() in (7, 8):
            p = conf.GetAtomPosition(a.GetIdx())
            pts.append([p.x, p.y, p.z])
    if not pts:
        return float("nan")
    pts_arr = np.array(pts, dtype=float)
    d = np.linalg.norm(pts_arr[:, None, :] - target_coords[None, :, :], axis=2)
    return float(d.min())


def run_docker_gnina(
    receptor_rel: str,
    autobox_rel: str,
    ligand_rel: str,
    out_sdf_rel: str,
    out_meta_rel: str,
    cnn: str = "default",
    autobox_add: float = 4.0,
    exhaustiveness: int = 8,
    num_modes: int = 9,
    cnn_scoring: str = "rescore",
    workers: int = 4,
    cpu_per_worker: int = 0,
    force: bool = False,
) -> dict[str, Any]:
    out_sdf = PREP / out_sdf_rel
    out_meta = PREP / out_meta_rel
    if not force and out_sdf.exists() and out_meta.exists() and out_sdf.stat().st_size > 0:
        print(f"[SKIP existing] {out_sdf_rel}", flush=True)
        return json.loads(out_meta.read_text(encoding="utf-8"))

    cmd = [
        "docker", "run", "--rm", "--gpus", "all",
        "-v", f"{PREP}:/work",
        "gnina/gnina:v1.3.3",
        "python3", "/work/docker_parallel_gnina.py",
        "--receptor", f"/work/{receptor_rel}",
        "--autobox_ligand", f"/work/{autobox_rel}",
        "--ligand_sdf", f"/work/{ligand_rel}",
        "--out_sdf", f"/work/{out_sdf_rel}",
        "--out_meta", f"/work/{out_meta_rel}",
        "--cnn", cnn,
        "--autobox_add", str(autobox_add),
        "--exhaustiveness", str(exhaustiveness),
        "--num_modes", str(num_modes),
        "--cnn_scoring", cnn_scoring,
        "--seed", str(SEED),
        "--workers", str(workers),
        "--cpu_per_worker", str(cpu_per_worker),
    ]
    print(f"[RUN GNINA] {out_sdf_rel} (cnn={cnn}, workers={workers}, add={autobox_add})", flush=True)
    t0 = time.perf_counter()
    res = subprocess.run(cmd, capture_output=True, text=True)
    wall_incl = round(time.perf_counter() - t0, 2)
    if res.returncode != 0:
        raise RuntimeError(f"GNINA run failed ({out_sdf_rel}):\nSTDOUT:\n{res.stdout[-2000:]}\nSTDERR:\n{res.stderr[-2000:]}")
    meta = json.loads(out_meta.read_text(encoding="utf-8"))
    meta["wall_seconds_incl_docker"] = wall_incl
    out_meta.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(
        f"  -> done in {meta['wall_seconds']}s (incl docker {wall_incl}s), "
        f"{meta['sec_per_instance']} s/inst, peak VRAM {meta['gpu_stats'].get('peak_vram_mib')} MiB",
        flush=True,
    )
    return meta


def parse_docked_sdf(
    docked_sdf: Path,
    receptor_pdb: Path,
    manifest_tsv: Path,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Parse multi-pose GNINA output SDF and return:
    (per_instance_df, per_isomer_df, per_compound_df).
    """
    asp = get_asp_coords(receptor_pdb)
    manifest = pd.read_csv(manifest_tsv, sep="\t")

    poses_by_inst: dict[str, list[dict[str, Any]]] = {}
    suppl = Chem.SDMolSupplier(str(docked_sdf), removeHs=False, sanitize=False)
    for mol in suppl:
        if mol is None:
            continue
        inst_id = mol.GetProp("_Name").strip()
        if not inst_id:
            continue
        rec = {
            "instance_id": inst_id,
            "CNNscore": float(mol.GetProp("CNNscore")),
            "CNNaffinity": float(mol.GetProp("CNNaffinity")),
            "CNN_VS": float(mol.GetProp("CNN_VS")),
            "minimizedAffinity": float(mol.GetProp("minimizedAffinity")),
            "CNNaffinity_variance": float(mol.GetProp("CNNaffinity_variance")) if mol.HasProp("CNNaffinity_variance") else float("nan"),
            "min_polar_dist_ASP93_A": min_polar_dist(mol, asp["ASP93"]),
            "min_polar_dist_ASP289_A": min_polar_dist(mol, asp["ASP289"]),
        }
        poses_by_inst.setdefault(inst_id, []).append(rec)

    inst_rows = []
    for mrow in manifest.to_dict(orient="records"):
        inst_id = str(mrow["instance_id"])
        plist = poses_by_inst.get(inst_id, [])
        if not plist:
            inst_rows.append({
                **mrow,
                "n_poses": 0,
                "top1_CNNscore": np.nan,
                "top1_CNNaffinity": np.nan,
                "top1_CNN_VS": np.nan,
                "top1_minimizedAffinity": np.nan,
                "top1_Vina_neg": np.nan,
                "top1_ASP93_dist_A": np.nan,
                "top1_ASP289_dist_A": np.nan,
                "best_CNN_VS": np.nan,
                "best_CNNaffinity": np.nan,
                "best_CNNscore": np.nan,
                "best_Vina_neg": np.nan,
                "best_minimizedAffinity": np.nan,
            })
            continue
        # GNINA ranks poses by CNNscore (highest first) when --cnn_scoring rescore
        plist_sorted = sorted(plist, key=lambda x: x["CNNscore"], reverse=True)
        top1 = plist_sorted[0]
        best_vs_pose = max(plist, key=lambda x: x["CNN_VS"])
        best_aff_pose = max(plist, key=lambda x: x["CNNaffinity"])
        best_vina_pose = min(plist, key=lambda x: x["minimizedAffinity"])
        inst_rows.append({
            **mrow,
            "n_poses": len(plist),
            "top1_CNNscore": round(top1["CNNscore"], 4),
            "top1_CNNaffinity": round(top1["CNNaffinity"], 4),
            "top1_CNN_VS": round(top1["CNN_VS"], 4),
            "top1_minimizedAffinity": round(top1["minimizedAffinity"], 3),
            "top1_Vina_neg": round(-top1["minimizedAffinity"], 3),
            "top1_ASP93_dist_A": round(top1["min_polar_dist_ASP93_A"], 2),
            "top1_ASP289_dist_A": round(top1["min_polar_dist_ASP289_A"], 2),
            "best_CNN_VS": round(best_vs_pose["CNN_VS"], 4),
            "best_CNNaffinity": round(best_aff_pose["CNNaffinity"], 4),
            "best_CNNscore": round(top1["CNNscore"], 4),
            "best_Vina_neg": round(-best_vina_pose["minimizedAffinity"], 3),
            "best_minimizedAffinity": round(best_vina_pose["minimizedAffinity"], 3),
        })

    per_inst = pd.DataFrame(inst_rows)

    # Aggregate to per-stereoisomer (across ring-pucker conformers)
    iso_rows = []
    for iso_id, grp in per_inst.groupby("isomer_id", sort=False):
        valid = grp.dropna(subset=["top1_CNN_VS"])
        first = grp.iloc[0]
        if valid.empty:
            iso_rows.append({
                "compound_id": first["compound_id"],
                "isomer_id": iso_id,
                "n_isomers_for_compound": int(first["n_isomers_for_compound"]),
                "n_conformers": int(len(grp)),
                "formal_charge_pH5": int(first["formal_charge_pH5"]),
                "isomer_smiles_neutral": first["isomer_smiles_neutral"],
                "isomer_smiles_pH5": first["isomer_smiles_pH5"],
                "best_conformer_instance_id": "",
                "CNN_VS": np.nan,
                "CNNaffinity": np.nan,
                "CNNscore": np.nan,
                "Vina_neg": np.nan,
                "minimizedAffinity": np.nan,
                "ASP93_dist_A": np.nan,
                "ASP289_dist_A": np.nan,
            })
            continue
        best_row = valid.loc[valid["top1_CNN_VS"].idxmax()]
        iso_rows.append({
            "compound_id": first["compound_id"],
            "isomer_id": iso_id,
            "n_isomers_for_compound": int(first["n_isomers_for_compound"]),
            "n_conformers": int(len(grp)),
            "formal_charge_pH5": int(first["formal_charge_pH5"]),
            "isomer_smiles_neutral": first["isomer_smiles_neutral"],
            "isomer_smiles_pH5": first["isomer_smiles_pH5"],
            "best_conformer_instance_id": best_row["instance_id"],
            "CNN_VS": float(valid["top1_CNN_VS"].max()),
            "CNNaffinity": float(valid["top1_CNNaffinity"].max()),
            "CNNscore": float(valid["top1_CNNscore"].max()),
            "Vina_neg": float(valid["best_Vina_neg"].max()),
            "minimizedAffinity": float(valid["best_minimizedAffinity"].min()),
            "ASP93_dist_A": float(best_row["top1_ASP93_dist_A"]),
            "ASP289_dist_A": float(best_row["top1_ASP289_dist_A"]),
        })
    per_iso = pd.DataFrame(iso_rows)

    # Aggregate to per-compound (across stereoisomers)
    cmp_rows = []
    for cid, grp in per_iso.groupby("compound_id", sort=False):
        valid = grp.dropna(subset=["CNN_VS"])
        if valid.empty:
            cmp_rows.append({
                "compound_id": cid,
                "n_isomers": int(len(grp)),
                "winning_isomer_id": "",
                "winning_instance_id": "",
                "CNN_VS": np.nan,
                "CNNaffinity": np.nan,
                "CNNscore": np.nan,
                "Vina_neg": np.nan,
                "minimizedAffinity": np.nan,
                "ASP93_dist_A": np.nan,
                "ASP289_dist_A": np.nan,
                "isomer_CNN_VS_spread": np.nan,
            })
            continue
        best_row = valid.loc[valid["CNN_VS"].idxmax()]
        spread = float(valid["CNN_VS"].max() - valid["CNN_VS"].min()) if len(valid) > 1 else 0.0
        cmp_rows.append({
            "compound_id": cid,
            "n_isomers": int(len(grp)),
            "winning_isomer_id": best_row["isomer_id"],
            "winning_instance_id": best_row["best_conformer_instance_id"],
            "CNN_VS": float(valid["CNN_VS"].max()),
            "CNNaffinity": float(valid["CNNaffinity"].max()),
            "CNNscore": float(valid["CNNscore"].max()),
            "Vina_neg": float(valid["Vina_neg"].max()),
            "minimizedAffinity": float(valid["minimizedAffinity"].min()),
            "ASP93_dist_A": float(best_row["ASP93_dist_A"]),
            "ASP289_dist_A": float(best_row["ASP289_dist_A"]),
            "isomer_CNN_VS_spread": round(spread, 4),
        })
    per_cmp = pd.DataFrame(cmp_rows)
    return per_inst, per_iso, per_cmp


def calc_ef(y_true: np.ndarray, scores: np.ndarray, frac: float) -> tuple[float, float, int, int]:
    """Return (EF, hit_rate, hits_in_top_k, k)."""
    n = len(y_true)
    p = int(y_true.sum())
    k = max(1, int(np.ceil(n * frac)))
    order = np.argsort(-scores, kind="mergesort")
    hits = int(y_true[order[:k]].sum())
    hit_rate = hits / k
    base_rate = p / n
    ef = hit_rate / base_rate if base_rate > 0 else float("nan")
    return float(ef), float(hit_rate), hits, k


def evaluate_metrics(df: pd.DataFrame, score_col: str, n_boot: int = 1000, seed: int = SEED) -> dict[str, Any]:
    sub = df.dropna(subset=[score_col]).copy()
    y = sub["label"].to_numpy(dtype=int)
    s = sub[score_col].to_numpy(dtype=float)
    pic50 = sub["pic50"].to_numpy(dtype=float)

    roc = float(roc_auc_score(y, s))
    pr = float(average_precision_score(y, s))
    rho, pval = spearmanr(s, pic50)

    efs = {}
    for pct in (1, 5, 10, 20):
        ef, hr, hits, k = calc_ef(y, s, pct / 100.0)
        efs[f"EF{pct}pct"] = {
            "ef": round(ef, 3),
            "hit_rate": round(hr, 3),
            "hits": hits,
            "top_k": k,
        }

    # Scaffold-cluster bootstrap 95% CI
    rng = np.random.default_rng(seed)
    scafs = sub["murcko_scaffold"].unique()
    scaf_to_idx = {sc: np.where(sub["murcko_scaffold"].to_numpy() == sc)[0] for sc in scafs}
    boot_roc, boot_pr, boot_ef10, boot_ef20 = [], [], [], []
    for _ in range(n_boot):
        chosen = rng.choice(scafs, size=len(scafs), replace=True)
        idx = np.concatenate([scaf_to_idx[sc] for sc in chosen])
        yb = y[idx]
        if yb.sum() == 0 or yb.sum() == len(yb):
            continue
        sb = s[idx]
        boot_roc.append(float(roc_auc_score(yb, sb)))
        boot_pr.append(float(average_precision_score(yb, sb)))
        boot_ef10.append(calc_ef(yb, sb, 0.10)[0])
        boot_ef20.append(calc_ef(yb, sb, 0.20)[0])

    def ci95(arr: list[float]) -> list[float]:
        lo, hi = np.percentile(arr, [2.5, 97.5])
        return [round(float(lo), 4), round(float(hi), 4)]

    act_med = float(np.median(s[y == 1]))
    inact_med = float(np.median(s[y == 0]))
    return {
        "n_evaluated": int(len(sub)),
        "roc_auc": round(roc, 4),
        "roc_auc_ci95": ci95(boot_roc),
        "pr_auc": round(pr, 4),
        "pr_auc_ci95": ci95(boot_pr),
        "ef10_ci95": ci95(boot_ef10),
        "ef20_ci95": ci95(boot_ef20),
        "theoretical_max_ef": round(float(len(y) / y.sum()), 3),
        "enrichment": efs,
        "spearman_pic50": round(float(rho), 4),
        "spearman_p": float(f"{pval:.3e}"),
        "active_median": round(act_med, 4),
        "inactive_median": round(inact_med, 4),
    }


def run_benchmark_scaling(sel_sdf_path: Path) -> list[dict[str, Any]]:
    """Measure exact GPU worker scaling (1, 2, 4 workers) on a 40-instance slice of Selection Set."""
    bench_dir = G3_RES / "gpu_scaling_bench"
    bench_dir.mkdir(parents=True, exist_ok=True)
    slice_sdf = bench_dir / "bench_40_instances.sdf"
    if not slice_sdf.exists():
        text = sel_sdf_path.read_text(encoding="utf-8")
        blocks = [b for b in text.split("$$$$") if b.strip()][:40]
        cleaned = []
        for b in blocks:
            b2 = b[2:] if b.startswith("\r\n") else (b[1:] if b.startswith("\n") else b)
            if not b2.endswith("\n"):
                b2 += "\n"
            cleaned.append(b2 + "$$$$\n")
        slice_sdf.write_text("".join(cleaned), encoding="utf-8")

    results = []
    for workers, cpu_w in [(1, 8), (2, 8), (4, 6), (6, 4)]:
        meta = run_docker_gnina(
            receptor_rel="receptors/5HU1_ASP93H_ASP289m.pdb",
            autobox_rel="native_ligands/5HU1_66F_native.sdf",
            ligand_rel="gate3_results/gpu_scaling_bench/bench_40_instances.sdf",
            out_sdf_rel=f"gate3_results/gpu_scaling_bench/docked_w{workers}.sdf",
            out_meta_rel=f"gate3_results/gpu_scaling_bench/timing_w{workers}.json",
            cnn="default",
            autobox_add=4.0,
            workers=workers,
            cpu_per_worker=cpu_w,
        )
        results.append(meta)
    return results


def estimate_tier1_instances() -> dict[str, Any]:
    """Read-only scan of the 4,367 Tier 1 SMILES to compute exact stereoisomer counts
    and saturated-ring prevalence for accurate Tier 1 runtime projection (NO docking!)."""
    from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions

    t1 = pd.read_csv(EXP / "bace_admet_tier1_candidates.tsv.gz", sep="\t", usecols=["chembl_id", "canonical_smiles"])
    n_compounds = len(t1)
    total_isos = 0
    isos_with_sat_ring = 0
    multi_iso_compounds = 0
    opts = StereoEnumerationOptions(tryEmbedding=False, onlyUnassigned=True, unique=True, maxIsomers=4, rand=SEED)
    for smi in t1["canonical_smiles"].tolist():
        m = Chem.MolFromSmiles(smi)
        isos = list(EnumerateStereoisomers(m, options=opts))
        n_iso = max(1, len(isos))
        total_isos += n_iso
        if n_iso > 1:
            multi_iso_compounds += 1
        has_sat = any(a.IsInRing() and not a.GetIsAromatic() for a in m.GetAtoms())
        if has_sat:
            isos_with_sat_ring += n_iso
    return {
        "tier1_compounds": int(n_compounds),
        "tier1_stereoisomers_max4": int(total_isos),
        "tier1_multi_isomer_compounds": int(multi_iso_compounds),
        "tier1_stereoisomers_with_saturated_ring": int(isos_with_sat_ring),
        "tier1_mean_isomers_per_compound": round(total_isos / n_compounds, 3),
    }


def main() -> None:
    G3_RES.mkdir(parents=True, exist_ok=True)
    summary: dict[str, Any] = {}

    # =========================================================================
    # GATE 2: 6 Clinical BACE1 Inhibitors Cross-docking (5HU1 & 4DJV)
    # =========================================================================
    clin_df = pd.read_csv(G2_DIR / "clinical_controls.tsv", sep="\t")
    g2_summary: dict[str, Any] = {}
    for tag, rec_rel, box_rel in [
        ("5HU1_ASP93H_ASP289m_default", "receptors/5HU1_ASP93H_ASP289m.pdb", "native_ligands/5HU1_66F_native.sdf"),
        ("5HU1_ASP93m_ASP289H_default", "receptors/5HU1_ASP93m_ASP289H.pdb", "native_ligands/5HU1_66F_native.sdf"),
        ("4DJV_ASP93H_ASP289m_default", "receptors/4DJV_aligned_ASP93H_ASP289m.pdb", "native_ligands/4DJV_0KM_aligned_native.sdf"),
    ]:
        meta = run_docker_gnina(
            receptor_rel=rec_rel,
            autobox_rel=box_rel,
            ligand_rel="gate2_clinical/clinical_controls_pH5.sdf",
            out_sdf_rel=f"gate2_clinical/docked_{tag}.sdf",
            out_meta_rel=f"gate2_clinical/docked_{tag}_timing.json",
            cnn="default",
            autobox_add=4.0,
            workers=2,
        )
        per_inst, per_iso, per_cmp = parse_docked_sdf(
            G2_DIR / f"docked_{tag}.sdf",
            PREP / rec_rel,
            G2_DIR / "clinical_controls_instances.tsv",
        )
        per_cmp = clin_df.merge(per_cmp, left_on="drug_name", right_on="compound_id", how="left")
        per_inst.to_csv(G2_DIR / f"results_{tag}_per_instance.tsv", sep="\t", index=False, lineterminator="\n")
        per_iso.to_csv(G2_DIR / f"results_{tag}_per_isomer.tsv", sep="\t", index=False, lineterminator="\n")
        per_cmp.to_csv(G2_DIR / f"results_{tag}_per_drug.tsv", sep="\t", index=False, lineterminator="\n")
        g2_summary[tag] = {
            "timing": meta,
            "drugs": per_cmp[
                ["drug_name", "chembl_id", "clinical_phase", "CNN_VS", "CNNaffinity", "CNNscore", "minimizedAffinity", "ASP93_dist_A", "ASP289_dist_A"]
            ].to_dict(orient="records"),
            "n_asp_contact_le_3_5A": int(((per_cmp["ASP93_dist_A"] <= 3.5) | (per_cmp["ASP289_dist_A"] <= 3.5)).sum()),
            "n_dual_asp_contact_le_3_5A": int(((per_cmp["ASP93_dist_A"] <= 3.5) & (per_cmp["ASP289_dist_A"] <= 3.5)).sum()),
        }
    summary["gate2_clinical"] = g2_summary

    # =========================================================================
    # GPU SCALING BENCHMARK (1 vs 2 vs 4 parallel workers on RTX 4060)
    # =========================================================================
    bench_res = run_benchmark_scaling(G3_DIR / "selection_set_120_pH5.sdf")
    summary["gpu_scaling_benchmark_40_instances"] = bench_res
    # Pick fastest worker count from benchmark (usually 4)
    best_w_entry = min(bench_res, key=lambda x: x["wall_seconds"])
    opt_workers = int(best_w_entry["workers"])
    opt_cpu = int(best_w_entry["cpu_per_worker"])
    print(f"[GPU BENCHMARK] Optimal workers={opt_workers} (cpu/w={opt_cpu}), {best_w_entry['sec_per_instance']} s/inst", flush=True)

    # =========================================================================
    # GATE 3A: SELECTION SET (120 compounds: 60 active / 60 inactive)
    # Config & Score Selection WITHOUT touching Held-out Lockbox
    # =========================================================================
    sel_df = pd.read_csv(G3_DIR / "selection_set_120.tsv", sep="\t")
    sel_configs = [
        ("5HU1_ASP93H_default", "receptors/5HU1_ASP93H_ASP289m.pdb", "native_ligands/5HU1_66F_native.sdf", "default", 4.0),
        ("5HU1_ASP93H_fast", "receptors/5HU1_ASP93H_ASP289m.pdb", "native_ligands/5HU1_66F_native.sdf", "fast", 4.0),
        ("5HU1_ASP289H_default", "receptors/5HU1_ASP93m_ASP289H.pdb", "native_ligands/5HU1_66F_native.sdf", "default", 4.0),
        ("4DJV_ASP93H_default", "receptors/4DJV_aligned_ASP93H_ASP289m.pdb", "native_ligands/4DJV_0KM_aligned_native.sdf", "default", 4.0),
    ]

    sel_results: dict[str, Any] = {}
    sel_cmp_dfs: dict[str, pd.DataFrame] = {}
    sel_iso_dfs: dict[str, pd.DataFrame] = {}

    for cfg_name, rec_rel, box_rel, cnn, add_val in sel_configs:
        meta = run_docker_gnina(
            receptor_rel=rec_rel,
            autobox_rel=box_rel,
            ligand_rel="gate3_controls/selection_set_120_pH5.sdf",
            out_sdf_rel=f"gate3_results/sel_{cfg_name}.sdf",
            out_meta_rel=f"gate3_results/sel_{cfg_name}_timing.json",
            cnn=cnn,
            autobox_add=add_val,
            workers=opt_workers,
            cpu_per_worker=opt_cpu,
        )
        per_inst, per_iso, per_cmp = parse_docked_sdf(
            G3_RES / f"sel_{cfg_name}.sdf",
            PREP / rec_rel,
            G3_DIR / "selection_set_120_instances.tsv",
        )
        per_cmp_full = sel_df.merge(per_cmp, left_on="chembl_id", right_on="compound_id", how="left")
        per_iso_full = per_iso.merge(sel_df[["chembl_id", "label", "pic50", "murcko_scaffold"]], left_on="compound_id", right_on="chembl_id", how="left")

        per_inst.to_csv(G3_RES / f"sel_{cfg_name}_per_instance.tsv", sep="\t", index=False, lineterminator="\n")
        per_iso_full.to_csv(G3_RES / f"sel_{cfg_name}_per_isomer.tsv", sep="\t", index=False, lineterminator="\n")
        per_cmp_full.to_csv(G3_RES / f"sel_{cfg_name}_per_compound.tsv", sep="\t", index=False, lineterminator="\n")

        sel_cmp_dfs[cfg_name] = per_cmp_full
        sel_iso_dfs[cfg_name] = per_iso_full

        metrics = {sc: evaluate_metrics(per_cmp_full, sc) for sc in ("CNN_VS", "CNNaffinity", "CNNscore", "Vina_neg")}
        sel_results[cfg_name] = {
            "timing": meta,
            "metrics": metrics,
        }

    # Evaluate 2-state Ensemble (max(5HU1_ASP93H_default, 4DJV_ASP93H_default)) on Selection Set
    df_5h = sel_cmp_dfs["5HU1_ASP93H_default"].set_index("chembl_id")
    df_4d = sel_cmp_dfs["4DJV_ASP93H_default"].set_index("chembl_id")
    ens_sel = df_5h[["parent_smiles", "label", "pic50", "mw", "logp", "tpsa", "hbd", "murcko_scaffold"]].copy()
    for sc in ("CNN_VS", "CNNaffinity", "CNNscore", "Vina_neg"):
        ens_sel[sc] = np.maximum(df_5h[sc].to_numpy(dtype=float), df_4d[sc].to_numpy(dtype=float))
    ens_sel["winning_receptor"] = np.where(df_5h["CNN_VS"] >= df_4d["CNN_VS"], "5HU1", "4DJV")
    ens_sel = ens_sel.reset_index()
    ens_sel.to_csv(G3_RES / "sel_ENSEMBLE_5HU1_4DJV_default_per_compound.tsv", sep="\t", index=False, lineterminator="\n")
    sel_results["ENSEMBLE_5HU1_4DJV_default"] = {
        "timing": {
            "wall_seconds": round(
                sel_results["5HU1_ASP93H_default"]["timing"]["wall_seconds"]
                + sel_results["4DJV_ASP93H_default"]["timing"]["wall_seconds"],
                2,
            ),
            "note": "Sum of 5HU1_ASP93H_default + 4DJV_ASP93H_default",
        },
        "metrics": {sc: evaluate_metrics(ens_sel, sc) for sc in ("CNN_VS", "CNNaffinity", "CNNscore", "Vina_neg")},
    }
    summary["gate3A_selection_set"] = sel_results

    # Select winning single-receptor config & winning score metric purely on Selection Set ROC-AUC (tie-break PR-AUC)
    best_single_cfg = None
    best_single_score = None
    best_key = (-1.0, -1.0)
    for cfg_name in ("5HU1_ASP93H_default", "5HU1_ASP93H_fast", "5HU1_ASP289H_default", "4DJV_ASP93H_default"):
        for sc in ("CNN_VS", "CNNaffinity", "CNNscore", "Vina_neg"):
            m = sel_results[cfg_name]["metrics"][sc]
            key = (m["roc_auc"], m["pr_auc"])
            if key > best_key:
                best_key = key
                best_single_cfg = cfg_name
                best_single_score = sc

    # Also check if Ensemble beats single best by >= 0.015 ROC-AUC on Selection Set
    ens_best_score = max(
        ("CNN_VS", "CNNaffinity", "CNNscore", "Vina_neg"),
        key=lambda sc: (sel_results["ENSEMBLE_5HU1_4DJV_default"]["metrics"][sc]["roc_auc"],
                        sel_results["ENSEMBLE_5HU1_4DJV_default"]["metrics"][sc]["pr_auc"]),
    )
    ens_roc = sel_results["ENSEMBLE_5HU1_4DJV_default"]["metrics"][ens_best_score]["roc_auc"]
    single_roc = best_key[0]
    use_ensemble_primary = (ens_roc - single_roc) >= 0.015

    selection_decision = {
        "best_single_config": best_single_cfg,
        "best_single_score": best_single_score,
        "best_single_selection_roc_auc": single_roc,
        "best_single_selection_pr_auc": best_key[1],
        "ensemble_best_score": ens_best_score,
        "ensemble_selection_roc_auc": ens_roc,
        "ensemble_gain_roc_auc": round(ens_roc - single_roc, 4),
        "primary_frozen_protocol": "ENSEMBLE_5HU1_4DJV_default" if use_ensemble_primary else best_single_cfg,
        "primary_frozen_score": ens_best_score if use_ensemble_primary else best_single_score,
        "decision_rule": "Freeze best single-receptor config & metric on Selection Set; promote 2-state Ensemble (5HU1+4DJV) to primary only if Selection ROC-AUC improves by >= 0.015.",
    }
    summary["gate3A_selection_decision"] = selection_decision
    print("[SELECTION DECISION]", json.dumps(selection_decision, indent=2), flush=True)

    # =========================================================================
    # GATE 3B: FROZEN HELD-OUT LOCKBOX VALIDATION (120 compounds, 0 scaffold overlap)
    # =========================================================================
    val_df = pd.read_csv(G3_DIR / "validation_lockbox_120.tsv", sep="\t")
    cfg_lookup = {c[0]: c for c in sel_configs}

    # Always run the frozen winning single-receptor config on Lockbox ONCE.
    # If Ensemble was promoted (or to evaluate pre-specified secondary 4DJV/5HU1 receptor cleanly), run both 5HU1 & 4DJV if needed.
    val_to_run = [best_single_cfg]
    if use_ensemble_primary:
        val_to_run = ["5HU1_ASP93H_default", "4DJV_ASP93H_default"]
    elif best_single_cfg == "5HU1_ASP93H_default":
        # Pre-specified secondary comparison: also evaluate 4DJV_ASP93H_default for transparent 2-state ensemble check
        val_to_run = ["5HU1_ASP93H_default", "4DJV_ASP93H_default"]
    elif best_single_cfg == "4DJV_ASP93H_default":
        val_to_run = ["4DJV_ASP93H_default", "5HU1_ASP93H_default"]
    else:
        val_to_run = [best_single_cfg]

    val_results: dict[str, Any] = {}
    val_cmp_dfs: dict[str, pd.DataFrame] = {}

    for cfg_name in val_to_run:
        _, rec_rel, box_rel, cnn, add_val = cfg_lookup[cfg_name]
        meta = run_docker_gnina(
            receptor_rel=rec_rel,
            autobox_rel=box_rel,
            ligand_rel="gate3_controls/validation_lockbox_120_pH5.sdf",
            out_sdf_rel=f"gate3_results/val_lockbox_{cfg_name}.sdf",
            out_meta_rel=f"gate3_results/val_lockbox_{cfg_name}_timing.json",
            cnn=cnn,
            autobox_add=add_val,
            workers=opt_workers,
            cpu_per_worker=opt_cpu,
        )
        per_inst, per_iso, per_cmp = parse_docked_sdf(
            G3_RES / f"val_lockbox_{cfg_name}.sdf",
            PREP / rec_rel,
            G3_DIR / "validation_lockbox_120_instances.tsv",
        )
        per_cmp_full = val_df.merge(per_cmp, left_on="chembl_id", right_on="compound_id", how="left")
        per_iso_full = per_iso.merge(val_df[["chembl_id", "label", "pic50", "murcko_scaffold"]], left_on="compound_id", right_on="chembl_id", how="left")

        per_inst.to_csv(G3_RES / f"val_lockbox_{cfg_name}_per_instance.tsv", sep="\t", index=False, lineterminator="\n")
        per_iso_full.to_csv(G3_RES / f"val_lockbox_{cfg_name}_per_isomer.tsv", sep="\t", index=False, lineterminator="\n")
        per_cmp_full.to_csv(G3_RES / f"val_lockbox_{cfg_name}_per_compound.tsv", sep="\t", index=False, lineterminator="\n")

        val_cmp_dfs[cfg_name] = per_cmp_full
        val_results[cfg_name] = {
            "timing": meta,
            "metrics": {sc: evaluate_metrics(per_cmp_full, sc) for sc in ("CNN_VS", "CNNaffinity", "CNNscore", "Vina_neg")},
        }

    if "5HU1_ASP93H_default" in val_cmp_dfs and "4DJV_ASP93H_default" in val_cmp_dfs:
        v5 = val_cmp_dfs["5HU1_ASP93H_default"].set_index("chembl_id")
        v4 = val_cmp_dfs["4DJV_ASP93H_default"].set_index("chembl_id")
        ens_val = v5[["parent_smiles", "label", "pic50", "mw", "logp", "tpsa", "hbd", "murcko_scaffold"]].copy()
        for sc in ("CNN_VS", "CNNaffinity", "CNNscore", "Vina_neg"):
            ens_val[sc] = np.maximum(v5[sc].to_numpy(dtype=float), v4[sc].to_numpy(dtype=float))
        ens_val["winning_receptor"] = np.where(v5["CNN_VS"] >= v4["CNN_VS"], "5HU1", "4DJV")
        ens_val = ens_val.reset_index()
        ens_val.to_csv(G3_RES / "val_lockbox_ENSEMBLE_5HU1_4DJV_default_per_compound.tsv", sep="\t", index=False, lineterminator="\n")
        val_results["ENSEMBLE_5HU1_4DJV_default"] = {
            "timing": {
                "wall_seconds": round(
                    val_results["5HU1_ASP93H_default"]["timing"]["wall_seconds"]
                    + val_results["4DJV_ASP93H_default"]["timing"]["wall_seconds"],
                    2,
                ),
            },
            "metrics": {sc: evaluate_metrics(ens_val, sc) for sc in ("CNN_VS", "CNNaffinity", "CNNscore", "Vina_neg")},
        }

    summary["gate3B_validation_lockbox"] = val_results

    # =========================================================================
    # TIER 1 (4,367) EXACT EXPANSION & GPU RUNTIME PROJECTION (NO DOCKING!)
    # =========================================================================
    t1_scan = estimate_tier1_instances()
    curation_meta = json.loads((G3_DIR / "gate2_gate3_curation_summary.json").read_text(encoding="utf-8"))
    # Observed ring-pucker expansion per stereoisomer in Gate 3
    g3_isos = curation_meta["gate3_selection_set"]["n_stereoisomers"] + curation_meta["gate3_validation_lockbox"]["n_stereoisomers"]
    g3_insts = curation_meta["gate3_selection_set"]["n_docking_instances"] + curation_meta["gate3_validation_lockbox"]["n_docking_instances"]
    pucker_factor = g3_insts / g3_isos
    est_t1_instances_obs = int(round(t1_scan["tier1_stereoisomers_max4"] * pucker_factor))
    est_t1_instances_upper = int(t1_scan["tier1_stereoisomers_max4"] + t1_scan["tier1_stereoisomers_with_saturated_ring"])

    # Observed sec/instance across Selection + Lockbox for 5HU1_ASP93H_default and fast
    t_5hu1_def = sel_results["5HU1_ASP93H_default"]["timing"]
    t_5hu1_fast = sel_results["5HU1_ASP93H_fast"]["timing"]
    spi_default = t_5hu1_def["sec_per_instance"]
    spi_fast = t_5hu1_fast["sec_per_instance"]

    summary["tier1_runtime_projection_no_docking_run"] = {
        **t1_scan,
        "gate3_observed_pucker_factor_per_isomer": round(pucker_factor, 3),
        "estimated_tier1_instances_from_gate3_factor": est_t1_instances_obs,
        "upper_bound_tier1_instances_if_every_sat_ring_has_2_puckers": est_t1_instances_upper,
        "measured_sec_per_instance_default_gpu": spi_default,
        "measured_sec_per_instance_fast_gpu": spi_fast,
        "projected_hours_single_receptor_default": {
            "expected_obs_pucker": round(est_t1_instances_obs * spi_default / 3600.0, 2),
            "upper_bound_2_puckers": round(est_t1_instances_upper * spi_default / 3600.0, 2),
        },
        "projected_hours_single_receptor_fast": {
            "expected_obs_pucker": round(est_t1_instances_obs * spi_fast / 3600.0, 2),
            "upper_bound_2_puckers": round(est_t1_instances_upper * spi_fast / 3600.0, 2),
        },
        "projected_hours_dual_receptor_5HU1_4DJV_default": {
            "expected_obs_pucker": round(2 * est_t1_instances_obs * spi_default / 3600.0, 2),
            "upper_bound_2_puckers": round(2 * est_t1_instances_upper * spi_default / 3600.0, 2),
        },
        "optimal_gpu_workers": opt_workers,
        "optimal_cpu_per_worker": opt_cpu,
    }

    out_json = G3_RES / "gate2_gate3_validation_summary.json"
    out_json.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n[SAVED] {out_json}", flush=True)


if __name__ == "__main__":
    main()
