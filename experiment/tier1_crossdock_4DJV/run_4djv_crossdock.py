"""Run targeted 4DJV (open-flap) GNINA cross-docking on:
  1) Gate 3 Held-out Lockbox (120 compounds, 337 instances) to validate 4DJV Selection-calibrated thresholds
  2) Deduplicated Option C union (306 compounds = Rescue 125 | Option B 117 | Pareto P3 76; 678 identical instances
     extracted directly from 5HU1 batch input SDFs for 100% controlled comparison)

Then perform full 5HU1 vs 4DJV comparison:
  - Binding scores (CNNaffinity, CNNscore, CNN_VS, minimizedAffinity, LLE_CNN, LE_CNN)
  - 3D in-place heavy-atom pose RMSD & centroid shift in the shared Kabsch coordinate frame
  - Catalytic Asp93/Asp289 contact retention & open-flap rescue
  - Stereoisomer agreement & spread comparison
  - Cohort/intersection breakdown (Option B, Pareto P1/P2/P3, 4DJV Rescue) without arbitrary weights or Top-N cutoffs.
"""
from __future__ import annotations

import gzip
import json
import math
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from scipy.stats import mannwhitneyu, spearmanr

rdBase.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[2]
EXP = ROOT / "experiment"
PREP = EXP / "docking_prep"
DOCK_5H = EXP / "tier1_docking_5HU1_ASP289H"
OUT_DIR = EXP / "tier1_crossdock_4DJV"
BATCH_DIR = OUT_DIR / "batches"

sys.path.insert(0, str(DOCK_5H))
from analyze_tier1_integrated import (
    aggregate_gate3_cnnaff_primary,
    boot_auc_ci,
    eval_binary_rule,
    mol_descriptors,
    pareto_fronts,
)

REC_4DJV_REL = "docking_prep/receptors/4DJV_aligned_ASP93H_ASP289m.pdb"
BOX_4DJV_REL = "docking_prep/native_ligands/4DJV_0KM_aligned_native.sdf"
DOCKER_RUNNER_REL = "docking_prep/docker_parallel_gnina.py"

SEED = 20261213
WORKERS = 6
CPU_PER_WORKER = 4
AUTOBOX_ADD = 4.0
EXHAUSTIVENESS = 8
NUM_MODES = 9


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


def run_gnina_4djv(in_sdf_rel: str, out_sdf_rel: str, out_meta_rel: str) -> dict[str, Any]:
    out_sdf = EXP / out_sdf_rel
    out_meta = EXP / out_meta_rel
    if out_sdf.exists() and out_meta.exists() and out_sdf.stat().st_size > 0:
        print(f"[SKIP existing] {out_sdf_rel}", flush=True)
        return json.loads(out_meta.read_text(encoding="utf-8"))

    out_sdf.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        "docker", "run", "--rm", "--gpus", "all",
        "-v", f"{EXP}:/exp",
        "gnina/gnina:v1.3.3",
        "python3", f"/exp/{DOCKER_RUNNER_REL}",
        "--receptor", f"/exp/{REC_4DJV_REL}",
        "--autobox_ligand", f"/exp/{BOX_4DJV_REL}",
        "--ligand_sdf", f"/exp/{in_sdf_rel}",
        "--out_sdf", f"/exp/{out_sdf_rel}",
        "--out_meta", f"/exp/{out_meta_rel}",
        "--cnn", "default",
        "--autobox_add", str(AUTOBOX_ADD),
        "--exhaustiveness", str(EXHAUSTIVENESS),
        "--num_modes", str(NUM_MODES),
        "--cnn_scoring", "rescore",
        "--seed", str(SEED),
        "--workers", str(WORKERS),
        "--cpu_per_worker", str(CPU_PER_WORKER),
    ]
    print(f"[RUN 4DJV GNINA] {out_sdf_rel} (workers={WORKERS}, cpu={CPU_PER_WORKER})", flush=True)
    t0 = time.perf_counter()
    res = subprocess.run(cmd, capture_output=True, text=True)
    wall_incl = round(time.perf_counter() - t0, 2)
    if res.returncode != 0:
        raise RuntimeError(f"4DJV GNINA failed ({out_sdf_rel}):\n{res.stdout[-1500:]}\n{res.stderr[-1500:]}")
    meta = json.loads(out_meta.read_text(encoding="utf-8"))
    meta["wall_seconds_incl_docker"] = wall_incl
    out_meta.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(
        f"  -> done in {meta['wall_seconds']}s ({meta['sec_per_instance']} s/inst), "
        f"VRAM={meta['gpu_stats'].get('peak_vram_mib')} MiB",
        flush=True,
    )
    return meta


def parse_docked_sdf_cnnaff_primary(
    docked_sdf: Path,
    manifest_df: pd.DataFrame,
    cmp_ids_order: list[str],
    asp_coords: dict[str, np.ndarray],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Parse GNINA output SDF with sanitize=False using exact CNNaffinity-primary aggregation."""
    poses_by_inst: dict[str, list[dict[str, Any]]] = {}
    suppl = Chem.SDMolSupplier(str(docked_sdf), removeHs=False, sanitize=False)
    for mol in suppl:
        if mol is None:
            continue
        inst_id = mol.GetProp("_Name").strip()
        if not inst_id:
            continue
        try:
            rec = {
                "CNNscore": float(mol.GetProp("CNNscore")),
                "CNNaffinity": float(mol.GetProp("CNNaffinity")),
                "CNN_VS": float(mol.GetProp("CNN_VS")),
                "minimizedAffinity": float(mol.GetProp("minimizedAffinity")),
                "CNNaffinity_variance": float(mol.GetProp("CNNaffinity_variance")) if mol.HasProp("CNNaffinity_variance") else float("nan"),
                "ASP93_dist_A": min_polar_dist(mol, asp_coords["ASP93"]),
                "ASP289_dist_A": min_polar_dist(mol, asp_coords["ASP289"]),
            }
        except Exception:
            continue
        poses_by_inst.setdefault(inst_id, []).append(rec)

    inst_rows = []
    for mrow in manifest_df.to_dict(orient="records"):
        inst_id = str(mrow["instance_id"])
        plist = poses_by_inst.get(inst_id, [])
        if not plist:
            inst_rows.append({
                **mrow, "n_poses": 0,
                "top1_CNNaffinity": np.nan, "top1_CNNaffinity_variance": np.nan,
                "top1_CNNscore": np.nan, "top1_CNN_VS": np.nan,
                "top1_minimizedAffinity": np.nan, "top1_Vina_neg": np.nan,
                "top1_ASP93_dist_A": np.nan, "top1_ASP289_dist_A": np.nan,
                "top1_asp93_contact_le_3_5A": 0, "top1_asp289_contact_le_3_5A": 0,
                "top1_asp_any_contact_le_3_5A": 0, "top1_asp_dual_contact_le_3_5A": 0,
                "best_CNNaffinity_any_pose": np.nan, "best_CNN_VS_any_pose": np.nan,
                "best_Vina_neg_any_pose": np.nan, "best_minimizedAffinity_any_pose": np.nan,
            })
            continue
        plist_sorted = sorted(plist, key=lambda x: x["CNNscore"], reverse=True)
        top1 = plist_sorted[0]
        d93, d289 = top1["ASP93_dist_A"], top1["ASP289_dist_A"]
        c93 = int(not math.isnan(d93) and d93 <= 3.5)
        c289 = int(not math.isnan(d289) and d289 <= 3.5)
        best_vina = min(p["minimizedAffinity"] for p in plist)
        inst_rows.append({
            **mrow, "n_poses": len(plist),
            "top1_CNNaffinity": round(top1["CNNaffinity"], 4),
            "top1_CNNaffinity_variance": round(top1["CNNaffinity_variance"], 4) if not math.isnan(top1["CNNaffinity_variance"]) else np.nan,
            "top1_CNNscore": round(top1["CNNscore"], 4),
            "top1_CNN_VS": round(top1["CNN_VS"], 4),
            "top1_minimizedAffinity": round(top1["minimizedAffinity"], 3),
            "top1_Vina_neg": round(-top1["minimizedAffinity"], 3),
            "top1_ASP93_dist_A": round(d93, 2) if not math.isnan(d93) else np.nan,
            "top1_ASP289_dist_A": round(d289, 2) if not math.isnan(d289) else np.nan,
            "top1_asp93_contact_le_3_5A": c93,
            "top1_asp289_contact_le_3_5A": c289,
            "top1_asp_any_contact_le_3_5A": int(c93 or c289),
            "top1_asp_dual_contact_le_3_5A": int(c93 and c289),
            "best_CNNaffinity_any_pose": round(max(p["CNNaffinity"] for p in plist), 4),
            "best_CNN_VS_any_pose": round(max(p["CNN_VS"] for p in plist), 4),
            "best_Vina_neg_any_pose": round(-best_vina, 3),
            "best_minimizedAffinity_any_pose": round(best_vina, 3),
        })
    per_inst = pd.DataFrame(inst_rows)

    iso_rows = []
    for iso_id, grp in per_inst.groupby("isomer_id", sort=False):
        first = grp.iloc[0]
        valid = grp.dropna(subset=["top1_CNNaffinity"])
        if valid.empty:
            continue
        ba = valid.loc[valid["top1_CNNaffinity"].idxmax()]
        bv = valid.loc[valid["top1_CNN_VS"].idxmax()]
        iso_rows.append({
            "compound_id": first["compound_id"],
            "isomer_id": iso_id,
            "n_isomers_enumerated": int(first.get("n_isomers_enumerated", first.get("n_isomers_for_compound", 1))),
            "n_conformers_docked": int(len(valid)),
            "winning_conformer_by_CNNaffinity": ba["instance_id"],
            "CNNaffinity": float(ba["top1_CNNaffinity"]),
            "CNNaffinity_variance": float(ba["top1_CNNaffinity_variance"]) if pd.notna(ba["top1_CNNaffinity_variance"]) else np.nan,
            "CNNscore_at_best_CNNaff": float(ba["top1_CNNscore"]),
            "CNN_VS_at_best_CNNaff": float(ba["top1_CNN_VS"]),
            "minimizedAffinity_at_best_CNNaff": float(ba["top1_minimizedAffinity"]),
            "ASP93_dist_A": float(ba["top1_ASP93_dist_A"]) if pd.notna(ba["top1_ASP93_dist_A"]) else np.nan,
            "ASP289_dist_A": float(ba["top1_ASP289_dist_A"]) if pd.notna(ba["top1_ASP289_dist_A"]) else np.nan,
            "asp93_contact_le_3_5A": int(ba["top1_asp93_contact_le_3_5A"]),
            "asp289_contact_le_3_5A": int(ba["top1_asp289_contact_le_3_5A"]),
            "asp_any_contact_le_3_5A": int(ba["top1_asp_any_contact_le_3_5A"]),
            "asp_dual_contact_le_3_5A": int(ba["top1_asp_dual_contact_le_3_5A"]),
            "max_CNN_VS": float(valid["top1_CNN_VS"].max()),
            "max_CNNscore": float(valid["top1_CNNscore"].max()),
            "max_Vina_neg": float(valid["best_Vina_neg_any_pose"].max()),
            "min_minimizedAffinity": float(valid["best_minimizedAffinity_any_pose"].min()),
            "winning_conformer_by_CNN_VS": bv["instance_id"],
        })
    per_iso = pd.DataFrame(iso_rows)

    iso_by_cmp = {cid: grp for cid, grp in per_iso.groupby("compound_id", sort=False)}
    inst_by_cmp = {cid: grp for cid, grp in per_inst.groupby("compound_id", sort=False)}
    cmp_rows = []
    for cid in cmp_ids_order:
        igrp = iso_by_cmp.get(cid)
        if igrp is None or igrp.dropna(subset=["CNNaffinity"]).empty:
            cmp_rows.append({"chembl_id": cid, "dock4djv_status": "failed"})
            continue
        valid = igrp.dropna(subset=["CNNaffinity"])
        ba = valid.loc[valid["CNNaffinity"].idxmax()]
        bv = valid.loc[valid["max_CNN_VS"].idxmax()]
        spread = float(valid["CNNaffinity"].max() - valid["CNNaffinity"].min()) if len(valid) > 1 else 0.0
        cmp_rows.append({
            "chembl_id": cid,
            "dock4djv_status": "ok",
            "dock4djv_n_isomers_docked": int(len(valid)),
            "dock4djv_n_instances_docked": int(inst_by_cmp[cid]["top1_CNNaffinity"].notna().sum()),
            "dock4djv_winning_isomer_by_CNNaffinity": ba["isomer_id"],
            "dock4djv_winning_instance_by_CNNaffinity": ba["winning_conformer_by_CNNaffinity"],
            "dock4djv_CNNaffinity": float(ba["CNNaffinity"]),
            "dock4djv_CNNaffinity_variance": float(ba["CNNaffinity_variance"]) if pd.notna(ba["CNNaffinity_variance"]) else np.nan,
            "dock4djv_CNNscore_at_best_CNNaff": float(ba["CNNscore_at_best_CNNaff"]),
            "dock4djv_CNN_VS_at_best_CNNaff": float(ba["CNN_VS_at_best_CNNaff"]),
            "dock4djv_minimizedAffinity_at_best_CNNaff": float(ba["minimizedAffinity_at_best_CNNaff"]),
            "dock4djv_ASP93_dist_A": float(ba["ASP93_dist_A"]) if pd.notna(ba["ASP93_dist_A"]) else np.nan,
            "dock4djv_ASP289_dist_A": float(ba["ASP289_dist_A"]) if pd.notna(ba["ASP289_dist_A"]) else np.nan,
            "dock4djv_asp93_contact_le_3_5A": int(ba["asp93_contact_le_3_5A"]),
            "dock4djv_asp289_contact_le_3_5A": int(ba["asp289_contact_le_3_5A"]),
            "dock4djv_asp_any_contact_le_3_5A": int(ba["asp_any_contact_le_3_5A"]),
            "dock4djv_asp_dual_contact_le_3_5A": int(ba["asp_dual_contact_le_3_5A"]),
            "dock4djv_max_CNN_VS": float(valid["max_CNN_VS"].max()),
            "dock4djv_max_CNNscore": float(valid["max_CNNscore"].max()),
            "dock4djv_min_minimizedAffinity": float(valid["min_minimizedAffinity"].min()),
            "dock4djv_winning_isomer_by_CNN_VS": bv["isomer_id"],
            "dock4djv_isomer_CNNaffinity_spread": round(spread, 4),
            "dock4djv_iso_min_CNNaffinity": float(valid["CNNaffinity"].min()),
            "dock4djv_iso_mean_CNNaffinity": round(float(valid["CNNaffinity"].mean()), 4),
        })
    per_cmp = pd.DataFrame(cmp_rows)
    return per_inst, per_iso, per_cmp


def heavy_atom_inplace_rmsd_and_centroid(mol_a: Chem.Mol, mol_b: Chem.Mol) -> tuple[float, float]:
    """Compute symmetry-corrected in-place heavy-atom RMSD (Å) and heavy-atom centroid shift (Å)
    between two poses in the shared Kabsch-aligned coordinate frame."""
    def strip_h(m: Chem.Mol) -> tuple[np.ndarray, Chem.Mol]:
        rw = Chem.RWMol(m)
        h_idx = [a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum() == 1]
        for idx in sorted(h_idx, reverse=True):
            rw.RemoveAtom(idx)
        m_noh = rw.GetMol()
        conf = m_noh.GetConformer()
        pts = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]
                        for i in range(m_noh.GetNumAtoms())], dtype=float)
        return pts, m_noh

    pts_a, ma = strip_h(mol_a)
    pts_b, mb = strip_h(mol_b)
    centroid_shift = float(np.linalg.norm(pts_a.mean(axis=0) - pts_b.mean(axis=0)))

    if ma.GetNumAtoms() != mb.GetNumAtoms():
        return float("nan"), round(centroid_shift, 3)

    def neut_topo(m: Chem.Mol) -> Chem.Mol:
        m2 = Chem.RWMol(m)
        for a in m2.GetAtoms():
            a.SetFormalCharge(0)
            a.SetNumExplicitHs(0)
            a.SetNoImplicit(False)
            a.SetIsAromatic(False)
        for b in m2.GetBonds():
            b.SetBondType(Chem.BondType.SINGLE)
            b.SetIsAromatic(False)
        return m2.GetMol()

    ta, tb = neut_topo(ma), neut_topo(mb)
    matches = tb.GetSubstructMatches(ta, uniquify=False, maxMatches=256)
    if not matches:
        # Fallback to direct atom-index order if identical instance
        rmsd = float(np.sqrt(np.mean(np.sum((pts_a - pts_b) ** 2, axis=1))))
        return round(rmsd, 3), round(centroid_shift, 3)
    best = 1e9
    for match in matches:
        p_m = pts_b[list(match)]
        r = float(np.sqrt(np.mean(np.sum((pts_a - p_m) ** 2, axis=1))))
        if r < best:
            best = r
    return round(best, 3), round(centroid_shift, 3)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    BATCH_DIR.mkdir(parents=True, exist_ok=True)
    asp_4djv = get_asp_coords(EXP / REC_4DJV_REL)
    summary: dict[str, Any] = {}

    # =========================================================================
    # STEP 1: VALIDATE 4DJV SCORE INTERPRETATION ON EXISTING SELECTION + LOCKBOX
    # =========================================================================
    val_4djv_meta = run_gnina_4djv(
        in_sdf_rel="docking_prep/gate3_controls/validation_lockbox_120_pH5.sdf",
        out_sdf_rel="docking_prep/gate3_results/val_lockbox_4DJV_ASP93H_default.sdf",
        out_meta_rel="docking_prep/gate3_results/val_lockbox_4DJV_ASP93H_default_timing.json",
    )
    # Parse Lockbox 4DJV into per_instance.tsv so aggregate_gate3_cnnaff_primary works identically
    val_manifest = pd.read_csv(PREP / "gate3_controls/validation_lockbox_120_instances.tsv", sep="\t")
    val_base = pd.read_csv(PREP / "gate3_controls/validation_lockbox_120.tsv", sep="\t")
    v_inst, v_iso, v_cmp = parse_docked_sdf_cnnaff_primary(
        PREP / "gate3_results/val_lockbox_4DJV_ASP93H_default.sdf",
        val_manifest,
        val_base["chembl_id"].astype(str).tolist(),
        asp_4djv,
    )
    # Rename columns in v_inst to match Gate 3 helper expectation
    v_inst_g3 = v_inst.rename(columns={
        "best_CNNaffinity_any_pose": "best_CNNaffinity",
        "best_CNN_VS_any_pose": "best_CNN_VS",
        "best_Vina_neg_any_pose": "best_Vina_neg",
        "best_minimizedAffinity_any_pose": "best_minimizedAffinity",
    })
    v_inst_g3.to_csv(PREP / "gate3_results/val_lockbox_4DJV_ASP93H_default_per_instance.tsv", sep="\t", index=False, lineterminator="\n")
    v_iso.to_csv(PREP / "gate3_results/val_lockbox_4DJV_ASP93H_default_per_isomer.tsv", sep="\t", index=False, lineterminator="\n")
    v_cmp.to_csv(PREP / "gate3_results/val_lockbox_4DJV_ASP93H_default_per_compound.tsv", sep="\t", index=False, lineterminator="\n")

    sel4 = aggregate_gate3_cnnaff_primary(
        PREP / "gate3_controls/selection_set_120.tsv",
        PREP / "gate3_results/sel_4DJV_ASP93H_default_per_instance.tsv",
    )
    val4 = aggregate_gate3_cnnaff_primary(
        PREP / "gate3_controls/validation_lockbox_120.tsv",
        PREP / "gate3_results/val_lockbox_4DJV_ASP93H_default_per_instance.tsv",
    )

    # Fit 4DJV thresholds ONLY on Selection Set
    y_s = sel4["label"].to_numpy(dtype=int)
    ca_s = sel4["CNNaffinity"].to_numpy(dtype=float)
    best_j4, thr_y4 = -2.0, 0.0
    best_s75_4, thr_s75_4 = -1.0, 0.0
    for thr in np.sort(sel4["CNNaffinity"].unique()):
        pred = (ca_s >= thr).astype(int)
        tp = int(((pred == 1) & (y_s == 1)).sum())
        fp = int(((pred == 1) & (y_s == 0)).sum())
        tn = int(((pred == 0) & (y_s == 0)).sum())
        fn = int(((pred == 0) & (y_s == 1)).sum())
        rec, spec = tp / (tp + fn), tn / (tn + fp)
        if rec + spec - 1 > best_j4:
            best_j4, thr_y4 = rec + spec - 1, float(thr)
        if rec >= 0.75 and spec > best_s75_4:
            best_s75_4, thr_s75_4 = spec, float(thr)

    m4_aucs = {
        col: {
            "selection": boot_auc_ci(sel4, col, higher_better=hb),
            "lockbox": boot_auc_ci(val4, col, higher_better=hb),
        }
        for col, hb in [
            ("CNNaffinity", True), ("LLE_CNN", True), ("LE_CNN", True),
            ("Vina_at_best_CNNaff", False), ("min_Vina", False),
            ("CNNscore_at_best_CNNaff", True), ("ASP_min_dist_A", False),
        ]
    }
    m4_thrs = {}
    for nm, thr in [
        ("sel4_Youden_J", thr_y4),
        ("sel4_HighSens_TPR75", thr_s75_4),
        ("ref_6.75", 6.75),
        ("ref_6.85", 6.85),
        ("ref_7.00", 7.00),
    ]:
        m4_thrs[nm] = {
            "threshold": round(thr, 4),
            "selection": eval_binary_rule(sel4, sel4["CNNaffinity"].to_numpy() >= thr),
            "lockbox": eval_binary_rule(val4, val4["CNNaffinity"].to_numpy() >= thr),
        }
    m4_gates = {
        gname: {"selection": eval_binary_rule(sel4, fn(sel4)), "lockbox": eval_binary_rule(val4, fn(val4))}
        for gname, fn in [
            ("Vina_lt_0", lambda d: d["Vina_at_best_CNNaff"].to_numpy() < 0),
            ("Vina_le_-7.0", lambda d: d["Vina_at_best_CNNaff"].to_numpy() <= -7.0),
            ("CNNscore_ge_0.50", lambda d: d["CNNscore_at_best_CNNaff"].to_numpy() >= 0.50),
            ("any_Asp_le_3.5A", lambda d: d["asp_any_le_3_5A"].to_numpy() == 1),
            ("CNNaff_Y4 + Vina_lt_0 + CS_ge_0.5", lambda d: (d["CNNaffinity"].to_numpy() >= thr_y4) & (d["Vina_at_best_CNNaff"].to_numpy() < 0) & (d["CNNscore_at_best_CNNaff"].to_numpy() >= 0.50)),
            ("CNNaff_Y4 + Vina_lt_0 + CS_ge_0.5 + Asp35", lambda d: (d["CNNaffinity"].to_numpy() >= thr_y4) & (d["Vina_at_best_CNNaff"].to_numpy() < 0) & (d["CNNscore_at_best_CNNaff"].to_numpy() >= 0.50) & (d["asp_any_le_3_5A"].to_numpy() == 1)),
            ("CNNaff_ge_7.0 + Vina_lt_0 + CS_ge_0.5 + Asp35", lambda d: (d["CNNaffinity"].to_numpy() >= 7.0) & (d["Vina_at_best_CNNaff"].to_numpy() < 0) & (d["CNNscore_at_best_CNNaff"].to_numpy() >= 0.50) & (d["asp_any_le_3_5A"].to_numpy() == 1)),
        ]
    }
    summary["step1_4djv_external_validation"] = {
        "lockbox_4djv_timing": val_4djv_meta,
        "selection_calibrated_thresholds": {"youden_J": round(thr_y4, 4), "high_sens_TPR75": round(thr_s75_4, 4)},
        "metric_roc_pr_auc": m4_aucs,
        "cnnaffinity_threshold_evaluation": m4_thrs,
        "gate_evaluation": m4_gates,
    }
    print(f"[4DJV VALIDATION] Selection Youden J={thr_y4:.4f} | Lockbox CNNaff ROC={m4_aucs['CNNaffinity']['lockbox']['roc_auc']} | Lockbox Vina ROC={m4_aucs['Vina_at_best_CNNaff']['lockbox']['roc_auc']}", flush=True)

    # =========================================================================
    # STEP 2: BUILD DEDUPLICATED UNION (306 COMPOUNDS) & EXTRACT EXACT 678 INPUTS
    # =========================================================================
    t1 = pd.read_csv(EXP / "bace_admet_tier1_docking_5HU1_ASP289H.tsv.gz", sep="\t")
    iso_5h = pd.read_csv(DOCK_5H / "tier1_5HU1_ASP289H_per_isomer.tsv.gz", sep="\t")
    iso_5h_agg = iso_5h.groupby("compound_id").agg(
        iso5h_min_CNNaffinity=("CNNaffinity", "min"),
        iso5h_mean_CNNaffinity=("CNNaffinity", "mean"),
    ).reset_index().rename(columns={"compound_id": "chembl_id"})
    t1 = t1.merge(iso_5h_agg, on="chembl_id", how="left")

    desc_df = pd.DataFrame([mol_descriptors(s) for s in t1["canonical_smiles"].tolist()])
    t1 = pd.concat([t1, desc_df], axis=1).copy()
    t1["LE_CNN_5HU1"] = t1["docking_CNNaffinity"] / t1["n_heavy"]
    t1["LLE_CNN_5HU1"] = t1["docking_CNNaffinity"] - t1["logP"]
    t1["gnn_mean_prob"] = t1[["gcn_sigmoid_score", "gat_sigmoid_score", "attentivefp_sigmoid_score"]].mean(axis=1)
    t1["gnn_3of3"] = (t1["positive_model_votes"] == 3).astype(int)

    m_clash93 = (t1["docking_minimizedAffinity_at_best_CNNaff"] > 0.0).to_numpy()
    m_elen33 = (
        (t1["gnn_3of3"] == 1)
        & (t1["attentivefp_sigmoid_score"] >= 0.80)
        & (t1["docking_CNNscore_at_best_CNNaff"] < 0.50)
        & ((t1["molecular_weight"] >= 400.0) | (t1["n_rings"] >= 4))
    ).to_numpy()
    m_rescue125 = m_clash93 | m_elen33

    m_optB = (
        (t1["gnn_3of3"] == 1)
        & (t1["docking_minimizedAffinity_at_best_CNNaff"] < 0.0)
        & (t1["docking_CNNscore_at_best_CNNaff"] >= 0.50)
        & (t1["docking_CNNaffinity"] >= 7.0073)
        & (t1["docking_asp_any_contact_le_3_5A"] == 1)
    ).to_numpy()

    pool_clean = ((t1["docking_minimizedAffinity_at_best_CNNaff"] < 0.0) & (t1["docking_CNNscore_at_best_CNNaff"] >= 0.50)).to_numpy()
    pidx = np.where(pool_clean)[0]

    def f1_mask(mat: np.ndarray) -> np.ndarray:
        r = np.zeros(len(t1), dtype=int)
        r[pidx] = pareto_fronts(mat[pidx], max_fronts=1)
        return r == 1

    m_p1 = f1_mask(np.column_stack([t1["gnn_mean_prob"], t1["docking_CNNaffinity"], t1["LLE_CNN_5HU1"]]))
    m_p2 = f1_mask(np.column_stack([t1["gnn_mean_prob"], t1["docking_CNNaffinity"], -t1["hERG"]]))
    m_p3 = f1_mask(np.column_stack([t1["gnn_mean_prob"], t1["docking_CNNaffinity"], t1["LLE_CNN_5HU1"], -t1["hERG"]]))

    m_union = m_rescue125 | m_optB | m_p3
    t1["in_rescue_clash93"] = m_clash93.astype(int)
    t1["in_rescue_elen33"] = m_elen33.astype(int)
    t1["in_rescue125"] = m_rescue125.astype(int)
    t1["in_optionB_117"] = m_optB.astype(int)
    t1["in_pareto_P1_18"] = m_p1.astype(int)
    t1["in_pareto_P2_49"] = m_p2.astype(int)
    t1["in_pareto_P3_76"] = m_p3.astype(int)

    def cohort_label(r: dict[str, Any]) -> str:
        if r["in_optionB_117"] and r["in_pareto_P3_76"]:
            return "OptionB_AND_Pareto"
        if r["in_optionB_117"]:
            return "OptionB_only"
        if r["in_pareto_P3_76"]:
            return "Pareto_only"
        if r["in_rescue_clash93"] and r["in_rescue_elen33"]:
            return "Rescue_Clash_AND_Elen"
        if r["in_rescue_clash93"]:
            return "Rescue_Clash93"
        return "Rescue_Elen33"

    union_df = t1[m_union].copy().reset_index(drop=True)
    union_df["cohort_group"] = [cohort_label(r) for r in union_df.to_dict(orient="records")]
    union_ids = set(union_df["chembl_id"].astype(str).tolist())
    union_df[
        ["chembl_id", "docking_batch", "cohort_group", "in_rescue_clash93", "in_rescue_elen33",
         "in_rescue125", "in_optionB_117", "in_pareto_P1_18", "in_pareto_P2_49", "in_pareto_P3_76"]
    ].to_csv(OUT_DIR / "union_306_membership.tsv", sep="\t", index=False, lineterminator="\n")

    # Extract EXACT identical pH 5.0 input SDF blocks & manifest rows from 5HU1 batches
    union_in_sdf = OUT_DIR / "union_306_input_pH5.sdf"
    union_manifest_tsv = OUT_DIR / "union_306_manifest.tsv"
    if not (union_in_sdf.exists() and union_manifest_tsv.exists() and union_in_sdf.stat().st_size > 0):
        needed_batches = sorted(union_df["docking_batch"].unique().tolist())
        manifest_parts = []
        sdf_blocks: list[str] = []
        seen_inst: set[str] = set()
        for btag in needed_batches:
            bm = pd.read_csv(DOCK_5H / "batches" / f"{btag}_manifest.tsv", sep="\t")
            sub_m = bm[bm["compound_id"].astype(str).isin(union_ids)].copy()
            manifest_parts.append(sub_m)
            keep_insts = set(sub_m["instance_id"].astype(str).tolist())
            raw_sdf = (DOCK_5H / "batches" / f"{btag}_input_pH5.sdf").read_text(encoding="utf-8", errors="replace")
            for blk in raw_sdf.split("$$$$"):
                if not blk.strip():
                    continue
                b_clean = blk[2:] if blk.startswith("\r\n") else (blk[1:] if blk.startswith("\n") else blk)
                nm = b_clean.splitlines()[0].strip() if b_clean.splitlines() else ""
                if nm in keep_insts and nm not in seen_inst:
                    if not b_clean.endswith("\n"):
                        b_clean += "\n"
                    sdf_blocks.append(b_clean + "$$$$\n")
                    seen_inst.add(nm)
        full_manifest = pd.concat(manifest_parts, ignore_index=True)
        assert len(sdf_blocks) == len(full_manifest), f"SDF block mismatch: {len(sdf_blocks)} vs {len(full_manifest)}"
        union_in_sdf.write_text("".join(sdf_blocks), encoding="utf-8")
        full_manifest.to_csv(union_manifest_tsv, sep="\t", index=False, lineterminator="\n")
    else:
        full_manifest = pd.read_csv(union_manifest_tsv, sep="\t")

    print(f"[UNION EXTRACTED] {len(union_df)} unique compounds, {len(full_manifest)} identical instances from 5HU1 batches", flush=True)

    # =========================================================================
    # STEP 3: BATCH-CHECKPOINTED 4DJV CROSS-DOCKING OF ALL 306 UNION COMPOUNDS
    # =========================================================================
    # Split into 3 balanced batches (~102 compounds each) for resumable checkpointing
    n_cb = 3
    cmp_chunks = np.array_split(union_df["chembl_id"].astype(str).tolist(), n_cb)
    batch_metas = []

    raw_union_blocks = {}
    for blk in union_in_sdf.read_text(encoding="utf-8", errors="replace").split("$$$$"):
        if not blk.strip():
            continue
        b_clean = blk[2:] if blk.startswith("\r\n") else (blk[1:] if blk.startswith("\n") else blk)
        nm = b_clean.splitlines()[0].strip() if b_clean.splitlines() else ""
        if not b_clean.endswith("\n"):
            b_clean += "\n"
        raw_union_blocks[nm] = b_clean + "$$$$\n"

    for bi, c_arr in enumerate(cmp_chunks):
        c_list = list(c_arr)
        c_set = set(c_list)
        btag = f"4djv_batch_{bi:02d}"
        b_in = BATCH_DIR / f"{btag}_input_pH5.sdf"
        b_man_df = full_manifest[full_manifest["compound_id"].astype(str).isin(c_set)].copy()
        if not b_in.exists() or b_in.stat().st_size == 0:
            b_in.write_text("".join(raw_union_blocks[iid] for iid in b_man_df["instance_id"].astype(str).tolist()), encoding="utf-8")
        meta = run_gnina_4djv(
            in_sdf_rel=b_in.relative_to(EXP).as_posix(),
            out_sdf_rel=f"tier1_crossdock_4DJV/batches/{btag}_docked.sdf",
            out_meta_rel=f"tier1_crossdock_4DJV/batches/{btag}_timing.json",
        )
        batch_metas.append(meta)

    # Merge all 3 batch docked SDFs & parse into 3-level tables
    merged_4djv_sdf = OUT_DIR / "tier1_4DJV_union306_all_poses.sdf"
    with open(merged_4djv_sdf, "w", encoding="utf-8") as fout:
        for bi in range(n_cb):
            fout.write((BATCH_DIR / f"4djv_batch_{bi:02d}_docked.sdf").read_text(encoding="utf-8", errors="replace"))

    per_inst_4, per_iso_4, per_cmp_4 = parse_docked_sdf_cnnaff_primary(
        merged_4djv_sdf,
        full_manifest,
        union_df["chembl_id"].astype(str).tolist(),
        asp_4djv,
    )
    assert (per_cmp_4["dock4djv_status"] == "ok").all(), "Some 4DJV compounds failed!"

    # Save 3-level 4DJV tables + gzipped poses + best-pose-per-compound SDF
    per_inst_4.to_csv(OUT_DIR / "tier1_4DJV_union306_per_instance.tsv.gz", sep="\t", index=False, compression="gzip", lineterminator="\n")
    per_iso_4.to_csv(OUT_DIR / "tier1_4DJV_union306_per_isomer.tsv.gz", sep="\t", index=False, compression="gzip", lineterminator="\n")
    per_cmp_4.to_csv(OUT_DIR / "tier1_4DJV_union306_per_compound.tsv.gz", sep="\t", index=False, compression="gzip", lineterminator="\n")

    all_poses_4_gz = OUT_DIR / "tier1_4DJV_union306_all_poses.sdf.gz"
    best_poses_4_gz = OUT_DIR / "tier1_4DJV_union306_best_pose_per_compound.sdf.gz"
    raw_all_4 = merged_4djv_sdf.read_text(encoding="utf-8", errors="replace")
    with gzip.open(all_poses_4_gz, "wt", encoding="utf-8") as fall:
        fall.write(raw_all_4)

    win4_to_row = {str(r["dock4djv_winning_instance_by_CNNaffinity"]): r for r in per_cmp_4.to_dict(orient="records")}
    best4_blocks: dict[str, tuple[float, str]] = {}
    for blk in raw_all_4.split("$$$$"):
        if not blk.strip():
            continue
        b_clean = blk[2:] if blk.startswith("\r\n") else (blk[1:] if blk.startswith("\n") else blk)
        lines = b_clean.splitlines()
        nm = lines[0].strip() if lines else ""
        if nm in win4_to_row:
            sc = -1.0
            for li, ln in enumerate(lines):
                if ln.startswith("> <CNNscore>") and li + 1 < len(lines):
                    try:
                        sc = float(lines[li + 1].strip())
                    except Exception:
                        pass
                    break
            prev = best4_blocks.get(nm)
            if prev is None or sc > prev[0]:
                best4_blocks[nm] = (sc, b_clean)

    best4_mols_by_cid: dict[str, Chem.Mol] = {}
    with gzip.open(best_poses_4_gz, "wt", encoding="utf-8") as fbest:
        for nm, (_, b_txt) in best4_blocks.items():
            crow = win4_to_row[nm]
            extra = (
                f"> <chembl_id>\n{crow['chembl_id']}\n\n"
                f"> <dock4djv_winning_isomer>\n{crow['dock4djv_winning_isomer_by_CNNaffinity']}\n\n"
                f"> <dock4djv_ASP93_dist_A>\n{crow['dock4djv_ASP93_dist_A']}\n\n"
                f"> <dock4djv_ASP289_dist_A>\n{crow['dock4djv_ASP289_dist_A']}\n\n"
            )
            full_blk = (b_txt if b_txt.endswith("\n") else b_txt + "\n") + extra + "$$$$\n"
            fbest.write(full_blk)
            m4 = Chem.MolFromMolBlock(b_txt, removeHs=False, sanitize=False)
            if m4 is not None:
                best4_mols_by_cid[str(crow["chembl_id"])] = m4

    # Remove uncompressed merged SDF (keep gzipped + batch checkpoints)
    merged_4djv_sdf.unlink(missing_ok=True)

    # =========================================================================
    # STEP 4: 5HU1 vs 4DJV COMPARISON (SCORES, 3D POSE RMSD, ASP, STEREOISOMERS)
    # =========================================================================
    # Load 5HU1 best poses for the 306 union compounds
    best5_mols_by_cid: dict[str, Chem.Mol] = {}
    with gzip.open(DOCK_5H / "tier1_5HU1_ASP289H_best_pose_per_compound.sdf.gz", "rt", encoding="utf-8", errors="replace") as f5:
        raw5 = f5.read()
    for blk in raw5.split("$$$$"):
        if not blk.strip():
            continue
        b_clean = blk[2:] if blk.startswith("\r\n") else (blk[1:] if blk.startswith("\n") else blk)
        cid_found = None
        lines = b_clean.splitlines()
        for li, ln in enumerate(lines):
            if ln.startswith("> <chembl_id>") and li + 1 < len(lines):
                cid_found = lines[li + 1].strip()
                break
        if cid_found in union_ids:
            m5 = Chem.MolFromMolBlock(b_clean, removeHs=False, sanitize=False)
            if m5 is not None:
                best5_mols_by_cid[cid_found] = m5

    comp = union_df.merge(per_cmp_4, on="chembl_id", how="left", validate="one_to_one")
    comp["LE_CNN_4DJV"] = comp["dock4djv_CNNaffinity"] / comp["n_heavy"]
    comp["LLE_CNN_4DJV"] = comp["dock4djv_CNNaffinity"] - comp["logP"]
    comp["delta_CNNaffinity_4DJV_minus_5HU1"] = (comp["dock4djv_CNNaffinity"] - comp["docking_CNNaffinity"]).round(4)
    comp["delta_CNNscore_4DJV_minus_5HU1"] = (comp["dock4djv_CNNscore_at_best_CNNaff"] - comp["docking_CNNscore_at_best_CNNaff"]).round(4)
    comp["delta_Vina_4DJV_minus_5HU1"] = (comp["dock4djv_minimizedAffinity_at_best_CNNaff"] - comp["docking_minimizedAffinity_at_best_CNNaff"]).round(3)
    comp["max_2state_CNNaffinity"] = np.maximum(comp["docking_CNNaffinity"], comp["dock4djv_CNNaffinity"]).round(4)
    comp["min_2state_CNNaffinity"] = np.minimum(comp["docking_CNNaffinity"], comp["dock4djv_CNNaffinity"]).round(4)
    comp["same_winning_isomer_5HU1_4DJV"] = (
        comp["winning_isomer_by_CNNaffinity"].astype(str) == comp["dock4djv_winning_isomer_by_CNNaffinity"].astype(str)
    ).astype(int)

    rmsds, cshifts = [], []
    for cid in comp["chembl_id"].astype(str).tolist():
        m5 = best5_mols_by_cid.get(cid)
        m4 = best4_mols_by_cid.get(cid)
        if m5 is not None and m4 is not None:
            r, cs = heavy_atom_inplace_rmsd_and_centroid(m5, m4)
        else:
            r, cs = float("nan"), float("nan")
        rmsds.append(r)
        cshifts.append(cs)
    comp["pose_RMSD_5HU1_vs_4DJV_A"] = rmsds
    comp["pose_centroid_shift_5HU1_vs_4DJV_A"] = cshifts

    # 4DJV pass criteria using 4DJV Selection-calibrated Youden J (thr_y4) and reference 7.00
    comp["pass_4djv_noclash_pose"] = (
        (comp["dock4djv_minimizedAffinity_at_best_CNNaff"] < 0.0)
        & (comp["dock4djv_CNNscore_at_best_CNNaff"] >= 0.50)
    ).astype(int)
    comp["pass_4djv_youden"] = (
        (comp["pass_4djv_noclash_pose"] == 1)
        & (comp["dock4djv_CNNaffinity"] >= thr_y4)
    ).astype(int)
    comp["pass_4djv_youden_asp35"] = (
        (comp["pass_4djv_youden"] == 1)
        & (comp["dock4djv_asp_any_contact_le_3_5A"] == 1)
    ).astype(int)
    comp["pass_4djv_strict_70_asp35"] = (
        (comp["pass_4djv_noclash_pose"] == 1)
        & (comp["dock4djv_CNNaffinity"] >= 7.00)
        & (comp["dock4djv_asp_any_contact_le_3_5A"] == 1)
    ).astype(int)
    # Rescued in 4DJV (strict mechanistic rescue for Rescue 125: GNN 3/3 + Vina<0 + CS>=0.5 + CNNaff>=thr_y4 + any Asp<=3.5A)
    comp["rescued_4djv_strict"] = (
        (comp["in_rescue125"] == 1)
        & (comp["gnn_3of3"] == 1)
        & (comp["pass_4djv_youden_asp35"] == 1)
    ).astype(int)
    comp["rescued_4djv_highpot_70"] = (
        (comp["in_rescue125"] == 1)
        & (comp["gnn_3of3"] == 1)
        & (comp["pass_4djv_strict_70_asp35"] == 1)
    ).astype(int)
    comp["rescued_4djv_broad_anyGNN"] = (
        (comp["in_rescue125"] == 1)
        & (comp["pass_4djv_youden_asp35"] == 1)
    ).astype(int)

    # Stereoisomer uncertainty flag (unassigned stereocenter with high spread in either receptor)
    comp["chiral_resolution_flag"] = (
        (comp["n_isomers_enumerated"] > 1)
        & ((comp["isomer_CNNaffinity_spread"] >= 0.50) | (comp["dock4djv_isomer_CNNaffinity_spread"] >= 0.50))
    ).astype(int)

    # Save complete 306-compound merged comparison table
    comp.to_csv(OUT_DIR / "tier1_union306_5HU1_vs_4DJV_comparison.tsv.gz", sep="\t", index=False, compression="gzip", lineterminator="\n")

    # Per-isomer 5HU1 vs 4DJV correlation across all union stereoisomers
    iso_5h_u = iso_5h[iso_5h["compound_id"].astype(str).isin(union_ids)].copy()
    iso_cmp = iso_5h_u.merge(
        per_iso_4[["isomer_id", "CNNaffinity", "CNNscore_at_best_CNNaff", "minimizedAffinity_at_best_CNNaff", "asp_any_contact_le_3_5A"]],
        on="isomer_id",
        suffixes=("_5HU1", "_4DJV"),
    )
    rho_iso, p_iso = spearmanr(iso_cmp["CNNaffinity_5HU1"], iso_cmp["CNNaffinity_4DJV"])

    # Summarize by cohort
    def cohort_stats(sub: pd.DataFrame) -> dict[str, Any]:
        n = int(len(sub))
        if n == 0:
            return {"n": 0}
        multi = sub[sub["n_isomers_docked"] > 1]
        return {
            "n": n,
            "unique_scaffolds": int(sub["murcko_scaffold"].nunique()),
            "scaffold_ratio": round(sub["murcko_scaffold"].nunique() / n, 3),
            "5HU1_CNNaff_med": round(float(sub["docking_CNNaffinity"].median()), 3),
            "4DJV_CNNaff_med": round(float(sub["dock4djv_CNNaffinity"].median()), 3),
            "delta_CNNaff_med": round(float(sub["delta_CNNaffinity_4DJV_minus_5HU1"].median()), 3),
            "5HU1_CNNscore_med": round(float(sub["docking_CNNscore_at_best_CNNaff"].median()), 3),
            "4DJV_CNNscore_med": round(float(sub["dock4djv_CNNscore_at_best_CNNaff"].median()), 3),
            "5HU1_Vina_med": round(float(sub["docking_minimizedAffinity_at_best_CNNaff"].median()), 2),
            "4DJV_Vina_med": round(float(sub["dock4djv_minimizedAffinity_at_best_CNNaff"].median()), 2),
            "4DJV_clash_free_pct": round(100.0 * (sub["dock4djv_minimizedAffinity_at_best_CNNaff"] < 0).mean(), 1),
            "5HU1_asp35_pct": round(100.0 * sub["docking_asp_any_contact_le_3_5A"].mean(), 1),
            "4DJV_asp35_pct": round(100.0 * sub["dock4djv_asp_any_contact_le_3_5A"].mean(), 1),
            "both_asp35_pct": round(100.0 * ((sub["docking_asp_any_contact_le_3_5A"] == 1) & (sub["dock4djv_asp_any_contact_le_3_5A"] == 1)).mean(), 1),
            "4DJV_dual_asp35_pct": round(100.0 * sub["dock4djv_asp_dual_contact_le_3_5A"].mean(), 1),
            "pose_RMSD_med_A": round(float(sub["pose_RMSD_5HU1_vs_4DJV_A"].median()), 2),
            "pose_RMSD_le_2_5A_pct": round(100.0 * (sub["pose_RMSD_5HU1_vs_4DJV_A"] <= 2.5).mean(), 1),
            "pose_centroid_shift_med_A": round(float(sub["pose_centroid_shift_5HU1_vs_4DJV_A"].median()), 2),
            "pass_4djv_noclash_pose_n": int(sub["pass_4djv_noclash_pose"].sum()),
            "pass_4djv_youden_n": int(sub["pass_4djv_youden"].sum()),
            "pass_4djv_youden_asp35_n": int(sub["pass_4djv_youden_asp35"].sum()),
            "pass_4djv_strict_70_asp35_n": int(sub["pass_4djv_strict_70_asp35"].sum()),
            "gnn_3of3_n": int(sub["gnn_3of3"].sum()),
            "hERG_lt_0_5_pct": round(100.0 * (sub["hERG"] < 0.5).mean(), 1),
            "hERG_lt_0_7_pct": round(100.0 * (sub["hERG"] < 0.7).mean(), 1),
            "multi_isomer_n": int(len(multi)),
            "same_winner_isomer_pct_among_multi": round(100.0 * multi["same_winning_isomer_5HU1_4DJV"].mean(), 1) if len(multi) else None,
            "chiral_resolution_flag_n": int(sub["chiral_resolution_flag"].sum()),
        }

    cohorts_summary = {
        "ALL_UNION_306": cohort_stats(comp),
        "OptionB_117": cohort_stats(comp[comp["in_optionB_117"] == 1]),
        "Pareto_P3_76": cohort_stats(comp[comp["in_pareto_P3_76"] == 1]),
        "Pareto_P1_18": cohort_stats(comp[comp["in_pareto_P1_18"] == 1]),
        "Pareto_P2_49": cohort_stats(comp[comp["in_pareto_P2_49"] == 1]),
        "OptionB_AND_ParetoP3_12": cohort_stats(comp[(comp["in_optionB_117"] == 1) & (comp["in_pareto_P3_76"] == 1)]),
        "OptionB_only_105": cohort_stats(comp[(comp["in_optionB_117"] == 1) & (comp["in_pareto_P3_76"] == 0)]),
        "ParetoP3_only_64": cohort_stats(comp[(comp["in_optionB_117"] == 0) & (comp["in_pareto_P3_76"] == 1)]),
        "Rescue_ALL_125": cohort_stats(comp[comp["in_rescue125"] == 1]),
        "Rescue_Clash93": cohort_stats(comp[comp["in_rescue_clash93"] == 1]),
        "Rescue_Elen33": cohort_stats(comp[comp["in_rescue_elen33"] == 1]),
        "Rescued_4DJV_Strict_GNN3_Y4_Asp35": cohort_stats(comp[comp["rescued_4djv_strict"] == 1]),
        "Rescued_4DJV_HighPot_GNN3_70_Asp35": cohort_stats(comp[comp["rescued_4djv_highpot_70"] == 1]),
        "Rescued_4DJV_Broad_AnyGNN_Y4_Asp35": cohort_stats(comp[comp["rescued_4djv_broad_anyGNN"] == 1]),
    }

    # Candidate final pool structures (proposals — NOT hard-filtered away; all 306 preserved!)
    m_core_dual = (comp["in_optionB_117"] == 1) & (comp["pass_4djv_youden_asp35"] == 1)
    m_pareto_dual = (comp["in_pareto_P3_76"] == 1) & (comp["pass_4djv_youden"] == 1)
    m_optB_and_P3 = (comp["in_optionB_117"] == 1) & (comp["in_pareto_P3_76"] == 1)
    m_resc_strict = comp["rescued_4djv_strict"] == 1
    m_resc_70 = comp["rescued_4djv_highpot_70"] == 1

    final_pool_proposals = {
        "Tier_A1_Flagship_DualState_OptionB_AND_Pareto (OptionB ∩ P3, dual-state confirmed)": cohort_stats(comp[m_optB_and_P3 & (comp["pass_4djv_youden"] == 1)]),
        "Tier_A_DualState_Confirmed_Core (OptionB dual-confirmed ∪ Pareto dual-confirmed ∪ 4DJV strict rescue)": cohort_stats(comp[m_core_dual | m_pareto_dual | m_resc_strict]),
        "Tier_A_Strict_Core (OptionB dual-confirmed ∪ OptionB∩P3 ∪ 4DJV highpot rescue>=7.0)": cohort_stats(comp[m_core_dual | m_optB_and_P3 | m_resc_70]),
        "Full_OptionC_Proposed_Pool (OptionB 117 ∪ Pareto P3 76 ∪ 4DJV strict rescue)": cohort_stats(comp[(comp["in_optionB_117"] == 1) | (comp["in_pareto_P3_76"] == 1) | m_resc_strict]),
        "Full_OptionC_with_P1P2_Only (OptionB 117 ∪ P1∪P2 60 ∪ 4DJV strict rescue)": cohort_stats(comp[(comp["in_optionB_117"] == 1) | (comp["in_pareto_P1_18"] == 1) | (comp["in_pareto_P2_49"] == 1) | m_resc_strict]),
    }

    # Global 5HU1 vs 4DJV correlation on the 306 union
    rho_cmp_ca, p_cmp_ca = spearmanr(comp["docking_CNNaffinity"], comp["dock4djv_CNNaffinity"])
    rho_cmp_cs, p_cmp_cs = spearmanr(comp["docking_CNNscore_at_best_CNNaff"], comp["dock4djv_CNNscore_at_best_CNNaff"])
    rho_cmp_vn, p_cmp_vn = spearmanr(comp["docking_minimizedAffinity_at_best_CNNaff"], comp["dock4djv_minimizedAffinity_at_best_CNNaff"])

    total_4djv_union_s = round(sum(float(m["wall_seconds"]) for m in batch_metas), 2)
    peak_vram_u = max(m["gpu_stats"].get("peak_vram_mib", 0) or 0 for m in batch_metas)

    summary["step2_union306_timing_and_integrity"] = {
        "n_unique_compounds": int(len(comp)),
        "n_isomers_docked": int(len(per_iso_4)),
        "n_instances_docked": int(len(per_inst_4)),
        "compounds_failed": int((per_cmp_4["dock4djv_status"] != "ok").sum()),
        "duplicate_chembl_id": int(comp["chembl_id"].duplicated().sum()),
        "total_4djv_gnina_gpu_seconds": total_4djv_union_s,
        "total_4djv_gnina_gpu_minutes": round(total_4djv_union_s / 60.0, 2),
        "mean_sec_per_instance": round(total_4djv_union_s / len(per_inst_4), 3),
        "peak_vram_mib": int(peak_vram_u),
        "batches": batch_metas,
    }
    summary["step3_5hu1_vs_4djv_correlations"] = {
        "compound_CNNaffinity_spearman": {"rho": round(float(rho_cmp_ca), 4), "p": float(f"{p_cmp_ca:.3e}")},
        "compound_CNNscore_spearman": {"rho": round(float(rho_cmp_cs), 4), "p": float(f"{p_cmp_cs:.3e}")},
        "compound_Vina_spearman": {"rho": round(float(rho_cmp_vn), 4), "p": float(f"{p_cmp_vn:.3e}")},
        "isomer_CNNaffinity_spearman": {"n_isomers": int(len(iso_cmp)), "rho": round(float(rho_iso), 4), "p": float(f"{p_iso:.3e}")},
    }
    summary["step4_cohort_comparison"] = cohorts_summary
    summary["step5_final_pool_proposals"] = final_pool_proposals

    # Also record the 12 OptionB ∩ Pareto P3 flagship compounds for inspection
    flagship_cols = [
        "chembl_id", "cohort_group", "in_pareto_P1_18", "in_pareto_P2_49", "in_pareto_P3_76",
        "gnn_mean_prob", "attentivefp_sigmoid_score", "BBB_Martins", "AMES", "hERG", "warning_dili_ge_0_5",
        "docking_CNNaffinity", "dock4djv_CNNaffinity", "docking_CNNscore_at_best_CNNaff", "dock4djv_CNNscore_at_best_CNNaff",
        "docking_minimizedAffinity_at_best_CNNaff", "dock4djv_minimizedAffinity_at_best_CNNaff",
        "LLE_CNN_5HU1", "LLE_CNN_4DJV", "docking_ASP93_dist_A", "docking_ASP289_dist_A",
        "dock4djv_ASP93_dist_A", "dock4djv_ASP289_dist_A", "pose_RMSD_5HU1_vs_4DJV_A",
        "n_isomers_enumerated", "isomer_CNNaffinity_spread", "chiral_resolution_flag", "murcko_scaffold",
    ]
    summary["flagship_optionB_AND_paretoP3_12"] = comp[m_optB_and_P3][flagship_cols].to_dict(orient="records")
    summary["rescued_4djv_strict_records"] = comp[m_resc_strict][flagship_cols].to_dict(orient="records")

    out_json = OUT_DIR / "tier1_4DJV_crossdock_summary.json"
    out_json.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n[SAVED] {out_json}", flush=True)


if __name__ == "__main__":
    main()
