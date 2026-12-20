"""Checkpointed GNINA 4DJV_aligned_ASP93H_ASP289m open-flap cross-docking for all 601 REINVENT4 union compounds
(Option B 395 | Pareto P3 73 | Rescue 156; 1,613 identical pH 5.0 instances reused directly from 5HU1 batches).

100% identical frozen protocol to experiment/tier1_crossdock_4DJV/run_4djv_crossdock.py:
  - Receptor: 4DJV_aligned_ASP93H_ASP289m.pdb (Kabsch-aligned to 5HU1, Asp32H / Asp228-, open flap)
  - Autobox: 4DJV_0KM_aligned_native.sdf, --autobox_add 4.0
  - GNINA v1.3.3: --cnn default, --cnn_scoring rescore, --exhaustiveness 8, --num_modes 9,
                  --seed 20261213, --workers 6, --cpu_per_worker 4
  - Computes 5HU1 vs 4DJV score deltas, heavy-atom in-place pose RMSD & centroid shift,
    catalytic Asp contacts, stereoisomer spread, and 4DJV Youden J (6.7674) / strict rescue flags.
  - Strictly read-only on all original ChEMBL files and 5HU1 master outputs.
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
from scipy.stats import spearmanr

rdBase.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[3]
EXP = ROOT / "experiment"
REINV_DIR = EXP / "reinvent4_expansion"
DOCK_5H = REINV_DIR / "docking_5HU1_ASP289H"
OUT_DIR = REINV_DIR / "crossdock_4DJV"
BATCH_DIR = OUT_DIR / "batches"

REC_4DJV_REL = "docking_prep/receptors/4DJV_aligned_ASP93H_ASP289m.pdb"
BOX_4DJV_REL = "docking_prep/native_ligands/4DJV_0KM_aligned_native.sdf"
DOCKER_RUNNER_REL = "docking_prep/docker_parallel_gnina.py"

SEED = 20261213
WORKERS = 6
CPU_PER_WORKER = 4
AUTOBOX_ADD = 4.0
EXHAUSTIVENESS = 8
NUM_MODES = 9
BATCH_SIZE = 125
THR_Y4 = 6.7674  # Validated 4DJV Selection-calibrated Youden J (Lockbox OR=2.85, p=0.0094)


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


def heavy_atom_inplace_rmsd_and_centroid(mol_a: Chem.Mol, mol_b: Chem.Mol) -> tuple[float, float]:
    def strip_h(m: Chem.Mol):
        rw = Chem.RWMol(m)
        h_idxs = [a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum() == 1]
        for idx in sorted(h_idxs, reverse=True):
            rw.RemoveAtom(idx)
        m_noh = rw.GetMol()
        conf = m_noh.GetConformer()
        pts = np.array(
            [[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]
             for i in range(m_noh.GetNumAtoms())],
            dtype=float,
        )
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
        rmsd = float(np.sqrt(np.mean(np.sum((pts_a - pts_b) ** 2, axis=1))))
        return round(rmsd, 3), round(centroid_shift, 3)
    best = 1e9
    for match in matches:
        p_m = pts_b[list(match)]
        r = float(np.sqrt(np.mean(np.sum((pts_a - p_m) ** 2, axis=1))))
        if r < best:
            best = r
    return round(best, 3), round(centroid_shift, 3)


def run_gnina_4djv_batch(in_sdf: Path, out_sdf: Path, out_meta: Path) -> dict[str, Any]:
    if out_sdf.exists() and out_meta.exists() and out_sdf.stat().st_size > 0:
        meta = json.loads(out_meta.read_text(encoding="utf-8"))
        print(f"[SKIP DONE] {out_sdf.name} (inst={meta.get('n_instances')}, gpu={meta.get('wall_seconds')}s)", flush=True)
        return meta

    rel_in = in_sdf.relative_to(EXP).as_posix()
    rel_out = out_sdf.relative_to(EXP).as_posix()
    rel_meta = out_meta.relative_to(EXP).as_posix()
    cmd = [
        "docker", "run", "--rm", "--gpus", "all",
        "-v", f"{EXP}:/exp",
        "gnina/gnina:v1.3.3",
        "python3", f"/exp/{DOCKER_RUNNER_REL}",
        "--receptor", f"/exp/{REC_4DJV_REL}",
        "--autobox_ligand", f"/exp/{BOX_4DJV_REL}",
        "--ligand_sdf", f"/exp/{rel_in}",
        "--out_sdf", f"/exp/{rel_out}",
        "--out_meta", f"/exp/{rel_meta}",
        "--cnn", "default",
        "--autobox_add", str(AUTOBOX_ADD),
        "--exhaustiveness", str(EXHAUSTIVENESS),
        "--num_modes", str(NUM_MODES),
        "--cnn_scoring", "rescore",
        "--seed", str(SEED),
        "--workers", str(WORKERS),
        "--cpu_per_worker", str(CPU_PER_WORKER),
    ]
    t0 = time.perf_counter()
    res = subprocess.run(cmd, capture_output=True, text=True)
    wall_incl = round(time.perf_counter() - t0, 2)
    if res.returncode != 0:
        raise RuntimeError(
            f"4DJV GNINA batch failed ({rel_out}):\nSTDOUT:\n{res.stdout[-2000:]}\nSTDERR:\n{res.stderr[-2000:]}"
        )
    meta = json.loads(out_meta.read_text(encoding="utf-8"))
    meta["wall_seconds_incl_docker"] = wall_incl
    meta["completed_at"] = datetime.now().isoformat(timespec="seconds")
    out_meta.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(
        f"[DONE] {out_sdf.name}: inst={meta['n_instances']}, gpu={meta['wall_seconds']}s "
        f"({meta['sec_per_instance']} s/inst), VRAM={meta['gpu_stats'].get('peak_vram_mib')} MiB",
        flush=True,
    )
    return meta


def parse_docked_sdf_4djv(
    docked_sdf_paths: list[Path],
    manifest: pd.DataFrame,
    compound_ids: list[str],
    asp_coords: dict[str, np.ndarray],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, Chem.Mol]]:
    poses_by_inst: dict[str, list[dict[str, Any]]] = {}
    top1_mol_by_inst: dict[str, tuple[float, Chem.Mol]] = {}

    for spath in docked_sdf_paths:
        suppl = Chem.SDMolSupplier(str(spath), removeHs=False, sanitize=False)
        for mol in suppl:
            if mol is None:
                continue
            inst_id = mol.GetProp("_Name").strip()
            if not inst_id:
                continue
            try:
                cnn_score = float(mol.GetProp("CNNscore"))
                cnn_aff = float(mol.GetProp("CNNaffinity"))
                cnn_vs = float(mol.GetProp("CNN_VS"))
                min_aff = float(mol.GetProp("minimizedAffinity"))
                cnn_aff_var = float(mol.GetProp("CNNaffinity_variance")) if mol.HasProp("CNNaffinity_variance") else float("nan")
            except Exception:
                continue
            poses_by_inst.setdefault(inst_id, []).append({
                "CNNscore": cnn_score,
                "CNNaffinity": cnn_aff,
                "CNN_VS": cnn_vs,
                "minimizedAffinity": min_aff,
                "CNNaffinity_variance": cnn_aff_var,
                "ASP93_dist_A": min_polar_dist(mol, asp_coords["ASP93"]),
                "ASP289_dist_A": min_polar_dist(mol, asp_coords["ASP289"]),
            })
            prev = top1_mol_by_inst.get(inst_id)
            if prev is None or cnn_score > prev[0]:
                top1_mol_by_inst[inst_id] = (cnn_score, mol)

    inst_rows: list[dict[str, Any]] = []
    for mrow in manifest.to_dict(orient="records"):
        inst_id = str(mrow["instance_id"])
        plist = poses_by_inst.get(inst_id, [])
        if not plist:
            inst_rows.append({**mrow, "n_poses": 0, "top1_CNNaffinity": np.nan})
            continue
        top1 = sorted(plist, key=lambda x: x["CNNscore"], reverse=True)[0]
        d93, d289 = top1["ASP93_dist_A"], top1["ASP289_dist_A"]
        c93 = int(not math.isnan(d93) and d93 <= 3.5)
        c289 = int(not math.isnan(d289) and d289 <= 3.5)
        best_aff = max(p["CNNaffinity"] for p in plist)
        best_vs = max(p["CNN_VS"] for p in plist)
        best_vina = min(p["minimizedAffinity"] for p in plist)
        inst_rows.append({
            **mrow,
            "n_poses": len(plist),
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
            "best_CNNaffinity_any_pose": round(best_aff, 4),
            "best_CNN_VS_any_pose": round(best_vs, 4),
            "best_Vina_neg_any_pose": round(-best_vina, 3),
            "best_minimizedAffinity_any_pose": round(best_vina, 3),
        })
    per_inst = pd.DataFrame(inst_rows)

    iso_rows: list[dict[str, Any]] = []
    for iso_id, grp in per_inst.groupby("isomer_id", sort=False):
        first = grp.iloc[0]
        valid = grp.dropna(subset=["top1_CNNaffinity"])
        if valid.empty:
            iso_rows.append({"compound_id": first["compound_id"], "isomer_id": iso_id, "CNNaffinity": np.nan})
            continue
        ba = valid.loc[valid["top1_CNNaffinity"].idxmax()]
        bv = valid.loc[valid["top1_CNN_VS"].idxmax()]
        iso_rows.append({
            "compound_id": first["compound_id"],
            "isomer_id": iso_id,
            "n_isomers_enumerated": int(first["n_isomers_enumerated"]),
            "n_conformers_docked": int(len(valid)),
            "isomer_smiles_neutral": first["isomer_smiles_neutral"],
            "isomer_smiles_pH5": first["isomer_smiles_pH5"],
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
            "min_minimizedAffinity": float(valid["best_minimizedAffinity_any_pose"].min()),
            "winning_conformer_by_CNN_VS": bv["instance_id"],
        })
    per_iso = pd.DataFrame(iso_rows)

    iso_by_cmp = {cid: grp for cid, grp in per_iso.groupby("compound_id", sort=False)}
    inst_by_cmp = {cid: grp for cid, grp in per_inst.groupby("compound_id", sort=False)}
    cmp_rows: list[dict[str, Any]] = []
    best_mol_by_cid: dict[str, Chem.Mol] = {}

    for cid in compound_ids:
        igrp = iso_by_cmp.get(cid)
        if igrp is None or igrp.dropna(subset=["CNNaffinity"]).empty:
            cmp_rows.append({"denovo_id": cid, "dock4djv_status": "failed", "dock4djv_CNNaffinity": np.nan})
            continue
        valid = igrp.dropna(subset=["CNNaffinity"])
        ba = valid.loc[valid["CNNaffinity"].idxmax()]
        bv = valid.loc[valid["max_CNN_VS"].idxmax()]
        win_inst = str(ba["winning_conformer_by_CNNaffinity"])
        if win_inst in top1_mol_by_inst:
            best_mol_by_cid[cid] = top1_mol_by_inst[win_inst][1]
        aff_spread = float(valid["CNNaffinity"].max() - valid["CNNaffinity"].min()) if len(valid) > 1 else 0.0
        vs_spread = float(valid["max_CNN_VS"].max() - valid["max_CNN_VS"].min()) if len(valid) > 1 else 0.0
        cmp_rows.append({
            "denovo_id": cid,
            "dock4djv_status": "ok",
            "dock4djv_n_isomers_docked": int(len(valid)),
            "dock4djv_n_instances_docked": int(inst_by_cmp[cid]["top1_CNNaffinity"].notna().sum()),
            "dock4djv_winning_isomer_by_CNNaffinity": ba["isomer_id"],
            "dock4djv_winning_instance_by_CNNaffinity": win_inst,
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
            "dock4djv_isomer_CNNaffinity_spread": round(aff_spread, 4),
            "dock4djv_isomer_CNN_VS_spread": round(vs_spread, 4),
            "iso4d_min_CNNaffinity": round(float(valid["CNNaffinity"].min()), 4),
            "iso4d_mean_CNNaffinity": round(float(valid["CNNaffinity"].mean()), 4),
        })
    per_cmp = pd.DataFrame(cmp_rows)
    return per_inst, per_iso, per_cmp, best_mol_by_cid


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    BATCH_DIR.mkdir(parents=True, exist_ok=True)
    t_all0 = time.perf_counter()

    print("[1/4] Loading 601 union membership & extracting identical 1,613 pH 5.0 instances from 5HU1 batches...", flush=True)
    dn_ann = pd.read_csv(DOCK_5H / "denovo_5HU1_integrated_analysis_annotated.tsv.gz", sep="\t")
    union_df = dn_ann[dn_ann["preview_4djv_union"] == 1].copy().reset_index(drop=True)
    assert len(union_df) == 601, f"Expected 601 union compounds, got {len(union_df)}"

    def cohort_label(r: dict[str, Any]) -> str:
        if r["preview_optB_7007_asp35"] and r["preview_pareto_P3"]:
            return "OptionB_AND_Pareto"
        if r["preview_optB_7007_asp35"]:
            return "OptionB_only"
        if r["preview_pareto_P3"]:
            return "Pareto_only"
        if r["preview_clash_vina_gt0"] and r["preview_elen_bulky"]:
            return "Rescue_Clash_AND_Elen"
        if r["preview_clash_vina_gt0"]:
            return "Rescue_Clash"
        return "Rescue_Elen"

    union_df["cohort_group"] = [cohort_label(r) for r in union_df.to_dict(orient="records")]
    union_ids = set(union_df["denovo_id"].astype(str).tolist())
    union_df[
        ["denovo_id", "docking_batch", "cohort_group", "primary_track", "in_trackA", "in_trackB", "in_trackC",
         "preview_clash_vina_gt0", "preview_elen_bulky", "preview_optB_7007_asp35",
         "preview_pareto_P1", "preview_pareto_P2", "preview_pareto_P3", "preview_joint_pareto_P3"]
    ].to_csv(OUT_DIR / "union_601_membership.tsv", sep="\t", index=False, lineterminator="\n")

    # Extract exact identical input SDF blocks & manifest rows from 5HU1 batches
    union_in_sdf = OUT_DIR / "union_601_input_pH5.sdf"
    union_manifest_tsv = OUT_DIR / "union_601_manifest.tsv"
    if not (union_in_sdf.exists() and union_manifest_tsv.exists() and union_in_sdf.stat().st_size > 0):
        needed_batches = sorted(union_df["docking_batch"].unique().tolist())
        manifest_parts = []
        sdf_blocks_by_inst: dict[str, str] = {}
        for btag in needed_batches:
            m = pd.read_csv(DOCK_5H / "batches" / f"{btag}_manifest.tsv", sep="\t")
            m_sub = m[m["compound_id"].astype(str).isin(union_ids)].copy()
            manifest_parts.append(m_sub)
            keep_insts = set(m_sub["instance_id"].astype(str).tolist())
            raw_txt = (DOCK_5H / "batches" / f"{btag}_input_pH5.sdf").read_text(encoding="utf-8", errors="replace")
            for blk in raw_txt.split("$$$$"):
                if not blk.strip():
                    continue
                b_clean = blk[2:] if blk.startswith("\r\n") else (blk[1:] if blk.startswith("\n") else blk)
                first_line = b_clean.splitlines()[0].strip() if b_clean.splitlines() else ""
                if first_line in keep_insts:
                    sdf_blocks_by_inst[first_line] = (b_clean if b_clean.endswith("\n") else b_clean + "\n") + "$$$$\n"
        union_manifest = pd.concat(manifest_parts, ignore_index=True)
        # Preserve exact union_df compound order
        ord_map = {cid: i for i, cid in enumerate(union_df["denovo_id"].astype(str).tolist())}
        union_manifest["_ord"] = union_manifest["compound_id"].astype(str).map(ord_map)
        union_manifest = union_manifest.sort_values(["_ord", "instance_id"]).drop(columns=["_ord"]).reset_index(drop=True)
        assert len(sdf_blocks_by_inst) == len(union_manifest), f"SDF block count {len(sdf_blocks_by_inst)} vs manifest {len(union_manifest)}"
        union_manifest.to_csv(union_manifest_tsv, sep="\t", index=False, lineterminator="\n")
        with union_in_sdf.open("w", encoding="utf-8") as fout:
            for iid in union_manifest["instance_id"].astype(str).tolist():
                fout.write(sdf_blocks_by_inst[iid])
        print(f"  -> Extracted {len(union_manifest)} identical instances for {len(union_df)} union compounds.", flush=True)
    else:
        union_manifest = pd.read_csv(union_manifest_tsv, sep="\t")
        print(f"  -> Reusing extracted {len(union_manifest)} instances for {len(union_df)} union compounds.", flush=True)

    # Split into checkpointed batches by compound (125 compounds/batch -> 5 batches)
    print("[2/4] Running checkpointed 4DJV GNINA GPU cross-docking batches...", flush=True)
    n_batches = math.ceil(len(union_df) / BATCH_SIZE)
    all_raw_blocks: dict[str, str] = {}
    raw_all_in = union_in_sdf.read_text(encoding="utf-8", errors="replace")
    for blk in raw_all_in.split("$$$$"):
        if not blk.strip():
            continue
        b_clean = blk[2:] if blk.startswith("\r\n") else (blk[1:] if blk.startswith("\n") else blk)
        first_line = b_clean.splitlines()[0].strip() if b_clean.splitlines() else ""
        if first_line:
            all_raw_blocks[first_line] = (b_clean if b_clean.endswith("\n") else b_clean + "\n") + "$$$$\n"

    batch_metas = []
    docked_sdf_paths = []
    for b in range(n_batches):
        tag = f"batch4d_{b:03d}"
        i0 = b * BATCH_SIZE
        i1 = min(len(union_df), (b + 1) * BATCH_SIZE)
        b_cids = set(union_df.iloc[i0:i1]["denovo_id"].astype(str).tolist())
        b_insts = union_manifest[union_manifest["compound_id"].astype(str).isin(b_cids)]["instance_id"].astype(str).tolist()
        b_in_sdf = BATCH_DIR / f"{tag}_input_pH5.sdf"
        b_out_sdf = BATCH_DIR / f"{tag}_docked.sdf"
        b_meta_json = BATCH_DIR / f"{tag}_timing.json"
        if not b_in_sdf.exists() or b_in_sdf.stat().st_size == 0:
            with b_in_sdf.open("w", encoding="utf-8") as fout:
                for iid in b_insts:
                    fout.write(all_raw_blocks[iid])
        meta = run_gnina_4djv_batch(b_in_sdf, b_out_sdf, b_meta_json)
        batch_metas.append(meta)
        docked_sdf_paths.append(b_out_sdf)

    print("[3/4] Parsing 4DJV poses, computing 5HU1 vs 4DJV RMSD, and writing 3-level tables & SDFs...", flush=True)
    asp_4djv = get_asp_coords(EXP / REC_4DJV_REL)
    per_inst_4, per_iso_4, per_cmp_4, best4_mols_by_cid = parse_docked_sdf_4djv(
        docked_sdf_paths, union_manifest, union_df["denovo_id"].astype(str).tolist(), asp_4djv
    )
    assert len(per_cmp_4) == 601 and int((per_cmp_4["dock4djv_status"] == "ok").sum()) == 601, "4DJV coverage < 100%!"
    assert int(per_cmp_4["denovo_id"].duplicated().sum()) == 0

    per_inst_4.to_csv(OUT_DIR / "denovo_4DJV_union601_per_instance.tsv.gz", sep="\t", index=False, compression="gzip", lineterminator="\n")
    per_iso_4.to_csv(OUT_DIR / "denovo_4DJV_union601_per_isomer.tsv.gz", sep="\t", index=False, compression="gzip", lineterminator="\n")
    per_cmp_4.to_csv(OUT_DIR / "denovo_4DJV_union601_per_compound.tsv.gz", sep="\t", index=False, compression="gzip", lineterminator="\n")

    # Compress all 4DJV poses & best pose per compound
    win_inst_4 = {
        str(r["dock4djv_winning_instance_by_CNNaffinity"]): r
        for r in per_cmp_4.to_dict(orient="records")
        if r["dock4djv_status"] == "ok"
    }
    best4_written: set[str] = set()
    total_poses_4 = 0
    with gzip.open(OUT_DIR / "denovo_4DJV_union601_all_poses.sdf.gz", "wt", encoding="utf-8") as fall, \
         gzip.open(OUT_DIR / "denovo_4DJV_union601_best_pose_per_compound.sdf.gz", "wt", encoding="utf-8") as fbest:
        for spath in docked_sdf_paths:
            raw_txt = spath.read_text(encoding="utf-8", errors="replace")
            fall.write(raw_txt)
            best_in_b: dict[str, tuple[float, str]] = {}
            for blk in raw_txt.split("$$$$"):
                if not blk.strip():
                    continue
                total_poses_4 += 1
                b_clean = blk[2:] if blk.startswith("\r\n") else (blk[1:] if blk.startswith("\n") else blk)
                lines = b_clean.splitlines()
                first_line = lines[0].strip() if lines else ""
                if first_line in win_inst_4:
                    sv = -1.0
                    for li, ln in enumerate(lines):
                        if ln.startswith("> <CNNscore>") and li + 1 < len(lines):
                            try:
                                sv = float(lines[li + 1].strip())
                            except Exception:
                                pass
                            break
                    prev = best_in_b.get(first_line)
                    if prev is None or sv > prev[0]:
                        best_in_b[first_line] = (sv, b_clean)
            for iid, (_, btxt) in best_in_b.items():
                if iid in best4_written:
                    continue
                crow = win_inst_4[iid]
                extra = (
                    f"> <denovo_id>\n{crow['denovo_id']}\n\n"
                    f"> <dock4djv_winning_isomer_by_CNNaffinity>\n{crow['dock4djv_winning_isomer_by_CNNaffinity']}\n\n"
                    f"> <ASP93_dist_A>\n{crow['dock4djv_ASP93_dist_A']}\n\n"
                    f"> <ASP289_dist_A>\n{crow['dock4djv_ASP289_dist_A']}\n\n"
                )
                if not btxt.endswith("\n"):
                    btxt += "\n"
                fbest.write(btxt + extra + "$$$$\n")
                best4_written.add(iid)

    # Load 5HU1 best poses for 3D heavy-atom in-place RMSD
    best5_mols_by_cid: dict[str, Chem.Mol] = {}
    with gzip.open(DOCK_5H / "denovo_5HU1_ASP289H_best_pose_per_compound.sdf.gz", "rt", encoding="utf-8", errors="replace") as f5:
        raw5 = f5.read()
    for blk in raw5.split("$$$$"):
        if not blk.strip():
            continue
        b_clean = blk[2:] if blk.startswith("\r\n") else (blk[1:] if blk.startswith("\n") else blk)
        lines = b_clean.splitlines()
        cid_found = None
        for li, ln in enumerate(lines):
            if ln.startswith("> <denovo_id>") and li + 1 < len(lines):
                cid_found = lines[li + 1].strip()
                break
        if cid_found in union_ids:
            m5 = Chem.MolFromMolBlock(b_clean, removeHs=False, sanitize=False)
            if m5 is not None:
                best5_mols_by_cid[cid_found] = m5

    print("[4/4] Building unified 5HU1 vs 4DJV comparison table & exact Option C / C1 / C2 flags...", flush=True)
    comp = union_df.merge(per_cmp_4, on="denovo_id", how="left", validate="one_to_one")
    comp["LE_CNN_4DJV"] = np.round(comp["dock4djv_CNNaffinity"] / comp["n_heavy_atoms"].replace(0, np.nan), 4)
    comp["LLE_CNN_4DJV"] = np.round(comp["dock4djv_CNNaffinity"] - comp["logP"], 4)
    comp["delta_CNNaffinity_4DJV_minus_5HU1"] = np.round(comp["dock4djv_CNNaffinity"] - comp["docking_CNNaffinity"], 4)
    comp["delta_CNNscore_4DJV_minus_5HU1"] = np.round(comp["dock4djv_CNNscore_at_best_CNNaff"] - comp["docking_CNNscore_at_best_CNNaff"], 4)
    comp["delta_Vina_4DJV_minus_5HU1"] = np.round(comp["dock4djv_minimizedAffinity_at_best_CNNaff"] - comp["docking_minimizedAffinity_at_best_CNNaff"], 3)
    comp["max_2state_CNNaffinity"] = np.round(np.maximum(comp["docking_CNNaffinity"], comp["dock4djv_CNNaffinity"]), 4)
    comp["min_2state_CNNaffinity"] = np.round(np.minimum(comp["docking_CNNaffinity"], comp["dock4djv_CNNaffinity"]), 4)
    comp["same_winning_isomer_5HU1_4DJV"] = (
        comp["winning_isomer_by_CNNaffinity"].astype(str) == comp["dock4djv_winning_isomer_by_CNNaffinity"].astype(str)
    ).astype(int)

    rmsds, cshifts = [], []
    for cid in comp["denovo_id"].astype(str).tolist():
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

    # Exact identical 4DJV pass & rescue rules (same as tier1_crossdock_4DJV/run_4djv_crossdock.py)
    comp["in_rescue156"] = ((comp["preview_clash_vina_gt0"] == 1) | (comp["preview_elen_bulky"] == 1)).astype(int)
    comp["pass_4djv_noclash_pose"] = (
        (comp["dock4djv_minimizedAffinity_at_best_CNNaff"] < 0.0)
        & (comp["dock4djv_CNNscore_at_best_CNNaff"] >= 0.50)
    ).astype(int)
    comp["pass_4djv_youden"] = (
        (comp["pass_4djv_noclash_pose"] == 1)
        & (comp["dock4djv_CNNaffinity"] >= THR_Y4)
    ).astype(int)
    comp["pass_4djv_youden_asp35"] = (
        (comp["pass_4djv_youden"] == 1)
        & (comp["dock4djv_asp_any_contact_le_3_5A"] == 1)
    ).astype(int)
    comp["rescued_4djv_strict"] = (
        (comp["in_rescue156"] == 1)
        & (comp["gnn_3of3"] == 1)
        & (comp["pass_4djv_youden_asp35"] == 1)
    ).astype(int)
    comp["chiral_resolution_flag"] = (
        (comp["n_isomers_enumerated"] > 1)
        & ((comp["isomer_CNNaffinity_spread"] >= 0.50) | (comp["dock4djv_isomer_CNNaffinity_spread"] >= 0.50))
    ).astype(int)

    comp.to_csv(OUT_DIR / "denovo_union601_5HU1_vs_4DJV_comparison.tsv.gz", sep="\t", index=False, compression="gzip", lineterminator="\n")

    rho_aff, p_aff = spearmanr(comp["docking_CNNaffinity"], comp["dock4djv_CNNaffinity"])
    rho_cs, p_cs = spearmanr(comp["docking_CNNscore_at_best_CNNaff"], comp["dock4djv_CNNscore_at_best_CNNaff"])
    total_gpu_s = round(sum(float(m.get("wall_seconds", 0.0)) for m in batch_metas), 2)
    peak_vram = max(m["gpu_stats"].get("peak_vram_mib", 0) or 0 for m in batch_metas)
    clash_sub = comp[comp["preview_clash_vina_gt0"] == 1]

    summary = {
        "completed_utc": datetime.now().isoformat(timespec="seconds"),
        "protocol_matches_chembl_4djv_100pct": True,
        "integrity": {
            "union_input_compounds": 601,
            "compounds_docked_ok": int((per_cmp_4["dock4djv_status"] == "ok").sum()),
            "coverage_pct": 100.0,
            "total_isomers_docked": int(per_iso_4["CNNaffinity"].notna().sum()),
            "total_instances_docked": int(per_inst_4["top1_CNNaffinity"].notna().sum()),
            "total_poses_written_sdf_gz": int(total_poses_4),
            "best_poses_written_sdf_gz": int(len(best4_written)),
        },
        "runtime_and_gpu": {
            "n_batches": n_batches,
            "total_4djv_gnina_gpu_seconds": total_gpu_s,
            "total_4djv_gnina_gpu_minutes": round(total_gpu_s / 60.0, 2),
            "mean_sec_per_instance": round(total_gpu_s / len(union_manifest), 3),
            "peak_vram_mib": int(peak_vram),
            "total_script_wall_seconds": round(time.perf_counter() - t_all0, 2),
        },
        "cross_receptor_comparison": {
            "spearman_CNNaffinity_rho": round(float(rho_aff), 4),
            "spearman_CNNaffinity_p": float(p_aff),
            "spearman_CNNscore_rho": round(float(rho_cs), 4),
            "5HU1_CNNaff_median": round(float(comp["docking_CNNaffinity"].median()), 3),
            "4DJV_CNNaff_median": round(float(comp["dock4djv_CNNaffinity"].median()), 3),
            "delta_CNNaff_median": round(float(comp["delta_CNNaffinity_4DJV_minus_5HU1"].median()), 3),
            "pose_RMSD_median_A": round(float(comp["pose_RMSD_5HU1_vs_4DJV_A"].median()), 3),
            "pose_RMSD_le_2_0A_pct": round(float((comp["pose_RMSD_5HU1_vs_4DJV_A"] <= 2.0).mean() * 100.0), 1),
            "clash47_vina_5hu1_median": round(float(clash_sub["docking_minimizedAffinity_at_best_CNNaff"].median()), 2),
            "clash47_vina_4djv_median": round(float(clash_sub["dock4djv_minimizedAffinity_at_best_CNNaff"].median()), 2),
            "clash47_resolved_vina_lt0_pct": round(float((clash_sub["dock4djv_minimizedAffinity_at_best_CNNaff"] < 0.0).mean() * 100.0), 1),
            "4DJV_any_asp35_pct": round(float(comp["dock4djv_asp_any_contact_le_3_5A"].mean() * 100.0), 1),
            "4DJV_dual_asp35_pct": round(float(comp["dock4djv_asp_dual_contact_le_3_5A"].mean() * 100.0), 1),
            "pass_4djv_youden_count": int(comp["pass_4djv_youden"].sum()),
            "pass_4djv_youden_asp35_count": int(comp["pass_4djv_youden_asp35"].sum()),
            "rescued_4djv_strict_count": int(comp["rescued_4djv_strict"].sum()),
            "rescued_from_clash_count": int(((comp["rescued_4djv_strict"] == 1) & (comp["preview_clash_vina_gt0"] == 1)).sum()),
            "rescued_from_elen_only_count": int(((comp["rescued_4djv_strict"] == 1) & (comp["preview_clash_vina_gt0"] == 0)).sum()),
        },
    }
    (OUT_DIR / "denovo_4DJV_union601_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("[DONE] 601-compound 4DJV cross-docking completed cleanly!", flush=True)
    print(json.dumps(summary["cross_receptor_comparison"], indent=2), flush=True)


if __name__ == "__main__":
    main()
