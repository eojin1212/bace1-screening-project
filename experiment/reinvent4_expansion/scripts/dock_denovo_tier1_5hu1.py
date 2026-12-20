"""Resumable batch-checkpointed GNINA GPU docking pipeline for all 2,758 REINVENT4 Novel Tier 1 candidates.

100% identical frozen validated protocol to experiment/tier1_docking_5HU1_ASP289H/run_tier1_docking.py:
  - Receptor: 5HU1_ASP93m_ASP289H.pdb (mature Asp32- / Asp228H, closed flap)
  - Autobox: 5HU1_66F_native.sdf, --autobox_add 4.0
  - GNINA v1.3.3: --cnn default, --cnn_scoring rescore, --exhaustiveness 8,
                  --num_modes 9, --seed 20261213, --workers 6, --cpu_per_worker 4
  - Ligand prep: stereoisomer enumeration (max=4, onlyUnassigned=True, seed=20261213),
                 OpenBabel pH 5.0 protonation, RDKit ETKDGv3 + MMFF94s/UFF multi-ring-pucker (max=2),
                 relaxed chirality + OpenBabel --gen3d fallback, plus dedicated automatic retry pass
                 for any failed compounds.
  - Preserves per-instance, per-stereoisomer, per-compound tables, all poses (.sdf.gz),
    best-pose-per-compound (.sdf.gz), catalytic ASP93/ASP289 polar contact distances,
    stereoisomer uncertainty (spread & chiral_resolution_flag), LE_CNN, LLE_CNN, AD, and all
    143 original BACE1 + ADMET-AI 104-col + provenance columns.
  - Strictly read-only on all existing ChEMBL research results. Does NOT run 4DJV cross-docking.
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import subprocess
import time
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdMolTransforms
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions

rdBase.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[3]
EXP = ROOT / "experiment"
REINV_DIR = EXP / "reinvent4_expansion"
OUT_DIR = REINV_DIR / "docking_5HU1_ASP289H"
BATCH_DIR = OUT_DIR / "batches"

TIER1_INPUT = REINV_DIR / "evaluation" / "denovo_tier1_candidates.tsv.gz"
MERGED_MASTER_OUT = OUT_DIR / "denovo_tier1_docking_5HU1_ASP289H_master.tsv.gz"

RECEPTOR_REL_EXP = "docking_prep/receptors/5HU1_ASP93m_ASP289H.pdb"
AUTOBOX_REL_EXP = "docking_prep/native_ligands/5HU1_66F_native.sdf"
DOCKER_RUNNER_REL_EXP = "docking_prep/docker_parallel_gnina.py"

SEED = 20261213
PH = 5.0
MAX_STEREOISOMERS = 4
MAX_RING_PUCKERS = 2
BATCH_SIZE = 100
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


def enumerate_isomers(smiles: str, max_iso: int = MAX_STEREOISOMERS) -> list[str]:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return []
    opts = StereoEnumerationOptions(
        tryEmbedding=False,
        onlyUnassigned=True,
        unique=True,
        maxIsomers=max_iso,
        rand=SEED,
    )
    isos = list(EnumerateStereoisomers(mol, options=opts))
    if not isos:
        return [Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)]
    return [Chem.MolToSmiles(m, canonical=True, isomericSmiles=True) for m in isos]


def get_nonaromatic_ring_torsions(mol: Chem.Mol) -> list[tuple[int, int, int, int]]:
    ri = mol.GetRingInfo()
    torsions: list[tuple[int, int, int, int]] = []
    for ring in ri.AtomRings():
        if len(ring) < 4:
            continue
        if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            continue
        n = len(ring)
        for k in range(n):
            torsions.append((ring[k], ring[(k + 1) % n], ring[(k + 2) % n], ring[(k + 3) % n]))
    return torsions


def ring_torsion_vector(mol: Chem.Mol, conf_id: int, torsions: list[tuple[int, int, int, int]]) -> np.ndarray:
    conf = mol.GetConformer(conf_id)
    return np.array([rdMolTransforms.GetDihedralDeg(conf, a, b, c, d) for a, b, c, d in torsions], dtype=float)


def max_angle_diff_deg(v1: np.ndarray, v2: np.ndarray) -> float:
    diff = np.abs(v1 - v2) % 360.0
    diff = np.minimum(diff, 360.0 - diff)
    return float(diff.max()) if len(diff) else 0.0


def batch_obabel_protonate(smi_records: list[tuple[str, str]], bdir: Path, tag: str) -> dict[str, str]:
    in_smi = bdir / f"{tag}_tmp_in.smi"
    out_smi = bdir / f"{tag}_tmp_out.smi"
    in_smi.write_text("\n".join(f"{smi}\t{cid}" for cid, smi in smi_records) + "\n", encoding="utf-8")
    rel_in = in_smi.relative_to(EXP).as_posix()
    rel_out = out_smi.relative_to(EXP).as_posix()
    cmd = [
        "docker", "run", "--rm",
        "-v", f"{EXP}:/exp",
        "gnina/gnina:v1.3.3",
        "obabel", "-ismi", f"/exp/{rel_in}", "-osmi", "-O", f"/exp/{rel_out}", "-p", str(PH),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"obabel batch protonation failed ({tag}): {res.stderr[-1500:]}")
    prot_map: dict[str, str] = {}
    for line in out_smi.read_text(encoding="utf-8").splitlines():
        parts = line.strip().split()
        if len(parts) >= 2:
            prot_map[parts[1]] = parts[0]
    in_smi.unlink(missing_ok=True)
    out_smi.unlink(missing_ok=True)
    return prot_map


def obabel_gen3d_fallback(smiles: str, iso_id: str, bdir: Path, tag: str) -> Chem.Mol | None:
    in_smi = bdir / f"{tag}_fb_in.smi"
    out_sdf = bdir / f"{tag}_fb_out.sdf"
    in_smi.write_text(f"{smiles}\t{iso_id}\n", encoding="utf-8")
    rel_in = in_smi.relative_to(EXP).as_posix()
    rel_out = out_sdf.relative_to(EXP).as_posix()
    cmd = [
        "docker", "run", "--rm",
        "-v", f"{EXP}:/exp",
        "gnina/gnina:v1.3.3",
        "obabel", "-ismi", f"/exp/{rel_in}", "-osdf", "-O", f"/exp/{rel_out}", "--gen3d",
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    mol = None
    if res.returncode == 0 and out_sdf.exists() and out_sdf.stat().st_size > 0:
        suppl = Chem.SDMolSupplier(str(out_sdf), removeHs=False, sanitize=False)
        for m in suppl:
            if m is not None and m.GetNumConformers() > 0:
                mol = m
                break
    in_smi.unlink(missing_ok=True)
    out_sdf.unlink(missing_ok=True)
    return mol


def prepare_batch_ligands(batch_df: pd.DataFrame, tag: str, force_obabel_gen3d: bool = False) -> tuple[Path, Path, Path, float]:
    """Prepare pH 5.0 stereoisomer + multi-ring-pucker 3D SDF for one batch."""
    t0 = time.perf_counter()
    in_sdf = BATCH_DIR / f"{tag}_input_pH5.sdf"
    manifest_tsv = BATCH_DIR / f"{tag}_manifest.tsv"
    fail_tsv = BATCH_DIR / f"{tag}_failures.tsv"

    iso_rows: list[dict[str, Any]] = []
    failures: list[dict[str, Any]] = []

    for row in batch_df.to_dict(orient="records"):
        cid = str(row["denovo_id"])
        smi = str(row["canonical_smiles"])
        isos = enumerate_isomers(smi, max_iso=MAX_STEREOISOMERS)
        if not isos:
            failures.append({
                "batch": tag, "compound_id": cid, "isomer_id": "",
                "stage": "smiles_parse", "severity": "error", "detail": "RDKit MolFromSmiles failed",
            })
            continue
        for idx, is_smi in enumerate(isos, 1):
            iso_rows.append({
                "compound_id": cid,
                "isomer_id": f"{cid}__iso{idx}",
                "n_isomers_enumerated": len(isos),
                "isomer_smiles_neutral": is_smi,
            })

    prot_map = batch_obabel_protonate(
        [(r["isomer_id"], r["isomer_smiles_neutral"]) for r in iso_rows], BATCH_DIR, tag
    )

    writer = Chem.SDWriter(str(in_sdf))
    conf_records: list[dict[str, Any]] = []
    embedded_by_cmp: dict[str, int] = {}
    failed_isos_for_fallback: list[tuple[dict[str, Any], str]] = []

    for r in iso_rows:
        cid = r["compound_id"]
        iso_id = r["isomer_id"]
        psmi = prot_map.get(iso_id, r["isomer_smiles_neutral"])
        mol0 = Chem.MolFromSmiles(psmi)
        if mol0 is None:
            psmi = r["isomer_smiles_neutral"]
            mol0 = Chem.MolFromSmiles(psmi)
            failures.append({
                "batch": tag, "compound_id": cid, "isomer_id": iso_id,
                "stage": "obabel_protonate", "severity": "fallback", "detail": "reverted_to_neutral_smiles",
            })
        if force_obabel_gen3d:
            failed_isos_for_fallback.append((r, psmi))
            continue

        formal_chg = int(Chem.GetFormalCharge(mol0))
        ring_torsions = get_nonaromatic_ring_torsions(mol0)
        has_sat_ring = len(ring_torsions) > 0
        n_embed = 20 if has_sat_ring else 4

        mol = Chem.AddHs(mol0)
        params = AllChem.ETKDGv3()
        params.randomSeed = SEED
        params.numThreads = 0
        params.maxIterations = 200
        embed_method = "ETKDGv3"
        cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=n_embed, params=params))
        if not cids:
            params.useRandomCoords = True
            params.maxIterations = 300
            embed_method = "ETKDGv3_random"
            cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=min(10, n_embed), params=params))
        if not cids:
            failed_isos_for_fallback.append((r, psmi))
            continue

        ranked: list[tuple[float, int]]
        try:
            if AllChem.MMFFHasAllMoleculeParams(mol):
                opt_res = AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=0, mmffVariant="MMFF94s", maxIters=300)
                ranked = sorted([(float(e), c) for c, (_, e) in zip(cids, opt_res)], key=lambda x: x[0])
            else:
                opt_res = AllChem.UFFOptimizeMoleculeConfs(mol, numThreads=0, maxIters=300)
                ranked = sorted([(float(e), c) for c, (_, e) in zip(cids, opt_res)], key=lambda x: x[0])
                embed_method += "_UFF"
        except Exception as exc:
            ranked = [(float("nan"), c) for c in cids]
            embed_method += "_noopt"
            failures.append({
                "batch": tag, "compound_id": cid, "isomer_id": iso_id,
                "stage": "ff_optimize", "severity": "warning", "detail": str(exc)[:160],
            })

        kept: list[tuple[float, int]] = []
        if has_sat_ring:
            e0 = ranked[0][0]
            kept_vecs: list[np.ndarray] = []
            for e, conf_id in ranked:
                if not math.isnan(e) and not math.isnan(e0) and (e - e0 > 4.0) and len(kept) >= 1:
                    break
                vec = ring_torsion_vector(mol, conf_id, ring_torsions)
                if not kept:
                    kept.append((e, conf_id))
                    kept_vecs.append(vec)
                else:
                    if all(max_angle_diff_deg(vec, kv) >= 25.0 for kv in kept_vecs):
                        kept.append((e, conf_id))
                        kept_vecs.append(vec)
                if len(kept) >= MAX_RING_PUCKERS:
                    break
        else:
            kept = [ranked[0]]

        for cidx, (e, conf_id) in enumerate(kept, 1):
            inst_id = f"{iso_id}__c{cidx}"
            mol.SetProp("_Name", inst_id)
            mol.SetProp("compound_id", cid)
            mol.SetProp("isomer_id", iso_id)
            writer.write(mol, confId=conf_id)
            conf_records.append({
                "instance_id": inst_id,
                "compound_id": cid,
                "isomer_id": iso_id,
                "conformer_rank": cidx,
                "n_isomers_enumerated": r["n_isomers_enumerated"],
                "has_saturated_ring": int(has_sat_ring),
                "formal_charge_pH5": formal_chg,
                "mmff_energy": round(float(e), 3) if not math.isnan(e) else np.nan,
                "embed_method": embed_method,
                "isomer_smiles_neutral": r["isomer_smiles_neutral"],
                "isomer_smiles_pH5": psmi,
            })
        embedded_by_cmp[cid] = embedded_by_cmp.get(cid, 0) + 1

    # Fallback pass for failed stereoisomers
    for r, psmi in failed_isos_for_fallback:
        cid = r["compound_id"]
        iso_id = r["isomer_id"]
        cmp_has_other = embedded_by_cmp.get(cid, 0) > 0
        if cmp_has_other and not force_obabel_gen3d:
            failures.append({
                "batch": tag, "compound_id": cid, "isomer_id": iso_id,
                "stage": "etkdg_embed", "severity": "skipped_epimer",
                "detail": "strained_epimer_failed_embedding_other_isomers_present",
            })
            continue

        mol0 = Chem.MolFromSmiles(psmi) or Chem.MolFromSmiles(r["isomer_smiles_neutral"])
        formal_chg = int(Chem.GetFormalCharge(mol0))
        has_sat_ring = len(get_nonaromatic_ring_torsions(mol0)) > 0
        rc = -1
        fb_method = "obabel_gen3d"
        mol = None
        if not force_obabel_gen3d:
            mol = Chem.AddHs(mol0)
            p_fb = AllChem.ETKDGv3()
            p_fb.randomSeed = SEED
            p_fb.useRandomCoords = True
            p_fb.enforceChirality = False
            p_fb.maxIterations = 500
            rc = AllChem.EmbedMolecule(mol, p_fb)
            fb_method = "ETKDGv3_random_relaxed"
        if rc != 0:
            fb_mol = obabel_gen3d_fallback(psmi, iso_id, BATCH_DIR, tag)
            if fb_mol is not None:
                mol = fb_mol
                fb_method = "obabel_gen3d"
                rc = 0
        if rc == 0 and mol is not None:
            inst_id = f"{iso_id}__c1"
            mol.SetProp("_Name", inst_id)
            mol.SetProp("compound_id", cid)
            mol.SetProp("isomer_id", iso_id)
            writer.write(mol)
            conf_records.append({
                "instance_id": inst_id,
                "compound_id": cid,
                "isomer_id": iso_id,
                "conformer_rank": 1,
                "n_isomers_enumerated": r["n_isomers_enumerated"],
                "has_saturated_ring": int(has_sat_ring),
                "formal_charge_pH5": formal_chg,
                "mmff_energy": np.nan,
                "embed_method": fb_method,
                "isomer_smiles_neutral": r["isomer_smiles_neutral"],
                "isomer_smiles_pH5": psmi,
            })
            embedded_by_cmp[cid] = embedded_by_cmp.get(cid, 0) + 1
            failures.append({
                "batch": tag, "compound_id": cid, "isomer_id": iso_id,
                "stage": "etkdg_embed", "severity": "fallback_recovered", "detail": fb_method,
            })
        else:
            failures.append({
                "batch": tag, "compound_id": cid, "isomer_id": iso_id,
                "stage": "etkdg_embed", "severity": "error", "detail": "all_3d_embedding_methods_failed",
            })

    writer.close()
    pd.DataFrame(conf_records).to_csv(manifest_tsv, sep="\t", index=False, lineterminator="\n")
    fail_cols = ["batch", "compound_id", "isomer_id", "stage", "severity", "detail"]
    pd.DataFrame(failures, columns=fail_cols).to_csv(fail_tsv, sep="\t", index=False, lineterminator="\n")
    prep_s = round(time.perf_counter() - t0, 2)
    return in_sdf, manifest_tsv, fail_tsv, prep_s


def run_batch_gnina(in_sdf: Path, out_sdf: Path, out_meta: Path) -> dict[str, Any]:
    rel_in = in_sdf.relative_to(EXP).as_posix()
    rel_out = out_sdf.relative_to(EXP).as_posix()
    rel_meta = out_meta.relative_to(EXP).as_posix()
    cmd = [
        "docker", "run", "--rm", "--gpus", "all",
        "-v", f"{EXP}:/exp",
        "gnina/gnina:v1.3.3",
        "python3", f"/exp/{DOCKER_RUNNER_REL_EXP}",
        "--receptor", f"/exp/{RECEPTOR_REL_EXP}",
        "--autobox_ligand", f"/exp/{AUTOBOX_REL_EXP}",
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
            f"GNINA batch failed ({rel_out}):\nSTDOUT:\n{res.stdout[-2000:]}\nSTDERR:\n{res.stderr[-2000:]}"
        )
    meta = json.loads(out_meta.read_text(encoding="utf-8"))
    meta["wall_seconds_incl_docker"] = wall_incl
    return meta


def parse_batch_results(
    batch_df: pd.DataFrame,
    docked_sdf: Path,
    manifest_tsv: Path,
    fail_tsv: Path,
    asp_coords: dict[str, np.ndarray],
    tag: str,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, list[dict[str, Any]]]:
    manifest = pd.read_csv(manifest_tsv, sep="\t")
    poses_by_inst: dict[str, list[dict[str, Any]]] = {}

    suppl = Chem.SDMolSupplier(str(docked_sdf), removeHs=False, sanitize=False)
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

    dock_failures: list[dict[str, Any]] = []
    inst_rows: list[dict[str, Any]] = []
    for mrow in manifest.to_dict(orient="records"):
        inst_id = str(mrow["instance_id"])
        plist = poses_by_inst.get(inst_id, [])
        if not plist:
            dock_failures.append({
                "batch": tag, "compound_id": mrow["compound_id"], "isomer_id": mrow["isomer_id"],
                "stage": "gnina_docking", "severity": "error", "detail": f"no_poses_for_{inst_id}",
            })
            inst_rows.append({
                **mrow,
                "batch": tag, "n_poses": 0,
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
        d93 = top1["ASP93_dist_A"]
        d289 = top1["ASP289_dist_A"]
        c93 = int(not math.isnan(d93) and d93 <= 3.5)
        c289 = int(not math.isnan(d289) and d289 <= 3.5)

        best_aff = max(p["CNNaffinity"] for p in plist)
        best_vs = max(p["CNN_VS"] for p in plist)
        best_vina = min(p["minimizedAffinity"] for p in plist)

        inst_rows.append({
            **mrow,
            "batch": tag, "n_poses": len(plist),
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
            iso_rows.append({
                "batch": tag, "compound_id": first["compound_id"], "isomer_id": iso_id,
                "n_isomers_enumerated": int(first["n_isomers_enumerated"]), "n_conformers_docked": 0,
                "has_saturated_ring": int(first["has_saturated_ring"]), "formal_charge_pH5": int(first["formal_charge_pH5"]),
                "embed_method": first["embed_method"], "isomer_smiles_neutral": first["isomer_smiles_neutral"],
                "isomer_smiles_pH5": first["isomer_smiles_pH5"], "winning_conformer_by_CNNaffinity": "",
                "CNNaffinity": np.nan, "CNNaffinity_variance": np.nan,
                "CNNscore_at_best_CNNaff": np.nan, "CNN_VS_at_best_CNNaff": np.nan,
                "minimizedAffinity_at_best_CNNaff": np.nan, "ASP93_dist_A": np.nan, "ASP289_dist_A": np.nan,
                "asp93_contact_le_3_5A": 0, "asp289_contact_le_3_5A": 0,
                "asp_any_contact_le_3_5A": 0, "asp_dual_contact_le_3_5A": 0,
                "max_CNN_VS": np.nan, "max_CNNscore": np.nan, "max_Vina_neg": np.nan,
                "min_minimizedAffinity": np.nan, "winning_conformer_by_CNN_VS": "",
            })
            continue
        best_aff_row = valid.loc[valid["top1_CNNaffinity"].idxmax()]
        best_vs_row = valid.loc[valid["top1_CNN_VS"].idxmax()]
        iso_rows.append({
            "batch": tag, "compound_id": first["compound_id"], "isomer_id": iso_id,
            "n_isomers_enumerated": int(first["n_isomers_enumerated"]), "n_conformers_docked": int(len(valid)),
            "has_saturated_ring": int(first["has_saturated_ring"]), "formal_charge_pH5": int(first["formal_charge_pH5"]),
            "embed_method": first["embed_method"], "isomer_smiles_neutral": first["isomer_smiles_neutral"],
            "isomer_smiles_pH5": first["isomer_smiles_pH5"],
            "winning_conformer_by_CNNaffinity": best_aff_row["instance_id"],
            "CNNaffinity": float(best_aff_row["top1_CNNaffinity"]),
            "CNNaffinity_variance": float(best_aff_row["top1_CNNaffinity_variance"]) if pd.notna(best_aff_row["top1_CNNaffinity_variance"]) else np.nan,
            "CNNscore_at_best_CNNaff": float(best_aff_row["top1_CNNscore"]),
            "CNN_VS_at_best_CNNaff": float(best_aff_row["top1_CNN_VS"]),
            "minimizedAffinity_at_best_CNNaff": float(best_aff_row["top1_minimizedAffinity"]),
            "ASP93_dist_A": float(best_aff_row["top1_ASP93_dist_A"]) if pd.notna(best_aff_row["top1_ASP93_dist_A"]) else np.nan,
            "ASP289_dist_A": float(best_aff_row["top1_ASP289_dist_A"]) if pd.notna(best_aff_row["top1_ASP289_dist_A"]) else np.nan,
            "asp93_contact_le_3_5A": int(best_aff_row["top1_asp93_contact_le_3_5A"]),
            "asp289_contact_le_3_5A": int(best_aff_row["top1_asp289_contact_le_3_5A"]),
            "asp_any_contact_le_3_5A": int(best_aff_row["top1_asp_any_contact_le_3_5A"]),
            "asp_dual_contact_le_3_5A": int(best_aff_row["top1_asp_dual_contact_le_3_5A"]),
            "max_CNN_VS": float(valid["top1_CNN_VS"].max()),
            "max_CNNscore": float(valid["top1_CNNscore"].max()),
            "max_Vina_neg": float(valid["best_Vina_neg_any_pose"].max()),
            "min_minimizedAffinity": float(valid["best_minimizedAffinity_any_pose"].min()),
            "winning_conformer_by_CNN_VS": best_vs_row["instance_id"],
        })
    per_iso = pd.DataFrame(iso_rows)

    iso_by_cmp = {cid: grp for cid, grp in per_iso.groupby("compound_id", sort=False)}
    inst_by_cmp = {cid: grp for cid, grp in per_inst.groupby("compound_id", sort=False)}
    cmp_rows: list[dict[str, Any]] = []

    for cid in batch_df["denovo_id"].astype(str).tolist():
        igrp = iso_by_cmp.get(cid)
        if igrp is None or igrp.dropna(subset=["CNNaffinity"]).empty:
            cmp_rows.append({
                "denovo_id": cid, "docking_batch": tag, "docking_status": "failed",
                "n_isomers_enumerated": int(igrp["n_isomers_enumerated"].iloc[0]) if igrp is not None and len(igrp) else 0,
                "n_isomers_docked": 0, "n_instances_docked": 0,
                "winning_isomer_by_CNNaffinity": "", "winning_instance_by_CNNaffinity": "",
                "docking_CNNaffinity": np.nan, "docking_CNNaffinity_variance": np.nan,
                "docking_CNNscore_at_best_CNNaff": np.nan, "docking_CNN_VS_at_best_CNNaff": np.nan,
                "docking_minimizedAffinity_at_best_CNNaff": np.nan,
                "docking_ASP93_dist_A": np.nan, "docking_ASP289_dist_A": np.nan,
                "docking_asp93_contact_le_3_5A": 0, "docking_asp289_contact_le_3_5A": 0,
                "docking_asp_any_contact_le_3_5A": 0, "docking_asp_dual_contact_le_3_5A": 0,
                "docking_max_CNN_VS": np.nan, "docking_max_CNNscore": np.nan,
                "docking_max_Vina_neg": np.nan, "docking_min_minimizedAffinity": np.nan,
                "winning_isomer_by_CNN_VS": "",
                "isomer_CNNaffinity_spread": np.nan, "isomer_CNN_VS_spread": np.nan,
                "iso5h_min_CNNaffinity": np.nan, "iso5h_mean_CNNaffinity": np.nan,
                "chiral_resolution_flag": 0,
            })
            continue
        valid = igrp.dropna(subset=["CNNaffinity"])
        best_aff_row = valid.loc[valid["CNNaffinity"].idxmax()]
        best_vs_row = valid.loc[valid["max_CNN_VS"].idxmax()]
        n_inst_ok = int(inst_by_cmp[cid]["top1_CNNaffinity"].notna().sum())
        aff_spread = float(valid["CNNaffinity"].max() - valid["CNNaffinity"].min()) if len(valid) > 1 else 0.0
        vs_spread = float(valid["max_CNN_VS"].max() - valid["max_CNN_VS"].min()) if len(valid) > 1 else 0.0

        cmp_rows.append({
            "denovo_id": cid, "docking_batch": tag, "docking_status": "ok",
            "n_isomers_enumerated": int(best_aff_row["n_isomers_enumerated"]),
            "n_isomers_docked": int(len(valid)), "n_instances_docked": n_inst_ok,
            "winning_isomer_by_CNNaffinity": best_aff_row["isomer_id"],
            "winning_instance_by_CNNaffinity": best_aff_row["winning_conformer_by_CNNaffinity"],
            "docking_CNNaffinity": float(best_aff_row["CNNaffinity"]),
            "docking_CNNaffinity_variance": float(best_aff_row["CNNaffinity_variance"]) if pd.notna(best_aff_row["CNNaffinity_variance"]) else np.nan,
            "docking_CNNscore_at_best_CNNaff": float(best_aff_row["CNNscore_at_best_CNNaff"]),
            "docking_CNN_VS_at_best_CNNaff": float(best_aff_row["CNN_VS_at_best_CNNaff"]),
            "docking_minimizedAffinity_at_best_CNNaff": float(best_aff_row["minimizedAffinity_at_best_CNNaff"]),
            "docking_ASP93_dist_A": float(best_aff_row["ASP93_dist_A"]) if pd.notna(best_aff_row["ASP93_dist_A"]) else np.nan,
            "docking_ASP289_dist_A": float(best_aff_row["ASP289_dist_A"]) if pd.notna(best_aff_row["ASP289_dist_A"]) else np.nan,
            "docking_asp93_contact_le_3_5A": int(best_aff_row["asp93_contact_le_3_5A"]),
            "docking_asp289_contact_le_3_5A": int(best_aff_row["asp289_contact_le_3_5A"]),
            "docking_asp_any_contact_le_3_5A": int(best_aff_row["asp_any_contact_le_3_5A"]),
            "docking_asp_dual_contact_le_3_5A": int(best_aff_row["asp_dual_contact_le_3_5A"]),
            "docking_max_CNN_VS": float(valid["max_CNN_VS"].max()),
            "docking_max_CNNscore": float(valid["max_CNNscore"].max()),
            "docking_max_Vina_neg": float(valid["max_Vina_neg"].max()),
            "docking_min_minimizedAffinity": float(valid["min_minimizedAffinity"].min()),
            "winning_isomer_by_CNN_VS": best_vs_row["isomer_id"],
            "isomer_CNNaffinity_spread": round(aff_spread, 4),
            "isomer_CNN_VS_spread": round(vs_spread, 4),
            "iso5h_min_CNNaffinity": round(float(valid["CNNaffinity"].min()), 4),
            "iso5h_mean_CNNaffinity": round(float(valid["CNNaffinity"].mean()), 4),
            "chiral_resolution_flag": int(aff_spread >= 0.50),
        })

    per_cmp = pd.DataFrame(cmp_rows)
    if dock_failures:
        old_f = pd.read_csv(fail_tsv, sep="\t")
        new_f = pd.concat([old_f, pd.DataFrame(dock_failures)], ignore_index=True)
        new_f.to_csv(fail_tsv, sep="\t", index=False, lineterminator="\n")
    return per_inst, per_iso, per_cmp, dock_failures


def process_single_batch(
    batch_idx: int,
    n_batches: int,
    batch_df: pd.DataFrame,
    asp_coords: dict[str, np.ndarray],
    tag_override: str | None = None,
    force_obabel_gen3d: bool = False,
) -> dict[str, Any]:
    tag = tag_override or f"batch_{batch_idx:03d}"
    done_marker = BATCH_DIR / f"{tag}.done"
    timing_json = BATCH_DIR / f"{tag}_timing.json"
    docked_sdf = BATCH_DIR / f"{tag}_docked.sdf"
    per_inst_tsv = BATCH_DIR / f"{tag}_per_instance.tsv"
    per_iso_tsv = BATCH_DIR / f"{tag}_per_isomer.tsv"
    per_cmp_tsv = BATCH_DIR / f"{tag}_per_compound.tsv"

    if (
        done_marker.exists()
        and timing_json.exists()
        and docked_sdf.exists()
        and per_inst_tsv.exists()
        and per_iso_tsv.exists()
        and per_cmp_tsv.exists()
        and docked_sdf.stat().st_size > 0
    ):
        meta = json.loads(timing_json.read_text(encoding="utf-8"))
        print(f"[SKIP DONE] {tag} ({batch_idx + 1}/{n_batches}): n_cmp={len(batch_df)}, inst={meta.get('n_instances')}, gpu={meta.get('wall_seconds')}s", flush=True)
        return meta

    b_t0 = time.perf_counter()
    in_sdf = BATCH_DIR / f"{tag}_input_pH5.sdf"
    manifest_tsv = BATCH_DIR / f"{tag}_manifest.tsv"
    fail_tsv = BATCH_DIR / f"{tag}_failures.tsv"

    if in_sdf.exists() and manifest_tsv.exists() and fail_tsv.exists() and in_sdf.stat().st_size > 0:
        prep_s = 0.0
    else:
        in_sdf, manifest_tsv, fail_tsv, prep_s = prepare_batch_ligands(batch_df, tag, force_obabel_gen3d=force_obabel_gen3d)

    if docked_sdf.exists() and timing_json.exists() and docked_sdf.stat().st_size > 0:
        meta = json.loads(timing_json.read_text(encoding="utf-8"))
    else:
        meta = run_batch_gnina(in_sdf, docked_sdf, timing_json)

    parse_t0 = time.perf_counter()
    per_inst, per_iso, per_cmp, _ = parse_batch_results(
        batch_df, docked_sdf, manifest_tsv, fail_tsv, asp_coords, tag
    )
    per_inst.to_csv(per_inst_tsv, sep="\t", index=False, lineterminator="\n")
    per_iso.to_csv(per_iso_tsv, sep="\t", index=False, lineterminator="\n")
    per_cmp.to_csv(per_cmp_tsv, sep="\t", index=False, lineterminator="\n")
    parse_s = round(time.perf_counter() - parse_t0, 2)

    n_ok = int((per_cmp["docking_status"] == "ok").sum())
    n_fail = int((per_cmp["docking_status"] != "ok").sum())
    batch_total_s = round(time.perf_counter() - b_t0, 2)

    meta["batch"] = tag
    meta["n_compounds"] = int(len(batch_df))
    meta["n_compounds_ok"] = n_ok
    meta["n_compounds_failed"] = n_fail
    meta["n_isomers_docked"] = int(per_iso["CNNaffinity"].notna().sum())
    meta["ligand_prep_seconds"] = prep_s
    meta["parse_seconds"] = parse_s
    meta["batch_total_seconds"] = batch_total_s
    meta["completed_at"] = datetime.now().isoformat(timespec="seconds")
    timing_json.write_text(json.dumps(meta, indent=2), encoding="utf-8")

    tmp_done = BATCH_DIR / f"{tag}.done.tmp"
    tmp_done.write_text(
        json.dumps({"batch": tag, "n_compounds": len(batch_df), "n_ok": n_ok, "n_fail": n_fail, "completed_at": meta["completed_at"]}),
        encoding="utf-8",
    )
    tmp_done.replace(done_marker)

    with open(OUT_DIR / "progress_log.jsonl", "a", encoding="utf-8") as plog:
        plog.write(json.dumps({
            "batch": tag, "batch_index": batch_idx, "n_batches": n_batches,
            "n_compounds_ok": n_ok, "n_compounds_failed": n_fail,
            "n_instances": meta["n_instances"], "prep_s": prep_s,
            "gnina_s": meta["wall_seconds"], "sec_per_inst": meta["sec_per_instance"],
            "peak_vram_mib": meta["gpu_stats"].get("peak_vram_mib"),
            "batch_total_s": batch_total_s, "completed_at": meta["completed_at"],
        }) + "\n")

    print(
        f"[DONE {batch_idx + 1:02d}/{n_batches}] {tag}: cmp={n_ok}/{len(batch_df)}, inst={meta['n_instances']}, "
        f"prep={prep_s}s, gnina={meta['wall_seconds']}s ({meta['sec_per_instance']} s/inst), "
        f"VRAM={meta['gpu_stats'].get('peak_vram_mib')} MiB",
        flush=True,
    )
    return meta


def merge_and_verify(t1_df: pd.DataFrame, n_batches: int, asp_coords: dict[str, np.ndarray]) -> dict[str, Any]:
    print("\n[MERGE] Checking all batches, retrying any failed compounds, and verifying integrity...", flush=True)
    merge_t0 = time.perf_counter()

    missing_batches = [f"batch_{b:03d}" for b in range(n_batches) if not (BATCH_DIR / f"batch_{b:03d}.done").exists()]
    if missing_batches:
        raise RuntimeError(f"Cannot merge: incomplete batches: {missing_batches}")

    tags_used = [f"batch_{b:03d}" for b in range(n_batches)]
    inst_dfs, iso_dfs, cmp_dfs, fail_dfs, batch_metas = [], [], [], [], []
    for tag in tags_used:
        inst_dfs.append(pd.read_csv(BATCH_DIR / f"{tag}_per_instance.tsv", sep="\t"))
        iso_dfs.append(pd.read_csv(BATCH_DIR / f"{tag}_per_isomer.tsv", sep="\t"))
        cmp_dfs.append(pd.read_csv(BATCH_DIR / f"{tag}_per_compound.tsv", sep="\t"))
        fail_dfs.append(pd.read_csv(BATCH_DIR / f"{tag}_failures.tsv", sep="\t"))
        batch_metas.append(json.loads((BATCH_DIR / f"{tag}_timing.json").read_text(encoding="utf-8")))

    all_inst = pd.concat(inst_dfs, ignore_index=True)
    all_iso = pd.concat(iso_dfs, ignore_index=True)
    all_cmp = pd.concat(cmp_dfs, ignore_index=True)
    all_fail = pd.concat(fail_dfs, ignore_index=True) if fail_dfs else pd.DataFrame()

    # Automatic failure retry pass (with obabel --gen3d fallback) if any compound failed
    failed_ids = set(all_cmp[all_cmp["docking_status"] != "ok"]["denovo_id"].astype(str).tolist())
    retried_count = 0
    recovered_count = 0
    if failed_ids:
        retried_count = len(failed_ids)
        print(f"[RETRY] Found {retried_count} failed compound(s) -> running automatic obabel --gen3d retry pass...", flush=True)
        retry_df = t1_df[t1_df["denovo_id"].astype(str).isin(failed_ids)].copy()
        retry_meta = process_single_batch(
            n_batches, n_batches + 1, retry_df, asp_coords, tag_override="batch_retry", force_obabel_gen3d=True
        )
        batch_metas.append(retry_meta)
        tags_used.append("batch_retry")
        r_inst = pd.read_csv(BATCH_DIR / "batch_retry_per_instance.tsv", sep="\t")
        r_iso = pd.read_csv(BATCH_DIR / "batch_retry_per_isomer.tsv", sep="\t")
        r_cmp = pd.read_csv(BATCH_DIR / "batch_retry_per_compound.tsv", sep="\t")
        r_fail = pd.read_csv(BATCH_DIR / "batch_retry_failures.tsv", sep="\t")
        rec_ids = set(r_cmp[r_cmp["docking_status"] == "ok"]["denovo_id"].astype(str).tolist())
        recovered_count = len(rec_ids)
        print(f"[RETRY] Recovered {recovered_count}/{retried_count} compound(s).", flush=True)
        if rec_ids:
            all_cmp = pd.concat([all_cmp[~all_cmp["denovo_id"].astype(str).isin(rec_ids)], r_cmp[r_cmp["denovo_id"].astype(str).isin(rec_ids)]], ignore_index=True)
            all_iso = pd.concat([all_iso[~all_iso["compound_id"].astype(str).isin(rec_ids)], r_iso[r_iso["compound_id"].astype(str).isin(rec_ids)]], ignore_index=True)
            all_inst = pd.concat([all_inst[~all_inst["compound_id"].astype(str).isin(rec_ids)], r_inst[r_inst["compound_id"].astype(str).isin(rec_ids)]], ignore_index=True)
        all_fail = pd.concat([all_fail, r_fail], ignore_index=True)

    # Restore exact input order for per_compound
    order_map = {cid: i for i, cid in enumerate(t1_df["denovo_id"].astype(str).tolist())}
    all_cmp["_ord"] = all_cmp["denovo_id"].astype(str).map(order_map)
    all_cmp = all_cmp.sort_values("_ord").drop(columns=["_ord"]).reset_index(drop=True)

    # Strict integrity checks
    assert len(all_cmp) == len(t1_df), f"Compound count mismatch: {len(all_cmp)} vs {len(t1_df)}"
    dup_cmp = int(all_cmp["denovo_id"].duplicated().sum())
    dup_iso = int(all_iso["isomer_id"].duplicated().sum())
    dup_inst = int(all_inst["instance_id"].duplicated().sum())
    assert dup_cmp == 0, f"Duplicate denovo_id: {dup_cmp}"
    assert dup_iso == 0, f"Duplicate isomer_id: {dup_iso}"
    assert dup_inst == 0, f"Duplicate instance_id: {dup_inst}"
    assert set(all_cmp["denovo_id"]) == set(t1_df["denovo_id"]), "denovo_id set mismatch!"

    # Save 3-level docking tables
    out_inst_path = OUT_DIR / "denovo_5HU1_ASP289H_per_instance.tsv.gz"
    out_iso_path = OUT_DIR / "denovo_5HU1_ASP289H_per_isomer.tsv.gz"
    out_cmp_path = OUT_DIR / "denovo_5HU1_ASP289H_per_compound.tsv.gz"
    out_fail_path = OUT_DIR / "denovo_5HU1_ASP289H_failures_audit.tsv"

    all_inst.to_csv(out_inst_path, sep="\t", index=False, compression="gzip", lineterminator="\n")
    all_iso.to_csv(out_iso_path, sep="\t", index=False, compression="gzip", lineterminator="\n")
    all_cmp.to_csv(out_cmp_path, sep="\t", index=False, compression="gzip", lineterminator="\n")
    all_fail.to_csv(out_fail_path, sep="\t", index=False, lineterminator="\n")

    # Left-join onto denovo_tier1_candidates + compute LE_CNN_5HU1 & LLE_CNN_5HU1
    merged = t1_df.merge(all_cmp, on="denovo_id", how="left", validate="one_to_one")
    assert len(merged) == len(t1_df)
    assert merged["docking_status"].notna().all()

    heavy_atoms = [Chem.MolFromSmiles(s).GetNumHeavyAtoms() for s in merged["canonical_smiles"].tolist()]
    merged["n_heavy_atoms"] = heavy_atoms
    merged["LE_CNN_5HU1"] = np.round(merged["docking_CNNaffinity"] / merged["n_heavy_atoms"].replace(0, np.nan), 4)
    merged["LLE_CNN_5HU1"] = np.round(merged["docking_CNNaffinity"] - merged["logP"], 4)
    merged.to_csv(MERGED_MASTER_OUT, sep="\t", index=False, compression="gzip", lineterminator="\n")

    # Merge all poses & extract best pose per compound
    print("[MERGE] Compressing all poses & extracting best pose per compound...", flush=True)
    all_poses_gz = OUT_DIR / "denovo_5HU1_ASP289H_all_poses.sdf.gz"
    best_poses_gz = OUT_DIR / "denovo_5HU1_ASP289H_best_pose_per_compound.sdf.gz"

    win_inst_to_row = {
        str(r["winning_instance_by_CNNaffinity"]): r
        for r in all_cmp.to_dict(orient="records")
        if r["docking_status"] == "ok" and str(r["winning_instance_by_CNNaffinity"])
    }
    best_pose_written: set[str] = set()
    total_poses_written = 0

    with gzip.open(all_poses_gz, "wt", encoding="utf-8") as fall, gzip.open(best_poses_gz, "wt", encoding="utf-8") as fbest:
        for tag in tags_used:
            sdf_path = BATCH_DIR / f"{tag}_docked.sdf"
            raw_text = sdf_path.read_text(encoding="utf-8", errors="replace")
            fall.write(raw_text)

            blocks = raw_text.split("$$$$")
            best_by_inst_in_batch: dict[str, tuple[float, str]] = {}
            for blk in blocks:
                if not blk.strip():
                    continue
                total_poses_written += 1
                b_clean = blk[2:] if blk.startswith("\r\n") else (blk[1:] if blk.startswith("\n") else blk)
                lines = b_clean.splitlines()
                first_line = lines[0].strip() if lines else ""
                if first_line in win_inst_to_row:
                    score_val = -1.0
                    for li, ln in enumerate(lines):
                        if ln.startswith("> <CNNscore>") and li + 1 < len(lines):
                            try:
                                score_val = float(lines[li + 1].strip())
                            except Exception:
                                pass
                            break
                    prev = best_by_inst_in_batch.get(first_line)
                    if prev is None or score_val > prev[0]:
                        best_by_inst_in_batch[first_line] = (score_val, b_clean)

            for inst_id, (_, blk_txt) in best_by_inst_in_batch.items():
                if inst_id in best_pose_written:
                    continue
                crow = win_inst_to_row[inst_id]
                extra_tags = (
                    f"> <denovo_id>\n{crow['denovo_id']}\n\n"
                    f"> <winning_isomer_by_CNNaffinity>\n{crow['winning_isomer_by_CNNaffinity']}\n\n"
                    f"> <ASP93_dist_A>\n{crow['docking_ASP93_dist_A']}\n\n"
                    f"> <ASP289_dist_A>\n{crow['docking_ASP289_dist_A']}\n\n"
                )
                if not blk_txt.endswith("\n"):
                    blk_txt += "\n"
                fbest.write(blk_txt + extra_tags + "$$$$\n")
                best_pose_written.add(inst_id)

    ok_cmp = all_cmp[all_cmp["docking_status"] == "ok"]
    total_prep_s = round(sum(float(m.get("ligand_prep_seconds", 0.0)) for m in batch_metas), 2)
    total_gnina_s = round(sum(float(m.get("wall_seconds", 0.0)) for m in batch_metas), 2)
    total_gnina_incl_s = round(sum(float(m.get("wall_seconds_incl_docker", m.get("wall_seconds", 0.0))) for m in batch_metas), 2)
    total_parse_s = round(sum(float(m.get("parse_seconds", 0.0)) for m in batch_metas), 2)
    total_batch_s = round(sum(float(m.get("batch_total_seconds", 0.0)) for m in batch_metas), 2)
    total_instances = int(len(all_inst))
    peak_vram = max(m["gpu_stats"].get("peak_vram_mib", 0) or 0 for m in batch_metas)
    mean_gpu_util = round(float(np.mean([m["gpu_stats"].get("mean_gpu_util_pct", 0) or 0 for m in batch_metas])), 1)

    def dist_stats(series: pd.Series) -> dict[str, float]:
        s = series.dropna()
        return {
            "count": int(len(s)), "mean": round(float(s.mean()), 4), "std": round(float(s.std()), 4),
            "min": round(float(s.min()), 4), "p10": round(float(s.quantile(0.10)), 4),
            "p25": round(float(s.quantile(0.25)), 4), "median": round(float(s.median()), 4),
            "p75": round(float(s.quantile(0.75)), 4), "p90": round(float(s.quantile(0.90)), 4),
            "max": round(float(s.max()), 4),
        }

    multi_iso = ok_cmp[ok_cmp["n_isomers_docked"] > 1]
    fail_counts = all_fail["severity"].value_counts().to_dict() if not all_fail.empty else {}

    summary = {
        "protocol": {
            "receptor": RECEPTOR_REL_EXP, "autobox_ligand": AUTOBOX_REL_EXP, "autobox_add": AUTOBOX_ADD,
            "gnina_image": "gnina/gnina:v1.3.3", "cnn": "default", "cnn_scoring": "rescore",
            "exhaustiveness": EXHAUSTIVENESS, "num_modes": NUM_MODES, "seed": SEED,
            "ligand_pH": PH, "max_stereoisomers": MAX_STEREOISOMERS, "max_ring_puckers": MAX_RING_PUCKERS,
            "workers": WORKERS, "cpu_per_worker": CPU_PER_WORKER, "primary_metric": "docking_CNNaffinity",
            "sdf_parser_sanitize": False, "matches_chembl_tier1_protocol_100pct": True,
        },
        "integrity_audit": {
            "tier1_input_compounds": int(len(t1_df)),
            "compounds_docked_ok": int(len(ok_cmp)),
            "compounds_failed": int((all_cmp["docking_status"] != "ok").sum()),
            "coverage_pct": round(100.0 * len(ok_cmp) / len(t1_df), 3),
            "retry_attempted": retried_count,
            "retry_recovered": recovered_count,
            "total_isomers_docked": int(all_iso["CNNaffinity"].notna().sum()),
            "total_instances_docked": int(all_inst["top1_CNNaffinity"].notna().sum()),
            "total_instances_manifest": total_instances,
            "total_poses_written_sdf_gz": int(total_poses_written),
            "best_poses_written_sdf_gz": int(len(best_pose_written)),
            "duplicate_denovo_id": dup_cmp,
            "duplicate_isomer_id": dup_iso,
            "duplicate_instance_id": dup_inst,
            "merged_master_shape": [int(merged.shape[0]), int(merged.shape[1])],
            "audit_events_by_severity": {str(k): int(v) for k, v in fail_counts.items()},
        },
        "runtime_and_gpu": {
            "n_batches": n_batches, "batch_size": BATCH_SIZE,
            "total_ligand_prep_seconds": total_prep_s,
            "total_gnina_gpu_seconds": total_gnina_s,
            "total_gnina_gpu_hours": round(total_gnina_s / 3600.0, 3),
            "total_gnina_incl_docker_seconds": total_gnina_incl_s,
            "total_parse_seconds": total_parse_s,
            "total_batch_sum_seconds": total_batch_s,
            "total_batch_sum_hours": round(total_batch_s / 3600.0, 3),
            "merge_seconds": round(time.perf_counter() - merge_t0, 2),
            "mean_sec_per_instance_gnina": round(total_gnina_s / max(1, total_instances), 3),
            "mean_sec_per_compound_gnina": round(total_gnina_s / len(t1_df), 3),
            "mean_instances_per_min": round(total_instances / max(1e-6, total_gnina_s / 60.0), 2),
            "peak_vram_mib": int(peak_vram),
            "mean_gpu_util_pct": mean_gpu_util,
        },
        "score_distributions_compound_level": {
            "docking_CNNaffinity": dist_stats(ok_cmp["docking_CNNaffinity"]),
            "docking_CNNscore_at_best_CNNaff": dist_stats(ok_cmp["docking_CNNscore_at_best_CNNaff"]),
            "docking_CNN_VS_at_best_CNNaff": dist_stats(ok_cmp["docking_CNN_VS_at_best_CNNaff"]),
            "docking_minimizedAffinity_at_best_CNNaff": dist_stats(ok_cmp["docking_minimizedAffinity_at_best_CNNaff"]),
            "docking_ASP93_dist_A": dist_stats(ok_cmp["docking_ASP93_dist_A"]),
            "docking_ASP289_dist_A": dist_stats(ok_cmp["docking_ASP289_dist_A"]),
            "LE_CNN_5HU1": dist_stats(merged["LE_CNN_5HU1"]),
            "LLE_CNN_5HU1": dist_stats(merged["LLE_CNN_5HU1"]),
        },
        "catalytic_asp_contacts_at_best_CNNaffinity": {
            "asp93_le_3_5A_count": int(ok_cmp["docking_asp93_contact_le_3_5A"].sum()),
            "asp93_le_3_5A_pct": round(100.0 * ok_cmp["docking_asp93_contact_le_3_5A"].mean(), 2),
            "asp289_le_3_5A_count": int(ok_cmp["docking_asp289_contact_le_3_5A"].sum()),
            "asp289_le_3_5A_pct": round(100.0 * ok_cmp["docking_asp289_contact_le_3_5A"].mean(), 2),
            "any_asp_le_3_5A_count": int(ok_cmp["docking_asp_any_contact_le_3_5A"].sum()),
            "any_asp_le_3_5A_pct": round(100.0 * ok_cmp["docking_asp_any_contact_le_3_5A"].mean(), 2),
            "dual_asp_le_3_5A_count": int(ok_cmp["docking_asp_dual_contact_le_3_5A"].sum()),
            "dual_asp_le_3_5A_pct": round(100.0 * ok_cmp["docking_asp_dual_contact_le_3_5A"].mean(), 2),
            "pose_confident_CNNscore_ge_0_5_count": int((ok_cmp["docking_CNNscore_at_best_CNNaff"] >= 0.5).sum()),
            "pose_confident_CNNscore_ge_0_5_pct": round(100.0 * (ok_cmp["docking_CNNscore_at_best_CNNaff"] >= 0.5).mean(), 2),
        },
        "stereoisomer_sensitivity": {
            "multi_isomer_compounds": int(len(multi_iso)),
            "median_CNNaffinity_spread": round(float(multi_iso["isomer_CNNaffinity_spread"].median()), 4) if len(multi_iso) else 0.0,
            "max_CNNaffinity_spread": round(float(multi_iso["isomer_CNNaffinity_spread"].max()), 4) if len(multi_iso) else 0.0,
            "spread_ge_0_5_count": int((multi_iso["isomer_CNNaffinity_spread"] >= 0.5).sum()),
            "spread_ge_0_5_pct": round(100.0 * (multi_iso["isomer_CNNaffinity_spread"] >= 0.5).mean(), 2) if len(multi_iso) else 0.0,
        },
        "output_files": {
            "merged_master_tsv_gz": str(MERGED_MASTER_OUT),
            "per_compound_tsv_gz": str(out_cmp_path),
            "per_isomer_tsv_gz": str(out_iso_path),
            "per_instance_tsv_gz": str(out_inst_path),
            "all_poses_sdf_gz": str(all_poses_gz),
            "best_pose_per_compound_sdf_gz": str(best_poses_gz),
            "failures_audit_tsv": str(out_fail_path),
        },
    }

    summary_path = OUT_DIR / "denovo_5HU1_ASP289H_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[MERGE DONE] Saved {summary_path}", flush=True)
    return summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--start_batch", type=int, default=0)
    ap.add_argument("--end_batch", type=int, default=-1)
    ap.add_argument("--merge_only", action="store_true")
    args = ap.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    BATCH_DIR.mkdir(parents=True, exist_ok=True)

    t1_df = pd.read_csv(TIER1_INPUT, sep="\t")
    n_total = len(t1_df)
    n_batches = math.ceil(n_total / BATCH_SIZE)
    end_b = (n_batches - 1) if args.end_batch < 0 else min(args.end_batch, n_batches - 1)
    asp_coords = get_asp_coords(EXP / RECEPTOR_REL_EXP)

    if not args.merge_only:
        print(
            f"[START] REINVENT4 Novel Tier 1 5HU1 docking: {n_total} compounds, {n_batches} batches (size={BATCH_SIZE}), "
            f"running batches {args.start_batch}..{end_b}",
            flush=True,
        )
        for b in range(args.start_batch, end_b + 1):
            i0 = b * BATCH_SIZE
            i1 = min(n_total, (b + 1) * BATCH_SIZE)
            bdf = t1_df.iloc[i0:i1].copy()
            process_single_batch(b, n_batches, bdf, asp_coords)

    all_done = all((BATCH_DIR / f"batch_{b:03d}.done").exists() for b in range(n_batches))
    if args.merge_only or all_done:
        summary = merge_and_verify(t1_df, n_batches, asp_coords)
        print(json.dumps(summary["integrity_audit"], indent=2), flush=True)
        print(json.dumps(summary["runtime_and_gpu"], indent=2), flush=True)
    else:
        n_done = sum(1 for b in range(n_batches) if (BATCH_DIR / f"batch_{b:03d}.done").exists())
        print(f"[PARTIAL RUN COMPLETE] {n_done}/{n_batches} batches done.", flush=True)


if __name__ == "__main__":
    main()
