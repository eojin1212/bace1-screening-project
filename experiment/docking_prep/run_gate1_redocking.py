"""Gate 1: Cognate redocking validation on 5HU1 (Verubecestat 66F) and 4DJV (0KM).

Generates fresh 3D ligand conformers from SMILES (no crystal coordinate memory),
tests pH 5.0 vs pH 7.4 ligand protonation, Asp93/Asp289 protonation states,
autobox buffer (4 vs 6 A), and GNINA v1.3.3 CNN models (default vs fast) on RTX 4060.
Computes exact in-place symmetry-corrected heavy-atom RMSD and Asp93/289 H-bond distances.
"""
from __future__ import annotations

import json
import subprocess
import time
from pathlib import Path
from typing import Any

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

rdBase.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[2]
PREP = ROOT / "experiment" / "docking_prep"
REC_DIR = PREP / "receptors"
LIG_DIR = PREP / "native_ligands"
G1_DIR = PREP / "gate1_redocking"

SEED = 20261213


def build_fresh_3d_sdf(smiles: str, name: str, raw_sdf: Path, prot_sdf: Path, ph: float) -> dict[str, Any]:
    """Generate a brand-new 3D conformer from SMILES (ETKDGv3 + MMFF94s) and protonate with obabel."""
    mol = Chem.MolFromSmiles(smiles)
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    rc = AllChem.EmbedMolecule(mol, params)
    if rc != 0:
        params.useRandomCoords = True
        rc = AllChem.EmbedMolecule(mol, params)
        if rc != 0:
            raise RuntimeError(f"3D embed failed for {name}")
    if AllChem.MMFFHasAllMoleculeParams(mol):
        AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94s", maxIters=500)
    else:
        AllChem.UFFOptimizeMolecule(mol, maxIters=500)
    mol.SetProp("_Name", name)
    w = Chem.SDWriter(str(raw_sdf))
    w.write(mol)
    w.close()

    rel_in = raw_sdf.relative_to(PREP).as_posix()
    rel_out = prot_sdf.relative_to(PREP).as_posix()
    cmd = [
        "docker", "run", "--rm",
        "-v", f"{PREP}:/work",
        "gnina/gnina:v1.3.3",
        "obabel", "-isdf", f"/work/{rel_in}", "-osdf", "-O", f"/work/{rel_out}", "-p", str(ph),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"obabel protonation failed: {res.stderr}")
    pmol = next(Chem.SDMolSupplier(str(prot_sdf), removeHs=False))
    return {
        "prot_sdf": str(prot_sdf),
        "ph": ph,
        "formal_charge": int(Chem.GetFormalCharge(pmol)),
        "n_atoms_with_h": int(pmol.GetNumAtoms()),
    }


def inplace_symmetry_rmsd(docked_mol: Chem.Mol, native_mol: Chem.Mol) -> float:
    """Exact in-place (NO superposition) symmetry-corrected heavy-atom RMSD."""
    d_noh = Chem.RemoveHs(docked_mol)
    n_noh = Chem.RemoveHs(native_mol)
    # Match graph topology ignoring formal charge/bond-order tautomer differences on protonated warhead
    d_q = Chem.Mol(d_noh)
    n_q = Chem.Mol(n_noh)
    for m in (d_q, n_q):
        for a in m.GetAtoms():
            a.SetFormalCharge(0)
            a.SetNumExplicitHs(0)
        for b in m.GetBonds():
            b.SetBondType(Chem.BondType.SINGLE)
            b.SetIsAromatic(False)
    matches = n_q.GetSubstructMatches(d_q, uniquify=False)
    if not matches:
        raise RuntimeError("No heavy-atom substructure match between docked and native ligand!")
    d_conf = d_noh.GetConformer()
    n_conf = n_noh.GetConformer()
    d_pts = np.array([list(d_conf.GetAtomPosition(i)) for i in range(d_noh.GetNumAtoms())], dtype=np.float64)
    n_pts = np.array([list(n_conf.GetAtomPosition(i)) for i in range(n_noh.GetNumAtoms())], dtype=np.float64)
    best = float("inf")
    for match in matches:
        diff = d_pts - n_pts[list(match)]
        rmsd = float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))
        if rmsd < best:
            best = rmsd
    return best


def min_dist_to_catalytic_asps(docked_mol: Chem.Mol, receptor_pdb: Path) -> dict[str, float]:
    d_noh = Chem.RemoveHs(docked_mol)
    conf = d_noh.GetConformer()
    polar_pts = []
    for a in d_noh.GetAtoms():
        if a.GetAtomicNum() in (7, 8):
            polar_pts.append(list(conf.GetAtomPosition(a.GetIdx())))
    p_arr = np.array(polar_pts, dtype=np.float64)
    out = {}
    lines = receptor_pdb.read_text(encoding="utf-8", errors="ignore").splitlines()
    for rn in (93, 289):
        od_pts = []
        for l in lines:
            if l.startswith("ATOM  ") and l[21] == "A" and int(l[22:26]) == rn and l[12:16].strip() in ("OD1", "OD2"):
                od_pts.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        o_arr = np.array(od_pts, dtype=np.float64)
        d = float(np.linalg.norm(p_arr[:, None, :] - o_arr[None, :, :], axis=2).min())
        out[f"min_polar_dist_ASP{rn}_A"] = round(d, 2)
    return out


def run_gnina_single(
    receptor_pdb: Path,
    ligand_sdf: Path,
    autobox_sdf: Path,
    out_sdf: Path,
    autobox_add: int = 4,
    cnn_model: str = "default",
    exhaustiveness: int = 8,
    num_modes: int = 9,
    seed: int = SEED,
) -> float:
    rel_r = receptor_pdb.relative_to(PREP).as_posix()
    rel_l = ligand_sdf.relative_to(PREP).as_posix()
    rel_a = autobox_sdf.relative_to(PREP).as_posix()
    rel_o = out_sdf.relative_to(PREP).as_posix()
    cmd = [
        "docker", "run", "--rm", "--gpus", "all",
        "-v", f"{PREP}:/work",
        "gnina/gnina:v1.3.3",
        "gnina",
        "-r", f"/work/{rel_r}",
        "-l", f"/work/{rel_l}",
        "--autobox_ligand", f"/work/{rel_a}",
        "--autobox_add", str(autobox_add),
        "--exhaustiveness", str(exhaustiveness),
        "--num_modes", str(num_modes),
        "--cnn_scoring", "rescore",
        "--seed", str(seed),
        "-o", f"/work/{rel_o}",
    ]
    if cnn_model != "default":
        cmd.extend(["--cnn", cnn_model])
    t0 = time.perf_counter()
    res = subprocess.run(cmd, capture_output=True, text=True)
    elapsed = time.perf_counter() - t0
    if res.returncode != 0:
        raise RuntimeError(f"GNINA failed ({res.returncode}):\n{res.stderr}\n{res.stdout}")
    return elapsed


def evaluate_docked_sdf(docked_sdf: Path, native_sdf: Path, receptor_pdb: Path) -> dict[str, Any]:
    native = next(Chem.SDMolSupplier(str(native_sdf), removeHs=False))
    poses = [m for m in Chem.SDMolSupplier(str(docked_sdf), removeHs=False) if m is not None]
    rows = []
    for rank, m in enumerate(poses, 1):
        rmsd = inplace_symmetry_rmsd(m, native)
        cnn_score = float(m.GetProp("CNNscore")) if m.HasProp("CNNscore") else None
        cnn_aff = float(m.GetProp("CNNaffinity")) if m.HasProp("CNNaffinity") else None
        vina = float(m.GetProp("minimizedAffinity")) if m.HasProp("minimizedAffinity") else None
        cnn_vs = (cnn_score * cnn_aff) if (cnn_score is not None and cnn_aff is not None) else None
        asp_d = min_dist_to_catalytic_asps(m, receptor_pdb) if rank == 1 else {}
        rows.append(
            {
                "rank": rank,
                "rmsd_A": round(rmsd, 3),
                "CNNscore": round(cnn_score, 4) if cnn_score is not None else None,
                "CNNaffinity": round(cnn_aff, 4) if cnn_aff is not None else None,
                "CNN_VS": round(cnn_vs, 4) if cnn_vs is not None else None,
                "minimizedAffinity": round(vina, 3) if vina is not None else None,
                **asp_d,
            }
        )
    best_top3_rmsd = min(r["rmsd_A"] for r in rows[:3]) if rows else None
    best_any_rmsd = min(r["rmsd_A"] for r in rows) if rows else None
    # Also check rank-1 by Vina energy
    best_vina_row = min(rows, key=lambda r: r["minimizedAffinity"]) if rows else None
    return {
        "n_poses": len(rows),
        "top1_by_CNNscore": rows[0] if rows else None,
        "top1_by_Vina": best_vina_row,
        "best_rmsd_top3_A": best_top3_rmsd,
        "best_rmsd_any_A": best_any_rmsd,
        "pass_top1_le_2A": bool(rows and rows[0]["rmsd_A"] <= 2.0),
        "pass_top3_le_2A": bool(best_top3_rmsd is not None and best_top3_rmsd <= 2.0),
    }


def main() -> None:
    G1_DIR.mkdir(parents=True, exist_ok=True)
    rec_meta = json.loads((PREP / "receptor_prep_summary.json").read_text(encoding="utf-8"))
    smi_66f = rec_meta["native_ligands"]["5HU1_66F"]["canonical_smiles"]
    smi_0km = rec_meta["native_ligands"]["4DJV_0KM_aligned"]["canonical_smiles"]

    # Build fresh 3D inputs at pH 5.0 and pH 7.4
    fresh = {
        "66F_pH5": build_fresh_3d_sdf(smi_66f, "66F_fresh_pH5", G1_DIR / "66F_raw3d.sdf", G1_DIR / "66F_pH5.sdf", 5.0),
        "66F_pH74": build_fresh_3d_sdf(smi_66f, "66F_fresh_pH74", G1_DIR / "66F_raw3d.sdf", G1_DIR / "66F_pH74.sdf", 7.4),
        "0KM_pH5": build_fresh_3d_sdf(smi_0km, "0KM_fresh_pH5", G1_DIR / "0KM_raw3d.sdf", G1_DIR / "0KM_pH5.sdf", 5.0),
        "0KM_pH74": build_fresh_3d_sdf(smi_0km, "0KM_fresh_pH74", G1_DIR / "0KM_raw3d.sdf", G1_DIR / "0KM_pH74.sdf", 7.4),
    }
    print("Fresh 3D ligands protonated:", {k: v["formal_charge"] for k, v in fresh.items()}, flush=True)

    nat_66f = LIG_DIR / "5HU1_66F_native.sdf"
    nat_0km = LIG_DIR / "4DJV_0KM_aligned_native.sdf"

    experiments = [
        # 5HU1: 3 Asp states (pH 5.0 ligand, add 4, default CNN)
        ("5HU1_ASP93H_ASP289m_pH5_add4_default", REC_DIR / "5HU1_ASP93H_ASP289m.pdb", G1_DIR / "66F_pH5.sdf", nat_66f, 4, "default"),
        ("5HU1_ASP93m_ASP289H_pH5_add4_default", REC_DIR / "5HU1_ASP93m_ASP289H.pdb", G1_DIR / "66F_pH5.sdf", nat_66f, 4, "default"),
        ("5HU1_ASP93m_ASP289m_pH5_add4_default", REC_DIR / "5HU1_ASP93m_ASP289m.pdb", G1_DIR / "66F_pH5.sdf", nat_66f, 4, "default"),
        # 5HU1: pH 7.4 ligand check, add 6 check, fast CNN check
        ("5HU1_ASP93H_ASP289m_pH74_add4_default", REC_DIR / "5HU1_ASP93H_ASP289m.pdb", G1_DIR / "66F_pH74.sdf", nat_66f, 4, "default"),
        ("5HU1_ASP93H_ASP289m_pH5_add6_default", REC_DIR / "5HU1_ASP93H_ASP289m.pdb", G1_DIR / "66F_pH5.sdf", nat_66f, 6, "default"),
        ("5HU1_ASP93H_ASP289m_pH5_add4_fast", REC_DIR / "5HU1_ASP93H_ASP289m.pdb", G1_DIR / "66F_pH5.sdf", nat_66f, 4, "fast"),
        # 4DJV (aligned): 2 monoprotonated states (pH 5.0, add 4, default) + fast
        ("4DJV_ASP93H_ASP289m_pH5_add4_default", REC_DIR / "4DJV_aligned_ASP93H_ASP289m.pdb", G1_DIR / "0KM_pH5.sdf", nat_0km, 4, "default"),
        ("4DJV_ASP93m_ASP289H_pH5_add4_default", REC_DIR / "4DJV_aligned_ASP93m_ASP289H.pdb", G1_DIR / "0KM_pH5.sdf", nat_0km, 4, "default"),
        ("4DJV_ASP93H_ASP289m_pH5_add4_fast", REC_DIR / "4DJV_aligned_ASP93H_ASP289m.pdb", G1_DIR / "0KM_pH5.sdf", nat_0km, 4, "fast"),
    ]

    results = []
    for tag, rec, lig, nat, add, cnn in experiments:
        out_sdf = G1_DIR / f"docked_{tag}.sdf"
        sec = run_gnina_single(rec, lig, nat, out_sdf, autobox_add=add, cnn_model=cnn)
        ev = evaluate_docked_sdf(out_sdf, nat, rec)
        ev["tag"] = tag
        ev["wall_seconds_incl_docker"] = round(sec, 2)
        results.append(ev)
        t1 = ev["top1_by_CNNscore"]
        print(
            f"[{tag:40s}] Top1 RMSD={t1['rmsd_A']:.3f} A (Top3={ev['best_rmsd_top3_A']:.3f} A) | "
            f"CNNscore={t1['CNNscore']:.3f} CNNaff={t1['CNNaffinity']:.2f} Vina={t1['minimizedAffinity']:.2f} | "
            f"ASP93={t1['min_polar_dist_ASP93_A']}A ASP289={t1['min_polar_dist_ASP289_A']}A | {sec:.1f}s",
            flush=True,
        )

    summary = {"fresh_ligands": fresh, "redocking_runs": results}
    (G1_DIR / "gate1_redocking_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print("\nSaved Gate 1 summary.")


if __name__ == "__main__":
    main()
