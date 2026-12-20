"""Prepare human BACE1 5HU1 (closed flap) and 4DJV (open flap) receptors for GNINA,
verify Kabsch C-alpha structural alignment, and build/verify explicit Asp93(32)/Asp289(228)
protonation variants."""
from __future__ import annotations

import json
import math
import subprocess
from pathlib import Path
from typing import Any

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

rdBase.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[2]
PREP = ROOT / "experiment" / "docking_prep"
RAW_PDB = PREP / "raw_pdb"
REC_DIR = PREP / "receptors"
LIG_DIR = PREP / "native_ligands"

# Exact RCSB CCD stereoisomeric SMILES for native ligands (for exact bond-order assignment)
NATIVE_CCD_SMILES = {
    "66F": "C[C@@]1(CS(=O)(=O)N(C(=N1)N)C)c2cc(ccc2F)NC(=O)c3ccc(cn3)F",
    "0KM": "COc1cccc(c1)c2cccc(c2)[C@@]3(C(=O)N(C(=N3)N)C)c4ccccc4",
}


def parse_chain_a(pdb_path: Path, lig_resname: str) -> tuple[list[str], list[str]]:
    """Extract Chain A standard ATOM lines (altloc ' ' or 'A') and native ligand HETATM lines."""
    prot_lines: list[str] = []
    lig_lines: list[str] = []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("ATOM  ") and line[21] == "A" and line[16] in (" ", "A"):
            # Clear altloc indicator to ' ' for clean downstream parsing
            clean = line[:16] + " " + line[17:]
            prot_lines.append(clean)
        elif line.startswith("HETATM") and line[21] == "A" and line[17:20].strip() == lig_resname and line[16] in (" ", "A"):
            clean = line[:16] + " " + line[17:]
            lig_lines.append(clean)
    return prot_lines, lig_lines


def get_ca_dict(atom_lines: list[str]) -> dict[int, np.ndarray]:
    ca: dict[int, np.ndarray] = {}
    for l in atom_lines:
        if l[12:16].strip() == "CA":
            resi = int(l[22:26])
            ca[resi] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])], dtype=np.float64)
    return ca


def kabsch_align(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Find rotation R and translation t minimizing ||(P @ R.T + t) - Q||."""
    cP = P.mean(axis=0)
    cQ = Q.mean(axis=0)
    P0 = P - cP
    Q0 = Q - cQ
    H = P0.T @ Q0
    U, _, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1
        R = Vt.T @ U.T
    t = cQ - cP @ R.T
    return R, t


def transform_pdb_lines(lines: list[str], R: np.ndarray, t: np.ndarray) -> list[str]:
    out = []
    for l in lines:
        if l.startswith(("ATOM  ", "HETATM")):
            xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])], dtype=np.float64)
            new_xyz = xyz @ R.T + t
            nl = f"{l[:30]}{new_xyz[0]:8.3f}{new_xyz[1]:8.3f}{new_xyz[2]:8.3f}{l[54:]}"
            out.append(nl)
        else:
            out.append(l)
    return out


def make_native_sdf(pdb_path: Path, ccd_smiles: str, sdf_out: Path, mol_name: str) -> dict[str, Any]:
    """Convert native PDB ligand to SDF with exact CCD bond orders (preserving crystal 3D coordinates)."""
    raw_mol = Chem.MolFromPDBFile(str(pdb_path), removeHs=True, sanitize=False)
    if raw_mol is None:
        raise RuntimeError(f"Failed to parse {pdb_path}")
    tmpl = Chem.MolFromSmiles(ccd_smiles)
    if tmpl is None:
        raise RuntimeError(f"Invalid CCD SMILES: {ccd_smiles}")
    mol = AllChem.AssignBondOrdersFromTemplate(tmpl, raw_mol)
    Chem.SanitizeMol(mol)
    mol.SetProp("_Name", mol_name)
    w = Chem.SDWriter(str(sdf_out))
    w.write(mol)
    w.close()
    conf = mol.GetConformer()
    pts = np.array([list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())])
    return {
        "sdf": str(sdf_out),
        "n_heavy_atoms": int(mol.GetNumHeavyAtoms()),
        "canonical_smiles": Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True),
        "center": [round(float(x), 3) for x in pts.mean(axis=0)],
        "span": [round(float(x), 3) for x in (pts.max(axis=0) - pts.min(axis=0))],
    }


def run_docker_obabel_protonate(in_pdb: Path, out_pdb: Path, ph: float) -> None:
    rel_in = in_pdb.relative_to(PREP).as_posix()
    rel_out = out_pdb.relative_to(PREP).as_posix()
    cmd = [
        "docker", "run", "--rm",
        "-v", f"{PREP}:/work",
        "gnina/gnina:v1.3.3",
        "obabel", "-ipdb", f"/work/{rel_in}", "-opdb", "-O", f"/work/{rel_out}", "-p", str(ph),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"obabel failed: {res.stderr}")


def inspect_asp_hydrogens(pdb_path: Path, resnums: tuple[int, int] = (93, 289)) -> dict[str, Any]:
    """Inspect all atoms and O-H geometry on ASP93 and ASP289."""
    lines = pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines()
    info: dict[str, Any] = {}
    for rn in resnums:
        atoms = []
        od_pts = {}
        cg_pt = None
        h_pts = []
        for l in lines:
            if l.startswith("ATOM  ") and l[21] == "A" and int(l[22:26]) == rn:
                aname = l[12:16].strip()
                elem = l[76:78].strip() or aname[0]
                pt = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
                atoms.append((aname, elem, pt))
                if aname in ("OD1", "OD2"):
                    od_pts[aname] = pt
                elif aname == "CG":
                    cg_pt = pt
                elif elem == "H" or aname.startswith("H"):
                    h_pts.append((aname, pt))
        # Check if any H is bonded to OD1 or OD2 (distance < 1.25 A)
        carboxyl_h = []
        for hname, hpt in h_pts:
            for odname, odpt in od_pts.items():
                d = float(np.linalg.norm(hpt - odpt))
                if d < 1.25:
                    ang = None
                    if cg_pt is not None:
                        v1 = cg_pt - odpt
                        v2 = hpt - odpt
                        cos_a = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))
                        ang = round(math.degrees(math.acos(max(-1.0, min(1.0, cos_a)))), 1)
                    carboxyl_h.append({"h_atom": hname, "bonded_to": odname, "dist_A": round(d, 3), "cg_od_h_deg": ang})
        info[f"ASP{rn}_mature_{rn-61}"] = {
            "total_atoms": len(atoms),
            "carboxyl_protonated": len(carboxyl_h) > 0,
            "carboxyl_hydrogens": carboxyl_h,
        }
    return info


def build_explicit_asp_state(
    ph5_pdb: Path,
    ph2_pdb: Path,
    out_pdb: Path,
    protonate_resnums: set[int],
) -> dict[str, Any]:
    """Start from pH 5.0 receptor; ensure ONLY residues in protonate_resnums have carboxyl H
    (transplanting exact HD2 line from pH 2.0 receptor if needed, or removing carboxyl H if not)."""
    ph5_lines = ph5_pdb.read_text(encoding="utf-8", errors="ignore").splitlines()
    ph2_lines = ph2_pdb.read_text(encoding="utf-8", errors="ignore").splitlines()

    # Extract carboxyl H lines from ph2_pdb for ASP93 and ASP289
    def find_carboxyl_h_lines(lines: list[str], rn: int) -> list[str]:
        od_pts = []
        cand_h = []
        for l in lines:
            if l.startswith("ATOM  ") and l[21] == "A" and int(l[22:26]) == rn:
                aname = l[12:16].strip()
                elem = l[76:78].strip() or aname[0]
                pt = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
                if aname in ("OD1", "OD2"):
                    od_pts.append(pt)
                elif elem == "H" or aname.startswith("H"):
                    cand_h.append((l, pt))
        found = []
        for l, hpt in cand_h:
            if any(float(np.linalg.norm(hpt - od)) < 1.25 for od in od_pts):
                found.append(l)
        return found

    ph2_carboxyl_h = {rn: find_carboxyl_h_lines(ph2_lines, rn) for rn in (93, 289)}
    ph5_carboxyl_h = {rn: set(find_carboxyl_h_lines(ph5_lines, rn)) for rn in (93, 289)}

    # Build new PDB lines
    out_lines: list[str] = []
    inserted: set[int] = set()
    for i, l in enumerate(ph5_lines):
        if l.startswith("ATOM  ") and l[21] == "A":
            rn = int(l[22:26])
            if rn in (93, 289):
                # Skip existing carboxyl H on ASP93/ASP289; we will re-insert cleanly if requested
                if l in ph5_carboxyl_h[rn]:
                    continue
                out_lines.append(l)
                # Check if next line leaves residue rn
                next_same = (
                    i + 1 < len(ph5_lines)
                    and ph5_lines[i + 1].startswith("ATOM  ")
                    and ph5_lines[i + 1][21] == "A"
                    and int(ph5_lines[i + 1][22:26]) == rn
                )
                if not next_same and rn in protonate_resnums and rn not in inserted:
                    if not ph2_carboxyl_h[rn]:
                        raise RuntimeError(f"No carboxyl H found in pH 2.0 PDB for ASP{rn}")
                    # Use first carboxyl H (exact valid geometry from obabel pH 2.0)
                    h_line = ph2_carboxyl_h[rn][0]
                    # Normalize atom name to HD2
                    h_line = h_line[:12] + " HD2" + h_line[16:]
                    out_lines.append(h_line)
                    inserted.add(rn)
                continue
        if l.startswith(("ATOM  ", "TER", "END")):
            out_lines.append(l)

    # Renumber atom serial numbers cleanly
    final_lines = []
    serial = 1
    for l in out_lines:
        if l.startswith("ATOM  "):
            final_lines.append(f"ATOM  {serial:5d}{l[11:]}")
            serial += 1
        elif l.startswith("TER"):
            final_lines.append(f"TER   {serial:5d}")
            serial += 1
        elif l.startswith("END"):
            final_lines.append("END")
    if not final_lines or not final_lines[-1].startswith("END"):
        final_lines.append("END")

    out_pdb.write_text("\n".join(final_lines) + "\n", encoding="utf-8")
    return inspect_asp_hydrogens(out_pdb)


def main() -> None:
    REC_DIR.mkdir(parents=True, exist_ok=True)
    LIG_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Extract Chain A & native ligands
    prot_5hu1, lig_66f = parse_chain_a(RAW_PDB / "5HU1.pdb", "66F")
    prot_4djv, lig_0km = parse_chain_a(RAW_PDB / "4DJV.pdb", "0KM")

    p5_raw = REC_DIR / "5HU1_chainA_clean.pdb"
    p4_raw = REC_DIR / "4DJV_chainA_clean_origframe.pdb"
    p5_raw.write_text("\n".join(prot_5hu1) + "\nEND\n", encoding="utf-8")
    p4_raw.write_text("\n".join(prot_4djv) + "\nEND\n", encoding="utf-8")

    # 2. Structural alignment of 4DJV onto 5HU1 (Kabsch on common C-alpha atoms)
    ca5 = get_ca_dict(prot_5hu1)
    ca4 = get_ca_dict(prot_4djv)
    common_res = sorted(set(ca5.keys()) & set(ca4.keys()))
    P4 = np.array([ca4[r] for r in common_res])
    Q5 = np.array([ca5[r] for r in common_res])
    pre_rmsd = float(np.sqrt(np.mean(np.sum((P4 - Q5) ** 2, axis=1))))

    # Align on core (excluding flexible flap 128..138 [mature 67..77])
    flap_res = set(range(128, 139))
    core_idx = [i for i, r in enumerate(common_res) if r not in flap_res]
    flap_idx = [i for i, r in enumerate(common_res) if r in flap_res]

    R, t = kabsch_align(P4[core_idx], Q5[core_idx])
    P4_aln = P4 @ R.T + t

    overall_rmsd = float(np.sqrt(np.mean(np.sum((P4_aln - Q5) ** 2, axis=1))))
    core_rmsd = float(np.sqrt(np.mean(np.sum((P4_aln[core_idx] - Q5[core_idx]) ** 2, axis=1))))
    flap_rmsd = float(np.sqrt(np.mean(np.sum((P4_aln[flap_idx] - Q5[flap_idx]) ** 2, axis=1))))

    prot_4djv_aln = transform_pdb_lines(prot_4djv, R, t)
    lig_0km_aln = transform_pdb_lines(lig_0km, R, t)

    p4_aln_raw = REC_DIR / "4DJV_chainA_aligned_clean.pdb"
    p4_aln_raw.write_text("\n".join(prot_4djv_aln) + "\nEND\n", encoding="utf-8")

    # Measure Tyr132(71) OH & Asp93/289 CG displacement after alignment
    def get_atom_pt(lines: list[str], resn: str, resi: int, aname: str) -> np.ndarray:
        for l in lines:
            if l.startswith("ATOM  ") and l[17:20].strip() == resn and int(l[22:26]) == resi and l[12:16].strip() == aname:
                return np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        raise RuntimeError(f"Atom not found: {resn}{resi} {aname}")

    tyr71_oh_shift = float(np.linalg.norm(get_atom_pt(prot_5hu1, "TYR", 132, "OH") - get_atom_pt(prot_4djv_aln, "TYR", 132, "OH")))
    tyr71_ca_shift = float(np.linalg.norm(get_atom_pt(prot_5hu1, "TYR", 132, "CA") - get_atom_pt(prot_4djv_aln, "TYR", 132, "CA")))
    asp32_cg_shift = float(np.linalg.norm(get_atom_pt(prot_5hu1, "ASP", 93, "CG") - get_atom_pt(prot_4djv_aln, "ASP", 93, "CG")))
    asp228_cg_shift = float(np.linalg.norm(get_atom_pt(prot_5hu1, "ASP", 289, "CG") - get_atom_pt(prot_4djv_aln, "ASP", 289, "CG")))

    # Save native ligands as PDB and exact-bond-order SDF
    l66f_pdb = LIG_DIR / "5HU1_66F_native.pdb"
    l0km_pdb = LIG_DIR / "4DJV_0KM_aligned_native.pdb"
    l66f_pdb.write_text("\n".join(lig_66f) + "\nEND\n", encoding="utf-8")
    l0km_pdb.write_text("\n".join(lig_0km_aln) + "\nEND\n", encoding="utf-8")

    meta_66f = make_native_sdf(l66f_pdb, NATIVE_CCD_SMILES["66F"], LIG_DIR / "5HU1_66F_native.sdf", "5HU1_66F_Verubecestat")
    meta_0km = make_native_sdf(l0km_pdb, NATIVE_CCD_SMILES["0KM"], LIG_DIR / "4DJV_0KM_aligned_native.sdf", "4DJV_0KM_Iminohydantoin")

    # 3. Protonate via Docker obabel at pH 5.0 and pH 2.0 (for carboxyl H coordinates)
    p5_ph5 = REC_DIR / "5HU1_obabel_pH5.pdb"
    p5_ph2 = REC_DIR / "5HU1_obabel_pH2.pdb"
    p4_ph5 = REC_DIR / "4DJV_aligned_obabel_pH5.pdb"
    p4_ph2 = REC_DIR / "4DJV_aligned_obabel_pH2.pdb"

    run_docker_obabel_protonate(p5_raw, p5_ph5, 5.0)
    run_docker_obabel_protonate(p5_raw, p5_ph2, 2.0)
    run_docker_obabel_protonate(p4_aln_raw, p4_ph5, 5.0)
    run_docker_obabel_protonate(p4_aln_raw, p4_ph2, 2.0)

    obabel_pH5_default_check = {
        "5HU1_obabel_pH5_raw": inspect_asp_hydrogens(p5_ph5),
        "4DJV_obabel_pH5_raw": inspect_asp_hydrogens(p4_ph5),
    }

    # Build explicit verified Asp93(32) / Asp289(228) protonation states
    states = {}
    for state_name, prot_set in [
        ("ASP93H_ASP289m", {93}),
        ("ASP93m_ASP289H", {289}),
        ("ASP93m_ASP289m", set()),
    ]:
        out5 = REC_DIR / f"5HU1_{state_name}.pdb"
        states[f"5HU1_{state_name}"] = {
            "file": str(out5),
            "verification": build_explicit_asp_state(p5_ph5, p5_ph2, out5, prot_set),
        }
    for state_name, prot_set in [
        ("ASP93H_ASP289m", {93}),
        ("ASP93m_ASP289H", {289}),
    ]:
        out4 = REC_DIR / f"4DJV_aligned_{state_name}.pdb"
        states[f"4DJV_aligned_{state_name}"] = {
            "file": str(out4),
            "verification": build_explicit_asp_state(p4_ph5, p4_ph2, out4, prot_set),
        }

    summary = {
        "structural_alignment_4DJV_onto_5HU1": {
            "common_ca_residues": len(common_res),
            "core_ca_residues_excl_flap_128_138": len(core_idx),
            "flap_ca_residues_128_138_mature_67_77": len(flap_idx),
            "pre_alignment_ca_rmsd_A": round(pre_rmsd, 3),
            "post_alignment_overall_ca_rmsd_A": round(overall_rmsd, 3),
            "post_alignment_core_ca_rmsd_A": round(core_rmsd, 3),
            "post_alignment_flap_ca_rmsd_A": round(flap_rmsd, 3),
            "tyr132_mature_tyr71_ca_shift_A": round(tyr71_ca_shift, 3),
            "tyr132_mature_tyr71_oh_shift_A": round(tyr71_oh_shift, 3),
            "asp93_mature_asp32_cg_shift_A": round(asp32_cg_shift, 3),
            "asp289_mature_asp228_cg_shift_A": round(asp228_cg_shift, 3),
        },
        "native_ligands": {"5HU1_66F": meta_66f, "4DJV_0KM_aligned": meta_0km},
        "obabel_pH5_default_asp_check": obabel_pH5_default_check,
        "explicit_asp_protonation_receptors": states,
    }
    out_js = PREP / "receptor_prep_summary.json"
    out_js.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
