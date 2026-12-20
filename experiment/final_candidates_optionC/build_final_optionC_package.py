"""Finalize Option C 185 predicted BACE1 inhibitor candidates (mutually exclusive Tier C1=43, Tier C2=142),
verify complete integrity & intersections, package all 5HU1/4DJV binding poses and 2D structure images,
and generate 3D binding-site overlay & residue-interaction visualizations for 4 representative candidates.
"""
from __future__ import annotations

import gzip
import io
import json
import math
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from PIL import Image
from rdkit import Chem, rdBase
from rdkit.Chem import Draw

rdBase.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[2]
EXP = ROOT / "experiment"
PREP = EXP / "docking_prep"
DOCK_5H = EXP / "tier1_docking_5HU1_ASP289H"
DOCK_4D = EXP / "tier1_crossdock_4DJV"
OUT_DIR = EXP / "final_candidates_optionC"
POSE_DIR = OUT_DIR / "poses"
POSE_PER_CMP = POSE_DIR / "per_compound"
STRUCT_DIR = OUT_DIR / "structures"
STRUCT_PER_CMP = STRUCT_DIR / "per_compound"
VIZ_DIR = OUT_DIR / "visualizations"

REC_5HU1_PDB = PREP / "receptors/5HU1_ASP93m_ASP289H.pdb"
REC_4DJV_PDB = PREP / "receptors/4DJV_aligned_ASP93H_ASP289m.pdb"

REP4_IDS = [
    ("CHEMBL6193479", "Rep 1: Dual-State Flagship (Option B ∩ P1/P2/P3 + 4DJV Dual-Asp)"),
    ("CHEMBL4209360", "Rep 2: High-Affinity Dual-State Flagship (Option B ∩ P2/P3)"),
    ("CHEMBL5925403", "Rep 3: Closed-Flap Ultra-High-Affinity Flagship (Option B ∩ P1/P2/P3)"),
    ("CHEMBL3965121", "Rep 4: Open-Flap 4DJV Rescued Candidate (5HU1 Clash -> 4DJV Dual-Asp)"),
]


# ---------------------------------------------------------------------------
# PDB & 3D Interaction Helpers
# ---------------------------------------------------------------------------
def parse_pdb_atoms(pdb_path: Path) -> list[dict[str, Any]]:
    atoms = []
    for line in pdb_path.read_text(encoding="utf-8").splitlines():
        if not line.startswith("ATOM"):
            continue
        aname = line[12:16].strip()
        resname = line[17:20].strip()
        resnum = int(line[22:26])
        elem = line[76:78].strip() if len(line) >= 78 and line[76:78].strip() else aname[0]
        if elem == "H" or aname.startswith("H"):
            continue
        x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        atoms.append({
            "aname": aname,
            "resname": resname,
            "resnum": resnum,
            "mature_num": resnum - 61,
            "res_label": f"{resname}{resnum} ({resname.capitalize()}{resnum - 61})",
            "short_label": f"{resname.capitalize()}{resnum - 61}",
            "elem": elem.upper(),
            "xyz": np.array([x, y, z], dtype=float),
        })
    return atoms


def load_sdf_blocks_by_chembl(sdf_gz_path: Path, keep_ids: set[str]) -> dict[str, str]:
    out: dict[str, str] = {}
    with gzip.open(sdf_gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        raw = fh.read()
    for blk in raw.split("$$$$"):
        if not blk.strip():
            continue
        b_clean = blk[2:] if blk.startswith("\r\n") else (blk[1:] if blk.startswith("\n") else blk)
        lines = b_clean.splitlines()
        cid = None
        for i, ln in enumerate(lines):
            if ln.startswith("> <chembl_id>") and i + 1 < len(lines):
                cid = lines[i + 1].strip()
                break
        if cid in keep_ids:
            out[cid] = (b_clean if b_clean.endswith("\n") else b_clean + "\n") + "$$$$\n"
    return out


def analyze_3d_interactions(mol_block: str, rec_atoms: list[dict[str, Any]]) -> dict[str, Any]:
    """Compute exact polar/H-bond (<=3.5A), hydrophobic (<=4.0A), and aromatic/halogen contacts
    from real 3D coordinates."""
    mol = Chem.MolFromMolBlock(mol_block, removeHs=False, sanitize=False)
    conf = mol.GetConformer()
    lig_heavy = []
    for a in mol.GetAtoms():
        z = a.GetAtomicNum()
        if z == 1:
            continue
        p = conf.GetAtomPosition(a.GetIdx())
        lig_heavy.append({
            "idx": a.GetIdx(),
            "elem": a.GetSymbol().upper(),
            "xyz": np.array([p.x, p.y, p.z], dtype=float),
        })

    lig_pts = np.array([a["xyz"] for a in lig_heavy])
    rec_pts = np.array([a["xyz"] for a in rec_atoms])
    dmat = np.linalg.norm(lig_pts[:, None, :] - rec_pts[None, :, :], axis=2)

    polar_contacts: list[dict[str, Any]] = []
    res_best: dict[str, dict[str, Any]] = {}

    for li, la in enumerate(lig_heavy):
        near_r = np.where(dmat[li] <= 4.2)[0]
        for ri in near_r:
            ra = rec_atoms[int(ri)]
            dist = float(dmat[li, ri])
            is_polar = (la["elem"] in ("N", "O") and ra["elem"] in ("N", "O") and dist <= 3.5)
            is_hal = (la["elem"] in ("F", "CL", "BR") and ra["elem"] in ("N", "O", "C") and dist <= 3.7)
            is_hydro = (la["elem"] in ("C", "S", "F", "CL", "BR") and ra["elem"] in ("C", "S") and dist <= 4.0)

            if is_polar:
                polar_contacts.append({
                    "residue": ra["res_label"],
                    "short_label": ra["short_label"],
                    "rec_atom": ra["aname"],
                    "lig_atom": f"{la['elem']}{la['idx']}",
                    "dist_A": round(dist, 2),
                    "lig_xyz": la["xyz"].tolist(),
                    "rec_xyz": ra["xyz"].tolist(),
                })

            itype = "H-bond/Polar" if is_polar else ("Halogen" if is_hal else ("Hydrophobic" if is_hydro else "vdW"))
            if dist <= 4.0:
                key = ra["short_label"]
                prev = res_best.get(key)
                # Prefer polar type if both exist within 3.5A; otherwise shortest distance
                if prev is None or (is_polar and prev["type"] != "H-bond/Polar") or (
                    (is_polar == (prev["type"] == "H-bond/Polar")) and dist < prev["min_dist_A"]
                ):
                    res_best[key] = {
                        "residue": ra["res_label"],
                        "short_label": key,
                        "resnum": ra["resnum"],
                        "mature_num": ra["mature_num"],
                        "min_dist_A": round(dist, 2),
                        "type": itype,
                        "rec_atom": ra["aname"],
                        "lig_atom": f"{la['elem']}{la['idx']}",
                    }

    polar_contacts.sort(key=lambda x: x["dist_A"])
    # Deduplicate polar contacts per (residue, rec_atom) keeping shortest
    seen_p = set()
    polar_uniq = []
    for pc in polar_contacts:
        k = (pc["short_label"], pc["rec_atom"])
        if k not in seen_p:
            seen_p.add(k)
            polar_uniq.append(pc)

    res_list = sorted(res_best.values(), key=lambda x: (0 if x["type"] == "H-bond/Polar" else 1, x["min_dist_A"]))
    return {
        "n_polar_contacts_le_3_5A": len(polar_uniq),
        "n_interacting_residues_le_4_0A": len(res_list),
        "polar_contacts": polar_uniq[:12],
        "top_residues": res_list[:15],
    }


def draw_residue_sticks(ax, rec_atoms: list[dict[str, Any]], resnum: int, color: str, lw: float = 2.0, alpha: float = 0.85, label: str | None = None):
    sub = [a for a in rec_atoms if a["resnum"] == resnum and a["aname"] not in ("N", "C", "O")]
    if not sub:
        return None
    pts = np.array([a["xyz"] for a in sub])
    # Draw covalent bonds between atoms <= 1.75A apart
    for i in range(len(sub)):
        for j in range(i + 1, len(sub)):
            d = float(np.linalg.norm(pts[i] - pts[j]))
            if 0.8 <= d <= 1.75:
                ax.plot([pts[i, 0], pts[j, 0]], [pts[i, 1], pts[j, 1]], [pts[i, 2], pts[j, 2]],
                        color=color, linewidth=lw, alpha=alpha)
    for a in sub:
        ec = "#D62728" if a["elem"] == "O" else ("#1F77B4" if a["elem"] == "N" else color)
        sz = 28 if a["elem"] in ("O", "N") else 12
        ax.scatter(a["xyz"][0], a["xyz"][1], a["xyz"][2], color=ec, s=sz, alpha=alpha, depthshade=False)
    ctr = pts.mean(axis=0)
    if label:
        ax.text(ctr[0], ctr[1], ctr[2] + 0.55, label, fontsize=8.5, fontweight="bold", color=color)
    return ctr


def draw_ligand_3d(ax, mol_block: str, bond_color: str, lw: float = 2.2, alpha: float = 0.95):
    mol = Chem.MolFromMolBlock(mol_block, removeHs=False, sanitize=False)
    conf = mol.GetConformer()
    atom_xyz = {}
    for a in mol.GetAtoms():
        if a.GetAtomicNum() == 1:
            continue
        p = conf.GetAtomPosition(a.GetIdx())
        atom_xyz[a.GetIdx()] = (a.GetSymbol().upper(), np.array([p.x, p.y, p.z], dtype=float))
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in atom_xyz and j in atom_xyz:
            p1, p2 = atom_xyz[i][1], atom_xyz[j][1]
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], [p1[2], p2[2]], color=bond_color, linewidth=lw, alpha=alpha)
    elem_colors = {"N": "#1D4ED8", "O": "#DC2626", "F": "#16A34A", "CL": "#15803D", "S": "#CA8A04"}
    for idx, (el, p) in atom_xyz.items():
        if el in elem_colors:
            ax.scatter(p[0], p[1], p[2], color=elem_colors[el], s=26, edgecolors="white", linewidths=0.4, alpha=alpha, depthshade=False)
    pts = np.array([v[1] for v in atom_xyz.values()])
    return pts


def make_representative_figure(
    row: pd.Series,
    title_str: str,
    blk_5h: str,
    blk_4d: str,
    rec_5h: list[dict[str, Any]],
    rec_4d: list[dict[str, Any]],
    int_5h: dict[str, Any],
    int_4d: dict[str, Any],
    out_png: Path,
) -> None:
    fig = plt.figure(figsize=(17.6, 6.2), dpi=300, facecolor="white")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.02, 1.32, 1.18], wspace=0.36)

    # --- Panel A: 2D Chemical Structure + Key Metrics Card ---
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.axis("off")
    mol2d = Chem.MolFromSmiles(str(row["canonical_smiles"]))
    img2d = Draw.MolToImage(mol2d, size=(520, 340))
    ax_a.imshow(img2d)
    ax_a.set_position([0.02, 0.36, 0.28, 0.52])

    n_iso_val = int(row["n_isomers_enumerated"])
    stereo_str = "Defined (1)" if n_iso_val == 1 else f"Multi ({n_iso_val})"
    card_lines = [
        f"ID: {row['chembl_id']}   |   Tier: {row['final_tier']}",
        f"Cohort: {row['cohort_group']}  |  Stereo: {stereo_str}",
        f"GNN 3/3 mean={row['gnn_mean_prob']:.3f} (AFP={row['attentivefp_sigmoid_score']:.3f}, GAT={row['gat_sigmoid_score']:.3f}, GCN={row['gcn_sigmoid_score']:.3f})",
        f"5HU1 (Closed): CNNaff={row['docking_CNNaffinity']:.3f}, CS={row['docking_CNNscore_at_best_CNNaff']:.3f}, Vina={row['docking_minimizedAffinity_at_best_CNNaff']:.2f}, Asp={row['docking_ASP93_dist_A']:.2f}/{row['docking_ASP289_dist_A']:.2f} A",
        f"4DJV (Open):   CNNaff={row['dock4djv_CNNaffinity']:.3f}, CS={row['dock4djv_CNNscore_at_best_CNNaff']:.3f}, Vina={row['dock4djv_minimizedAffinity_at_best_CNNaff']:.2f}, Asp={row['dock4djv_ASP93_dist_A']:.2f}/{row['dock4djv_ASP289_dist_A']:.2f} A",
        f"ADMET: BBB={row['BBB_Martins']:.3f}, AMES={row['AMES']:.3f}, hERG={row['hERG']:.3f}, LLE={row['LLE_CNN_5HU1']:.2f}, MW={row['molecular_weight']:.1f}, TPSA={row['tpsa']:.1f}",
        f"Pose RMSD (5HU1 vs 4DJV): {row['pose_RMSD_5HU1_vs_4DJV_A']:.2f} A  |  Warnings: {row['all_warnings_combined'][:58]}",
    ]
    fig.text(
        0.02, 0.04, "\n".join(card_lines),
        fontsize=7.6, family="monospace", va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=0.9),
    )

    # --- Panel B: 3D Shared-Frame Pocket Overlay (5HU1 Closed vs 4DJV Open) ---
    ax_b = fig.add_subplot(gs[0, 1], projection="3d")
    draw_residue_sticks(ax_b, rec_5h, 93, color="#334155", lw=2.4, label="Asp32 (93)")
    draw_residue_sticks(ax_b, rec_5h, 289, color="#475569", lw=2.4, label="Asp228 (289)")
    draw_residue_sticks(ax_b, rec_5h, 132, color="#2563EB", lw=1.9, alpha=0.75, label="Tyr71 closed")
    draw_residue_sticks(ax_b, rec_4d, 132, color="#EA580C", lw=1.9, alpha=0.75, label="Tyr71 open")

    pts5 = draw_ligand_3d(ax_b, blk_5h, bond_color="#1D4ED8", lw=2.3, alpha=0.92)
    pts4 = draw_ligand_3d(ax_b, blk_4d, bond_color="#EA580C", lw=2.3, alpha=0.88)

    # Draw dashed H-bonds to Asp32 / Asp228 (single shortest per residue per state to avoid clutter)
    seen_5h_asp = set()
    for pc in int_5h["polar_contacts"]:
        sl = pc["short_label"]
        if sl in ("Asp32", "Asp228") and sl not in seen_5h_asp:
            seen_5h_asp.add(sl)
            p1, p2 = np.array(pc["lig_xyz"]), np.array(pc["rec_xyz"])
            ax_b.plot([p1[0], p2[0]], [p1[1], p2[1]], [p1[2], p2[2]], ls="--", color="#1D4ED8", lw=1.7)
            mid = 0.5 * (p1 + p2)
            ax_b.text(mid[0], mid[1], mid[2] + 0.45, f"5H:{pc['dist_A']:.2f}A", fontsize=7.0,
                      color="#1E40AF", fontweight="bold",
                      bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.75))
    seen_4d_asp = set()
    for pc in int_4d["polar_contacts"]:
        sl = pc["short_label"]
        if sl in ("Asp32", "Asp228") and sl not in seen_4d_asp:
            seen_4d_asp.add(sl)
            p1, p2 = np.array(pc["lig_xyz"]), np.array(pc["rec_xyz"])
            ax_b.plot([p1[0], p2[0]], [p1[1], p2[1]], [p1[2], p2[2]], ls=":", color="#C2410C", lw=1.9)
            mid = 0.5 * (p1 + p2)
            ax_b.text(mid[0], mid[1], mid[2] - 0.55, f"4D:{pc['dist_A']:.2f}A", fontsize=7.0,
                      color="#9A3412", fontweight="bold",
                      bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.75))

    all_pts = np.vstack([pts5, pts4])
    ctr = all_pts.mean(axis=0)
    span = max(7.4, float(np.max(np.abs(all_pts - ctr))) + 1.8)
    ax_b.set_xlim(ctr[0] - span, ctr[0] + span)
    ax_b.set_ylim(ctr[1] - span, ctr[1] + span)
    ax_b.set_zlim(ctr[2] - span, ctr[2] + span)
    ax_b.view_init(elev=24, azim=-55)
    ax_b.set_xlabel("X (A)", fontsize=8, labelpad=2)
    ax_b.set_ylabel("Y (A)", fontsize=8, labelpad=2)
    ax_b.set_zlabel("Z (A)", fontsize=8, labelpad=1)
    ax_b.tick_params(labelsize=7, pad=1)
    ax_b.set_title("3D Binding Pose Overlay (Shared Kabsch Frame)", fontsize=10, fontweight="bold", pad=6)

    legend_elems = [
        Line2D([0], [0], color="#1D4ED8", lw=2.3, label="5HU1 pose & Tyr71 (Closed)"),
        Line2D([0], [0], color="#EA580C", lw=2.3, label="4DJV pose & Tyr71 (Open)"),
        Line2D([0], [0], color="#334155", lw=2.3, label="Catalytic Asp32 / Asp228"),
    ]
    ax_b.legend(handles=legend_elems, loc="upper left", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.85)

    # --- Panel C: Residue Contact Distance Profile (5HU1 vs 4DJV) ---
    ax_c = fig.add_subplot(gs[0, 2])
    r5_map = {r["short_label"]: r for r in int_5h["top_residues"]}
    r4_map = {r["short_label"]: r for r in int_4d["top_residues"]}
    key_order = ["Asp32", "Asp228", "Tyr71", "Gly34", "Phe108", "Gly230", "Thr231", "Gln73", "Trp76", "Ile118"]
    present = [k for k in key_order if k in r5_map or k in r4_map]
    # Add other polar-interacting residues up to 10 total
    for r in int_5h["top_residues"] + int_4d["top_residues"]:
        if len(present) >= 10:
            break
        if r["short_label"] not in present and r["type"] == "H-bond/Polar":
            present.append(r["short_label"])
    for r in int_5h["top_residues"] + int_4d["top_residues"]:
        if len(present) >= 10:
            break
        if r["short_label"] not in present:
            present.append(r["short_label"])

    y_pos = np.arange(len(present))
    d5 = [r5_map[k]["min_dist_A"] if k in r5_map else 4.5 for k in present]
    d4 = [r4_map[k]["min_dist_A"] if k in r4_map else 4.5 for k in present]
    h = 0.36
    bars5 = ax_c.barh(y_pos - h / 2, d5, height=h, color="#2563EB", alpha=0.85, label="5HU1 (Closed)")
    bars4 = ax_c.barh(y_pos + h / 2, d4, height=h, color="#EA580C", alpha=0.85, label="4DJV (Open)")
    ax_c.axvline(3.5, color="#DC2626", ls="--", lw=1.1, label="H-bond cutoff (3.5 A)")
    ax_c.set_yticks(y_pos)
    ylabels = []
    for k in present:
        t5 = "H" if (k in r5_map and r5_map[k]["type"] == "H-bond/Polar") else ""
        t4 = "H" if (k in r4_map and r4_map[k]["type"] == "H-bond/Polar") else ""
        tag = f" [{t5}/{t4}]" if (t5 or t4) else ""
        ylabels.append(f"{k}{tag}")
    ax_c.set_yticklabels(ylabels, fontsize=8.2)
    ax_c.invert_yaxis()
    ax_c.set_xlim(0, 5.15)
    ax_c.set_xlabel("Shortest Heavy-Atom Contact Distance (A)", fontsize=8.5)
    ax_c.set_title("Pocket Residue Contacts ([H]=Polar <=3.5A)", fontsize=10, fontweight="bold")
    ax_c.legend(loc="upper center", bbox_to_anchor=(0.48, -0.14), ncol=3, fontsize=7.3, frameon=True)
    ax_c.grid(axis="x", alpha=0.25)

    for b, k in zip(bars5, present):
        val = r5_map[k]["min_dist_A"] if k in r5_map else None
        ax_c.text(b.get_width() + 0.06, b.get_y() + b.get_height() / 2,
                  f"{val:.2f}" if val is not None else ">4.0", va="center", fontsize=6.8, color="#1E3A8A")
    for b, k in zip(bars4, present):
        val = r4_map[k]["min_dist_A"] if k in r4_map else None
        ax_c.text(b.get_width() + 0.06, b.get_y() + b.get_height() / 2,
                  f"{val:.2f}" if val is not None else ">4.0", va="center", fontsize=6.8, color="#9A3412")

    fig.suptitle(title_str, fontsize=11.5, fontweight="bold", y=0.98)
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_landscape_figure(t1_all: pd.DataFrame, comp306: pd.DataFrame, optC: pd.DataFrame, out_png: Path) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), dpi=300, facecolor="white")

    # Panel A: 5HU1 vs 4DJV CNNaffinity across all 306 cross-docked compounds
    ax = axes[0]
    m_c1_flag = comp306["chembl_id"].isin(optC.loc[optC["final_subtier"] == "C1_Flagship_OptionB_AND_Pareto", "chembl_id"])
    m_c1_dual = comp306["chembl_id"].isin(optC.loc[optC["final_subtier"].isin(["C1_OptionB_DualConfirmed", "C1_Pareto_DualConfirmed"]), "chembl_id"])
    m_c1_resc = comp306["chembl_id"].isin(optC.loc[optC["final_subtier"] == "C1_4DJV_OpenFlap_Rescued", "chembl_id"])
    m_c2 = comp306["chembl_id"].isin(optC.loc[optC["final_tier"] == "Tier_C2_ClosedFlap_Expansion", "chembl_id"])
    m_nr = ~(m_c1_flag | m_c1_dual | m_c1_resc | m_c2)

    ax.scatter(comp306.loc[m_nr, "docking_CNNaffinity"], comp306.loc[m_nr, "dock4djv_CNNaffinity"],
               s=18, c="#CBD5E1", alpha=0.65, label=f"Non-rescued Rescue125 (n={m_nr.sum()})")
    ax.scatter(comp306.loc[m_c2, "docking_CNNaffinity"], comp306.loc[m_c2, "dock4djv_CNNaffinity"],
               s=24, c="#60A5FA", alpha=0.75, label=f"Tier C2 Closed-Flap (n={m_c2.sum()})")
    ax.scatter(comp306.loc[m_c1_dual, "docking_CNNaffinity"], comp306.loc[m_c1_dual, "dock4djv_CNNaffinity"],
               s=42, c="#1D4ED8", edgecolors="white", lw=0.5, label=f"Tier C1 Dual-State (n={m_c1_dual.sum()})")
    ax.scatter(comp306.loc[m_c1_flag, "docking_CNNaffinity"], comp306.loc[m_c1_flag, "dock4djv_CNNaffinity"],
               s=70, marker="*", c="#DC2626", edgecolors="black", lw=0.4, label=f"Tier C1 B∩P3 Flagship (n={m_c1_flag.sum()})")
    ax.scatter(comp306.loc[m_c1_resc, "docking_CNNaffinity"], comp306.loc[m_c1_resc, "dock4djv_CNNaffinity"],
               s=60, marker="D", c="#EA580C", edgecolors="black", lw=0.5, label=f"Tier C1 4DJV Rescued (n={m_c1_resc.sum()})")

    ax.axvline(7.0073, color="#1E40AF", ls="--", lw=1.0, alpha=0.7)
    ax.axhline(6.7674, color="#C2410C", ls="--", lw=1.0, alpha=0.7)
    ax.set_xlabel("5HU1 (Closed Flap) CNNaffinity (pK)", fontsize=9)
    ax.set_ylabel("4DJV (Open Flap) CNNaffinity (pK)", fontsize=9)
    ax.set_title("A. 5HU1 vs 4DJV Cross-Docking (n=306)", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.3, loc="lower right", frameon=True)
    ax.grid(alpha=0.25)

    # Panel B: 2D GNN vs 3D CNNaffinity across all 4,367 Tier 1 + Option C 185
    ax = axes[1]
    gnn_all = t1_all[["gcn_sigmoid_score", "gat_sigmoid_score", "attentivefp_sigmoid_score"]].mean(axis=1)
    ax.scatter(gnn_all, t1_all["docking_CNNaffinity"], s=8, c="#E2E8F0", alpha=0.55, label="Tier 1 background (n=4,367)")
    c2_df = optC[optC["final_tier"] == "Tier_C2_ClosedFlap_Expansion"]
    c1_df = optC[optC["final_tier"] == "Tier_C1_Core"]
    ax.scatter(c2_df["gnn_mean_prob"], c2_df["docking_CNNaffinity"], s=22, c="#60A5FA", alpha=0.8, label=f"Tier C2 (n={len(c2_df)})")
    ax.scatter(c1_df["gnn_mean_prob"], c1_df["docking_CNNaffinity"], s=45, c="#DC2626", edgecolors="white", lw=0.4, label=f"Tier C1 Core (n={len(c1_df)})")
    ax.axhline(7.0073, color="#334155", ls="--", lw=0.9, alpha=0.7)
    ax.set_xlabel("2D GNN Mean Probability (GCN/GAT/AFP)", fontsize=9)
    ax.set_ylabel("5HU1 CNNaffinity (pK)", fontsize=9)
    ax.set_title("B. 2D GNN vs 3D Docking Landscape", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.6, loc="lower right", frameon=True)
    ax.grid(alpha=0.25)

    # Panel C: LLE vs hERG Safety-Efficiency Trade-off in Option C 185
    ax = axes[2]
    for grp, col, mk, lbl in [
        ("OptionB_only", "#2563EB", "o", "Option B only (105)"),
        ("Pareto_only", "#10B981", "s", "Pareto P3 only (64)"),
        ("OptionB_AND_Pareto", "#DC2626", "*", "Option B ∩ P3 (12)"),
        ("Rescue_Clash93", "#EA580C", "D", "4DJV Rescued (4)"),
    ]:
        sub = optC[optC["cohort_group"] == grp]
        lle_col = np.where(sub["cohort_group"] == "Rescue_Clash93", sub["LLE_CNN_4DJV"], sub["LLE_CNN_5HU1"])
        ax.scatter(lle_col, sub["hERG"], s=75 if mk == "*" else 34, marker=mk, c=col,
                   edgecolors="black" if mk in ("*", "D") else "white", lw=0.45, alpha=0.88, label=lbl)
    ax.axhline(0.50, color="#16A34A", ls="--", lw=0.9, alpha=0.7, label="hERG 0.50 (Low risk)")
    ax.axhline(0.70, color="#DC2626", ls=":", lw=0.9, alpha=0.7, label="hERG 0.70 (High risk)")
    ax.set_xlabel("Lipophilic Ligand Efficiency (LLE_CNN)", fontsize=9)
    ax.set_ylabel("ADMET-AI hERG Probability (Lower = Safer)", fontsize=9)
    ax.set_title("C. Option C (n=185) Efficiency vs hERG Risk", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.2, loc="lower left", frameon=True)
    ax.grid(alpha=0.25)

    fig.suptitle("Final Option C Predicted BACE1 Inhibitor Candidates (n=185: Tier C1=43, Tier C2=142)",
                 fontsize=12, fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_mol_grid(df: pd.DataFrame, out_png: Path, mols_per_row: int = 5, sub_img_size: tuple[int, int] = (320, 260)) -> None:
    mols = [Chem.MolFromSmiles(s) for s in df["canonical_smiles"].tolist()]
    legends = []
    for r in df.to_dict(orient="records"):
        asp5 = "A+" if int(r["docking_asp_any_contact_le_3_5A"]) == 1 else "A-"
        asp4 = "A+" if int(r["dock4djv_asp_any_contact_le_3_5A"]) == 1 else "A-"
        tag = r["final_subtier"].replace("C1_", "").replace("C2_", "").replace("_", " ")[:22]
        legends.append(
            f"{r['chembl_id']} [{tag}]\n"
            f"5H:{r['docking_CNNaffinity']:.2f}({asp5}) 4D:{r['dock4djv_CNNaffinity']:.2f}({asp4}) hERG:{r['hERG']:.2f}"
        )
    img = Draw.MolsToGridImage(mols, molsPerRow=mols_per_row, subImgSize=sub_img_size, legends=legends, returnPNG=False)
    img.save(out_png)


def main() -> None:
    for p in (OUT_DIR, POSE_DIR, POSE_PER_CMP, STRUCT_DIR, STRUCT_PER_CMP, VIZ_DIR):
        p.mkdir(parents=True, exist_ok=True)

    # -------------------------------------------------------------------------
    # 1. Load source tables (READ-ONLY!) & build mutually exclusive Option C 185
    # -------------------------------------------------------------------------
    t1_orig = pd.read_csv(EXP / "bace_admet_tier1_candidates.tsv.gz", sep="\t")
    t1_5h = pd.read_csv(EXP / "bace_admet_tier1_docking_5HU1_ASP289H.tsv.gz", sep="\t")
    comp306 = pd.read_csv(DOCK_4D / "tier1_union306_5HU1_vs_4DJV_comparison.tsv.gz", sep="\t")

    mB = comp306["in_optionB_117"] == 1
    mP = comp306["in_pareto_P3_76"] == 1
    mR = comp306["rescued_4djv_strict"] == 1
    m4y = comp306["pass_4djv_youden"] == 1
    m4ya = comp306["pass_4djv_youden_asp35"] == 1

    m_optC = mB | mP | mR
    m_c1 = (mB & mP) | (mB & m4ya) | (mP & m4y) | mR
    m_c2 = m_optC & (~m_c1)

    assert int(m_optC.sum()) == 185, f"Expected 185, got {m_optC.sum()}"
    assert int(m_c1.sum()) == 43, f"Expected 43, got {m_c1.sum()}"
    assert int(m_c2.sum()) == 142, f"Expected 142, got {m_c2.sum()}"
    assert int((m_c1 & m_c2).sum()) == 0, "Tier C1 and Tier C2 overlap!"

    optC = comp306[m_optC].copy().reset_index(drop=True)

    def assign_tier_and_rationale(r: dict[str, Any]) -> tuple[str, str, int, str, str, str]:
        inB = bool(r["in_optionB_117"])
        inP3 = bool(r["in_pareto_P3_76"])
        inP1 = bool(r["in_pareto_P1_18"])
        inP2 = bool(r["in_pareto_P2_49"])
        inR = bool(r["rescued_4djv_strict"])
        p4y = bool(r["pass_4djv_youden"])
        p4ya = bool(r["pass_4djv_youden_asp35"])

        dual_conf = int((inB and p4ya) or (inP3 and p4y))
        if inB and inP3:
            tier = "Tier_C1_Core"
            subtier = "C1_Flagship_OptionB_AND_Pareto"
        elif inR:
            tier = "Tier_C1_Core"
            subtier = "C1_4DJV_OpenFlap_Rescued"
        elif inB and p4ya:
            tier = "Tier_C1_Core"
            subtier = "C1_OptionB_DualConfirmed"
        elif inP3 and p4y:
            tier = "Tier_C1_Core"
            subtier = "C1_Pareto_DualConfirmed"
        elif inB:
            tier = "Tier_C2_ClosedFlap_Expansion"
            subtier = "C2_OptionB_ClosedFlap"
        else:
            tier = "Tier_C2_ClosedFlap_Expansion"
            subtier = "C2_Pareto_ClosedFlap"

        parts = []
        if inB:
            parts.append("OptionB(GNN3/3+5HU1_Youden+Asp<=3.5A)")
        if inP3:
            ptags = [t for t, f in [("P1_LLE", inP1), ("P2_hERG", inP2), ("P3_4D", inP3)] if f]
            parts.append(f"Pareto_Front1({','.join(ptags)})")
        if inR:
            parts.append("4DJV_OpenFlap_Rescued(from_5HU1_Clash93+GNN3/3+4DJV_Youden+Asp<=3.5A)")
        if inB and p4ya:
            parts.append("4DJV_DualConfirmed(Youden+Asp<=3.5A)")
        elif inP3 and p4y:
            parts.append("4DJV_DualConfirmed(Youden)")
        elif not inR:
            parts.append("5HU1_ClosedFlap_Selective")
        rationale = " + ".join(parts)

        # Stereoisomer uncertainty note
        n_iso = int(r["n_isomers_enumerated"])
        if n_iso == 1:
            iso_note = "defined_stereochemistry"
        elif int(r["chiral_resolution_flag"]) == 1:
            iso_note = f"unassigned_stereo_HIGH_SPREAD(n={n_iso},5HU1_spread={r['isomer_CNNaffinity_spread']:.2f},4DJV_spread={r['dock4djv_isomer_CNNaffinity_spread']:.2f})"
        else:
            iso_note = f"unassigned_stereo_low_spread(n={n_iso},5HU1_spread={r['isomer_CNNaffinity_spread']:.2f},4DJV_spread={r['dock4djv_isomer_CNNaffinity_spread']:.2f})"

        # Combined warnings
        warns = []
        ws = str(r.get("warning_summary", "")).strip()
        if ws and ws.lower() not in ("nan", "none", ""):
            warns.append(ws)
        if float(r["hERG"]) >= 0.70:
            warns.append(f"hERG_high({r['hERG']:.2f})")
        elif float(r["hERG"]) >= 0.50:
            warns.append(f"hERG_mod({r['hERG']:.2f})")
        if int(r["chiral_resolution_flag"]) == 1:
            warns.append("chiral_resolution_required")
        if inR:
            warns.append("5HU1_closed_flap_clash_rescued_by_4DJV")
        all_warn = "; ".join(warns) if warns else "none"
        return tier, subtier, dual_conf, rationale, iso_note, all_warn

    meta_cols = [assign_tier_and_rationale(r) for r in optC.to_dict(orient="records")]
    optC["final_tier"] = [x[0] for x in meta_cols]
    optC["final_subtier"] = [x[1] for x in meta_cols]
    optC["dual_state_confirmed"] = [x[2] for x in meta_cols]
    optC["selection_rationale"] = [x[3] for x in meta_cols]
    optC["isomer_uncertainty_note"] = [x[4] for x in meta_cols]
    optC["all_warnings_combined"] = [x[5] for x in meta_cols]
    optC["pose_5hu1_sdf"] = [f"poses/per_compound/{cid}_5HU1.sdf" for cid in optC["chembl_id"]]
    optC["pose_4djv_sdf"] = [f"poses/per_compound/{cid}_4DJV.sdf" for cid in optC["chembl_id"]]
    optC["structure_2d_png"] = [f"structures/per_compound/{cid}.png" for cid in optC["chembl_id"]]

    # Deterministic, interpretable sort (by tier/subtier, then primary 5HU1/max 2-state CNNaffinity)
    subtier_order = {
        "C1_Flagship_OptionB_AND_Pareto": 1,
        "C1_OptionB_DualConfirmed": 2,
        "C1_Pareto_DualConfirmed": 3,
        "C1_4DJV_OpenFlap_Rescued": 4,
        "C2_OptionB_ClosedFlap": 5,
        "C2_Pareto_ClosedFlap": 6,
    }
    optC["_ord"] = optC["final_subtier"].map(subtier_order)
    optC = optC.sort_values(["_ord", "max_2state_CNNaffinity", "gnn_mean_prob"], ascending=[True, False, False]).drop(columns=["_ord"]).reset_index(drop=True)

    c1_df = optC[optC["final_tier"] == "Tier_C1_Core"].copy().reset_index(drop=True)
    c2_df = optC[optC["final_tier"] == "Tier_C2_ClosedFlap_Expansion"].copy().reset_index(drop=True)
    assert len(c1_df) == 43 and len(c2_df) == 142
    assert len(set(c1_df["chembl_id"]) & set(c2_df["chembl_id"])) == 0
    assert set(c1_df["chembl_id"]) | set(c2_df["chembl_id"]) == set(optC["chembl_id"])

    # Save tables (both uncompressed .tsv and .tsv.gz)
    for stem, df_out in [
        ("final_candidates_optionC_185", optC),
        ("final_tierC1_core_43", c1_df),
        ("final_tierC2_expansion_142", c2_df),
    ]:
        df_out.to_csv(OUT_DIR / f"{stem}.tsv", sep="\t", index=False, lineterminator="\n")
        df_out.to_csv(OUT_DIR / f"{stem}.tsv.gz", sep="\t", index=False, compression="gzip", lineterminator="\n")

    # Save per-stereoisomer 5HU1 + 4DJV table for all 185 final candidates
    optC_ids = set(optC["chembl_id"].astype(str).tolist())
    iso5 = pd.read_csv(DOCK_5H / "tier1_5HU1_ASP289H_per_isomer.tsv.gz", sep="\t")
    iso4 = pd.read_csv(DOCK_4D / "tier1_4DJV_union306_per_isomer.tsv.gz", sep="\t")
    iso5_sub = iso5[iso5["compound_id"].astype(str).isin(optC_ids)].copy()
    iso4_sub = iso4[iso4["compound_id"].astype(str).isin(optC_ids)].copy()
    iso_merged = iso5_sub.merge(
        iso4_sub.drop(columns=["compound_id", "n_isomers_enumerated"]),
        on="isomer_id",
        how="outer",
        suffixes=("_5HU1", "_4DJV"),
    )
    iso_merged = iso_merged.merge(
        optC[["chembl_id", "final_tier", "final_subtier", "cohort_group"]],
        left_on="compound_id",
        right_on="chembl_id",
        how="left",
    ).drop(columns=["chembl_id"])
    iso_merged.to_csv(OUT_DIR / "final_candidates_optionC_185_per_isomer_5HU1_4DJV.tsv", sep="\t", index=False, lineterminator="\n")
    iso_merged.to_csv(OUT_DIR / "final_candidates_optionC_185_per_isomer_5HU1_4DJV.tsv.gz", sep="\t", index=False, compression="gzip", lineterminator="\n")

    # -------------------------------------------------------------------------
    # 2. Package ALL 185 5HU1 & 4DJV Binding Poses and 2D Structure Images
    # -------------------------------------------------------------------------
    poses_5h = load_sdf_blocks_by_chembl(DOCK_5H / "tier1_5HU1_ASP289H_best_pose_per_compound.sdf.gz", optC_ids)
    poses_4d = load_sdf_blocks_by_chembl(DOCK_4D / "tier1_4DJV_union306_best_pose_per_compound.sdf.gz", optC_ids)
    assert len(poses_5h) == 185, f"5HU1 pose count mismatch: {len(poses_5h)}"
    assert len(poses_4d) == 185, f"4DJV pose count mismatch: {len(poses_4d)}"

    # Write per-compound SDFs & 2D structure PNGs
    for r in optC.to_dict(orient="records"):
        cid = str(r["chembl_id"])
        (POSE_PER_CMP / f"{cid}_5HU1.sdf").write_text(poses_5h[cid], encoding="utf-8")
        (POSE_PER_CMP / f"{cid}_4DJV.sdf").write_text(poses_4d[cid], encoding="utf-8")
        m = Chem.MolFromSmiles(str(r["canonical_smiles"]))
        img = Draw.MolToImage(m, size=(420, 320))
        img.save(STRUCT_PER_CMP / f"{cid}.png")

    # Write merged SDFs (all 185, Tier C1 43, Tier C2 142)
    for stem, df_sub in [
        ("final_optionC_185", optC),
        ("final_tierC1_43", c1_df),
        ("final_tierC2_142", c2_df),
    ]:
        cids_ordered = df_sub["chembl_id"].astype(str).tolist()
        for rec_tag, pmap in [("5HU1", poses_5h), ("4DJV", poses_4d)]:
            txt = "".join(pmap[c] for c in cids_ordered)
            (POSE_DIR / f"{stem}_{rec_tag}_best_poses.sdf").write_text(txt, encoding="utf-8")
            with gzip.open(POSE_DIR / f"{stem}_{rec_tag}_best_poses.sdf.gz", "wt", encoding="utf-8") as fg:
                fg.write(txt)

    # Generate 2D structure overview grids
    make_mol_grid(c1_df, STRUCT_DIR / "tierC1_core_43_grid.png", mols_per_row=5)
    hi16 = c1_df[c1_df["final_subtier"].isin(["C1_Flagship_OptionB_AND_Pareto", "C1_4DJV_OpenFlap_Rescued"])]
    make_mol_grid(hi16, STRUCT_DIR / "tierC1_flagship12_and_rescue4_grid.png", mols_per_row=4, sub_img_size=(380, 300))
    c2_n = len(c2_df)
    chunk_sz = math.ceil(c2_n / 3)
    for pi in range(3):
        chunk = c2_df.iloc[pi * chunk_sz : min(c2_n, (pi + 1) * chunk_sz)].reset_index(drop=True)
        make_mol_grid(chunk, STRUCT_DIR / f"tierC2_expansion_142_grid_p{pi + 1}.png", mols_per_row=6, sub_img_size=(290, 240))

    # -------------------------------------------------------------------------
    # 3. 4 Representative Candidates 3D Binding & Interaction Visualizations
    # -------------------------------------------------------------------------
    rec_5h_atoms = parse_pdb_atoms(REC_5HU1_PDB)
    rec_4d_atoms = parse_pdb_atoms(REC_4DJV_PDB)

    optC_idx = optC.set_index("chembl_id")
    rep_interactions: dict[str, Any] = {}
    rep_pngs: list[Path] = []

    for r_idx, (cid, rtitle) in enumerate(REP4_IDS, 1):
        row = optC_idx.loc[cid].copy()
        row["chembl_id"] = cid
        int5 = analyze_3d_interactions(poses_5h[cid], rec_5h_atoms)
        int4 = analyze_3d_interactions(poses_4d[cid], rec_4d_atoms)
        out_png = VIZ_DIR / f"rep{r_idx}_{cid}_binding.png"
        make_representative_figure(row, rtitle, poses_5h[cid], poses_4d[cid], rec_5h_atoms, rec_4d_atoms, int5, int4, out_png)
        rep_pngs.append(out_png)
        rep_interactions[cid] = {
            "title": rtitle,
            "final_tier": str(row["final_tier"]),
            "final_subtier": str(row["final_subtier"]),
            "selection_rationale": str(row["selection_rationale"]),
            "canonical_smiles": str(row["canonical_smiles"]),
            "murcko_scaffold": str(row["murcko_scaffold"]),
            "gnn_mean_prob": round(float(row["gnn_mean_prob"]), 4),
            "BBB_Martins": round(float(row["BBB_Martins"]), 4),
            "AMES": round(float(row["AMES"]), 4),
            "hERG": round(float(row["hERG"]), 4),
            "warning_dili_ge_0_5": int(row["warning_dili_ge_0_5"]),
            "5HU1": {
                "CNNaffinity": float(row["docking_CNNaffinity"]),
                "CNNscore": float(row["docking_CNNscore_at_best_CNNaff"]),
                "Vina": float(row["docking_minimizedAffinity_at_best_CNNaff"]),
                "LLE_CNN": round(float(row["LLE_CNN_5HU1"]), 3),
                "ASP93_A": float(row["docking_ASP93_dist_A"]),
                "ASP289_A": float(row["docking_ASP289_dist_A"]),
                "interactions": int5,
            },
            "4DJV": {
                "CNNaffinity": float(row["dock4djv_CNNaffinity"]),
                "CNNscore": float(row["dock4djv_CNNscore_at_best_CNNaff"]),
                "Vina": float(row["dock4djv_minimizedAffinity_at_best_CNNaff"]),
                "LLE_CNN": round(float(row["LLE_CNN_4DJV"]), 3),
                "ASP93_A": float(row["dock4djv_ASP93_dist_A"]),
                "ASP289_A": float(row["dock4djv_ASP289_dist_A"]),
                "interactions": int4,
            },
            "pose_RMSD_5HU1_vs_4DJV_A": float(row["pose_RMSD_5HU1_vs_4DJV_A"]),
            "all_warnings_combined": str(row["all_warnings_combined"]),
            "figure_png": str(out_png),
        }

    # Combine all 4 representative PNGs into one vertical 4x1 plate
    imgs = [Image.open(p) for p in rep_pngs]
    w_max = max(im.width for im in imgs)
    h_sum = sum(im.height for im in imgs) + 30 * (len(imgs) - 1)
    plate = Image.new("RGB", (w_max, h_sum), (255, 255, 255))
    y_off = 0
    for im in imgs:
        plate.paste(im, (0, y_off))
        y_off += im.height + 30
    plate.save(VIZ_DIR / "representative_4_combined_plate.png")

    # Generate Option C landscape overview figure
    make_landscape_figure(t1_5h, comp306, optC, VIZ_DIR / "optionC_185_landscape_summary.png")

    # Generate ready-to-run PyMOL inspection script
    pml_lines = [
        "# PyMOL script to inspect the 4 representative Option C BACE1 candidates in 5HU1 (closed) and 4DJV (open)",
        f"load {REC_5HU1_PDB.as_posix()}, rec_5HU1_closed",
        f"load {REC_4DJV_PDB.as_posix()}, rec_4DJV_open",
        "hide everything",
        "show cartoon, rec_5HU1_closed or rec_4DJV_open",
        "color slate, rec_5HU1_closed",
        "color wheat, rec_4DJV_open",
        "set cartoon_transparency, 0.45",
        "select cat_asp_5hu1, rec_5HU1_closed and resi 93+289",
        "select flap_tyr_5hu1, rec_5HU1_closed and resi 132",
        "select flap_tyr_4djv, rec_4DJV_open and resi 132",
        "show sticks, cat_asp_5hu1 or flap_tyr_5hu1 or flap_tyr_4djv",
        "color tv_blue, flap_tyr_5hu1",
        "color tv_orange, flap_tyr_4djv",
    ]
    for cid, _ in REP4_IDS:
        p5 = (POSE_PER_CMP / f"{cid}_5HU1.sdf").as_posix()
        p4 = (POSE_PER_CMP / f"{cid}_4DJV.sdf").as_posix()
        pml_lines.append(f"load {p5}, {cid}_5HU1")
        pml_lines.append(f"load {p4}, {cid}_4DJV")
        pml_lines.append(f"show sticks, {cid}_5HU1 or {cid}_4DJV")
        pml_lines.append(f"util.cbab {cid}_5HU1")
        pml_lines.append(f"util.cbao {cid}_4DJV")
    pml_lines.extend([
        "zoom cat_asp_5hu1, 8",
        "bg_color white",
        "set ray_opaque_background, on",
    ])
    (VIZ_DIR / "inspect_rep4_in_pymol.pml").write_text("\n".join(pml_lines) + "\n", encoding="utf-8")
    (VIZ_DIR / "representative_4_interactions.json").write_text(
        json.dumps(rep_interactions, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    # -------------------------------------------------------------------------
    # 4. Strict Data Integrity & Intersection Audit Summary
    # -------------------------------------------------------------------------
    key_cols_no_null = [
        "chembl_id", "canonical_smiles", "murcko_scaffold", "gcn_sigmoid_score", "gat_sigmoid_score",
        "attentivefp_sigmoid_score", "BBB_Martins", "AMES", "hERG", "DILI",
        "docking_CNNaffinity", "docking_CNNscore_at_best_CNNaff", "docking_minimizedAffinity_at_best_CNNaff",
        "docking_ASP93_dist_A", "docking_ASP289_dist_A",
        "dock4djv_CNNaffinity", "dock4djv_CNNscore_at_best_CNNaff", "dock4djv_minimizedAffinity_at_best_CNNaff",
        "dock4djv_ASP93_dist_A", "dock4djv_ASP289_dist_A", "pose_RMSD_5HU1_vs_4DJV_A",
        "final_tier", "final_subtier", "selection_rationale",
    ]
    null_check = {c: int(optC[c].isna().sum()) for c in key_cols_no_null if int(optC[c].isna().sum()) > 0}
    assert len(null_check) == 0, f"Unexpected nulls: {null_check}"
    assert len(list(POSE_PER_CMP.glob("*_5HU1.sdf"))) == 185
    assert len(list(POSE_PER_CMP.glob("*_4DJV.sdf"))) == 185
    assert len(list(STRUCT_PER_CMP.glob("*.png"))) == 185
    assert t1_orig.shape == (4367, 135)
    assert t1_5h.shape == (4367, 160)

    audit = {
        "counts_and_exclusivity": {
            "final_optionC_total": int(len(optC)),
            "tier_C1_core": int(len(c1_df)),
            "tier_C2_expansion": int(len(c2_df)),
            "tier_C1_and_C2_overlap": int(len(set(c1_df["chembl_id"]) & set(c2_df["chembl_id"]))),
            "subtier_counts": {k: int(v) for k, v in optC["final_subtier"].value_counts().to_dict().items()},
            "cohort_group_counts": {k: int(v) for k, v in optC["cohort_group"].value_counts().to_dict().items()},
            "venn_membership": {
                "OptionB_117": int(optC["in_optionB_117"].sum()),
                "Pareto_P3_76": int(optC["in_pareto_P3_76"].sum()),
                "Pareto_P1_18": int(optC["in_pareto_P1_18"].sum()),
                "Pareto_P2_49": int(optC["in_pareto_P2_49"].sum()),
                "OptionB_AND_ParetoP3": int(((optC["in_optionB_117"] == 1) & (optC["in_pareto_P3_76"] == 1)).sum()),
                "4DJV_Strict_Rescued": int(optC["rescued_4djv_strict"].sum()),
                "Dual_State_Confirmed": int(optC["dual_state_confirmed"].sum()),
            },
        },
        "scaffold_diversity": {
            "optionC_185_unique_scaffolds": int(optC["murcko_scaffold"].nunique()),
            "optionC_185_ratio": round(optC["murcko_scaffold"].nunique() / len(optC), 3),
            "tier_C1_43_unique_scaffolds": int(c1_df["murcko_scaffold"].nunique()),
            "tier_C1_43_ratio": round(c1_df["murcko_scaffold"].nunique() / len(c1_df), 3),
            "tier_C2_142_unique_scaffolds": int(c2_df["murcko_scaffold"].nunique()),
            "tier_C2_142_ratio": round(c2_df["murcko_scaffold"].nunique() / len(c2_df), 3),
            "scaffolds_shared_C1_C2": int(len(set(c1_df["murcko_scaffold"]) & set(c2_df["murcko_scaffold"]))),
        },
        "data_integrity": {
            "original_tier1_shape_untouched": list(t1_orig.shape),
            "tier1_5hu1_master_shape_untouched": list(t1_5h.shape),
            "final_optionC_columns": int(optC.shape[1]),
            "per_isomer_rows_5HU1_4DJV": int(len(iso_merged)),
            "duplicate_chembl_id": int(optC["chembl_id"].duplicated().sum()),
            "key_column_nulls": null_check,
            "per_compound_5HU1_sdf_files": 185,
            "per_compound_4DJV_sdf_files": 185,
            "per_compound_2d_png_files": 185,
        },
        "warnings_and_stereoisomer_profile": {
            "optionC_defined_stereo": int((optC["n_isomers_enumerated"] == 1).sum()),
            "optionC_unassigned_stereo": int((optC["n_isomers_enumerated"] > 1).sum()),
            "optionC_chiral_resolution_flag": int(optC["chiral_resolution_flag"].sum()),
            "tierC1_chiral_resolution_flag": int(c1_df["chiral_resolution_flag"].sum()),
            "tierC2_chiral_resolution_flag": int(c2_df["chiral_resolution_flag"].sum()),
            "optionC_hERG_lt_0_5": int((optC["hERG"] < 0.50).sum()),
            "optionC_hERG_0_5_to_0_7": int(((optC["hERG"] >= 0.50) & (optC["hERG"] < 0.70)).sum()),
            "optionC_hERG_ge_0_7": int((optC["hERG"] >= 0.70).sum()),
            "optionC_DILI_warn_ge_0_5": int(optC["warning_dili_ge_0_5"].sum()),
        },
        "representative_4_ids": [cid for cid, _ in REP4_IDS],
    }

    (OUT_DIR / "final_candidates_integrity_summary.json").write_text(
        json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(audit, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
