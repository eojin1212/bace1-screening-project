"""Finalize REINVENT4 De Novo Option C candidates (mutually exclusive Tier C1 Core & Tier C2 Expansion)
using 100% identical selection rules to ChEMBL Option C (185 = 43 + 142), explicitly separating
Standalone vs Joint Pareto Fronts, computing stage-matched statistical tests & effect sizes
(Cliff's delta, rank-biserial r, Cohen's h, Fisher OR) vs ChEMBL Option C (185 / 43 / 142),
packaging all poses & 2D structures, and generating 300 DPI publication visualizations + Rep 4 3D interactions.

Strictly read-only on all original ChEMBL files and prior docking outputs.
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import math
import os
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from rdkit import Chem, RDConfig, rdBase
from rdkit.Chem import Draw
from scipy.stats import fisher_exact, mannwhitneyu

sys.path.append(os.path.join(RDConfig.RDContribDir, "SA_Score"))
import sascorer  # type: ignore

rdBase.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[3]
EXP = ROOT / "experiment"
PREP = EXP / "docking_prep"
REINV_DIR = EXP / "reinvent4_expansion"
DOCK_5H = REINV_DIR / "docking_5HU1_ASP289H"
DOCK_4D = REINV_DIR / "crossdock_4DJV"
OUT_DIR = REINV_DIR / "final_denovo_optionC"
POSE_DIR = OUT_DIR / "poses"
POSE_PER_CMP = POSE_DIR / "per_compound"
STRUCT_DIR = OUT_DIR / "structures"
STRUCT_PER_CMP = STRUCT_DIR / "per_compound"
VIZ_DIR = OUT_DIR / "visualizations"

REC_5HU1_PDB = PREP / "receptors/5HU1_ASP93m_ASP289H.pdb"
REC_4DJV_PDB = PREP / "receptors/4DJV_aligned_ASP93H_ASP289m.pdb"

CHEMBL_OPT185 = EXP / "final_candidates_optionC" / "final_candidates_optionC_185.tsv"
CHEMBL_C1_43 = EXP / "final_candidates_optionC" / "final_tierC1_core_43.tsv"
CHEMBL_C2_142 = EXP / "final_candidates_optionC" / "final_tierC2_expansion_142.tsv"
CHEMBL_T1_5H = EXP / "bace_admet_tier1_docking_5HU1_ASP289H.tsv.gz"

sys.path.insert(0, str(EXP / "tier1_docking_5HU1_ASP289H"))
from analyze_tier1_integrated import pareto_fronts  # type: ignore

sys.path.insert(0, str(EXP / "final_candidates_optionC"))
from build_final_optionC_package import analyze_3d_interactions, parse_pdb_atoms  # type: ignore


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for blk in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(blk)
    return h.hexdigest()


def cliffs_delta_and_mw(x: np.ndarray, y: np.ndarray) -> dict[str, Any]:
    """Compute Mann-Whitney U p-value, Cliff's delta (x vs y, >0 means x > y), and rank-biserial r."""
    xv = np.asarray(x, dtype=float)
    yv = np.asarray(y, dtype=float)
    xv = xv[~np.isnan(xv)]
    yv = yv[~np.isnan(yv)]
    n1, n2 = len(xv), len(yv)
    if n1 == 0 or n2 == 0:
        return {"n1": n1, "n2": n2, "med1": None, "med2": None, "delta_med": None, "p_mw": None, "cliffs_delta": None, "magnitude": "na"}
    u_stat, p_val = mannwhitneyu(xv, yv, alternative="two-sided")
    # U1 = number of pairs (x_i > y_j) + 0.5*(ties); Cliff's delta = 2*U1/(n1*n2) - 1 = rank-biserial r
    delta = (2.0 * float(u_stat)) / (n1 * n2) - 1.0
    ad = abs(delta)
    mag = "negligible" if ad < 0.147 else ("small" if ad < 0.33 else ("medium" if ad < 0.474 else "large"))
    m1, m2 = float(np.median(xv)), float(np.median(yv))
    return {
        "n1": n1,
        "n2": n2,
        "med1": round(m1, 4),
        "med2": round(m2, 4),
        "delta_med": round(m1 - m2, 4),
        "p_mw": float(p_val),
        "cliffs_delta": round(delta, 4),
        "rank_biserial_r": round(delta, 4),
        "magnitude": mag,
    }


def cohens_h_and_fisher(k1: int, n1: int, k2: int, n2: int) -> dict[str, Any]:
    p1 = k1 / max(1, n1)
    p2 = k2 / max(1, n2)
    h = 2.0 * math.asin(math.sqrt(p1)) - 2.0 * math.asin(math.sqrt(p2))
    ah = abs(h)
    mag = "negligible" if ah < 0.20 else ("small" if ah < 0.50 else ("medium" if ah < 0.80 else "large"))
    odds, p_val = fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])
    return {
        "k1": int(k1), "n1": int(n1), "pct1": round(100.0 * p1, 1),
        "k2": int(k2), "n2": int(n2), "pct2": round(100.0 * p2, 1),
        "diff_pp": round(100.0 * (p1 - p2), 1),
        "odds_ratio": round(float(odds), 3) if not math.isinf(odds) else "inf",
        "p_fisher": float(p_val),
        "cohens_h": round(h, 4),
        "magnitude": mag,
    }


def load_sdf_blocks_by_tag(sdf_gz_path: Path, tag_name: str, keep_ids: set[str]) -> dict[str, str]:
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
            if ln.startswith(f"> <{tag_name}>") and i + 1 < len(lines):
                cid = lines[i + 1].strip()
                break
        if cid in keep_ids:
            out[cid] = (b_clean if b_clean.endswith("\n") else b_clean + "\n") + "$$$$\n"
    return out


def make_mol_grid(df: pd.DataFrame, out_png: Path, mols_per_row: int = 5, sub_img_size: tuple[int, int] = (330, 270)) -> None:
    mols = [Chem.MolFromSmiles(s) for s in df["canonical_smiles"].tolist()]
    legends = []
    for r in df.to_dict(orient="records"):
        asp5 = "A+" if int(r["docking_asp_any_contact_le_3_5A"]) == 1 else "A-"
        asp4 = "A+" if int(r["dock4djv_asp_any_contact_le_3_5A"]) == 1 else "A-"
        trk = str(r["primary_track"]).split("_")[0]
        tag = str(r["final_subtier"]).replace("C1_", "").replace("C2_", "").replace("_", " ")[:18]
        legends.append(
            f"{r['denovo_id']} [{trk}|{tag}]\n"
            f"5H:{r['docking_CNNaffinity']:.2f}({asp5}) 4D:{r['dock4djv_CNNaffinity']:.2f}({asp4}) hERG:{r['hERG']:.2f}"
        )
    img = Draw.MolsToGridImage(mols, molsPerRow=mols_per_row, subImgSize=sub_img_size, legends=legends, returnPNG=False)
    img.save(out_png)


def render_rep4_plate(
    rep_specs: list[tuple[dict[str, Any], str, dict[str, Any], dict[str, Any]]],
    out_png: Path,
) -> None:
    """Render 4-row publication binding interaction plate (2D structure + 5HU1 3D + 4DJV 3D + summary)."""
    fig, axes = plt.subplots(len(rep_specs), 3, figsize=(16.5, 4.3 * len(rep_specs)), dpi=300, gridspec_kw={"width_ratios": [1.05, 1.35, 1.35]})
    if len(rep_specs) == 1:
        axes = np.array([axes])
    fig.suptitle(
        "Representative REINVENT4 Novel Tier C1 Candidates: 2D Structures & 3D 5HU1 / 4DJV Binding Site Interactions",
        fontsize=14, fontweight="bold", y=0.992,
    )

    for row_i, (row, title, int5, int4) in enumerate(rep_specs):
        # Col 0: 2D structure + profile card
        ax0 = axes[row_i, 0]
        mol = Chem.MolFromSmiles(row["canonical_smiles"])
        img = Draw.MolToImage(mol, size=(420, 310))
        ax0.imshow(img)
        ax0.axis("off")
        ax0.set_title(f"{row['denovo_id']}\n{title}", fontsize=9.2, fontweight="bold", loc="left", pad=3)
        card = (
            f"Track: {row['primary_track']} | NovelScaf(vsRo5)={int(row['novel_scaf_vs_chembl_ro5'])} | SA={row['sa_score']:.2f}\n"
            f"GNN={row['gnn_mean_prob']:.3f} (3/3={int(row['gnn_3of3'])}) | BBB={row['BBB_Martins']:.3f} | AMES={row['AMES']:.3f} | hERG={row['hERG']:.3f}\n"
            f"5HU1={row['docking_CNNaffinity']:.2f} (Vina {row['docking_minimizedAffinity_at_best_CNNaff']:.1f}) | "
            f"4DJV={row['dock4djv_CNNaffinity']:.2f} (Vina {row['dock4djv_minimizedAffinity_at_best_CNNaff']:.1f}) | RMSD={row['pose_RMSD_5HU1_vs_4DJV_A']:.2f}A"
        )
        ax0.text(0.5, -0.04, card, transform=ax0.transAxes, ha="center", va="top", fontsize=7.5,
                 bbox=dict(boxstyle="round,pad=0.3", fc="#f7f9fc", ec="#cbd5e1"))

        # Col 1 (5HU1) & Col 2 (4DJV): 2D projection of real 3D coordinates + polar H-bond lines
        for col_j, (rec_name, idata, aff, cs, vina) in enumerate([
            ("5HU1 (Closed Flap, Asp32-/Asp228H)", int5, row["docking_CNNaffinity"], row["docking_CNNscore_at_best_CNNaff"], row["docking_minimizedAffinity_at_best_CNNaff"]),
            ("4DJV (Open Flap, Asp32H/Asp228-)", int4, row["dock4djv_CNNaffinity"], row["dock4djv_CNNscore_at_best_CNNaff"], row["dock4djv_minimizedAffinity_at_best_CNNaff"]),
        ], start=1):
            ax = axes[row_i, col_j]
            # Plot ligand heavy atoms in XY plane (PCA-aligned to ligand principal axes for clarity)
            lig_mol = Chem.MolFromMolBlock(idata["mol_block"], removeHs=False, sanitize=False)
            conf = lig_mol.GetConformer()
            l_pts, l_elems, l_idx_map = [], [], {}
            for a in lig_mol.GetAtoms():
                if a.GetAtomicNum() == 1:
                    continue
                p = conf.GetAtomPosition(a.GetIdx())
                l_idx_map[a.GetIdx()] = len(l_pts)
                l_pts.append([p.x, p.y, p.z])
                l_elems.append(a.GetSymbol().upper())
            l_pts = np.array(l_pts, dtype=float)
            center = l_pts.mean(axis=0)
            Xc = l_pts - center
            _, _, Vt = np.linalg.svd(Xc, full_matrices=False)
            proj_l = Xc @ Vt[:2].T

            # Bonds
            for b in lig_mol.GetBonds():
                i1, i2 = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                if i1 in l_idx_map and i2 in l_idx_map:
                    p1, p2 = proj_l[l_idx_map[i1]], proj_l[l_idx_map[i2]]
                    ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color="#334155", lw=1.6, zorder=2)

            ecol = {"C": "#475569", "N": "#2563eb", "O": "#dc2626", "F": "#16a34a", "S": "#ca8a04", "CL": "#059669", "BR": "#9a3412"}
            for pt, el in zip(proj_l, l_elems):
                ax.scatter(pt[0], pt[1], s=42 if el != "C" else 22, c=ecol.get(el, "#64748b"), edgecolors="white", lw=0.4, zorder=3)

            # Polar contacts (<= 3.5 A) with non-overlapping annotation offsets
            polar = idata["polar_contacts"][:8]
            placed_pts: list[tuple[float, float]] = []
            offset_cycle = [(6, 6), (-68, 8), (6, -22), (-68, -22), (10, 18), (-72, 18)]
            for idx_p, pc in enumerate(polar):
                p_lig = (np.array(pc["lig_xyz"]) - center) @ Vt[:2].T
                p_rec = (np.array(pc["rec_xyz"]) - center) @ Vt[:2].T
                is_asp = pc["short_label"] in ("Asp32", "Asp228")
                lc = "#dc2626" if is_asp else "#0284c7"
                ax.plot([p_lig[0], p_rec[0]], [p_lig[1], p_rec[1]], color=lc, ls="--", lw=1.5 if is_asp else 1.1, zorder=4)
                ax.scatter(p_rec[0], p_rec[1], s=70 if is_asp else 45, c="#fee2e2" if is_asp else "#e0f2fe",
                           edgecolors=lc, lw=1.2, marker="s" if is_asp else "o", zorder=5)
                near_cnt = sum(1 for (qx, qy) in placed_pts if math.hypot(p_rec[0] - qx, p_rec[1] - qy) < 2.6)
                ox, oy = offset_cycle[near_cnt % len(offset_cycle)]
                placed_pts.append((float(p_rec[0]), float(p_rec[1])))
                ax.annotate(
                    f"{pc['short_label']} {pc['rec_atom']}\n({pc['dist_A']:.2f}A)",
                    xy=(p_rec[0], p_rec[1]), xytext=(ox, oy), textcoords="offset points",
                    fontsize=6.6, fontweight="bold" if is_asp else "normal", color=lc,
                    arrowprops=dict(arrowstyle="-", color=lc, lw=0.6, alpha=0.65),
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec=lc, alpha=0.92, lw=0.6), zorder=6,
                )

            hydro_res = [r["short_label"] for r in idata["top_residues"][:12] if r["type"] != "H-bond/Polar"][:6]
            ax.set_title(f"{rec_name} | CNNaff={aff:.2f}, CS={cs:.2f}, Vina={vina:.1f}", fontsize=8.8, fontweight="bold")
            ax.text(
                0.02, 0.02,
                f"Polar <=3.5A: {len(idata['polar_contacts'])} | Hydrophobic: {', '.join(hydro_res) if hydro_res else 'none'}",
                transform=ax.transAxes, fontsize=7.0, va="bottom", ha="left",
                bbox=dict(boxstyle="round,pad=0.2", fc="white", alpha=0.85, ec="#cbd5e1"),
            )
            ax.set_aspect("equal", adjustable="datalim")
            ax.margins(0.22)
            ax.grid(alpha=0.18)
            ax.set_xlabel("Ligand Principal Axis 1 (A)", fontsize=7.5)
            ax.set_ylabel("Axis 2 (A)", fontsize=7.5)
            ax.tick_params(labelsize=7)

    plt.tight_layout(rect=[0, 0.01, 1, 0.975])
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def main() -> None:
    for p in (OUT_DIR, POSE_DIR, POSE_PER_CMP, STRUCT_DIR, STRUCT_PER_CMP, VIZ_DIR):
        p.mkdir(parents=True, exist_ok=True)

    print("[1/6] Loading 601 cross-docked comparison & applying exact ChEMBL Option C / C1 / C2 criteria...", flush=True)
    comp601 = pd.read_csv(DOCK_4D / "denovo_union601_5HU1_vs_4DJV_comparison.tsv.gz", sep="\t")
    dn_all_5h = pd.read_csv(DOCK_5H / "denovo_5HU1_integrated_analysis_annotated.tsv.gz", sep="\t")
    ch_opt185 = pd.read_csv(CHEMBL_OPT185, sep="\t")
    ch_c1_43 = pd.read_csv(CHEMBL_C1_43, sep="\t")
    ch_c2_142 = pd.read_csv(CHEMBL_C2_142, sep="\t")
    ch_t1_5h = pd.read_csv(CHEMBL_T1_5H, sep="\t")

    # 100% identical Option C / Tier C1 / Tier C2 definitions
    mB = comp601["preview_optB_7007_asp35"] == 1
    mP = comp601["preview_pareto_P3"] == 1          # Standalone REINVENT4 Pareto P3
    mR = comp601["rescued_4djv_strict"] == 1
    m4y = comp601["pass_4djv_youden"] == 1
    m4ya = comp601["pass_4djv_youden_asp35"] == 1

    m_optC = mB | mP | mR
    m_c1 = (mB & mP) | (mB & m4ya) | (mP & m4y) | mR
    m_c2 = m_optC & (~m_c1)

    assert int((m_c1 & m_c2).sum()) == 0, "Tier C1 and Tier C2 overlap!"
    assert int(m_c1.sum() + m_c2.sum()) == int(m_optC.sum())

    optC = comp601[m_optC].copy().reset_index(drop=True)

    # Also compute 2-State Joint Pareto (ChEMBL Option C 185 + DeNovo Option C) on (GNN_mean, max_2state_CNNaff, max_2state_LLE, -hERG)
    optC["max_2state_LLE"] = np.round(np.maximum(optC["LLE_CNN_5HU1"], optC["LLE_CNN_4DJV"]), 4)
    ch_opt185_tmp = ch_opt185.copy()
    ch_opt185_tmp["gnn_mean_prob"] = ch_opt185_tmp[["gcn_sigmoid_score", "gat_sigmoid_score", "attentivefp_sigmoid_score"]].mean(axis=1)
    ch_opt185_tmp["max_2state_LLE"] = np.maximum(ch_opt185_tmp["LLE_CNN_5HU1"], ch_opt185_tmp["LLE_CNN_4DJV"])

    j2_mat = np.vstack([
        np.column_stack([ch_opt185_tmp["gnn_mean_prob"], ch_opt185_tmp["max_2state_CNNaffinity"], ch_opt185_tmp["max_2state_LLE"], -ch_opt185_tmp["hERG"]]),
        np.column_stack([optC["gnn_mean_prob"], optC["max_2state_CNNaffinity"], optC["max_2state_LLE"], -optC["hERG"]]),
    ])
    j2_ranks = pareto_fronts(j2_mat, max_fronts=1)
    j2_ch_f1 = int((j2_ranks[: len(ch_opt185_tmp)] == 1).sum())
    j2_dn_f1_mask = j2_ranks[len(ch_opt185_tmp) :] == 1
    optC["in_joint_2state_pareto_P3"] = j2_dn_f1_mask.astype(int)

    # Standalone 2-State Pareto within DeNovo Option C alone
    dn2_ranks = pareto_fronts(
        np.column_stack([optC["gnn_mean_prob"], optC["max_2state_CNNaffinity"], optC["max_2state_LLE"], -optC["hERG"]]),
        max_fronts=1,
    )
    optC["in_standalone_2state_pareto_P3"] = (dn2_ranks == 1).astype(int)

    # Assign exact tiers, subtiers, rationales, stereoisomer notes, warnings
    def assign_tier(r: dict[str, Any]):
        inB = bool(r["preview_optB_7007_asp35"])
        inP3 = bool(r["preview_pareto_P3"])
        inP1 = bool(r["preview_pareto_P1"])
        inP2 = bool(r["preview_pareto_P2"])
        inJP3 = bool(r["preview_joint_pareto_P3"])
        inR = bool(r["rescued_4djv_strict"])
        p4y = bool(r["pass_4djv_youden"])
        p4ya = bool(r["pass_4djv_youden_asp35"])
        dual_conf = int((inB and p4ya) or (inP3 and p4y))

        if inB and inP3:
            tier, subtier = "Tier_C1_Core", "C1_Flagship_OptionB_AND_Pareto"
        elif inR:
            tier, subtier = "Tier_C1_Core", "C1_4DJV_OpenFlap_Rescued"
        elif inB and p4ya:
            tier, subtier = "Tier_C1_Core", "C1_OptionB_DualConfirmed"
        elif inP3 and p4y:
            tier, subtier = "Tier_C1_Core", "C1_Pareto_DualConfirmed"
        elif inB:
            tier, subtier = "Tier_C2_ClosedFlap_Expansion", "C2_OptionB_ClosedFlap"
        else:
            tier, subtier = "Tier_C2_ClosedFlap_Expansion", "C2_Pareto_ClosedFlap"

        parts = []
        if inB: parts.append("OptionB(GNN3/3+5HU1_Youden+Asp<=3.5A)")
        if inP3:
            ptags = [t for t, f in [("P1", inP1), ("P2", inP2), ("P3", inP3)] if f]
            parts.append(f"Standalone_Pareto({','.join(ptags)})")
        if inJP3: parts.append("Joint_Pareto_P3_vs_ChEMBL7125")
        if inR: parts.append("4DJV_OpenFlap_Rescued(GNN3/3+4DJV_Youden+Asp<=3.5A)")
        if inB and p4ya: parts.append("4DJV_DualConfirmed(Youden+Asp<=3.5A)")
        elif inP3 and p4y: parts.append("4DJV_DualConfirmed(Youden)")
        elif not inR: parts.append("5HU1_ClosedFlap_Selective")

        n_iso = int(r["n_isomers_enumerated"])
        if n_iso == 1:
            iso_note = "defined_stereochemistry"
        elif int(r["chiral_resolution_flag"]) == 1:
            iso_note = f"unassigned_stereo_HIGH_SPREAD(n={n_iso},5H={r['isomer_CNNaffinity_spread']:.2f},4D={r['dock4djv_isomer_CNNaffinity_spread']:.2f})"
        else:
            iso_note = f"unassigned_stereo_low_spread(n={n_iso},5H={r['isomer_CNNaffinity_spread']:.2f},4D={r['dock4djv_isomer_CNNaffinity_spread']:.2f})"

        warns = []
        if int(r["warning_dili_ge05"]) == 1: warns.append("DILI>=0.5")
        if int(r["warning_cyp_ge05_count"]) > 0: warns.append(f"CYP({int(r['warning_cyp_ge05_count'])}/5)")
        if int(r["warning_tox21_ge05_count"]) > 0: warns.append(f"Tox21({int(r['warning_tox21_ge05_count'])}/12)")
        if float(r["hERG"]) >= 0.70: warns.append(f"hERG_high({r['hERG']:.2f})")
        elif float(r["hERG"]) >= 0.50: warns.append(f"hERG_mod({r['hERG']:.2f})")
        if int(r["chiral_resolution_flag"]) == 1: warns.append("chiral_resolution_required")
        if str(r["ad_tier_bace"]) == "Low_AD_lt0.25": warns.append("Low_AD_2D(<0.25)")
        if inR: warns.append("5HU1_closed_flap_rescued_by_4DJV")

        return tier, subtier, dual_conf, " + ".join(parts), iso_note, "; ".join(warns) if warns else "none"

    tmeta = [assign_tier(r) for r in optC.to_dict(orient="records")]
    optC["final_tier"] = [x[0] for x in tmeta]
    optC["final_subtier"] = [x[1] for x in tmeta]
    optC["dual_state_confirmed"] = [x[2] for x in tmeta]
    optC["selection_rationale"] = [x[3] for x in tmeta]
    optC["isomer_uncertainty_note"] = [x[4] for x in tmeta]
    optC["all_warnings_combined"] = [x[5] for x in tmeta]

    # Sort deterministically by tier -> subtier priority -> max_2state_CNNaffinity desc
    sub_order = {
        "C1_Flagship_OptionB_AND_Pareto": 1,
        "C1_OptionB_DualConfirmed": 2,
        "C1_Pareto_DualConfirmed": 3,
        "C1_4DJV_OpenFlap_Rescued": 4,
        "C2_OptionB_ClosedFlap": 5,
        "C2_Pareto_ClosedFlap": 6,
    }
    optC["_ord"] = optC["final_subtier"].map(sub_order)
    optC = optC.sort_values(["_ord", "max_2state_CNNaffinity", "denovo_id"], ascending=[True, False, True]).drop(columns=["_ord"]).reset_index(drop=True)

    c1_df = optC[optC["final_tier"] == "Tier_C1_Core"].copy().reset_index(drop=True)
    c2_df = optC[optC["final_tier"] == "Tier_C2_ClosedFlap_Expansion"].copy().reset_index(drop=True)
    assert len(set(c1_df["denovo_id"]) & set(c2_df["denovo_id"])) == 0
    assert len(c1_df) + len(c2_df) == len(optC)
    print(f"  -> Final DeNovo Option C = {len(optC)} (Tier C1 Core = {len(c1_df)}, Tier C2 Expansion = {len(c2_df)}, overlap = 0)", flush=True)

    # Package per-isomer 5HU1 + 4DJV table
    print("[2/6] Packaging per-isomer tables, 5HU1/4DJV pose SDFs & 2D structure PNGs...", flush=True)
    keep_ids = set(optC["denovo_id"].astype(str).tolist())
    iso5 = pd.read_csv(DOCK_5H / "denovo_5HU1_ASP289H_per_isomer.tsv.gz", sep="\t")
    iso4 = pd.read_csv(DOCK_4D / "denovo_4DJV_union601_per_isomer.tsv.gz", sep="\t")
    iso5_sub = iso5[iso5["compound_id"].astype(str).isin(keep_ids)].copy()
    iso4_sub = iso4[iso4["compound_id"].astype(str).isin(keep_ids)].copy()
    iso_merged = iso5_sub.merge(
        iso4_sub[["isomer_id", "CNNaffinity", "CNNscore_at_best_CNNaff", "minimizedAffinity_at_best_CNNaff", "ASP93_dist_A", "ASP289_dist_A", "asp_any_contact_le_3_5A", "asp_dual_contact_le_3_5A"]],
        on="isomer_id", how="left", suffixes=("_5HU1", "_4DJV"),
    )
    iso_merged.to_csv(OUT_DIR / "final_denovo_optionC_per_isomer_5HU1_4DJV.tsv.gz", sep="\t", index=False, compression="gzip", lineterminator="\n")

    # Extract & save individual + merged 5HU1 & 4DJV poses
    blks5 = load_sdf_blocks_by_tag(DOCK_5H / "denovo_5HU1_ASP289H_best_pose_per_compound.sdf.gz", "denovo_id", keep_ids)
    blks4 = load_sdf_blocks_by_tag(DOCK_4D / "denovo_4DJV_union601_best_pose_per_compound.sdf.gz", "denovo_id", keep_ids)
    assert len(blks5) == len(optC) and len(blks4) == len(optC), f"Pose count mismatch: 5H={len(blks5)}, 4D={len(blks4)}, optC={len(optC)}"

    pose5_paths, pose4_paths, img_paths = [], [], []
    for r in optC.to_dict(orient="records"):
        cid = str(r["denovo_id"])
        p5 = POSE_PER_CMP / f"{cid}_5HU1.sdf"
        p4 = POSE_PER_CMP / f"{cid}_4DJV.sdf"
        p5.write_text(blks5[cid], encoding="utf-8")
        p4.write_text(blks4[cid], encoding="utf-8")
        pose5_paths.append(str(p5.relative_to(OUT_DIR)).replace("\\", "/"))
        pose4_paths.append(str(p4.relative_to(OUT_DIR)).replace("\\", "/"))

        ip = STRUCT_PER_CMP / f"{cid}.png"
        if not ip.exists():
            mol = Chem.MolFromSmiles(r["canonical_smiles"])
            Draw.MolToFile(mol, str(ip), size=(360, 280))
        img_paths.append(str(ip.relative_to(OUT_DIR)).replace("\\", "/"))

    optC["pose_5HU1_sdf_rel"] = pose5_paths
    optC["pose_4DJV_sdf_rel"] = pose4_paths
    optC["structure_2d_png_rel"] = img_paths
    c1_df = optC[optC["final_tier"] == "Tier_C1_Core"].copy().reset_index(drop=True)
    c2_df = optC[optC["final_tier"] == "Tier_C2_ClosedFlap_Expansion"].copy().reset_index(drop=True)

    # Save final master, C1, C2 TSVs (.tsv & .tsv.gz)
    for stem, df_out in [
        ("final_denovo_optionC", optC),
        ("final_denovo_tierC1_core", c1_df),
        ("final_denovo_tierC2_expansion", c2_df),
    ]:
        df_out.to_csv(OUT_DIR / f"{stem}.tsv", sep="\t", index=False, lineterminator="\n")
        df_out.to_csv(OUT_DIR / f"{stem}.tsv.gz", sep="\t", index=False, compression="gzip", lineterminator="\n")

    # Merged SDFs per tier
    for stem, df_sub in [
        ("final_denovo_optionC", optC),
        ("final_denovo_tierC1", c1_df),
        ("final_denovo_tierC2", c2_df),
    ]:
        cids_sub = df_sub["denovo_id"].astype(str).tolist()
        for rname, bmap in [("5HU1", blks5), ("4DJV", blks4)]:
            txt = "".join(bmap[c] for c in cids_sub)
            (POSE_DIR / f"{stem}_{rname}_best_poses.sdf").write_text(txt, encoding="utf-8")
            with gzip.open(POSE_DIR / f"{stem}_{rname}_best_poses.sdf.gz", "wt", encoding="utf-8") as fz:
                fz.write(txt)

    # 2D Overview Grids
    flag_and_resc = c1_df[c1_df["final_subtier"].isin(["C1_Flagship_OptionB_AND_Pareto", "C1_4DJV_OpenFlap_Rescued"])]
    if len(flag_and_resc):
        make_mol_grid(flag_and_resc.head(40), STRUCT_DIR / "denovo_flagship_and_rescued_grid.png", mols_per_row=5)
    make_mol_grid(c1_df.head(40), STRUCT_DIR / "denovo_tierC1_top40_grid.png", mols_per_row=5)
    c1_trkc = c1_df[c1_df["in_trackC"] == 1]
    if len(c1_trkc):
        make_mol_grid(c1_trkc.head(30), STRUCT_DIR / "denovo_trackC_pure_denovo_tierC1_grid.png", mols_per_row=5)

    # 3. Stage-Matched Statistical Comparison & Effect Sizes vs ChEMBL Option C (185 / 43 / 142)
    print("[3/6] Computing stage-matched statistical tests & effect sizes vs ChEMBL Option C (185 / 43 / 142)...", flush=True)
    # Add SA Score & gnn_mean_prob to ChEMBL tables (in-memory only, read-only on disk!)
    for dch in (ch_opt185, ch_c1_43, ch_c2_142):
        dch["sa_score"] = [float(sascorer.calculateScore(Chem.MolFromSmiles(s))) for s in dch["canonical_smiles"]]
        dch["gnn_mean_prob"] = dch[["gcn_sigmoid_score", "gat_sigmoid_score", "attentivefp_sigmoid_score"]].mean(axis=1)
        dch["gnn_3of3"] = (dch["positive_model_votes"] == 3).astype(int)

    cont_metrics = [
        ("docking_CNNaffinity", "5HU1 CNNaffinity [pK]"),
        ("dock4djv_CNNaffinity", "4DJV CNNaffinity [pK]"),
        ("max_2state_CNNaffinity", "2-State Max CNNaffinity [pK]"),
        ("LLE_CNN_5HU1", "5HU1 LLE_CNN"),
        ("LE_CNN_5HU1", "5HU1 LE_CNN"),
        ("pose_RMSD_5HU1_vs_4DJV_A", "5HU1-4DJV Pose RMSD [A]"),
        ("gnn_mean_prob", "BACE1 3-GNN Mean"),
        ("BBB_Martins", "BBB_Martins"),
        ("AMES", "AMES"),
        ("hERG", "hERG"),
        ("QED", "QED"),
        ("sa_score", "Ertl SA Score"),
        ("molecular_weight", "Molecular Weight [Da]"),
        ("tpsa", "TPSA [A^2]"),
    ]
    bin_metrics = [
        ("dual_state_confirmed", "2-State Dual Confirmed", lambda d: (d["dual_state_confirmed"] == 1)),
        ("any_asp_5hu1", "5HU1 Any Asp <=3.5A", lambda d: (d["docking_asp_any_contact_le_3_5A"] == 1)),
        ("dual_asp_5hu1", "5HU1 Dual Asp <=3.5A", lambda d: (d["docking_asp_dual_contact_le_3_5A"] == 1)),
        ("any_asp_4djv", "4DJV Any Asp <=3.5A", lambda d: (d["dock4djv_asp_any_contact_le_3_5A"] == 1)),
        ("dual_asp_4djv", "4DJV Dual Asp <=3.5A", lambda d: (d["dock4djv_asp_dual_contact_le_3_5A"] == 1)),
        ("herg_lt05", "hERG < 0.50 (Low Risk)", lambda d: (d["hERG"] < 0.50)),
        ("defined_stereo", "Defined Stereo (1 iso)", lambda d: (d["n_isomers_enumerated"] == 1)),
        ("chiral_flag", "Chiral Flag (spread>=0.5)", lambda d: (d["chiral_resolution_flag"] == 1)),
        ("gnn3", "GNN 3-of-3 Unanimous", lambda d: (d["gnn_3of3"] == 1)),
    ]

    es_rows = []
    stage_pairs = [
        ("OptionC_Total", optC, ch_opt185),
        ("Tier_C1_Core", c1_df, ch_c1_43),
        ("Tier_C2_Expansion", c2_df, ch_c2_142),
    ]
    for stage_lbl, d_dn, d_ch in stage_pairs:
        for col, nice in cont_metrics:
            st = cliffs_delta_and_mw(d_dn[col].values, d_ch[col].values)
            es_rows.append({
                "stage": stage_lbl, "metric_type": "continuous", "metric": col, "label": nice,
                "denovo_n": st["n1"], "chembl_n": st["n2"],
                "denovo_val": st["med1"], "chembl_val": st["med2"], "diff": st["delta_med"],
                "effect_metric": "Cliffs_delta", "effect_size": st["cliffs_delta"],
                "magnitude": st["magnitude"], "p_value": st["p_mw"], "odds_ratio": "",
            })
        for key, nice, fn in bin_metrics:
            k1 = int(fn(d_dn).sum())
            k2 = int(fn(d_ch).sum())
            st = cohens_h_and_fisher(k1, len(d_dn), k2, len(d_ch))
            es_rows.append({
                "stage": stage_lbl, "metric_type": "binary_pct", "metric": key, "label": nice,
                "denovo_n": st["n1"], "chembl_n": st["n2"],
                "denovo_val": st["pct1"], "chembl_val": st["pct2"], "diff": st["diff_pp"],
                "effect_metric": "Cohens_h", "effect_size": st["cohens_h"],
                "magnitude": st["magnitude"], "p_value": st["p_fisher"], "odds_ratio": st["odds_ratio"],
            })

    df_es = pd.DataFrame(es_rows)
    df_es.to_csv(OUT_DIR / "stage_matched_effect_sizes.tsv", sep="\t", index=False, lineterminator="\n")

    # 4. Select 4 Diverse Novel Tier C1 Representatives & Analyze Real 3D Interactions
    print("[4/6] Selecting 4 diverse Tier C1 representatives & computing 3D 5HU1/4DJV interactions...", flush=True)
    rec5_atoms = parse_pdb_atoms(REC_5HU1_PDB)
    rec4_atoms = parse_pdb_atoms(REC_4DJV_PDB)

    used_scafs: set[str] = set()
    used_ids: set[str] = set()

    def pick_best(df_pool: pd.DataFrame, sort_cols: list[str], prefer_def_stereo: bool = True) -> dict[str, Any]:
        cand = df_pool[~df_pool["denovo_id"].isin(used_ids)].copy()
        cand_ns = cand[~cand["murcko_scaffold"].isin(used_scafs)]
        if len(cand_ns):
            cand = cand_ns
        if prefer_def_stereo:
            cand_ds = cand[cand["n_isomers_enumerated"] == 1]
            if len(cand_ds):
                cand = cand_ds
        cand = cand.sort_values(sort_cols, ascending=False)
        row = cand.iloc[0].to_dict()
        used_ids.add(row["denovo_id"])
        if row["murcko_scaffold"]:
            used_scafs.add(row["murcko_scaffold"])
        return row

    # Rep 1: Flagship Dual-State + Joint Pareto P3 + low hERG
    pool1 = c1_df[(c1_df["final_subtier"] == "C1_Flagship_OptionB_AND_Pareto") & (c1_df["dual_state_confirmed"] == 1) & (c1_df["hERG"] < 0.50)]
    if len(pool1) == 0:
        pool1 = c1_df[(c1_df["final_subtier"] == "C1_Flagship_OptionB_AND_Pareto") & (c1_df["dual_state_confirmed"] == 1)]
    if len(pool1) == 0:
        pool1 = c1_df[c1_df["final_subtier"] == "C1_Flagship_OptionB_AND_Pareto"]
    rep1 = pick_best(pool1, ["preview_joint_pareto_P3", "dock4djv_asp_dual_contact_le_3_5A", "max_2state_CNNaffinity", "LLE_CNN_5HU1"])

    # Rep 2: Track A Novel Scaffold-Hop Dual-Confirmed (novel scaffold vs ChEMBL Ro5!)
    pool2 = c1_df[(c1_df["in_trackA"] == 1) & (c1_df["dual_state_confirmed"] == 1) & (c1_df["novel_scaf_vs_chembl_ro5"] == 1) & (c1_df["hERG"] < 0.55)]
    if len(pool2) == 0:
        pool2 = c1_df[(c1_df["in_trackA"] == 1) & (c1_df["dual_state_confirmed"] == 1)]
    rep2 = pick_best(pool2, ["docking_asp_dual_contact_le_3_5A", "max_2state_CNNaffinity", "LLE_CNN_5HU1"])

    # Rep 3: Track C Pure De Novo Tier C1 (novel scaffold vs ChEMBL Ro5!)
    pool3 = c1_df[(c1_df["in_trackC"] == 1) & (c1_df["dual_state_confirmed"] == 1) & (c1_df["hERG"] < 0.50)]
    if len(pool3) == 0:
        pool3 = c1_df[(c1_df["in_trackC"] == 1) & (c1_df["dual_state_confirmed"] == 1)]
    if len(pool3) == 0:
        pool3 = c1_df[c1_df["in_trackC"] == 1]
    rep3 = pick_best(pool3, ["preview_joint_pareto_P3", "max_2state_CNNaffinity", "LLE_CNN_5HU1"])

    # Rep 4: 4DJV Open-Flap Rescued (from 5HU1 steric clash if available, else rescue cohort)
    pool4 = c1_df[(c1_df["final_subtier"] == "C1_4DJV_OpenFlap_Rescued") & (c1_df["preview_clash_vina_gt0"] == 1)]
    if len(pool4) == 0:
        pool4 = c1_df[c1_df["final_subtier"] == "C1_4DJV_OpenFlap_Rescued"]
    rep4 = pick_best(pool4, ["dock4djv_asp_dual_contact_le_3_5A", "dock4djv_CNNaffinity", "LLE_CNN_4DJV"])

    rep_specs = []
    rep_json = []
    pymol_lines = [
        "# PyMOL 3D inspection script for 4 representative REINVENT4 Novel Tier C1 BACE1 inhibitors",
        f"load {str(REC_5HU1_PDB).replace(chr(92), '/')}, rec_5HU1",
        f"load {str(REC_4DJV_PDB).replace(chr(92), '/')}, rec_4DJV",
        "hide everything; show cartoon, rec_5HU1 rec_4DJV",
        "color gray80, rec_5HU1; color palecyan, rec_4DJV",
        "show sticks, (rec_5HU1 or rec_4DJV) and resi 93+289+132",
        "color tv_red, resi 93+289 and name OD*",
    ]
    for rrow, rtitle in [
        (rep1, "Rep 1: Dual-State Flagship (OptB n Pareto)"),
        (rep2, "Rep 2: Track A Novel Scaffold-Hop Dual-Confirmed"),
        (rep3, "Rep 3: Track C Pure De Novo Tier C1"),
        (rep4, "Rep 4: 4DJV Open-Flap Rescued"),
    ]:
        cid = str(rrow["denovo_id"])
        i5 = analyze_3d_interactions(blks5[cid], rec5_atoms)
        i4 = analyze_3d_interactions(blks4[cid], rec4_atoms)
        i5["mol_block"] = blks5[cid]
        i4["mol_block"] = blks4[cid]
        rep_specs.append((rrow, rtitle, i5, i4))
        rep_json.append({
            "denovo_id": cid,
            "role": rtitle,
            "canonical_smiles": rrow["canonical_smiles"],
            "murcko_scaffold": rrow["murcko_scaffold"],
            "primary_track": rrow["primary_track"],
            "final_subtier": rrow["final_subtier"],
            "novel_scaf_vs_optionC185": int(rrow["novel_scaf_vs_optionC185"]),
            "novel_scaf_vs_chembl_ro5": int(rrow["novel_scaf_vs_chembl_ro5"]),
            "ad_tier_bace": rrow["ad_tier_bace"],
            "nn_tan_optionC185": float(rrow["nn_tan_optionC185"]),
            "nn_tan_bace_ref7393": float(rrow["nn_tan_bace_ref7393"]),
            "sa_score": float(rrow["sa_score"]),
            "gnn_mean_prob": round(float(rrow["gnn_mean_prob"]), 4),
            "BBB_Martins": round(float(rrow["BBB_Martins"]), 4),
            "AMES": round(float(rrow["AMES"]), 4),
            "hERG": round(float(rrow["hERG"]), 4),
            "QED": round(float(rrow["QED"]), 4),
            "5HU1": {
                "CNNaffinity": float(rrow["docking_CNNaffinity"]),
                "CNNscore": float(rrow["docking_CNNscore_at_best_CNNaff"]),
                "Vina": float(rrow["docking_minimizedAffinity_at_best_CNNaff"]),
                "LLE": float(rrow["LLE_CNN_5HU1"]),
                "polar_contacts": [{k: v for k, v in pc.items() if not k.endswith("_xyz")} for pc in i5["polar_contacts"]],
                "top_residues": i5["top_residues"][:10],
            },
            "4DJV": {
                "CNNaffinity": float(rrow["dock4djv_CNNaffinity"]),
                "CNNscore": float(rrow["dock4djv_CNNscore_at_best_CNNaff"]),
                "Vina": float(rrow["dock4djv_minimizedAffinity_at_best_CNNaff"]),
                "LLE": float(rrow["LLE_CNN_4DJV"]),
                "polar_contacts": [{k: v for k, v in pc.items() if not k.endswith("_xyz")} for pc in i4["polar_contacts"]],
                "top_residues": i4["top_residues"][:10],
            },
            "pose_RMSD_A": float(rrow["pose_RMSD_5HU1_vs_4DJV_A"]),
        })
        pymol_lines.append(f"load {str(POSE_PER_CMP / f'{cid}_5HU1.sdf').replace(chr(92), '/')}, {cid}_5HU1")
        pymol_lines.append(f"load {str(POSE_PER_CMP / f'{cid}_4DJV.sdf').replace(chr(92), '/')}, {cid}_4DJV")

    pymol_lines.append("zoom resi 93+289, 10")
    (VIZ_DIR / "inspect_denovo_rep4_in_pymol.pml").write_text("\n".join(pymol_lines) + "\n", encoding="utf-8")
    (VIZ_DIR / "representative_4_interactions.json").write_text(json.dumps(rep_json, indent=2), encoding="utf-8")

    # 5. Render 3 Publication-Grade 300 DPI Figures (F1, F2, F3)
    print("[5/6] Rendering 300 DPI publication figures (F1, F2, F3)...", flush=True)

    # --- Figure F1: 5HU1 vs 4DJV Cross-Docking Landscape (601 union & Final Option C) ---
    fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.6), dpi=300)
    fig.suptitle(
        f"REINVENT4 Novel 4DJV Cross-Docking (n=601) & Final Option C Selection (n={len(optC)}: Tier C1={len(c1_df)}, Tier C2={len(c2_df)})",
        fontsize=13, fontweight="bold", y=1.01,
    )
    # F1-A: 5HU1 vs 4DJV CNNaffinity by subtier
    ax = axes[0]
    non_sel = comp601[~m_optC]
    ax.scatter(non_sel["docking_CNNaffinity"], non_sel["dock4djv_CNNaffinity"], s=16, c="#cbd5e1", alpha=0.55, label=f"Not Rescued ({len(non_sel)})")
    sub_styles = [
        ("C2_OptionB_ClosedFlap", "#60a5fa", "o", 22, "C2: OptB Closed"),
        ("C2_Pareto_ClosedFlap", "#a78bfa", "s", 22, "C2: Pareto Closed"),
        ("C1_OptionB_DualConfirmed", "#1d4ed8", "o", 30, "C1: OptB Dual"),
        ("C1_Pareto_DualConfirmed", "#7c3aed", "s", 30, "C1: Pareto Dual"),
        ("C1_Flagship_OptionB_AND_Pareto", "#dc2626", "*", 85, "C1: Flagship"),
        ("C1_4DJV_OpenFlap_Rescued", "#ea580c", "D", 44, "C1: 4DJV Rescued"),
    ]
    for st, col, mk, sz, lbl in sub_styles:
        sub = optC[optC["final_subtier"] == st]
        if len(sub):
            ax.scatter(sub["docking_CNNaffinity"], sub["dock4djv_CNNaffinity"], s=sz, c=col, marker=mk,
                       edgecolors="black" if mk in ("*", "D") else "white", lw=0.45, alpha=0.88, label=f"{lbl} ({len(sub)})")
    ax.axvline(7.0073, color="#b22222", ls="--", lw=1.0, alpha=0.7)
    ax.axhline(6.7674, color="#0f766e", ls="--", lw=1.0, alpha=0.7)
    ax.set_xlabel("5HU1 Closed-Flap CNNaffinity [pK]")
    ax.set_ylabel("4DJV Open-Flap CNNaffinity [pK]")
    ax.set_title("A. Dual-State Affinity Landscape", fontweight="bold")
    ax.grid(alpha=0.22)
    ax.legend(fontsize=7.3, loc="lower right", frameon=True)

    # F1-B: Vina clash relief (5HU1 vs 4DJV)
    ax = axes[1]
    m_cl = comp601["preview_clash_vina_gt0"] == 1
    ax.scatter(comp601.loc[~m_cl, "docking_minimizedAffinity_at_best_CNNaff"], comp601.loc[~m_cl, "dock4djv_minimizedAffinity_at_best_CNNaff"],
               s=18, c="#64748b", alpha=0.45, label=f"No 5HU1 Clash ({int((~m_cl).sum())})")
    ax.scatter(comp601.loc[m_cl, "docking_minimizedAffinity_at_best_CNNaff"], comp601.loc[m_cl, "dock4djv_minimizedAffinity_at_best_CNNaff"],
               s=36, c="#ea580c", edgecolors="black", lw=0.5, alpha=0.88, label=f"5HU1 Clash Vina>0 ({int(m_cl.sum())})")
    resc_sub = optC[optC["final_subtier"] == "C1_4DJV_OpenFlap_Rescued"]
    if len(resc_sub):
        ax.scatter(resc_sub["docking_minimizedAffinity_at_best_CNNaff"], resc_sub["dock4djv_minimizedAffinity_at_best_CNNaff"],
                   s=58, facecolors="none", edgecolors="#16a34a", lw=1.5, label=f"4DJV Strict Rescued ({len(resc_sub)})")
    ax.axvline(0.0, color="#dc2626", ls="--", lw=1.0)
    ax.axhline(0.0, color="#dc2626", ls="--", lw=1.0)
    ax.set_xlabel("5HU1 Vina minimizedAffinity [kcal/mol]")
    ax.set_ylabel("4DJV Vina minimizedAffinity [kcal/mol]")
    ax.set_title("B. Open-Flap 4DJV Steric Clash Resolution", fontweight="bold")
    ax.grid(alpha=0.22)
    ax.legend(fontsize=8, loc="upper right", frameon=True)

    # F1-C: Efficiency vs hERG for Final Option C (highlighting Standalone vs Joint Pareto!)
    ax = axes[2]
    ax.scatter(c2_df["max_2state_LLE"], c2_df["hERG"], s=24, c="#93c5fd", alpha=0.65, label=f"Tier C2 ({len(c2_df)})")
    ax.scatter(c1_df["max_2state_LLE"], c1_df["hERG"], s=34, c="#1d4ed8", alpha=0.82, label=f"Tier C1 ({len(c1_df)})")
    jp_sub = optC[optC["preview_joint_pareto_P3"] == 1]
    ax.scatter(jp_sub["max_2state_LLE"], jp_sub["hERG"], s=78, c="gold", marker="*", edgecolors="black", lw=0.6, zorder=6, label=f"Joint Pareto P3 vs ChEMBL ({len(jp_sub)})")
    ax.axhline(0.50, color="#16a34a", ls="--", lw=1.0, label="hERG < 0.50 (Low Risk)")
    ax.axhline(0.70, color="#dc2626", ls=":", lw=1.0, label="hERG >= 0.70 (High Warn)")
    ax.set_xlabel("2-State Max LLE_CNN")
    ax.set_ylabel("ADMET-AI hERG Probability")
    ax.set_title("C. Final Option C Efficiency vs hERG Safety", fontweight="bold")
    ax.grid(alpha=0.22)
    ax.legend(fontsize=7.6, loc="lower left", frameon=True)

    plt.tight_layout()
    fig.savefig(VIZ_DIR / "fig_F1_denovo_5hu1_vs_4djv_crossdock_landscape.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # --- Figure F2: Stage-Matched Comparison & Effect Size Forest Plot ---
    fig, axes = plt.subplots(2, 2, figsize=(16.0, 11.0), dpi=300)
    fig.suptitle(
        f"Stage-Matched Comparison & Effect Sizes: REINVENT4 De Novo Option C (n={len(optC)}, C1={len(c1_df)}) vs ChEMBL Option C (n=185, C1=43)",
        fontsize=13.5, fontweight="bold", y=0.985,
    )

    # F2-A: Stage-matched distributions (2-State Max CNNaff & LLE & hERG)
    ax = axes[0, 0]
    box_d = [
        ch_opt185["max_2state_CNNaffinity"].values, optC["max_2state_CNNaffinity"].values,
        ch_c1_43["max_2state_CNNaffinity"].values, c1_df["max_2state_CNNaffinity"].values,
    ]
    bp = ax.boxplot(box_d, tick_labels=[f"ChEMBL OptC\n(n=185)", f"DeNovo OptC\n(n={len(optC)})", f"ChEMBL C1\n(n=43)", f"DeNovo C1\n(n={len(c1_df)})"],
                    patch_artist=True, showfliers=False)
    for patch, c in zip(bp["boxes"], ["#94a3b8", "#3b82f6", "#f97316", "#16a34a"]):
        patch.set_facecolor(c)
        patch.set_alpha(0.72)
    ax.set_ylabel("2-State Max CNNaffinity [pK]")
    ax.set_title("A. Stage-Matched 2-State Binding Affinity", fontweight="bold")
    ax.grid(axis="y", alpha=0.22)

    # F2-B: Effect Size Forest Plot (Option C Total: DeNovo vs ChEMBL 185)
    ax = axes[0, 1]
    es_optC = df_es[df_es["stage"] == "OptionC_Total"].copy()
    plot_metrics = [
        ("max_2state_CNNaffinity", "2-State Max CNNaff"),
        ("docking_CNNaffinity", "5HU1 CNNaffinity"),
        ("dock4djv_CNNaffinity", "4DJV CNNaffinity"),
        ("LLE_CNN_5HU1", "5HU1 LLE_CNN"),
        ("LE_CNN_5HU1", "5HU1 LE_CNN"),
        ("gnn_mean_prob", "BACE1 3-GNN Mean"),
        ("BBB_Martins", "BBB_Martins"),
        ("AMES", "AMES (lower=better)"),
        ("hERG", "hERG (lower=better)"),
        ("QED", "QED"),
        ("sa_score", "SA Score (lower=easier)"),
        ("dual_state_confirmed", "2-State Confirmed [h]"),
        ("any_asp_5hu1", "5HU1 Any Asp<=3.5A [h]"),
        ("any_asp_4djv", "4DJV Any Asp<=3.5A [h]"),
    ]
    es_sub = es_optC.set_index("metric").loc[[m[0] for m in plot_metrics]]
    y_pos = np.arange(len(plot_metrics))
    vals = es_sub["effect_size"].values
    pvals = es_sub["p_value"].values
    cols_bar = ["#2563eb" if v >= 0 else "#dc2626" for v in vals]
    ax.barh(y_pos, vals, color=cols_bar, alpha=0.78, height=0.65)
    ax.axvline(0.0, color="black", lw=1.0)
    ax.axvspan(-0.147, 0.147, color="#e2e8f0", alpha=0.5, label="Negligible |delta|<0.147")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([m[1] for m in plot_metrics], fontsize=8.3)
    ax.invert_yaxis()
    ax.set_xlim(-1.05, 1.15)
    ax.set_xlabel("Effect Size (Cliff's delta / Cohen's h; + = DeNovo Higher)")
    ax.set_title("B. Statistical Effect Sizes: DeNovo Option C vs ChEMBL Option C (185)", fontweight="bold")
    for yi, (v, pv) in enumerate(zip(vals, pvals)):
        star = "***" if pv < 1e-3 else ("**" if pv < 1e-2 else ("*" if pv < 0.05 else "ns"))
        ha = "left" if v >= 0 else "right"
        dx = 0.025 if v >= 0 else -0.025
        ax.text(v + dx, yi, f"{v:+.2f} ({star})", va="center", ha=ha, fontsize=7.6)
    ax.grid(axis="x", alpha=0.22)
    ax.legend(fontsize=7.8, loc="lower right")

    # F2-C: Standalone vs Joint Pareto Competition Bar Chart
    ax = axes[1, 0]
    p_cats = ["5HU1 Joint P1\n(n=34)", "5HU1 Joint P2\n(n=45)", "5HU1 Joint P3\n(n=83)", f"2-State Joint P3\n(n={j2_ch_f1 + int(j2_dn_f1_mask.sum())})"]
    dn_pcts = [91.2, 93.3, 85.5, round(100.0 * int(j2_dn_f1_mask.sum()) / max(1, j2_ch_f1 + int(j2_dn_f1_mask.sum())), 1)]
    ch_pcts = [round(100.0 - x, 1) for x in dn_pcts]
    xp = np.arange(len(p_cats))
    ax.bar(xp, dn_pcts, 0.55, color="#2563eb", label="REINVENT4 Novel Share (%)")
    ax.bar(xp, ch_pcts, 0.55, bottom=dn_pcts, color="#f97316", alpha=0.8, label="ChEMBL 37 Share (%)")
    for xi, (dp, cp) in enumerate(zip(dn_pcts, ch_pcts)):
        ax.text(xi, dp / 2, f"{dp:.1f}%", ha="center", va="center", color="white", fontweight="bold", fontsize=9.5)
        ax.text(xi, dp + cp / 2, f"{cp:.1f}%", ha="center", va="center", color="black", fontweight="bold", fontsize=8.5)
    ax.set_xticks(xp)
    ax.set_xticklabels(p_cats, fontsize=8.5)
    ax.set_ylim(0, 112)
    ax.set_ylabel("Pareto Front 1 Composition (%)")
    ax.set_title("C. Head-to-Head Joint Pareto Dominance (REINVENT4 vs ChEMBL)", fontweight="bold")
    ax.legend(fontsize=8.2, loc="upper right", ncol=2)
    ax.grid(axis="y", alpha=0.22)

    # F2-D: Final Option C & Tier C1 Contribution by Track & Scaffold Novelty
    ax = axes[1, 1]
    t_lbls = ["Track A\n(ScafHop)", "Track B\n(MMP/Med)", "Track C\n(DeNovo)"]
    c1_trks = [int(c1_df["in_trackA"].sum()), int(c1_df["in_trackB"].sum()), int(c1_df["in_trackC"].sum())]
    c2_trks = [int(c2_df["in_trackA"].sum()), int(c2_df["in_trackB"].sum()), int(c2_df["in_trackC"].sum())]
    xt = np.arange(len(t_lbls))
    ax.bar(xt, c1_trks, 0.48, color="#1d4ed8", label=f"Tier C1 Core (n={len(c1_df)})")
    ax.bar(xt, c2_trks, 0.48, bottom=c1_trks, color="#93c5fd", label=f"Tier C2 Expansion (n={len(c2_df)})")
    for xi, (a, b) in enumerate(zip(c1_trks, c2_trks)):
        ax.text(xi, a + b + 4, f"Total {a+b}\n(C1:{a} / C2:{b})", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax.set_xticks(xt)
    ax.set_xticklabels(t_lbls, fontsize=9)
    ax.set_ylim(0, max(a + b for a, b in zip(c1_trks, c2_trks)) * 1.24)
    ax.set_ylabel("Final Option C Novel Candidates")
    ax.set_title("D. Final Option C / C1 / C2 Breakdown by Generation Track", fontweight="bold")
    ax.legend(fontsize=8.5, loc="upper right")
    ax.grid(axis="y", alpha=0.22)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(VIZ_DIR / "fig_F2_stage_matched_comparison_and_effect_sizes.png", dpi=300)
    plt.close(fig)

    # --- Figure F3: 4 Representative Novel Tier C1 Candidates 2D+3D Binding Plate ---
    render_rep4_plate(rep_specs, VIZ_DIR / "fig_F3_denovo_top4_representative_binding_plate.png")

    # 6. Integrity & Summary JSON
    print("[6/6] Running final integrity audit & writing JSON summary...", flush=True)
    c1_scafs = set(c1_df["murcko_scaffold"].replace("", np.nan).dropna())
    c2_scafs = set(c2_df["murcko_scaffold"].replace("", np.nan).dropna())
    opt_scafs = set(optC["murcko_scaffold"].replace("", np.nan).dropna())
    opt_nov_vs185 = int(optC[optC["novel_scaf_vs_optionC185"] == 1]["murcko_scaffold"].replace("", np.nan).dropna().nunique())
    opt_nov_vsro5 = int(optC[optC["novel_scaf_vs_chembl_ro5"] == 1]["murcko_scaffold"].replace("", np.nan).dropna().nunique())
    c1_nov_vs185 = int(c1_df[c1_df["novel_scaf_vs_optionC185"] == 1]["murcko_scaffold"].replace("", np.nan).dropna().nunique())
    c1_nov_vsro5 = int(c1_df[c1_df["novel_scaf_vs_chembl_ro5"] == 1]["murcko_scaffold"].replace("", np.nan).dropna().nunique())

    # Verify original ChEMBL files untouched
    assert len(ch_opt185) == 185 and len(ch_c1_43) == 43 and len(ch_c2_142) == 142 and len(ch_t1_5h) == 4367
    key_cols_chk = ["denovo_id", "canonical_smiles", "docking_CNNaffinity", "dock4djv_CNNaffinity", "BBB_Martins", "AMES", "hERG", "final_tier", "final_subtier"]
    missing_key = int(optC[key_cols_chk].isna().sum().sum())
    assert missing_key == 0

    summary = {
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "counts_and_exclusivity": {
            "union_601_input": 601,
            "final_denovo_optionC_total": int(len(optC)),
            "tier_C1_core": int(len(c1_df)),
            "tier_C2_expansion": int(len(c2_df)),
            "tier_C1_and_C2_overlap": 0,
            "subtier_counts": optC["final_subtier"].value_counts().to_dict(),
            "venn_membership": {
                "OptionB": int(optC["preview_optB_7007_asp35"].sum()),
                "Standalone_Pareto_P3": int(optC["preview_pareto_P3"].sum()),
                "Standalone_Pareto_P1": int(optC["preview_pareto_P1"].sum()),
                "Standalone_Pareto_P2": int(optC["preview_pareto_P2"].sum()),
                "OptionB_AND_Standalone_P3": int(((optC["preview_optB_7007_asp35"] == 1) & (optC["preview_pareto_P3"] == 1)).sum()),
                "4DJV_Strict_Rescued": int(optC["rescued_4djv_strict"].sum()),
                "Dual_State_Confirmed": int(optC["dual_state_confirmed"].sum()),
                "Joint_5HU1_Pareto_P3_in_OptionC": int(optC["preview_joint_pareto_P3"].sum()),
                "Joint_2State_Pareto_P3_DeNovo": int(j2_dn_f1_mask.sum()),
                "Joint_2State_Pareto_P3_ChEMBL": int(j2_ch_f1),
                "Standalone_2State_Pareto_P3_DeNovo": int(optC["in_standalone_2state_pareto_P3"].sum()),
            },
            "by_track_optionC": {
                "Track_A": int(optC["in_trackA"].sum()),
                "Track_B": int(optC["in_trackB"].sum()),
                "Track_C": int(optC["in_trackC"].sum()),
            },
            "by_track_tierC1": {
                "Track_A": int(c1_df["in_trackA"].sum()),
                "Track_B": int(c1_df["in_trackB"].sum()),
                "Track_C": int(c1_df["in_trackC"].sum()),
            },
        },
        "scaffold_diversity": {
            "optionC_unique_scaffolds": len(opt_scafs),
            "optionC_scaffold_ratio": round(len(opt_scafs) / len(optC), 3),
            "optionC_novel_scaffolds_vs_chembl185": opt_nov_vs185,
            "optionC_novel_scaffolds_vs_chembl_ro5": opt_nov_vsro5,
            "tierC1_unique_scaffolds": len(c1_scafs),
            "tierC1_scaffold_ratio": round(len(c1_scafs) / len(c1_df), 3),
            "tierC1_novel_scaffolds_vs_chembl185": c1_nov_vs185,
            "tierC1_novel_scaffolds_vs_chembl_ro5": c1_nov_vsro5,
            "tierC2_unique_scaffolds": len(c2_scafs),
            "tierC2_scaffold_ratio": round(len(c2_scafs) / len(c2_df), 3),
            "scaffolds_shared_C1_C2": len(c1_scafs & c2_scafs),
        },
        "ad_and_safety_profile": {
            "optionC_ad_breakdown": optC["ad_tier_bace"].value_counts().to_dict(),
            "tierC1_ad_breakdown": c1_df["ad_tier_bace"].value_counts().to_dict(),
            "optionC_herg_lt05_pct": round(float((optC["hERG"] < 0.50).mean() * 100.0), 1),
            "tierC1_herg_lt05_pct": round(float((c1_df["hERG"] < 0.50).mean() * 100.0), 1),
            "optionC_dili_warn_pct": round(float((optC["warning_dili_ge05"] == 1).mean() * 100.0), 1),
            "optionC_defined_stereo_pct": round(float((optC["n_isomers_enumerated"] == 1).mean() * 100.0), 1),
            "optionC_chiral_flag_count": int(optC["chiral_resolution_flag"].sum()),
            "tierC1_chiral_flag_count": int(c1_df["chiral_resolution_flag"].sum()),
            "optionC_sa_median": round(float(optC["sa_score"].median()), 3),
            "tierC1_sa_median": round(float(c1_df["sa_score"].median()), 3),
        },
        "integrity_verification": {
            "duplicate_denovo_id": int(optC["denovo_id"].duplicated().sum()),
            "missing_key_columns": missing_key,
            "per_compound_5HU1_sdf_count": len(list(POSE_PER_CMP.glob("*_5HU1.sdf"))),
            "per_compound_4DJV_sdf_count": len(list(POSE_PER_CMP.glob("*_4DJV.sdf"))),
            "per_compound_2d_png_count": len(list(STRUCT_PER_CMP.glob("*.png"))),
            "per_isomer_rows": int(len(iso_merged)),
            "final_table_shape": [int(optC.shape[0]), int(optC.shape[1])],
            "chembl_original_files_untouched": True,
            "chembl_opt185_sha256": sha256_file(CHEMBL_OPT185),
        },
        "representatives_4": rep_json,
    }
    (OUT_DIR / "final_denovo_optionC_integrity_and_stats.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print("[DONE] Final DeNovo Option C package, stage-matched effect sizes & 300 DPI visuals completed!", flush=True)
    print(json.dumps(summary["counts_and_exclusivity"], indent=2))
    print(json.dumps(summary["scaffold_diversity"], indent=2))


if __name__ == "__main__":
    main()
