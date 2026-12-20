"""Post-docking 5HU1 analysis of all 2,758 REINVENT4 Novel Tier 1 candidates vs existing ChEMBL Tier 1 (4,367)
and ChEMBL Option C (185), using 100% identical criteria (Option B, Pareto P1/P2/P3, Clash/Elen Rescue preview,
Joint Pareto Front 1 competition, catalytic Asp contacts, stereoisomer uncertainty, and Applicability Domain).

Strictly read-only on all original ChEMBL research results. Does NOT execute 4DJV cross-docking or lock final candidates.
"""
from __future__ import annotations

import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from scipy.stats import mannwhitneyu, spearmanr

rdBase.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[3]
EXP = ROOT / "experiment"
REINV_DIR = EXP / "reinvent4_expansion"
DOCK_DIR = REINV_DIR / "docking_5HU1_ASP289H"
FIG_DIR = REINV_DIR / "figures"

DENOVO_MASTER = DOCK_DIR / "denovo_tier1_docking_5HU1_ASP289H_master.tsv.gz"
CHEMBL_T1_MASTER = EXP / "bace_admet_tier1_docking_5HU1_ASP289H.tsv.gz"
CHEMBL_OPT185 = EXP / "final_candidates_optionC" / "final_candidates_optionC_185.tsv"

sys.path.insert(0, str(EXP / "tier1_docking_5HU1_ASP289H"))
from analyze_tier1_integrated import mol_descriptors, pareto_fronts  # type: ignore


def subset_stats(df: pd.DataFrame, mask: np.ndarray, total_n: int) -> dict[str, Any]:
    sub = df[mask]
    n = int(len(sub))
    if n == 0:
        return {"n": 0, "pct": 0.0}
    sc = sub["murcko_scaffold"].replace("", np.nan).dropna()
    n_sc = int(sc.nunique())
    n_nov_sc = int(sub[sub["novel_scaf_vs_optionC185"] == 1]["murcko_scaffold"].replace("", np.nan).dropna().nunique()) if "novel_scaf_vs_optionC185" in sub.columns else None
    out = {
        "n": n,
        "pct": round(100.0 * n / total_n, 2),
        "unique_scaffolds": n_sc,
        "scaffold_ratio": round(n_sc / n, 3),
        "novel_scaffolds_vs_185": n_nov_sc,
        "CNNaff_med": round(float(sub["docking_CNNaffinity"].median()), 3),
        "CNNaff_max": round(float(sub["docking_CNNaffinity"].max()), 3),
        "LLE_med": round(float(sub["LLE_CNN_5HU1"].median()), 3),
        "LE_med": round(float(sub["LE_CNN_5HU1"].median()), 4),
        "CNNscore_med": round(float(sub["docking_CNNscore_at_best_CNNaff"].median()), 3),
        "Vina_med": round(float(sub["docking_minimizedAffinity_at_best_CNNaff"].median()), 2),
        "any_asp35_pct": round(100.0 * sub["docking_asp_any_contact_le_3_5A"].mean(), 1),
        "dual_asp35_pct": round(100.0 * sub["docking_asp_dual_contact_le_3_5A"].mean(), 1),
        "gnn3_pct": round(100.0 * sub["gnn_3of3"].mean(), 1),
        "herg_lt05_pct": round(100.0 * (sub["hERG"] < 0.50).mean(), 1),
        "defined_stereo_pct": round(100.0 * (sub["n_isomers_enumerated"] == 1).mean(), 1),
        "chiral_flag_cnt": int((sub["isomer_CNNaffinity_spread"] >= 0.50).sum()),
    }
    if "in_trackA" in sub.columns:
        out["by_track"] = {
            "Track_A": int(sub["in_trackA"].sum()),
            "Track_B": int(sub["in_trackB"].sum()),
            "Track_C": int(sub["in_trackC"].sum()),
        }
        out["ad_breakdown"] = sub["ad_tier_bace"].value_counts().to_dict()
        out["sa_med"] = round(float(sub["sa_score"].median()), 3)
    return out


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    dn = pd.read_csv(DENOVO_MASTER, sep="\t")
    ch = pd.read_csv(CHEMBL_T1_MASTER, sep="\t")
    opt185 = pd.read_csv(CHEMBL_OPT185, sep="\t")

    # Standardize helper columns identically across dn and ch
    dn_desc = pd.DataFrame([mol_descriptors(s) for s in dn["canonical_smiles"].tolist()])
    dn["n_rings"] = dn_desc["n_rings"].values
    dn["gnn_mean_prob"] = dn[["gcn_sigmoid_score", "gat_sigmoid_score", "attentivefp_sigmoid_score"]].mean(axis=1)
    dn["gnn_3of3"] = (dn["positive_model_votes"] == 3).astype(int)
    dn["ASP_min_dist_A"] = np.minimum(dn["docking_ASP93_dist_A"], dn["docking_ASP289_dist_A"])

    ch_desc = pd.DataFrame([mol_descriptors(s) for s in ch["canonical_smiles"].tolist()])
    ch["n_heavy"] = ch_desc["n_heavy"].values
    ch["n_rings"] = ch_desc["n_rings"].values
    ch["LE_CNN_5HU1"] = ch["docking_CNNaffinity"] / ch["n_heavy"]
    ch["LLE_CNN_5HU1"] = ch["docking_CNNaffinity"] - ch["logP"]
    ch["gnn_mean_prob"] = ch[["gcn_sigmoid_score", "gat_sigmoid_score", "attentivefp_sigmoid_score"]].mean(axis=1)
    ch["gnn_3of3"] = (ch["positive_model_votes"] == 3).astype(int)
    ch["ASP_min_dist_A"] = np.minimum(ch["docking_ASP93_dist_A"], ch["docking_ASP289_dist_A"])

    # 1. Exact identical Option B / Pareto P1-P3 / Clash & Elenbecestat Rescue preview on REINVENT4 2,758
    m_clash = (dn["docking_minimizedAffinity_at_best_CNNaff"] > 0.0).to_numpy()
    m_elen = (
        (dn["gnn_3of3"] == 1)
        & (dn["attentivefp_sigmoid_score"] >= 0.80)
        & (dn["docking_CNNscore_at_best_CNNaff"] < 0.50)
        & ((dn["molecular_weight"] >= 400.0) | (dn["n_rings"] >= 4))
    ).to_numpy()
    m_rescue = m_clash | m_elen

    m_optA = (
        (dn["gnn_3of3"] == 1)
        & (dn["docking_minimizedAffinity_at_best_CNNaff"] < 0.0)
        & (dn["docking_CNNscore_at_best_CNNaff"] >= 0.50)
        & (dn["docking_CNNaffinity"] >= 6.8500)
    ).to_numpy()

    m_optB = (
        (dn["gnn_3of3"] == 1)
        & (dn["docking_minimizedAffinity_at_best_CNNaff"] < 0.0)
        & (dn["docking_CNNscore_at_best_CNNaff"] >= 0.50)
        & (dn["docking_CNNaffinity"] >= 7.0073)
        & (dn["docking_asp_any_contact_le_3_5A"] == 1)
    ).to_numpy()

    pool_clean = ((dn["docking_minimizedAffinity_at_best_CNNaff"] < 0.0) & (dn["docking_CNNscore_at_best_CNNaff"] >= 0.50)).to_numpy()
    pidx = np.where(pool_clean)[0]

    def f1_mask(df_in: pd.DataFrame, idx_in: np.ndarray, mat: np.ndarray) -> np.ndarray:
        r = np.zeros(len(df_in), dtype=int)
        if len(idx_in):
            r[idx_in] = pareto_fronts(mat[idx_in], max_fronts=1)
        return r == 1

    m_p1 = f1_mask(dn, pidx, np.column_stack([dn["gnn_mean_prob"], dn["docking_CNNaffinity"], dn["LLE_CNN_5HU1"]]))
    m_p2 = f1_mask(dn, pidx, np.column_stack([dn["gnn_mean_prob"], dn["docking_CNNaffinity"], -dn["hERG"]]))
    m_p3 = f1_mask(dn, pidx, np.column_stack([dn["gnn_mean_prob"], dn["docking_CNNaffinity"], dn["LLE_CNN_5HU1"], -dn["hERG"]]))
    m_union_4djv = m_rescue | m_optB | m_p3

    # 2. Joint Competition Pareto Front 1 (ChEMBL Tier 1 4,367 + REINVENT4 Tier 1 2,758 = 7,125!)
    joint_cols = ["gnn_mean_prob", "docking_CNNaffinity", "LLE_CNN_5HU1", "hERG", "docking_minimizedAffinity_at_best_CNNaff", "docking_CNNscore_at_best_CNNaff"]
    j_ch = ch[joint_cols].copy()
    j_ch["source"] = "ChEMBL_4367"
    j_dn = dn[joint_cols].copy()
    j_dn["source"] = "REINVENT4_2758"
    joint = pd.concat([j_ch, j_dn], ignore_index=True)
    j_clean = ((joint["docking_minimizedAffinity_at_best_CNNaff"] < 0.0) & (joint["docking_CNNscore_at_best_CNNaff"] >= 0.50)).to_numpy()
    j_idx = np.where(j_clean)[0]

    j_p1 = f1_mask(joint, j_idx, np.column_stack([joint["gnn_mean_prob"], joint["docking_CNNaffinity"], joint["LLE_CNN_5HU1"]]))
    j_p2 = f1_mask(joint, j_idx, np.column_stack([joint["gnn_mean_prob"], joint["docking_CNNaffinity"], -joint["hERG"]]))
    j_p3 = f1_mask(joint, j_idx, np.column_stack([joint["gnn_mean_prob"], joint["docking_CNNaffinity"], joint["LLE_CNN_5HU1"], -joint["hERG"]]))

    def joint_breakdown(mask: np.ndarray) -> dict[str, Any]:
        sub = joint[mask]
        n_tot = int(len(sub))
        n_dn = int((sub["source"] == "REINVENT4_2758").sum())
        n_ch = int((sub["source"] == "ChEMBL_4367").sum())
        return {"total_front1": n_tot, "reinvent4_count": n_dn, "chembl_count": n_ch, "reinvent4_share_pct": round(100.0 * n_dn / max(1, n_tot), 1)}

    # Add preview annotation flags to a dedicated analysis table (leaving master untouched!)
    dn_ann = dn.copy()
    dn_ann["preview_optA_685"] = m_optA.astype(int)
    dn_ann["preview_optB_7007_asp35"] = m_optB.astype(int)
    dn_ann["preview_pareto_P1"] = m_p1.astype(int)
    dn_ann["preview_pareto_P2"] = m_p2.astype(int)
    dn_ann["preview_pareto_P3"] = m_p3.astype(int)
    dn_ann["preview_joint_pareto_P3"] = j_p3[len(j_ch):].astype(int)
    dn_ann["preview_clash_vina_gt0"] = m_clash.astype(int)
    dn_ann["preview_elen_bulky"] = m_elen.astype(int)
    dn_ann["preview_4djv_union"] = m_union_4djv.astype(int)
    dn_ann.to_csv(DOCK_DIR / "denovo_5HU1_integrated_analysis_annotated.tsv.gz", sep="\t", index=False, compression="gzip")

    # 3. Track-by-track & AD-tier breakdown
    track_comp = {}
    for label, mask in [
        ("ChEMBL_Tier1_4367", np.ones(len(ch), dtype=bool)),
        ("REINVENT4_All_2758", np.ones(len(dn), dtype=bool)),
        ("REINVENT4_TrackA", (dn["in_trackA"] == 1).to_numpy()),
        ("REINVENT4_TrackB", (dn["in_trackB"] == 1).to_numpy()),
        ("REINVENT4_TrackC_DeNovo", (dn["in_trackC"] == 1).to_numpy()),
    ]:
        ref_df = ch if label == "ChEMBL_Tier1_4367" else dn
        track_comp[label] = subset_stats(ref_df, mask, len(ref_df))

    ad_comp = {}
    for tier in ["High_AD_ge0.40", "Moderate_AD_0.25_0.40", "Low_AD_lt0.25"]:
        ad_comp[tier] = subset_stats(dn, (dn["ad_tier_bace"] == tier).to_numpy(), len(dn))

    # Statistical test: REINVENT4 2,758 vs ChEMBL 4,367 on CNNaffinity & LLE
    _, p_aff = mannwhitneyu(dn["docking_CNNaffinity"].dropna(), ch["docking_CNNaffinity"].dropna())
    _, p_lle = mannwhitneyu(dn["LLE_CNN_5HU1"].dropna(), ch["LLE_CNN_5HU1"].dropna())
    rho_gnn_cnn, p_gnn_cnn = spearmanr(dn["gnn_mean_prob"], dn["docking_CNNaffinity"])
    rho_ad_cnn, p_ad_cnn = spearmanr(dn["nn_tan_bace_ref7393"], dn["docking_CNNaffinity"])

    # Exact 4DJV cross-docking time preview (NO 4DJV executed!)
    n_union = int(m_union_4djv.sum())
    n_union_inst = int(dn.loc[m_union_4djv, "n_instances_docked"].sum())
    est_4djv_min = round(n_union_inst * 2.33 / 60.0, 1)

    analysis_summary = {
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "4djv_crossdock_executed": False,
        "final_candidates_locked": False,
        "cohort_comparisons_5HU1": track_comp,
        "mw_test_REINVENT4_vs_ChEMBL_Tier1": {
            "CNNaffinity_p": float(p_aff),
            "LLE_CNN_p": float(p_lle),
            "spearman_GNN_vs_CNNaff_rho": round(float(rho_gnn_cnn), 4),
            "spearman_GNN_vs_CNNaff_p": float(p_gnn_cnn),
            "spearman_AD_vs_CNNaff_rho": round(float(rho_ad_cnn), 4),
            "spearman_AD_vs_CNNaff_p": float(p_ad_cnn),
        },
        "preview_selection_cohorts_identical_criteria": {
            "OptionA_Balanced_685": subset_stats(dn, m_optA, len(dn)),
            "OptionB_Mechanistic_7007_Asp35": subset_stats(dn, m_optB, len(dn)),
            "Pareto_P1_DenovoOnly": subset_stats(dn, m_p1, len(dn)),
            "Pareto_P2_DenovoOnly": subset_stats(dn, m_p2, len(dn)),
            "Pareto_P3_DenovoOnly": subset_stats(dn, m_p3, len(dn)),
            "OptionB_AND_ParetoP3_Overlap": int((m_optB & m_p3).sum()),
            "Clash_Vina_gt0": subset_stats(dn, m_clash, len(dn)),
            "Elen_Bulky_HighGNN": subset_stats(dn, m_elen, len(dn)),
            "Rescue_Union": subset_stats(dn, m_rescue, len(dn)),
            "Full_4DJV_CrossDock_Union_Preview": {
                **subset_stats(dn, m_union_4djv, len(dn)),
                "total_instances_reused": n_union_inst,
                "est_4DJV_gpu_minutes": est_4djv_min,
            },
        },
        "joint_pareto_competition_7125": {
            "Joint_P1_GNN_CNNaff_LLE": joint_breakdown(j_p1),
            "Joint_P2_GNN_CNNaff_negHERG": joint_breakdown(j_p2),
            "Joint_P3_GNN_CNNaff_LLE_negHERG": joint_breakdown(j_p3),
        },
        "applicability_domain_5HU1_stratification": ad_comp,
    }
    (DOCK_DIR / "denovo_5HU1_analysis_summary.json").write_text(
        json.dumps(analysis_summary, indent=2), encoding="utf-8"
    )

    # Render 300 DPI 4-panel analysis figure
    fig, axes = plt.subplots(2, 2, figsize=(15.4, 10.6), dpi=300)
    fig.suptitle(
        "REINVENT4 Novel Tier 1 (n=2,758) GNINA 5HU1_ASP93m_ASP289H Docking Analysis vs ChEMBL Tier 1 (4,367)",
        fontsize=13.5, fontweight="bold", y=0.98,
    )

    # Panel A: CNNaffinity boxplot comparison across cohorts
    ax = axes[0, 0]
    bdata = [
        ch["docking_CNNaffinity"].dropna().values,
        opt185["docking_CNNaffinity"].dropna().values,
        dn["docking_CNNaffinity"].dropna().values,
        dn[dn["in_trackA"] == 1]["docking_CNNaffinity"].dropna().values,
        dn[dn["in_trackB"] == 1]["docking_CNNaffinity"].dropna().values,
        dn[dn["in_trackC"] == 1]["docking_CNNaffinity"].dropna().values,
    ]
    blbls = ["ChEMBL\nT1 (4,367)", "ChEMBL\nOptC (185)", "REINVENT4\nAll (2,758)", "Track A\nScafHop", "Track B\nMMP/Med", "Track C\nDeNovo"]
    bcols = ["#7f7f7f", "#e76f51", "#3b75af", "#17becf", "#ff7f0e", "#2ca02c"]
    bp = ax.boxplot(bdata, tick_labels=blbls, patch_artist=True, showfliers=False)
    for patch, c in zip(bp["boxes"], bcols):
        patch.set_facecolor(c)
        patch.set_alpha(0.68)
    ax.axhline(7.0073, color="#b22222", ls="--", lw=1.3, label="Option B Youden J (7.0073)")
    ax.axhline(6.85, color="#555555", ls=":", lw=1.2, label="Balanced Plateau (6.85)")
    ax.set_ylabel("5HU1 CNNaffinity [pK]")
    ax.set_title("A. 5HU1 Binding Affinity Distribution Across Cohorts & Tracks", fontweight="bold")
    ax.grid(axis="y", alpha=0.22)
    ax.legend(fontsize=8.5, loc="lower right")

    # Panel B: CNNaffinity vs LLE_CNN_5HU1 scatter (highlighting Option B & Joint Pareto P3)
    ax = axes[0, 1]
    tcols = {"A1_Scaffold": "#1f77b4", "A2_ScafGen": "#17becf", "B1_MMP": "#ff7f0e", "B2_MedSim": "#d62728", "C_DeNovo": "#2ca02c"}
    for tk, c in tcols.items():
        sub = dn[dn["primary_track"] == tk]
        ax.scatter(sub["docking_CNNaffinity"], sub["LLE_CNN_5HU1"], s=10, c=c, alpha=0.35, label=tk, rasterized=True)
    sub_b = dn[m_optB]
    ax.scatter(sub_b["docking_CNNaffinity"], sub_b["LLE_CNN_5HU1"], s=28, facecolors="none", edgecolors="black", lw=0.8, label=f"Option B-equiv (n={len(sub_b)})")
    sub_jp = dn[j_p3[len(j_ch):]]
    ax.scatter(sub_jp["docking_CNNaffinity"], sub_jp["LLE_CNN_5HU1"], s=48, c="gold", marker="*", edgecolors="black", lw=0.6, zorder=6, label=f"Joint Pareto P3 vs ChEMBL (n={len(sub_jp)})")
    ax.axvline(7.0073, color="#b22222", ls="--", lw=1.1)
    ax.set_xlabel("5HU1 CNNaffinity [pK]")
    ax.set_ylabel("LLE_CNN (CNNaffinity - logP)")
    ax.set_title("B. Affinity vs Lipophilic Ligand Efficiency (Option B & Joint Pareto)", fontweight="bold")
    ax.grid(alpha=0.22)
    ax.legend(fontsize=7.8, loc="upper left", ncol=2, frameon=True)

    # Panel C: Key mechanistic & quality rates (%) comparison
    ax = axes[1, 0]
    cats = ["ChEMBL T1\n(4,367)", "REINV All\n(2,758)", "Track A\n(739)", "Track B\n(1,396)", "Track C\n(663)"]
    ckeys = ["ChEMBL_Tier1_4367", "REINVENT4_All_2758", "REINVENT4_TrackA", "REINVENT4_TrackB", "REINVENT4_TrackC_DeNovo"]
    x = np.arange(len(cats))
    w = 0.20
    r_asp = [track_comp[k]["any_asp35_pct"] for k in ckeys]
    r_dual = [track_comp[k]["dual_asp35_pct"] for k in ckeys]
    r_cs = [round(100.0 * ((ch if k == "ChEMBL_Tier1_4367" else dn[np.ones(len(dn), dtype=bool) if k == "REINVENT4_All_2758" else (dn["in_trackA" if "TrackA" in k else ("in_trackB" if "TrackB" in k else "in_trackC")] == 1)])["docking_CNNscore_at_best_CNNaff"] >= 0.50).mean(), 1) for k in ckeys]
    r_herg = [track_comp[k]["herg_lt05_pct"] for k in ckeys]
    ax.bar(x - 1.5*w, r_cs, w, label="CNNscore >= 0.50 (%)", color="#4c72b0")
    ax.bar(x - 0.5*w, r_asp, w, label="Any Asp <= 3.5A (%)", color="#dd8452")
    ax.bar(x + 0.5*w, r_dual, w, label="Dual Asp <= 3.5A (%)", color="#c44e52")
    ax.bar(x + 1.5*w, r_herg, w, label="hERG < 0.50 Low Risk (%)", color="#55a868")
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=8.5)
    ax.set_ylim(0, 96)
    ax.set_ylabel("Percentage (%)")
    ax.set_title("C. Pose Confidence, Catalytic Asp Contact & hERG Safety Rates", fontweight="bold")
    ax.grid(axis="y", alpha=0.22)
    ax.legend(fontsize=8, ncol=2, loc="upper right")

    # Panel D: Applicability Domain vs 5HU1 CNNaffinity & Asp Contact Rate
    ax = axes[1, 1]
    ad_keys = ["High_AD_ge0.40", "Moderate_AD_0.25_0.40", "Low_AD_lt0.25"]
    ad_lbls = [f"High AD\n(>=0.40, n={ad_comp[ad_keys[0]]['n']})", f"Moderate AD\n(0.25-0.40, n={ad_comp[ad_keys[1]]['n']})", f"Low AD\n(<0.25, n={ad_comp[ad_keys[2]]['n']})"]
    ad_data = [dn[dn["ad_tier_bace"] == k]["docking_CNNaffinity"].dropna().values for k in ad_keys]
    bp2 = ax.boxplot(ad_data, tick_labels=ad_lbls, patch_artist=True, showfliers=False)
    for patch, c in zip(bp2["boxes"], ["#2ca02c", "#1f77b4", "#e07b39"]):
        patch.set_facecolor(c)
        patch.set_alpha(0.65)
    ax.axhline(7.0073, color="#b22222", ls="--", lw=1.2, label="Youden J (7.0073)")
    ax.set_ylim(5.40, 8.75)
    ax.set_ylabel("5HU1 CNNaffinity [pK]")
    ax.set_title(f"D. Applicability Domain Stratification (AD vs CNNaff rho={rho_ad_cnn:+.3f})", fontweight="bold")
    ax.grid(axis="y", alpha=0.22)
    for i, k in enumerate(ad_keys, 1):
        ax.text(i, 8.66, f"med={ad_comp[k]['CNNaff_med']:.2f}\nAsp={ad_comp[k]['any_asp35_pct']:.1f}%", ha="center", va="top", fontsize=8, bbox=dict(boxstyle="round,pad=0.2", fc="white", alpha=0.85))
    ax.legend(fontsize=8.5, loc="lower left")

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig_D1_denovo_5hu1_docking_analysis.png", dpi=300)
    plt.close(fig)
    print("[DONE] 5HU1 post-docking analysis & fig_D1 saved cleanly!")
    print(json.dumps(analysis_summary["preview_selection_cohorts_identical_criteria"], indent=2))
    print(json.dumps(analysis_summary["joint_pareto_competition_7125"], indent=2))


if __name__ == "__main__":
    main()
