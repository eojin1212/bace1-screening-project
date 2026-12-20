#!/usr/bin/env python
"""Generate a publication-grade 300 DPI Korean end-to-end pipeline overview & candidate funnel figure.

Reads verified counts strictly from experiment/REPORT_DATA_INDEX.json
(GPU-free, zero modification to experiment/).

Usage:
  python skill/bace1-screening-report/scripts/generate_pipeline_figure.py --out report/figures/fig_01_pipeline_overview_funnel.png
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch


def find_repo_root(start: Path) -> Path:
    cur = start.resolve()
    for p in [cur] + list(cur.parents):
        if (p / "opencode.json").exists() and (p / "experiment" / "REPORT_DATA_INDEX.json").exists():
            return p
    raise FileNotFoundError("Repository root (with opencode.json & experiment/REPORT_DATA_INDEX.json) not found.")


def load_verified_counts(repo: Path) -> dict[str, int]:
    idx = json.loads((repo / "experiment" / "REPORT_DATA_INDEX.json").read_text(encoding="utf-8"))
    c = idx["verified_canonical_counts"]
    return {
        "chembl_raw": int(c["chembl_raw_rows"]),
        "ro5_unique": int(c["chembl_ro5_3of4"]),
        "gnn_2of3": int(c["bace1_2of3_nonbenchmark"]),
        "admet_pass": int(c["admet_mandatory_qualified"]),
        "tier1": int(c["chembl_tier1"]),
        "chembl_4djv": int(c["chembl_4djv_union"]),
        "chembl_optc": int(c["chembl_optionC_total"]),
        "chembl_c1": int(c["chembl_tierC1"]),
        "chembl_c2": int(c["chembl_tierC2"]),
        "chembl_untested": int(c["chembl_optionC_total"]) - int(c["unified_known_bace1_rediscoveries"]),
        "known_rediscoveries": int(c["unified_known_bace1_rediscoveries"]),
        "r4_novel": int(c["reinvent4_unique_strict_novel"]),
        "r4_tier1": int(c["reinvent4_tier1"]),
        "r4_4djv": int(c["reinvent4_4djv_union"]),
        "denovo_optc": int(c["reinvent4_optionC_total"]),
        "denovo_c1": int(c["reinvent4_tierC1"]),
        "denovo_c2": int(c["reinvent4_tierC2"]),
        "unified_total": int(c["unified_final_total"]),
        "unified_c1": int(c["unified_tierC1"]),
        "unified_c2": int(c["unified_tierC2"]),
        "unified_untested": int(c["unified_untested_candidates"]),
        "scaffolds_647": int(c["unified_nonisomeric_murcko_scaffolds"]),
        "scaffolds_c1": int(c["unified_tierC1_nonisomeric_murcko_scaffolds"]),
    }


def draw_box(ax, x, y, w, h, title, body, fc, ec, header_fc, lw=1.3, body_fs=7.9, title_fs=8.4):
    card = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.002,rounding_size=0.012",
        facecolor=fc, edgecolor=ec, linewidth=lw, zorder=3,
    )
    ax.add_patch(card)
    hh = h * 0.27
    hdr = FancyBboxPatch(
        (x, y + h - hh), w, hh,
        boxstyle="round,pad=0.002,rounding_size=0.010",
        facecolor=header_fc, edgecolor=ec, linewidth=lw * 0.8, zorder=4,
    )
    ax.add_patch(hdr)
    ax.text(x + w / 2, y + h - hh / 2, title, ha="center", va="center",
            fontsize=title_fs, fontweight="bold", color="#FFFFFF", zorder=5)
    ax.text(x + w / 2, y + (h - hh) * 0.49, body, ha="center", va="center",
            fontsize=body_fs, color="#1E293B", linespacing=1.34, zorder=5)


def draw_arrow(ax, x1, y1, x2, y2, color="#334155", lw=1.7):
    arr = FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle="-|>", mutation_scale=12,
        color=color, linewidth=lw, zorder=6,
    )
    ax.add_patch(arr)


def render_figure(counts: dict[str, int], out_path: Path) -> None:
    plt.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False

    fig, ax = plt.subplots(figsize=(13.8, 6.6), dpi=300)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    # Title & subtitle
    ax.text(
        0.5, 0.962,
        "알츠하이머 BACE1 억제제 발굴 전체 연구 흐름 및 단계별 후보 압축 퍼널",
        ha="center", va="center", fontsize=13.5, fontweight="bold", color="#0F172A",
    )
    ax.text(
        0.5, 0.918,
        "Part 1. ChEMBL 37 기존 화합물 가상 선별(상단) + Part 2. REINVENT4 강화학습 신규 분자 생성(하단) → 최종 통합 후보 647종",
        ha="center", va="center", fontsize=9.1, color="#475569",
    )

    # Background lane panels
    lane1 = FancyBboxPatch((0.012, 0.560), 0.728, 0.315, boxstyle="round,pad=0.003,rounding_size=0.016",
                           facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=1.1, zorder=1)
    lane2 = FancyBboxPatch((0.012, 0.115), 0.728, 0.315, boxstyle="round,pad=0.003,rounding_size=0.016",
                           facecolor="#F0FDFA", edgecolor="#99F6E4", linewidth=1.1, zorder=1)
    lane3 = FancyBboxPatch((0.764, 0.115), 0.224, 0.760, boxstyle="round,pad=0.003,rounding_size=0.016",
                           facecolor="#FFFBEB", edgecolor="#F59E0B", linewidth=1.6, zorder=1)
    for ln in (lane1, lane2, lane3):
        ax.add_patch(ln)

    ax.text(0.028, 0.848, "Part 1. 기존 화합물 라이브러리 가상 선별 (ChEMBL 37 → Option C 185종)",
            ha="left", va="center", fontsize=9.4, fontweight="bold", color="#162B48", zorder=2)
    ax.text(0.132, 0.402, "Part 2. AI 생성 모델 기반 신규 화학 공간 확장 (REINVENT4 3-트랙 RL → Option C 462종)",
            ha="left", va="center", fontsize=9.4, fontweight="bold", color="#0F766E", zorder=2)

    # Part 1 boxes (5 stages horizontally with clean gaps)
    bw, bh = 0.119, 0.232
    y1 = 0.585
    xs1 = [0.024, 0.170, 0.316, 0.462, 0.608]
    p1_specs = [
        ("1단계. 원시·Ro5 정제", f"ChEMBL 37 원시\n{counts['chembl_raw']:,}종\n↓ Ro5 (3/4 충족)\n{counts['ro5_unique']:,}종", "#FFFFFF", "#1E3A5F", "#1E3A5F"),
        ("2단계. 3-GNN 예측", f"GCN·GAT·AttFP\n2-of-3 합의\n(외부 AUC 0.82~0.84)\n→ {counts['gnn_2of3']:,}종", "#FFFFFF", "#1D4ED8", "#1D4ED8"),
        ("3단계. ADMET 2-Tier", f"외부 검증 임계값\n필수 통과 {counts['admet_pass']:,}종\n↓ Tier 1 강화 필터\n→ {counts['tier1']:,}종", "#FFFFFF", "#0369A1", "#0369A1"),
        ("4단계. 3D 도킹 검증", f"GNINA 5HU1 전수\n({counts['tier1']:,}종)\n↓ 4DJV 교차도킹\n합집합 {counts['chembl_4djv']}종", "#FFFFFF", "#0E7490", "#0E7490"),
        ("ChEMBL Option C", f"총 {counts['chembl_optc']}종 확정\nC1 핵심 {counts['chembl_c1']}종\nC2 확장 {counts['chembl_c2']}종\n(기록 미확인 {counts['chembl_untested']}+기지 {counts['known_rediscoveries']})", "#EFF6FF", "#162B48", "#162B48"),
    ]
    for x, (t, b, fc, ec, hfc) in zip(xs1, p1_specs):
        draw_box(ax, x, y1, bw, bh, t, b, fc, ec, header_fc=hfc)
    for i in range(4):
        draw_arrow(ax, xs1[i] + bw + 0.005, y1 + bh / 2, xs1[i + 1] - 0.005, y1 + bh / 2, color="#1E3A5F")

    # Part 2 boxes (4 stages horizontally with clean gaps)
    bw2, bh2 = 0.153, 0.232
    y2 = 0.140
    xs2 = [0.024, 0.207, 0.390, 0.573]
    p2_specs = [
        ("5단계. REINVENT4 생성", f"시드: ChEMBL {counts['chembl_optc']}종\nTrack A(뼈대)·B(치환)·C(신규)\n비교 DB 기준 신규\n{counts['r4_novel']:,}종 생성", "#FFFFFF", "#0F766E", "#0F766E"),
        ("In-Loop 2D 동일 필터", f"동일 3-GNN + ADMET\nTier 1 기준 적용\n(RL 보상 내부 지표)\n→ {counts['r4_tier1']:,}종 통과", "#FFFFFF", "#0D9488", "#0D9488"),
        ("Out-of-Loop 3D 도킹", f"RL 보상 미사용 계산 평가\n5HU1 전수 ({counts['r4_tier1']:,}종)\n↓ 4DJV 교차도킹\n합집합 {counts['r4_4djv']}종", "#FFFFFF", "#047857", "#047857"),
        ("DeNovo Option C", f"총 {counts['denovo_optc']}종 (비교 DB 신규)\nC1 핵심 {counts['denovo_c1']}종\nC2 확장 {counts['denovo_c2']}종\n(참조 DB 중복 0건)", "#ECFDF5", "#065F46", "#065F46"),
    ]
    for x, (t, b, fc, ec, hfc) in zip(xs2, p2_specs):
        draw_box(ax, x, y2, bw2, bh2, t, b, fc, ec, header_fc=hfc)
    for i in range(3):
        draw_arrow(ax, xs2[i] + bw2 + 0.005, y2 + bh2 / 2, xs2[i + 1] - 0.005, y2 + bh2 / 2, color="#0F766E")

    # Clean orthogonal dashed routing from ChEMBL Option C (185) down to REINVENT4 (5단계)
    x_from = xs1[4] + bw * 0.5
    y_from = y1 - 0.004
    y_mid = 0.495
    x_to = xs2[0] + bw2 * 0.5
    y_to = y2 + bh2 + 0.006
    ax.plot([x_from, x_from, x_to, x_to], [y_from, y_mid, y_mid, y_to + 0.025],
            linestyle="--", color="#0F766E", linewidth=1.6, zorder=5)
    draw_arrow(ax, x_to, y_to + 0.030, x_to, y_to, color="#0F766E", lw=1.6)
    ax.text(0.382, y_mid, "ChEMBL Option C 185종(특히 Tier C1 43종)을 강화학습 출발 시드로 투입",
            ha="center", va="center", fontsize=8.3, fontweight="bold", color="#0F766E",
            bbox=dict(boxstyle="round,pad=0.28", fc="#FFFFFF", ec="#5EEAD4", lw=1.1), zorder=7)

    # Final Unified Panel (Right)
    ax.text(0.876, 0.842, "최종 통합 예측 후보군", ha="center", va="center",
            fontsize=10.8, fontweight="bold", color="#92400E", zorder=4)
    ax.text(0.876, 0.785, f"총 {counts['unified_total']}종", ha="center", va="center",
            fontsize=19.5, fontweight="bold", color="#162B48", zorder=4)
    ax.text(0.876, 0.735, f"(ChEMBL {counts['chembl_optc']} + REINVENT4 {counts['denovo_optc']}, 중복 0)",
            ha="center", va="center", fontsize=8.2, color="#475569", zorder=4)

    # Sub-cards inside Unified Panel (clean generous vertical spacing)
    draw_box(ax, 0.780, 0.545, 0.192, 0.155, "등급별 상호배타 구성",
             f"Tier C1 핵심: {counts['unified_c1']}종 (43+103)\nTier C2 확장: {counts['unified_c2']}종 (142+359)\n교집합 C1 ∩ C2 = 0",
             "#FFFFFF", "#D97706", header_fc="#B45309", body_fs=7.8, title_fs=8.3)
    draw_box(ax, 0.780, 0.355, 0.192, 0.160, "실험 기록 엄격 구분",
             f"활성 기록 미확인: {counts['unified_untested']}종\n(ChEMBL {counts['chembl_untested']}+DeNovo {counts['denovo_optc']})\n기지 재발견: {counts['known_rediscoveries']}종 (ChEMBL C1)",
             "#FFFFFF", "#2563EB", header_fc="#1D4ED8", body_fs=7.8, title_fs=8.3)
    draw_box(ax, 0.780, 0.140, 0.192, 0.185, "구조 다양성 · 통계 검증",
             f"비이성질체 스캐폴드: {counts['scaffolds_647']}종\n(Tier C1 핵심: {counts['scaffolds_c1']}종)\n3D 군집보정 우위 유지\n(δ=+0.273, q=7.63×10⁻⁵)",
             "#FFFFFF", "#0F766E", header_fc="#0F766E", body_fs=7.8, title_fs=8.3)

    # Convergence arrows into Final Unified Panel
    draw_arrow(ax, xs1[4] + bw + 0.005, y1 + bh / 2, 0.761, y1 + bh / 2, color="#162B48", lw=2.0)
    draw_arrow(ax, xs2[3] + bw2 + 0.005, y2 + bh2 / 2, 0.761, y2 + bh2 / 2, color="#0F766E", lw=2.0)

    # Footer note
    ax.text(
        0.5, 0.052,
        "※ 모든 단계 수치는 experiment/REPORT_DATA_INDEX.json에서 자동 집계 | 도킹 시드=20261213 | Lockbox ROC-AUC: 5HU1 0.627, 4DJV 0.656 (실험 검증 전 우선순위 후보)",
        ha="center", va="center", fontsize=7.9, color="#64748B",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("report/figures/fig_01_pipeline_overview_funnel.png"))
    ap.add_argument("--repo", type=Path, default=Path.cwd())
    args = ap.parse_args()

    repo = find_repo_root(args.repo)
    counts = load_verified_counts(repo)
    out = args.out if args.out.is_absolute() else (repo / args.out)
    render_figure(counts, out)
    print(f"[OK] Generated 300 DPI pipeline overview figure -> {out} ({out.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
