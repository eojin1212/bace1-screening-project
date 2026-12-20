#!/usr/bin/env python
"""Auto-generate Table7A/B/C (8 fixed representatives) and unrounded cell provenance.

Reads ONLY the SSOT unified audited table:
  experiment/final_audit_remediation/tables/final_unified_647_candidates_audited.tsv.gz

Guarantees zero manual transcription errors, zero 5HU1/4DJV column swaps, and exact
per-receptor catalytic Asp contact status (<= 3.5 A) for all 8 representative compounds.
GPU-free, read-only on experiment/.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
from pathlib import Path
from typing import Any
from report_support import VERSION, guard_output, rep8_panels

REP8_ORDER = [
    "CHEMBL6193479",
    "CHEMBL4209360",
    "CHEMBL5925403",
    "CHEMBL3965121",
    "DENOVO_21483",
    "DENOVO_19966",
    "DENOVO_18642",
    "DENOVO_21341",
]

# Descriptive roles for the fixed published list, not a newly inferred ranking algorithm.
REP8_META: dict[str, dict[str, str]] = {
    "CHEMBL6193479": {
        "source_type": "ChEMBL (2-상태 이중 확인)",
        "reason": "여러 선별 축·두 구조 기준 충족",
    },
    "CHEMBL4209360": {
        "source_type": "ChEMBL (2-상태 이중 확인)",
        "reason": "높은 폐쇄형 점수·두 구조 기준 충족",
    },
    "CHEMBL5925403": {
        "source_type": "ChEMBL (폐쇄형 선택)",
        "reason": "폐쇄형 점수·LLE가 높은 구조 의존 사례",
    },
    "CHEMBL3965121": {
        "source_type": "ChEMBL (개방형 보완·기존 활성)",
        "reason": "개방형 보완 선별·기존 활성 176.6/177.0 nM",
    },
    "DENOVO_21483": {
        "source_type": "REINVENT4 B1 (이중 확인)",
        "reason": "부분 구조 변환·높은 예측 점수",
    },
    "DENOVO_19966": {
        "source_type": "REINVENT4 A1 (이중 확인)",
        "reason": "새 골격 탐색·두 구조 기준 충족",
    },
    "DENOVO_18642": {
        "source_type": "REINVENT4 C (이중 확인)",
        "reason": "신규 구조 생성·대표 8종 중 높은 LLE",
    },
    "DENOVO_21341": {
        "source_type": "REINVENT4 A2 (개방형 보완)",
        "reason": "개방형 보완 선별·기존 골격의 새 분자",
    },
}


def find_repo_root(start: Path) -> Path:
    cur = start.resolve()
    for p in [cur] + list(cur.parents):
        if (p / "opencode.json").exists() and (p / "experiment" / "REPORT_DATA_INDEX.json").exists():
            return p
    raise FileNotFoundError("Repository root not found.")


def asp_status(any_flag: int, dual_flag: int) -> tuple[str, str]:
    """Return (enum_code, Korean_label) for catalytic Asp contact <= 3.5 A."""
    if dual_flag == 1:
        return "dual", "이중"
    if any_flag == 1:
        return "single", "단일"
    return "none", "없음"


def load_rep8_ground_truth(repo: Path) -> list[dict[str, Any]]:
    tsv_gz = repo / "experiment" / "final_audit_remediation" / "tables" / "final_unified_647_candidates_audited.tsv.gz"
    tsv_plain = repo / "experiment" / "final_audit_remediation" / "tables" / "final_unified_647_candidates_audited.tsv"
    if tsv_gz.exists():
        opener = lambda: gzip.open(tsv_gz, "rt", encoding="utf-8", newline="")
    elif tsv_plain.exists():
        opener = lambda: tsv_plain.open("r", encoding="utf-8", newline="")
    else:
        raise FileNotFoundError(f"Missing unified 647 TSV: {tsv_gz}")

    by_id: dict[str, dict[str, str]] = {}
    with opener() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            cid = row["candidate_id"]
            if cid in REP8_META:
                by_id[cid] = row

    missing = [cid for cid in REP8_ORDER if cid not in by_id]
    if missing:
        raise ValueError(f"Missing representative compound(s) in unified 647 TSV: {missing}")

    records: list[dict[str, Any]] = []
    for cid in REP8_ORDER:
        r = by_id[cid]
        mw = float(r["molecular_weight"])
        logp = float(r["logP"])
        tpsa = float(r["tpsa"])
        qed = float(r["QED"])
        cnn_5hu1 = float(r["docking_CNNaffinity"])
        cnn_4djv = float(r["dock4djv_CNNaffinity"])
        max_2state = float(r["max_2state_CNNaffinity"])
        lle_5hu1 = float(r["LLE_CNN_5HU1"])
        le_5hu1 = float(r["LE_CNN_5HU1"])
        asp5_any = int(float(r["docking_asp_any_contact_le_3_5A"]))
        asp5_dual = int(float(r["docking_asp_dual_contact_le_3_5A"]))
        asp4_any = int(float(r["dock4djv_asp_any_contact_le_3_5A"]))
        asp4_dual = int(float(r["dock4djv_asp_dual_contact_le_3_5A"]))
        asp5_code, asp5_kr = asp_status(asp5_any, asp5_dual)
        asp4_code, asp4_kr = asp_status(asp4_any, asp4_dual)

        # Sanity cross-check: LLE_CNN_5HU1 == docking_CNNaffinity - logP
        if abs((cnn_5hu1 - logp) - lle_5hu1) > 0.02:
            raise ValueError(f"LLE arithmetic mismatch for {cid}: {cnn_5hu1} - {logp} != {lle_5hu1}")

        records.append({
            "candidate_id": cid,
            "source_cohort": r["source_cohort"],
            "primary_track": r["primary_track"],
            "final_tier": r["final_tier"],
            "final_subtier": r["final_subtier"],
            "dual_state_confirmed": int(float(r["dual_state_confirmed"])),
            "positive_model_votes": int(r["positive_model_votes"]),
            "source_row_exact": r,
            "experimental_bace1_status": r["experimental_bace1_status"],
            "experimental_bace1_ic50_nm": float(r["experimental_bace1_ic50_nm"]) if r.get("experimental_bace1_ic50_nm") else None,
            "source_type_kr": REP8_META[cid]["source_type"],
            "reason_kr": REP8_META[cid]["reason"],
            "mw": round(mw, 1),
            "logp": round(logp, 2),
            "tpsa": round(tpsa, 1),
            "qed": round(qed, 2),
            "cnn_5hu1": round(cnn_5hu1, 2),
            "cnn_4djv": round(cnn_4djv, 2),
            "max_2state_cnn": round(max_2state, 2),
            "lle_5hu1": round(lle_5hu1, 2),
            "le_5hu1": round(le_5hu1, 3),
            "raw": {
                "mw": mw,
                "logp": logp,
                "tpsa": tpsa,
                "qed": qed,
                "cnn_5hu1": cnn_5hu1,
                "cnn_4djv": cnn_4djv,
                "max_2state_cnn": max_2state,
                "lle_5hu1": lle_5hu1,
                "le_5hu1": le_5hu1,
                **{k: float(r[k]) for k in ("gnn_mean_prob", "BBB_Martins", "AMES", "hERG", "DILI")},
            },
            "asp_5hu1": {"any": asp5_any, "dual": asp5_dual, "code": asp5_code, "label_kr": asp5_kr},
            "asp_4djv": {"any": asp4_any, "dual": asp4_dual, "code": asp4_code, "label_kr": asp4_kr},
        })
    return records


def render_legacy_table7_markdown(records: list[dict[str, Any]]) -> str:
    """Render concise 7-column Markdown table grounded 100% in TSV."""
    lines = [
        "**표 7. 대표 후보 8종의 선정 이유·핵심 물성·2-상태 도킹 비교 (원본 통합 TSV 자동 생성)**",
        "",
        "| 후보 ID | 출처·유형 | 선정 이유 | 물성 (MW / logP / QED) | 5HU1 / 4DJV CNNaffinity | LLE (5HU1) | 촉매 Asp 접촉 (5HU1 / 4DJV) |",
        "|---|---|---|---|---|---|---|",
    ]
    for rec in records:
        props = f"{rec['mw']:.1f} / {rec['logp']:.2f} / {rec['qed']:.2f}"
        cnns = f"{rec['cnn_5hu1']:.2f} / {rec['cnn_4djv']:.2f}"
        lle = f"{rec['lle_5hu1']:.2f}"
        asps = f"{rec['asp_5hu1']['label_kr']} / {rec['asp_4djv']['label_kr']}"
        lines.append(
            f"| {rec['candidate_id']} | {rec['source_type_kr']} | {rec['reason_kr']} | {props} | {cnns} | {lle} | {asps} |"
        )
    lines.append("")
    lines.append(
        "*주: 5HU1은 폐쇄형(ASP93m/ASP289H), 4DJV는 개방형(ASP93H/ASP289m) 결합 예측치(CNNaffinity)이다. "
        "LLE(지질친화성 리간드 효율)는 5HU1 CNNaffinity에서 logP를 뺀 값이며, 촉매 Asp 접촉은 3.5 Å 이내 접촉 여부(이중: Asp93·Asp289 모두, 단일: 둘 중 하나, 없음: 3.5 Å 이내 미접촉)를 뜻한다.*"
    )
    return "\n".join(lines) + "\n"


def render_table7_markdown(records: list[dict[str, Any]]) -> str:
    return rep8_panels(records)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo", type=Path, default=Path.cwd(), help="Repository root")
    ap.add_argument("--md-out", type=Path, required=True, help="Output Markdown Table 7 path")
    ap.add_argument("--json-out", type=Path, default=None, help="Optional ground-truth JSON output path")
    args = ap.parse_args()

    repo = find_repo_root(args.repo)
    guard_output(args.md_out, repo)
    if args.json_out is not None:
        guard_output(args.json_out, repo)
    records = load_rep8_ground_truth(repo)
    md_text = render_table7_markdown(records)

    args.md_out.parent.mkdir(parents=True, exist_ok=True)
    args.md_out.write_text(md_text, encoding="utf-8")
    print(f"[OK] Auto-generated split Table 7A/B/C -> {args.md_out} ({len(records)} compounds)")

    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "source_tsv": "experiment/final_audit_remediation/tables/final_unified_647_candidates_audited.tsv.gz",
            "schema_version": VERSION,
            "table_panels": {"7A": 4, "7B": 5, "7C": 7},
            "metric_definitions": {
                "LLE_CNN_5HU1": "지질친화성 리간드 효율(Lipophilic Ligand Efficiency) = CNNaffinity(5HU1) - logP. 결합 친화도를 지질친화성(logP)으로 보정한 지표이며 분자 크기(비수소 원자 수)로 나눈 LE와 구분한다.",
                "LE_CNN_5HU1": "리간드 효율(Ligand Efficiency) = CNNaffinity(5HU1) / 비수소 원자 수(Heavy Atom Count).",
                "asp_contact_le_3_5A": "리간드 N/O와 해당 수용체 Asp93·Asp289 OD1/OD2 사이 최소거리 ≤3.5 Å. 이중=두 잔기, 단일=한 잔기, 없음=미접촉.",
            },
            "records": records,
        }
        args.json_out.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
        print(f"[OK] Rep-8 ground-truth JSON -> {args.json_out}")


if __name__ == "__main__":
    main()
