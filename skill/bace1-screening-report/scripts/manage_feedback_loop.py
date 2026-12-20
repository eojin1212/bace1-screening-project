#!/usr/bin/env python
"""Feedback loop tracker & non-destructive report version archiver/comparator.

Subcommands:
  archive  --version v1 --md report/final.md [--docx report/final.docx] [--pdf report/final.pdf]
  ingest   --comments comments_round1.json --round 1
  resolve  --round 1 --comment-id 0 --skill-version 1.1.0 --skill-files SKILL.md --summary "..." [--report-version v2]
  compare  --old v1 --new v2 [--out diff_v1_vs_v2.md]
"""
from __future__ import annotations

import argparse
import difflib
import hashlib
import json
import re
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


def find_repo_root(start: Path) -> Path:
    cur = start.resolve()
    for p in [cur] + list(cur.parents):
        if (p / "opencode.json").exists():
            return p
    return cur


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for blk in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(blk)
    return h.hexdigest()


def count_pdf_pages_stdlib(pdf_path: Path) -> int | None:
    if not pdf_path.exists():
        return None
    try:
        import pymupdf  # type: ignore
        with pymupdf.open(str(pdf_path)) as doc:
            return len(doc)
    except Exception:
        pass
    return len(re.findall(rb"/Type\s*/Page\b(?!s)", pdf_path.read_bytes()))


def load_tracker(tracker_path: Path) -> dict[str, Any]:
    if tracker_path.exists():
        return json.loads(tracker_path.read_text(encoding="utf-8"))
    return {
        "schema_version": "1.0",
        "skill_name": "bace1-screening-report",
        "current_skill_version": "1.0.0",
        "rounds": [],
    }


def save_tracker(tracker_path: Path, data: dict[str, Any]) -> None:
    tracker_path.parent.mkdir(parents=True, exist_ok=True)
    tracker_path.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")


def cmd_archive(args: argparse.Namespace, repo: Path) -> None:
    ver_dir = args.versions_dir / args.version
    if ver_dir.exists() and not args.force:
        print(f"[ERROR] Version directory already exists: {ver_dir} (use --force to overwrite)", file=sys.stderr)
        sys.exit(1)
    ver_dir.mkdir(parents=True, exist_ok=True)

    meta: dict[str, Any] = {
        "version": args.version,
        "archived_utc": datetime.now(timezone.utc).isoformat(),
        "skill_version": args.skill_version,
        "files": {},
    }
    for key, src in [("md", args.md), ("docx", args.docx), ("pdf", args.pdf)]:
        if src is not None and src.exists():
            dst = ver_dir / src.name
            shutil.copy2(src, dst)
            meta["files"][key] = {
                "filename": src.name,
                "bytes": dst.stat().st_size,
                "sha256": sha256_file(dst),
            }
            if key == "md":
                txt = dst.read_text(encoding="utf-8")
                meta["md_stats"] = {
                    "chars": len(txt),
                    "lines": len(txt.splitlines()),
                    "headings": sum(1 for ln in txt.splitlines() if ln.strip().startswith("#")),
                    "figures": len(re.findall(r"!\[[^\]]*\]\([^)]+\)", txt)),
                    "tables": sum(1 for ln in txt.splitlines() if re.match(r"^\s*\|?[\s:|-]+\|[\s:|-]*$", ln)),
                }
            if key == "pdf":
                meta["pdf_pages"] = count_pdf_pages_stdlib(dst)

    (ver_dir / "version_metadata.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[OK] Archived report version '{args.version}' -> {ver_dir}")


def cmd_ingest(args: argparse.Namespace, repo: Path) -> None:
    src = json.loads(args.comments.read_text(encoding="utf-8"))
    tracker = load_tracker(args.tracker)
    items = []
    for c in src.get("comments", []):
        items.append({
            **c,
            "round": args.round,
            "status": "pending",
            "applied_in_skill_version": None,
            "modified_skill_files": [],
            "change_summary": "",
            "verified_in_report_version": None,
        })
    # Replace round if already exists
    tracker["rounds"] = [r for r in tracker["rounds"] if r["round"] != args.round]
    tracker["rounds"].append({
        "round": args.round,
        "ingested_utc": datetime.now(timezone.utc).isoformat(),
        "source_docx": src.get("source_docx", ""),
        "n_comments": len(items),
        "items": items,
    })
    tracker["rounds"].sort(key=lambda r: r["round"])
    save_tracker(args.tracker, tracker)
    print(f"[OK] Ingested Round {args.round} ({len(items)} comment(s)) -> {args.tracker}")


def cmd_resolve(args: argparse.Namespace, repo: Path) -> None:
    tracker = load_tracker(args.tracker)
    found = False
    for rd in tracker["rounds"]:
        if rd["round"] != args.round:
            continue
        for it in rd["items"]:
            if str(it["comment_id"]) == str(args.comment_id):
                it["status"] = args.status
                it["applied_in_skill_version"] = args.skill_version
                it["modified_skill_files"] = [s.strip() for s in args.skill_files.split(",") if s.strip()]
                it["change_summary"] = args.summary
                it["verified_in_report_version"] = args.report_version
                found = True
    if not found:
        print(f"[ERROR] Comment round={args.round}, id={args.comment_id} not found in {args.tracker}", file=sys.stderr)
        sys.exit(1)

    tracker["current_skill_version"] = args.skill_version
    save_tracker(args.tracker, tracker)

    if args.changelog is not None:
        args.changelog.parent.mkdir(parents=True, exist_ok=True)
        entry = (
            f"\n### Round {args.round} / Comment #{args.comment_id} → Skill v{args.skill_version} ({args.status})\n"
            f"- **수정 파일**: `{args.skill_files}`\n"
            f"- **반영 요약**: {args.summary}\n"
            f"- **재생성 검증 버전**: `{args.report_version or 'pending'}`\n"
        )
        with args.changelog.open("a", encoding="utf-8") as fh:
            fh.write(entry)
    print(f"[OK] Marked Round {args.round} Comment #{args.comment_id} -> {args.status} (Skill v{args.skill_version})")


def cmd_compare(args: argparse.Namespace, repo: Path) -> None:
    d_old = args.versions_dir / args.old
    d_new = args.versions_dir / args.new
    m_old = json.loads((d_old / "version_metadata.json").read_text(encoding="utf-8"))
    m_new = json.loads((d_new / "version_metadata.json").read_text(encoding="utf-8"))

    md_old = (d_old / m_old["files"]["md"]["filename"]).read_text(encoding="utf-8").splitlines()
    md_new = (d_new / m_new["files"]["md"]["filename"]).read_text(encoding="utf-8").splitlines()
    diff_lines = list(difflib.unified_diff(md_old, md_new, fromfile=args.old, tofile=args.new, lineterm="", n=1))
    added = sum(1 for ln in diff_lines if ln.startswith("+") and not ln.startswith("+++"))
    removed = sum(1 for ln in diff_lines if ln.startswith("-") and not ln.startswith("---"))

    tracker = load_tracker(args.tracker)
    tot_c = sum(len(r["items"]) for r in tracker.get("rounds", []))
    res_c = sum(1 for r in tracker.get("rounds", []) for it in r["items"] if it["status"] == "resolved")

    lines = [
        f"# 보고서 버전 비교 검증: `{args.old}` vs `{args.new}`",
        "",
        "| 지표 | " + args.old + " | " + args.new + " | 변화 |",
        "|---|---:|---:|---:|",
        f"| Skill 버전 | `{m_old.get('skill_version')}` | `{m_new.get('skill_version')}` | — |",
        f"| PDF 페이지 수 | {m_old.get('pdf_pages')} | {m_new.get('pdf_pages')} | — |",
        f"| 본문 글자 수 | {m_old['md_stats']['chars']:,} | {m_new['md_stats']['chars']:,} | {m_new['md_stats']['chars'] - m_old['md_stats']['chars']:+,} |",
        f"| 표 개수 | {m_old['md_stats']['tables']} | {m_new['md_stats']['tables']} | {m_new['md_stats']['tables'] - m_old['md_stats']['tables']:+d} |",
        f"| 그림 개수 | {m_old['md_stats']['figures']} | {m_new['md_stats']['figures']} | {m_new['md_stats']['figures'] - m_old['md_stats']['figures']:+d} |",
        f"| Markdown Diff (추가/삭제 줄) | — | `+{added} / -{removed}` | — |",
        f"| 누적 Word 메모 해결률 | — | `{res_c} / {tot_c}` | — |",
        "",
        "## 주요 변경 Diff 발췌 (최대 60줄)",
        "```diff",
        *diff_lines[:60],
        "```",
    ]
    out_txt = "\n".join(lines) + "\n"
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(out_txt, encoding="utf-8")
        print(f"[OK] Version comparison written -> {args.out}")
    else:
        print(out_txt)


def main() -> None:
    repo = find_repo_root(Path.cwd())
    default_tracker = repo / "skill/bace1-screening-report/feedback/feedback_tracker.json"
    default_versions = repo / "report/versions"
    default_changelog = repo / "skill/bace1-screening-report/feedback/skill_changelog.md"

    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_arc = sub.add_parser("archive")
    p_arc.add_argument("--version", required=True)
    p_arc.add_argument("--md", required=True, type=Path)
    p_arc.add_argument("--docx", type=Path, default=None)
    p_arc.add_argument("--pdf", type=Path, default=None)
    p_arc.add_argument("--skill-version", default="1.0.0")
    p_arc.add_argument("--versions-dir", type=Path, default=default_versions)
    p_arc.add_argument("--force", action="store_true")

    p_ing = sub.add_parser("ingest")
    p_ing.add_argument("--comments", required=True, type=Path)
    p_ing.add_argument("--round", required=True, type=int)
    p_ing.add_argument("--tracker", type=Path, default=default_tracker)

    p_res = sub.add_parser("resolve")
    p_res.add_argument("--round", required=True, type=int)
    p_res.add_argument("--comment-id", required=True)
    p_res.add_argument("--status", default="resolved", choices=["resolved", "deferred", "pending"])
    p_res.add_argument("--skill-version", required=True)
    p_res.add_argument("--skill-files", required=True)
    p_res.add_argument("--summary", required=True)
    p_res.add_argument("--report-version", default=None)
    p_res.add_argument("--tracker", type=Path, default=default_tracker)
    p_res.add_argument("--changelog", type=Path, default=default_changelog)

    p_cmp = sub.add_parser("compare")
    p_cmp.add_argument("--old", required=True)
    p_cmp.add_argument("--new", required=True)
    p_cmp.add_argument("--versions-dir", type=Path, default=default_versions)
    p_cmp.add_argument("--tracker", type=Path, default=default_tracker)
    p_cmp.add_argument("--out", type=Path, default=None)

    args = ap.parse_args()
    {"archive": cmd_archive, "ingest": cmd_ingest, "resolve": cmd_resolve, "compare": cmd_compare}[args.cmd](args, repo)


if __name__ == "__main__":
    main()
