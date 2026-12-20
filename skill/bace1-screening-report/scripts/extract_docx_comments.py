#!/usr/bin/env python
"""Extract Microsoft Word Comments (word/comments.xml) AND their exact anchored body
text, paragraph context, and nearest section heading from a reviewed .docx file.

Pure Python standard library (zero external dependencies).

Usage:
  python extract_docx_comments.py --docx report/reviewed_v1.docx \
      --out skill/bace1-screening-report/feedback/comments_round1.json \
      --md-out skill/bace1-screening-report/feedback/comments_round1.md
"""
from __future__ import annotations

import argparse
import json
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
from typing import Any

W_NS = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
W = f"{{{W_NS}}}"


def extract_comments_from_docx(docx_path: Path) -> list[dict[str, Any]]:
    if not docx_path.exists():
        raise FileNotFoundError(f"DOCX file not found: {docx_path}")

    with zipfile.ZipFile(docx_path) as z:
        names = set(z.namelist())
        if "word/comments.xml" not in names:
            return []
        comments_root = ET.fromstring(z.read("word/comments.xml"))
        doc_root = ET.fromstring(z.read("word/document.xml"))

    # 1. Parse comment metadata & body text from word/comments.xml
    comments_meta: dict[str, dict[str, Any]] = {}
    for c_el in comments_root.findall(f".//{W}comment"):
        cid = c_el.attrib.get(f"{W}id", "")
        paras = []
        for p_el in c_el.findall(f".//{W}p"):
            ptxt = "".join(t.text or "" for t in p_el.findall(f".//{W}t")).strip()
            if ptxt:
                paras.append(ptxt)
        comments_meta[cid] = {
            "comment_id": cid,
            "author": c_el.attrib.get(f"{W}author", ""),
            "initials": c_el.attrib.get(f"{W}initials", ""),
            "date": c_el.attrib.get(f"{W}date", ""),
            "comment_text": "\n".join(paras),
        }

    # 2. Walk word/document.xml in exact order to map comment ranges -> anchored text, paragraph & heading
    active_ids: set[str] = set()
    anchored_chunks: dict[str, list[str]] = {cid: [] for cid in comments_meta}
    anchor_heading: dict[str, str] = {}
    anchor_para_idx: dict[str, int] = {}
    anchor_para_text: dict[str, str] = {}

    current_heading = "(문서 서두 / 제목)"
    para_idx = 0

    for p_el in doc_root.findall(f".//{W}p"):
        para_idx += 1
        pStyle = p_el.find(f"./{W}pPr/{W}pStyle")
        style_id = pStyle.attrib.get(f"{W}val", "") if pStyle is not None else ""
        full_p_text = "".join(t.text or "" for t in p_el.findall(f".//{W}t")).strip()

        if style_id.startswith(("Heading", "Title")) and full_p_text:
            current_heading = full_p_text

        # Traverse children of paragraph to capture exact commentRangeStart..End spans
        for node in p_el.iter():
            tag = node.tag
            if tag == f"{W}commentRangeStart":
                cid = node.attrib.get(f"{W}id", "")
                if cid in comments_meta:
                    active_ids.add(cid)
                    anchor_heading.setdefault(cid, current_heading)
                    anchor_para_idx.setdefault(cid, para_idx)
                    anchor_para_text.setdefault(cid, full_p_text)
            elif tag == f"{W}commentRangeEnd":
                cid = node.attrib.get(f"{W}id", "")
                active_ids.discard(cid)
            elif tag == f"{W}commentReference":
                cid = node.attrib.get(f"{W}id", "")
                if cid in comments_meta:
                    anchor_heading.setdefault(cid, current_heading)
                    anchor_para_idx.setdefault(cid, para_idx)
                    anchor_para_text.setdefault(cid, full_p_text)
            elif tag == f"{W}t" and node.text:
                for cid in active_ids:
                    anchored_chunks[cid].append(node.text)

    results: list[dict[str, Any]] = []
    for cid, meta in sorted(comments_meta.items(), key=lambda kv: (anchor_para_idx.get(kv[0], 10**9), int(kv[0]) if kv[0].isdigit() else 0)):
        results.append({
            **meta,
            "paragraph_index": anchor_para_idx.get(cid),
            "nearest_heading": anchor_heading.get(cid, "(위치 미확인)"),
            "anchored_text": "".join(anchored_chunks.get(cid, [])).strip(),
            "paragraph_context": anchor_para_text.get(cid, ""),
        })
    return results


def render_markdown(docx_path: Path, items: list[dict[str, Any]]) -> str:
    lines = [
        f"# DOCX Word 메모(Comment) 추출 결과 — `{docx_path.name}`",
        "",
        f"- **추출 메모 수**: `{len(items)}`건",
        "- **반영 원칙**: 보고서 본문을 직접 수정하지 말고 각 메모를 `skill/bace1-screening-report/SKILL.md` 또는 `references/` 지침 수정으로 반영한 뒤 새 Solar Pro 4 세션에서 보고서를 재생성한다.",
        "",
    ]
    if not items:
        lines.append("추출된 Word 메모가 없습니다.")
        return "\n".join(lines) + "\n"

    for it in items:
        lines.extend([
            f"## Comment #{it['comment_id']} ({it['author']} | {it['date']})",
            f"- **해당 절**: {it['nearest_heading']} (문단 #{it['paragraph_index']})",
            f"- **지정 본문(Anchor)**: `{it['anchored_text'] or '(지정 텍스트 없음)'}`",
            f"- **문단 문맥**: {it['paragraph_context']}",
            f"- **메모 내용**: **{it['comment_text']}**",
            "- **Skill 수정 계획**: _(미작성 — `manage_feedback_loop.py resolve`로 기록)_",
            "",
        ])
    return "\n".join(lines)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--docx", required=True, type=Path, help="Reviewed DOCX file containing Word comments")
    ap.add_argument("--out", type=Path, default=None, help="Output JSON path")
    ap.add_argument("--md-out", type=Path, default=None, help="Optional Markdown summary path")
    args = ap.parse_args()

    items = extract_comments_from_docx(args.docx)
    payload = {
        "source_docx": str(args.docx).replace("\\", "/"),
        "n_comments": len(items),
        "comments": items,
    }
    txt = json.dumps(payload, indent=2, ensure_ascii=False)
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(txt, encoding="utf-8")
        print(f"[OK] Extracted {len(items)} comment(s) -> {args.out}")
    else:
        print(txt)

    if args.md_out is not None:
        args.md_out.parent.mkdir(parents=True, exist_ok=True)
        args.md_out.write_text(render_markdown(args.docx, items), encoding="utf-8")
        print(f"[OK] Wrote Markdown comment checklist -> {args.md_out}")


if __name__ == "__main__":
    main()
