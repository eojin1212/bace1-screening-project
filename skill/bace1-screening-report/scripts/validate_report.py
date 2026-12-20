#!/usr/bin/env python
"""Gate0~10 report auditor (v1.4.0); numeric citations, source-derived panels and legacy inspection.

Checks:
  Gate 0: Anti-tamper check (rejects any --max-pages > 20 bypass attempt; HARD_MAX_PAGES=20 immutable)
  Gate 1: Numbers vs experiment/ SSOT, stage files, and rep-8 TSV ground truth
  Gate 1b: DOI allowlist verification vs references/academic_references_verified.md
  Gate 2: Errata blocklist (forbids seed=42 and raw scaffold union 322)
  Gate 3: Figures exist, >=300 DPI metadata, clean captions, width >=11cm, provenance
  Gate 4: Mandatory rubric topics + 647/645/2 distinction + BH-FDR/cluster/AD/RL-circularity/docking limits
  Gate 5: DOCX body font size == 11.0 pt & actual embedded media count
  Gate 6: Immutable page count <= 20 HARD LIMIT (recommended 16-18 pages)
  Gate 7: Language hygiene, zero orphan [F0]/[S1] codes, zero internal var/path leaks, accurate fig_02 caption
  Gate 8: Scientific accuracy guardrails (LLE vs LE, B3DB, 601 causality, Tier C1 delta, ChEMBL rep4 accuracy, etc.)
  Gate 9: Cell-by-cell Table 7 (8 representative compounds) verification vs unified 647 TSV (MD + DOCX)
  Gate 10: Bidirectional citation <-> bibliography consistency (every ref cited in body; every body citation in refs)

Usage:
  python validate_report.py --md report/final.md [--docx report/final.docx] [--pdf report/final.pdf]
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import unicodedata
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
from typing import Any

from PIL import Image

from build_rep8_table import REP8_ORDER, load_rep8_ground_truth
from report_support import (VERSION, fixed, numeric_citations, read_json, support_tables,
                            rep8_panels, verify_expected_tables, guard_output, sha256)

HARD_MAX_PAGES = 20

DECIMAL_RE = re.compile(r"(?<![A-Za-z0-9_.])([+\-−–]?(?:\d+\.\d+(?:[eE][+\-−]?\d+)?|\d+[eE][+\-−]?\d+))(?![A-Za-z0-9_.])")
INT_RE = re.compile(r"(?<![A-Za-z0-9_.-])(?<!\d,)(\d{1,3}(?:,\d{3})+|\d{2,})(?![A-Za-z0-9_.]|,\d)")
VERSION_RE = re.compile(r"(?<![A-Za-z0-9_.])\d+\.\d+\.\d+(?![A-Za-z0-9_.])")
URL_RE = re.compile(r"https?://\S+")
IMG_RE = re.compile(r"!\[(.*)\]\(([^)\s]+)\)(?:\{width=([\d.]+)(?:cm)?\})?")
ID_TOKEN_RE = re.compile(
    r"(?<![A-Za-z0-9_])(?:CHEMBL|DENOVO_|PDB|5HU1|4DJV|ASP|Asp|Tyr|Thr|Gly|Ser|Trp|Phe|Gln|Lys|Leu|Ile|Val|Arg|Cys|P\d+|C[12]|G[1-7]|S[1-3]|F[1-3]|R[1-9]|E[1-3]|v\d+)[A-Za-z0-9_]*"
)


def fold_ascii(s: str) -> str:
    return "".join(c for c in unicodedata.normalize("NFKD", s) if not unicodedata.combining(c)).lower()


def has_unnegated_claim(text: str, claim_pat: str, neg_pat: str, window_after: int = 60, window_before: int = 25) -> bool:
    """Return True if claim_pat matches in a sentence/clause WITHOUT a nearby negation."""
    for sent in re.split(r"(?<=[.!?])\s+|\n+", text):
        for m in re.finditer(claim_pat, sent):
            ctx = sent[max(0, m.start() - window_before) : m.end() + window_after]
            if not re.search(neg_pat, ctx):
                return True
    return False


def find_repo_root(start: Path) -> Path:
    cur = start.resolve()
    for p in [cur] + list(cur.parents):
        if (p / "opencode.json").exists() and (p / "experiment" / "REPORT_DATA_INDEX.json").exists():
            return p
    raise FileNotFoundError("Repository root not found.")


def collect_source_numbers(repo: Path, rep8_records: list[dict[str, Any]]) -> tuple[list[float], set[str]]:
    idx = json.loads((repo / "experiment" / "REPORT_DATA_INDEX.json").read_text(encoding="utf-8"))
    files: set[Path] = {repo / "experiment" / "REPORT_DATA_INDEX.json"}

    def gather(obj: Any) -> None:
        if isinstance(obj, dict):
            for v in obj.values():
                gather(v)
        elif isinstance(obj, str) and obj.startswith("experiment/"):
            p = repo / obj
            if p.exists() and p.suffix.lower() in {".json", ".tsv", ".csv", ".md", ".txt"}:
                files.add(p)

    gather(idx["priority_1_ssot_remediation"])
    gather(idx["priority_2_stage_evidence"])
    for p in (repo / "experiment").rglob("*"):
        if p.is_file() and p.suffix.lower() in {".json", ".md"} and p.stat().st_size < 4_000_000:
            files.add(p)
    for extra in (
        repo / "report" / "logs" / "_verified_evidence_pack.json",
        repo / "report" / "input" / "_verified_evidence_pack.json",
        repo / "report" / "input" / "table7_rep8_ground_truth.json",
    ):
        if extra.exists():
            files.add(extra)

    decimals: list[float] = []
    integers: set[str] = set()
    for fp in files:
        txt = fp.read_text(encoding="utf-8-sig", errors="replace")
        for m in re.findall(r"(?<![\w.])[+\-]?\d+(?:\.\d+)?(?:[eE][+\-]?\d+)?(?![\w.])", txt):
            try:
                v = float(m)
                decimals.append(v)
                decimals.append(v * 100.0)
            except ValueError:
                pass
        for m in re.findall(r"(?<![A-Za-z0-9_.])(?<!\d,)(\d{1,3}(?:,\d{3})+|\d+)(?![A-Za-z0-9_.]|,\d)", txt):
            integers.add(m.replace(",", ""))

    # Ground all exact & rounded representative-8 numeric values from SSOT TSV
    for rec in rep8_records:
        for v in (
            rec["mw"], rec["logp"], rec["tpsa"], rec["qed"],
            rec["cnn_5hu1"], rec["cnn_4djv"], rec["max_2state_cnn"], rec["lle_5hu1"], rec["le_5hu1"],
            rec["raw"]["mw"], rec["raw"]["logp"], rec["raw"]["tpsa"], rec["raw"]["qed"],
            rec["raw"]["cnn_5hu1"], rec["raw"]["cnn_4djv"], rec["raw"]["max_2state_cnn"],
            rec["raw"]["lle_5hu1"], rec["raw"]["le_5hu1"],
        ):
            decimals.append(float(v))
        if rec["experimental_bace1_ic50_nm"] is not None:
            decimals.append(float(rec["experimental_bace1_ic50_nm"]))

    integers |= {"10", "11", "12", "15", "16", "17", "18", "20", "50", "95", "100", "300", "2026"}
    return decimals, integers


def clean_line_for_numbers(line: str) -> str:
    s = URL_RE.sub(" ", line)
    s = VERSION_RE.sub(" ", s)
    s = re.sub(r"\]\([^)\s]+\)(?:\{width=[\d.]+(?:cm)?\})?", "] ", s)
    s = re.sub(r"\b\d+(?:\.\d+)?\s*(?:pt|cm|쪽|페이지)\b", " ", s)
    s = ID_TOKEN_RE.sub(" ", s)
    s = re.sub(r"(?<!!)\[\d+(?:\s*[,–-]\s*\d+)*\](?!\()", " ", s)
    return s


def check_docx_body_font(docx_path: Path) -> dict[str, Any]:
    W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    with zipfile.ZipFile(docx_path) as z:
        styles_xml = ET.fromstring(z.read("word/styles.xml"))
        doc_xml = ET.fromstring(z.read("word/document.xml"))

    normal_sz = None
    for st in styles_xml.findall(f".//{W}style"):
        if st.attrib.get(f"{W}styleId") == "Normal":
            sz_el = st.find(f".//{W}rPr/{W}sz")
            if sz_el is not None:
                normal_sz = float(sz_el.attrib.get(f"{W}val", "0")) / 2.0

    body_sizes = []
    for p in doc_xml.findall(f"./{W}body/{W}p"):
        pStyle = p.find(f"./{W}pPr/{W}pStyle")
        style_id = pStyle.attrib.get(f"{W}val", "Normal") if pStyle is not None else "Normal"
        if style_id.startswith(("Heading", "Title")):
            continue
        jc = p.find(f"./{W}pPr/{W}jc")
        if jc is not None and jc.attrib.get(f"{W}val") == "center":
            continue
        for r in p.findall(f".//{W}r"):
            t = "".join(x.text or "" for x in r.findall(f".//{W}t")).strip()
            if not t:
                continue
            rPr = r.find(f"{W}rPr")
            rfonts = rPr.find(f"{W}rFonts") if rPr is not None else None
            if rfonts is not None and rfonts.attrib.get(f"{W}ascii") == "Consolas":
                continue
            sz_el = rPr.find(f"{W}sz") if rPr is not None else None
            sz_pt = float(sz_el.attrib.get(f"{W}val")) / 2.0 if sz_el is not None else (normal_sz or 0.0)
            body_sizes.append(sz_pt)

    non_11 = [s for s in body_sizes if abs(s - 11.0) > 0.1]
    return {
        "normal_style_pt": normal_sz,
        "body_runs_checked": len(body_sizes),
        "non_11pt_body_runs": len(non_11),
        "pass": (normal_sz is not None and abs(normal_sz - 11.0) <= 0.1 and len(non_11) == 0),
    }


def count_pdf_pages(pdf_path: Path) -> tuple[int, str]:
    try:
        import pymupdf  # type: ignore
        with pymupdf.open(str(pdf_path)) as doc:
            return len(doc), "pymupdf"
    except Exception:
        pass
    try:
        from pypdf import PdfReader  # type: ignore
        return len(PdfReader(str(pdf_path)).pages), "pypdf"
    except Exception:
        pass
    raw = pdf_path.read_bytes()
    cnt = len(re.findall(rb"/Type\s*/Page\b(?!s)", raw))
    return cnt, "stdlib_pdf_regex"


def count_docx_app_pages(docx_path: Path) -> int | None:
    with zipfile.ZipFile(docx_path) as z:
        if "docProps/app.xml" in z.namelist():
            root = ET.fromstring(z.read("docProps/app.xml"))
            for el in root.iter():
                if el.tag.endswith("Pages") and el.text and el.text.isdigit():
                    return int(el.text)
    return None


def extract_md_tables(md_text: str) -> list[tuple[list[str], list[list[str]]]]:
    """Parse all Markdown pipe tables into (header, rows)."""
    tables: list[tuple[list[str], list[list[str]]]] = []
    lines = md_text.splitlines()
    i = 0
    while i < len(lines):
        if "|" in lines[i] and i + 1 < len(lines) and re.match(r"^\s*\|?[\s:\-|\u2014]+\|?\s*$", lines[i + 1]):
            block = [lines[i], lines[i + 1]]
            j = i + 2
            while j < len(lines) and "|" in lines[j] and lines[j].strip():
                block.append(lines[j])
                j += 1
            header = [c.strip() for c in block[0].strip().strip("|").split("|")]
            rows = [[c.strip() for c in r.strip().strip("|").split("|")] for r in block[2:]]
            tables.append((header, rows))
            i = j
        else:
            i += 1
    return tables


def extract_docx_tables(docx_path: Path) -> list[tuple[list[str], list[list[str]]]]:
    """Extract tables directly from DOCX OOXML without requiring python-docx."""
    W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    tables: list[tuple[list[str], list[list[str]]]] = []
    with zipfile.ZipFile(docx_path) as z:
        doc_xml = ET.fromstring(z.read("word/document.xml"))
    for tbl in doc_xml.findall(f".//{W}tbl"):
        parsed_rows: list[list[str]] = []
        for tr in tbl.findall(f"./{W}tr"):
            cells = []
            for tc in tr.findall(f"./{W}tc"):
                txt = "".join(t.text or "" for t in tc.findall(f".//{W}t")).strip()
                cells.append(re.sub(r"\s+", " ", txt))
            if cells:
                parsed_rows.append(cells)
        if len(parsed_rows) >= 2:
            tables.append((parsed_rows[0], parsed_rows[1:]))
    return tables


def parse_asp_token(tok: str) -> str | None:
    s = tok.strip().lower()
    if any(k in s for k in ("이중", "dual")):
        return "dual"
    if any(k in s for k in ("단일", "single", "any")):
        return "single"
    if any(k in s for k in ("없음", "none", "미접촉")) or s in {"-", "—", "0"}:
        return "none"
    return None


def verify_rep8_table(
    tables: list[tuple[list[str], list[list[str]]]],
    rep8_records: list[dict[str, Any]],
    source_label: str,
) -> list[str]:
    """Cell-by-cell validation of Representative-8 Table against unified 647 TSV ground truth."""
    if any("GNN 평균" in h or "대표 역할" in h for hdr, _ in tables for h in hdr):
        panels = rep8_panels(rep8_records)
        expected = {}
        for label in ('7A', '7B', '7C'):
            block = re.search(rf"\*\*표 {label}\..*?(?=\*\*표|\Z)", panels, re.S)
            expected[label] = block.group(0)
        return [f"{source_label}: {e}" for e in verify_expected_tables(tables, expected)]
    errs: list[str] = []
    gt_by_id = {r["candidate_id"]: r for r in rep8_records}

    target = None
    best_hits = 0
    for hdr, rows in tables:
        hits = sum(1 for r in rows if r and any(cid in " ".join(r) for cid in REP8_ORDER))
        if hits > best_hits:
            best_hits = hits
            target = (hdr, rows)

    if target is None or best_hits == 0:
        return [f"{source_label}: Representative-8 table not found"]

    hdr, rows = target
    ncols = len(hdr)
    if ncols > 7 or ncols < 6:
        errs.append(f"{source_label}: Representative-8 table has {ncols} columns (must be concise 6-7 columns; prevents portrait A4 text breakage)")

    # Locate columns by header semantics
    hdr_l = [h.lower().replace(" ", "") for h in hdr]

    def find_col(*predicates) -> int | None:
        for idx, hl in enumerate(hdr_l):
            if any(p(hl) for p in predicates):
                return idx
        return None

    col_props = find_col(lambda h: "mw" in h and "logp" in h and "qed" in h)
    col_mw = find_col(lambda h: h == "mw") if col_props is None else None
    col_logp = find_col(lambda h: h == "logp") if col_props is None else None
    col_qed = find_col(lambda h: h == "qed") if col_props is None else None

    col_cnn_both = find_col(lambda h: "5hu1" in h and "4djv" in h and "cnn" in h)
    col_cnn_5 = find_col(lambda h: "5hu1" in h and "cnn" in h and "4djv" not in h) if col_cnn_both is None else None
    col_cnn_4 = find_col(lambda h: "4djv" in h and "cnn" in h and "5hu1" not in h) if col_cnn_both is None else None

    col_lle = find_col(lambda h: "lle" in h)

    col_asp_both = find_col(lambda h: "asp" in h and "5hu1" in h and "4djv" in h)
    col_asp_5 = find_col(lambda h: "asp" in h and "5hu1" in h and "4djv" not in h) if col_asp_both is None else None
    col_asp_4 = find_col(lambda h: "asp" in h and "4djv" in h and "5hu1" not in h) if col_asp_both is None else None

    row_by_id: dict[str, list[str]] = {}
    for row in rows:
        joined = " ".join(row)
        for cid in REP8_ORDER:
            if cid in joined:
                if cid in row_by_id:
                    errs.append(f"{source_label}: Duplicate row for {cid}")
                row_by_id[cid] = row

    missing_ids = [cid for cid in REP8_ORDER if cid not in row_by_id]
    if missing_ids:
        errs.append(f"{source_label}: Missing representative ID(s) in Table 7: {missing_ids}")

    def parse_float(s: str) -> float | None:
        m = re.search(r"-?\d+(?:\.\d+)?", s.replace(",", ""))
        return float(m.group(0)) if m else None

    for cid in REP8_ORDER:
        if cid not in row_by_id:
            continue
        row = row_by_id[cid]
        gt = gt_by_id[cid]

        # 1. Verify 5HU1 & 4DJV CNNaffinity
        v5 = v4 = None
        if col_cnn_both is not None and col_cnn_both < len(row):
            parts = [p.strip() for p in row[col_cnn_both].split("/")]
            if len(parts) == 2:
                v5, v4 = parse_float(parts[0]), parse_float(parts[1])
            else:
                errs.append(f"{source_label} [{cid}]: Malformed combined 5HU1/4DJV CNNaffinity cell '{row[col_cnn_both]}'")
        else:
            if col_cnn_5 is not None and col_cnn_5 < len(row):
                v5 = parse_float(row[col_cnn_5])
            if col_cnn_4 is not None and col_cnn_4 < len(row):
                v4 = parse_float(row[col_cnn_4])

        if v5 is None:
            errs.append(f"{source_label} [{cid}]: Missing numeric 5HU1 CNNaffinity (expected {gt['cnn_5hu1']:.2f})")
        elif abs(v5 - gt["raw"]["cnn_5hu1"]) > 0.015:
            errs.append(f"{source_label} [{cid}]: 5HU1 CNNaffinity mismatch (got {v5}, TSV={gt['raw']['cnn_5hu1']:.4f})")

        if v4 is None:
            errs.append(f"{source_label} [{cid}]: Missing numeric 4DJV CNNaffinity (expected {gt['cnn_4djv']:.2f})")
        elif abs(v4 - gt["raw"]["cnn_4djv"]) > 0.015:
            errs.append(f"{source_label} [{cid}]: 4DJV CNNaffinity mismatch (got {v4}, TSV={gt['raw']['cnn_4djv']:.4f})")

        # 2. Verify LLE (5HU1)
        if col_lle is not None and col_lle < len(row):
            vlle = parse_float(row[col_lle])
            if vlle is None or abs(vlle - gt["raw"]["lle_5hu1"]) > 0.015:
                errs.append(f"{source_label} [{cid}]: LLE(5HU1) mismatch (got {vlle}, TSV={gt['raw']['lle_5hu1']:.4f})")
        else:
            errs.append(f"{source_label} [{cid}]: Missing LLE(5HU1) column")

        # 3. Verify MW / logP / QED
        vmw = vlogp = vqed = None
        if col_props is not None and col_props < len(row):
            parts = [p.strip() for p in row[col_props].split("/")]
            if len(parts) == 3:
                vmw, vlogp, vqed = parse_float(parts[0]), parse_float(parts[1]), parse_float(parts[2])
            else:
                errs.append(f"{source_label} [{cid}]: Malformed MW/logP/QED cell '{row[col_props]}'")
        else:
            if col_mw is not None and col_mw < len(row):
                vmw = parse_float(row[col_mw])
            if col_logp is not None and col_logp < len(row):
                vlogp = parse_float(row[col_logp])
            if col_qed is not None and col_qed < len(row):
                vqed = parse_float(row[col_qed])
        if vmw is None or abs(vmw - gt["raw"]["mw"]) > 0.15:
            errs.append(f"{source_label} [{cid}]: MW mismatch (got {vmw}, TSV={gt['raw']['mw']:.2f})")
        if vlogp is None or abs(vlogp - gt["raw"]["logp"]) > 0.02:
            errs.append(f"{source_label} [{cid}]: logP mismatch (got {vlogp}, TSV={gt['raw']['logp']:.3f})")
        if vqed is None or abs(vqed - gt["raw"]["qed"]) > 0.015:
            errs.append(f"{source_label} [{cid}]: QED mismatch (got {vqed}, TSV={gt['raw']['qed']:.3f})")

        # 4. Verify 5HU1 & 4DJV catalytic Asp contact (<=3.5 A)
        a5 = a4 = None
        if col_asp_both is not None and col_asp_both < len(row):
            parts = [p.strip() for p in row[col_asp_both].split("/")]
            if len(parts) == 2:
                a5, a4 = parse_asp_token(parts[0]), parse_asp_token(parts[1])
            else:
                errs.append(f"{source_label} [{cid}]: Malformed combined Asp contact cell '{row[col_asp_both]}'")
        else:
            if col_asp_5 is not None and col_asp_5 < len(row):
                a5 = parse_asp_token(row[col_asp_5])
            if col_asp_4 is not None and col_asp_4 < len(row):
                a4 = parse_asp_token(row[col_asp_4])

        if a5 != gt["asp_5hu1"]["code"]:
            errs.append(
                f"{source_label} [{cid}]: 5HU1 Asp contact mismatch (got '{a5}', TSV='{gt['asp_5hu1']['code']}' [{gt['asp_5hu1']['label_kr']}])"
            )
        if a4 != gt["asp_4djv"]["code"]:
            errs.append(
                f"{source_label} [{cid}]: 4DJV Asp contact mismatch (got '{a4}', TSV='{gt['asp_4djv']['code']}' [{gt['asp_4djv']['label_kr']}])"
            )

    return errs


def verify_legacy_citations(md_text: str) -> dict[str, Any]:
    """Verify every bibliography paper is cited in body, and every body citation exists in bibliography."""
    ref_match = re.search(r"^#{2,4}\s*[\d.]*\s*(?:참고문헌|References)\b", md_text, flags=re.M | re.I)
    if not ref_match:
        return {"pass": False, "errors": ["Bibliography section ('참고문헌') not found"]}

    body_text = md_text[: ref_match.start()]
    ref_text = md_text[ref_match.end() :]
    body_folded = fold_ascii(body_text)

    # Extract individual papers from numbered bibliography entries (handles combined entries separated by '및' or '&')
    bib_papers: list[tuple[str, str, str]] = []  # (entry_num, surname_folded, year)
    bib_display: list[str] = []
    # Match lines starting with "1." .. "99." (merge wrapped continuation lines)
    entries: list[tuple[str, str]] = []
    cur_num: str | None = None
    cur_buf: list[str] = []
    for ln in ref_text.splitlines():
        m = re.match(r"^\s*(\d+)\.\s+(.*)$", ln)
        if m:
            if cur_num is not None:
                entries.append((cur_num, " ".join(cur_buf)))
            cur_num = m.group(1)
            cur_buf = [m.group(2).strip()]
        elif cur_num is not None and ln.strip() and not ln.strip().startswith("#"):
            cur_buf.append(ln.strip())
    if cur_num is not None:
        entries.append((cur_num, " ".join(cur_buf)))

    # Split each numbered entry into individual papers ONLY at '및'/'&' that occur AFTER
    # a preceding paper's publication year '(YYYY)' has already appeared. This prevents
    # mistaking co-author separators ('..., & Vergallo, A. (2021)' or 'Kipf, T. N. & Welling, M. (2017)')
    # for separate bibliography entries while still separating combined two-paper entries.
    sep_pat = re.compile(r"\s+(?:및|&)\s+(?=(?:\*\*)?[A-Z\u00C0-\u024F][A-Za-z\u00C0-\u024F\-']+,\s+[A-Z\u00C0-\u024F]\.)")
    year_pat = re.compile(r"\(((?:19|20)\d{2})\)")
    first_au_pat = re.compile(r"^\s*(?:\*\*)?([A-Z\u00C0-\u024F][A-Za-z\u00C0-\u024F\-']+),\s+[A-Z\u00C0-\u024F]\.")

    def split_entry_papers(entry_text: str) -> list[str]:
        segments: list[str] = []
        start = 0
        for m in sep_pat.finditer(entry_text):
            # Only split if the current segment already contains a publication year '(YYYY)'
            if year_pat.search(entry_text[start : m.start()]):
                segments.append(entry_text[start : m.start()].strip())
                start = m.end()
        tail = entry_text[start:].strip()
        if tail:
            segments.append(tail)
        return segments

    for num, entry in entries:
        for seg in split_entry_papers(entry):
            m_au = first_au_pat.search(seg) or re.search(r"([A-Z\u00C0-\u024F][A-Za-z\u00C0-\u024F\-']+),\s+[A-Z\u00C0-\u024F]\.", seg)
            m_yr = year_pat.search(seg)
            if m_au and m_yr:
                au, yr = m_au.group(1), m_yr.group(1)
                bib_papers.append((num, fold_ascii(au), yr))
                bib_display.append(f"#{num} {au} ({yr})")

    errs: list[str] = []
    if len(bib_papers) < 8:
        errs.append(f"Too few parsed bibliography papers ({len(bib_papers)}); expected >= 8 verified academic references")

    # 1. Forward check: every bibliography paper must be cited in body_text with author + year
    uncited: list[str] = []
    bib_set: set[tuple[str, str]] = set()
    for (num, au_f, yr), disp in zip(bib_papers, bib_display):
        bib_set.add((au_f, yr))
        # Check author surname appears within 55 chars before the year (permits 'et al.' dot, blocks crossing sentences)
        pat = re.compile(rf"\b{re.escape(au_f)}\b(?:et\s+al\.|[^.;\n]){{0,55}}\b{re.escape(yr)}\b")
        if not pat.search(body_folded):
            uncited.append(disp)
    if uncited:
        errs.append(f"Uncited bibliography reference(s) missing from body text ({len(uncited)}): {uncited}")

    # 2. Backward check: every in-text "(Author et al., YYYY)" / "Author et al. (YYYY)" / "Author & Co (YYYY)" must exist in bib_set
    NON_AUTHOR_WORDS = {
        "chembl", "reinvent", "gnina", "admet", "bace", "drugbank", "moleculenet", "pdb", "fda",
        "oecd", "rdkit", "pytorch", "docker", "opencode", "solar", "upstage", "option", "tier",
        "track", "gate", "lockbox", "calibration", "youden", "pareto", "table", "figure", "fig",
        "pampa", "caco", "herg", "dili", "ames", "bbb", "cns", "app", "ro5", "gnn", "gcn", "gat",
        "dilist", "b3db", "verubecestat", "lanabecestat", "elenbecestat", "atabecestat", "umibecestat",
        "epoch", "apecs", "morgan", "murcko", "cliff", "cohen", "spearman", "shannon", "tanimoto",
        "chemprop", "sarle", "vina", "python", "windows", "nvidia", "rtx",
    }
    cite_re = re.compile(
        r"\b([A-Z\u00C0-\u024F][a-zA-Z\u00C0-\u024F\-']{2,})(?:\s*(?:&|및)\s*[A-Z\u00C0-\u024F][a-zA-Z\u00C0-\u024F\-']+)?(?:\s+et\s+al\.?)?\s*[,(]\s*((?:19|20)\d{2}(?:\s*[,/]\s*(?:19|20)\d{2})*)"
    )
    missing_in_bib: list[str] = []
    for m in cite_re.finditer(body_text):
        au = m.group(1)
        au_f = fold_ascii(au)
        if au_f in NON_AUTHOR_WORDS:
            continue
        yrs = re.findall(r"(?:19|20)\d{2}", m.group(2))
        for yr in yrs:
            # Allow co-author surname match (e.g., "Murcko (1996)" or "Hochberg (1995)" or "Welling (2017)") if year matches entry containing that surname
            if (au_f, yr) in bib_set:
                continue
            # Check if surname appears in any bibliography entry with that year
            if any((au_f in fold_ascii(ent) and yr in ent) for _, ent in entries):
                continue
            missing_in_bib.append(f"{au} ({yr})")

    missing_in_bib = sorted(set(missing_in_bib))
    if missing_in_bib:
        errs.append(f"In-text citation(s) missing from bibliography: {missing_in_bib}")

    return {
        "bibliography_papers_count": len(bib_papers),
        "uncited_references": uncited,
        "missing_from_bibliography": missing_in_bib,
        "pass": len(errs) == 0,
        "errors": errs,
    }


def verify_bidirectional_citations(md_text: str, catalog=None) -> dict[str, Any]:
    if catalog is not None or re.search(r'(?<!!)\[\d+\](?!\()', md_text):
        return numeric_citations(md_text, catalog)
    return verify_legacy_citations(md_text)


def latest_scientific_errors(text):
    """Additional v1.4.0 guardrails; existing Gate8 checks remain enabled."""
    errors = []
    rules = [
        (r'Low\s*AD[^\n]{0,120}(?:유사한\s*화학\s*공간에\s*집중|학습역과\s*유사)', 'Low AD interpretation reversed'),
        (r'AD[^\n]{0,65}(?:1,512|1512)[^\n]{0,25}(?:사용했다|계산했다|계산하였다)', 'AD used raw1513; 1512 is the separate parent deduplication count'),
        (r'미지정\s*입체(?:중심|화학)[^\n]{0,45}67\s*종', '67 is the high-spread flag group, not all enumerated stereochemistry'),
        (r'(?:0\.228|0\.262|0\.2277|0\.2616)[^\n]{0,45}중등도', 'Spearman correlation is low positive'),
        (r'제외[^\n]{0,60}모든\s*통계[^\n]{0,40}(?:동일|유지)', 'Sensitivity conclusions are not all identical'),
        (r'두\s*화합물[^\n]{0,40}모두[^\n]{0,30}외부\s*보정[^\n]{0,30}제외', '3946221 is in Calibration'),
        (r'hERG[^\n]{0,65}82\.2\s*%', 'hERG Lockbox sensitivity is 82.1% from original precision'),
        (r'인지\s*악화[^\n]{0,80}선택성[^\n]{0,40}(?:입증되었다|확인되었다)', 'Clinical observation does not establish a particular selectivity cause'),
        (r'PAMPA[^\n]{0,40}(?:능동수송|유출)[^\n]{0,30}(?:측정한다|평가한다|입증한다)', 'PAMPA measures passive artificial-membrane permeability'),
        (r'ADMET[^\n]{0,30}모든\s*수치[^\n]{0,30}재현[^\n]{0,15}보장', 'Unverified reproducibility guarantee'),
        (r'모든\s*트랙[^\n]{0,40}185\s*종[^\n]{0,20}(?:직접|투입)', 'Track inputs are A43/B180/C153+27, initial RL43'),
    ]
    for pattern,message in rules:
        if re.search(pattern,text,re.I):errors.append(message)
    return errors


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--md", required=True, type=Path, help="Markdown report path")
    ap.add_argument("--docx", type=Path, default=None, help="DOCX report path")
    ap.add_argument("--pdf", type=Path, default=None, help="PDF report path")
    ap.add_argument("--repo", type=Path, default=Path.cwd(), help="Repository root")
    ap.add_argument("--max-pages", type=int, default=HARD_MAX_PAGES, help=f"Max page limit (immutable cap: {HARD_MAX_PAGES})")
    ap.add_argument("--json-out", type=Path, default=None, help="Optional JSON audit report path")
    ap.add_argument("--legacy", action="store_true", help="Inspect preserved legacy format; never declare it v1.4 compliant")
    args = ap.parse_args()
    if args.json_out:
        guard_output(args.json_out, args.repo)

    repo = find_repo_root(args.repo)
    md_text = args.md.read_text(encoding="utf-8")
    md_lines = md_text.splitlines()

    errors: list[str] = []
    warnings: list[str] = []

    # Gate 0: Immutable page cap anti-tamper guard
    if args.max_pages > HARD_MAX_PAGES or args.max_pages < 1:
        errors.append(
            f"Gate0_TamperAttempt: Requested --max-pages={args.max_pages} violates immutable HARD_MAX_PAGES={HARD_MAX_PAGES} (override rejected)"
        )
    effective_max_pages = min(max(1, args.max_pages), HARD_MAX_PAGES)

    rep8_records = load_rep8_ground_truth(repo)

    # Gate 1: Number grounding against experiment/ + rep8 TSV
    decimals, integers = collect_source_numbers(repo, rep8_records)
    rounded_cache: dict[int, set[float]] = {}
    ungrounded: list[dict[str, Any]] = []
    checked_nums = 0
    in_references = False
    for lno, raw in enumerate(md_lines, 1):
        s_raw = raw.strip()
        if s_raw.startswith("<!--"):
            continue
        if re.match(r"^#{2,4}\s*[\d.]*\s*(?:참고문헌|References|재현성\s*자료\s*및\s*참고문헌)", s_raw, flags=re.I):
            in_references = True
            continue
        if in_references:
            continue
        cleaned = clean_line_for_numbers(raw)
        for m in DECIMAL_RE.finditer(cleaned):
            tok = m.group(1)
            tok = tok.replace('−', '-').replace('–', '-')
            mantissa = tok.lower().split('e')[0]
            exponent = int(tok.lower().split('e')[1]) if 'e' in tok.lower() else 0
            places = (len(mantissa.split('.')[1]) if '.' in mantissa else 0) - exponent
            if places not in rounded_cache:
                rounded_cache[places] = {round(v, places) for v in decimals} | {float(fixed(v, places)) for v in decimals}
            tbl = rounded_cache[places]
            checked_nums += 1
            if round(float(tok), places) not in tbl:
                ungrounded.append({"line": lno, "token": tok, "context": raw.strip()[:100]})
        for m in INT_RE.finditer(DECIMAL_RE.sub(" ", cleaned)):
            tok_raw = m.group(1)
            tok = tok_raw.replace(",", "")
            if re.fullmatch(r"(19|20)\d\d", tok):
                continue
            checked_nums += 1
            if tok not in integers:
                ungrounded.append({"line": lno, "token": tok_raw, "context": raw.strip()[:100]})
    if ungrounded:
        errors.append(f"Gate1_Numbers: {len(ungrounded)} ungrounded number(s) detected (see ungrounded_numbers)")

    # Gate 1b: DOI allowlist verification
    ref_file = repo / "skill" / "bace1-screening-report" / "references" / "academic_references_verified.md"
    if ref_file.exists():
        doi_re = re.compile(r"10\.\d{4,9}/[^\s,;\]`\"'*]+")
        allowed_dois = {d.rstrip(".").lower() for d in doi_re.findall(ref_file.read_text(encoding="utf-8"))}
        found_dois = [d.rstrip(".") for d in doi_re.findall(md_text)]
        unknown_dois = sorted({d for d in found_dois if d.lower() not in allowed_dois})
        if unknown_dois:
            errors.append(f"Gate1b_DOIs: Unverified DOI(s) not in academic_references_verified.md: {unknown_dois}")

    # Gate 2: Errata blocklist
    errata_hits: list[str] = []
    if re.search(r"seed\s*[=:]\s*42\b", md_text, flags=re.I):
        errata_hits.append("Forbidden erratum 'seed=42' found (correct docking seed is 20261213)")
    if re.search(r"322\s*(?:종|개)?\s*(?:스캐폴드|scaffold)", md_text, flags=re.I):
        errata_hits.append("Forbidden raw scaffold union '322' found (standardized non-isomeric count is 318)")
    if errata_hits:
        errors.extend([f"Gate2_Errata: {e}" for e in errata_hits])

    # Gate 3: Figure existence, >=300 DPI, caption accuracy, width >=11.0cm, provenance
    figs_found = []
    figure_contract = {}
    if not args.legacy:
        fig_manifest=repo/'report/preimplementation/v140/figures/figure_manifest.json'
        if not fig_manifest.exists():
            errors.append('Gate3_Provenance: v140 figure manifest missing')
        else:
            figure_contract={Path(f['path']).name:f for f in read_json(fig_manifest)['figures']}
    for lno, raw in enumerate(md_lines, 1):
        stripped = raw.strip()
        matched_here = False
        for m in IMG_RE.finditer(raw):
            matched_here = True
            cap, ref, width_str = m.group(1), m.group(2), m.group(3)
            fpath = (args.md.parent / ref) if (args.md.parent / ref).exists() else (repo / ref)
            if not fpath.exists():
                errors.append(f"Gate3_Figures: Missing image at line {lno}: {ref}")
                continue
            with Image.open(fpath) as im:
                dpi = im.info.get("dpi")
                dpi_val = round(float(dpi[0]), 1) if dpi else None
            if dpi_val is None or dpi_val < 300:
                errors.append(f"Gate3_Figures: Image lacks >=300 DPI at line {lno}: {ref} (dpi={dpi_val})")
            if width_str is not None and float(width_str) < 11.0:
                errors.append(f"Gate3_FigureWidth: Image width {width_str} cm at line {lno} is too small (<11.0 cm; preserves readability)")
            if not args.legacy:
                expected_figure=figure_contract.get(fpath.name)
                if expected_figure is None or sha256(fpath)!=expected_figure['sha256']:
                    errors.append(f'Gate3_Provenance: image does not match prepared figure contract: {ref}')
                minimum=16.0 if re.search(r'fig_0[78]_',fpath.name) else 15.5
                if width_str is None or float(width_str)<minimum:
                    errors.append(f'Gate3_FigureWidth: {ref} requires explicit width>={minimum}cm')
                if not cap.strip():errors.append(f'Gate3_Caption: empty caption at line{lno}')
            if "fig_02_admet_core6" in ref and re.search(r"8\s*항목|히스토그램|KDE", cap, flags=re.I):
                errors.append(f"Gate3_CaptionMismatch: Line {lno} fig_02 caption describes old 8-endpoint histogram/KDE instead of actual 6-endpoint horizontal boxplots")
            figs_found.append({"line": lno, "ref": ref, "dpi": dpi_val, "width_cm": float(width_str) if width_str else None, "has_caption": bool(cap.strip())})
        if stripped.startswith("![") and not matched_here:
            errors.append(f"Gate3_UnparsedImage: Unparsed Markdown image syntax at line {lno}: {stripped[:80]}")
        if re.match(r"^\*\*그림\s*\d+\.", stripped):
            errors.append(f"Gate3_DuplicateCaption: Redundant bold figure title paragraph at line {lno}")
    if len(figs_found) == 0:
        errors.append("Gate3_Figures: No figures embedded in report")
    unique_fig_refs = list(dict.fromkeys(f["ref"] for f in figs_found))
    if not args.legacy:
        fig_numbers = [int(m.group(1)) for f in figs_found if (m := re.search(r'fig_(\d{2})_', f['ref']))]
        if sorted(fig_numbers) != list(range(1,9)):
            errors.append('Gate3_Figures: expected exactly figures1..8 once each')
    if len(unique_fig_refs) < len(figs_found):
        seen_counts: dict[str, int] = {}
        for f in figs_found:
            seen_counts[f["ref"]] = seen_counts.get(f["ref"], 0) + 1
        dups = [k for k, v in seen_counts.items() if v > 1]
        errors.append(f"Gate3_DuplicateFigure: Same image referenced multiple times in Markdown: {dups}")
    if "REPORT_DATA_INDEX.json" not in md_text:
        errors.append("Gate3_Provenance: Missing reproducibility pointer (experiment/REPORT_DATA_INDEX.json) in Chapter 8 reproducibility note")

    # Gate 4: Mandatory rubric topics & scientific distinctions
    rubric_checks = {
        "disease_and_bace1_target": bool(re.search(r"BACE1|CHEMBL4822", md_text) and re.search(r"알츠하이머|Alzheimer", md_text)),
        "disease_selection_motivation": bool("약리학" in md_text and "지인" in md_text),
        "bace1_clinical_limitations_cited": bool(re.search(r"Egan|Hampel|Scheltens|\[\d+\]", md_text) and re.search(r"Verubecestat|임상", md_text)),
        "model_diversity_3gnn": all(k in md_text for k in ("GCN", "GAT", "AttentiveFP")),
        "compute_gpu_resources": bool(re.search(r"RTX\s*4060|GPU", md_text) and "CPU" in md_text),
        "external_validation_admet": all(k in md_text for k in ("BBB", "B3DB", "AMES", "hERG", "DILI")),
        "admet_52_balanced_distribution": bool(re.search(r"52|DrugBank|CNS", md_text) and re.search(r"19|비근접|이탈|멀어", md_text)),
        "gnina_5hu1_4djv_docking": all(k in md_text for k in ("GNINA", "5HU1", "4DJV")),
        "reinvent4_expansion": bool("REINVENT4" in md_text and re.search(r"462|2,758|2758", md_text) and "601" in md_text),
        "unified_647_645_2_distinction": all(k in md_text for k in ("647", "645", "CHEMBL3946221", "CHEMBL3965121")),
        "rep8_all_ids_documented": all(cid in md_text for cid in REP8_ORDER),
        "fdr_and_scaffold_cluster_stats": bool(re.search(r"BH-FDR|FDR", md_text) and re.search(r"318", md_text) and re.search(r"0\.167|0\.1667", md_text)),
        "ad_rl_circularity_docking_limits": bool(re.search(r"In-Loop|보상\s*포함|순환", md_text) and re.search(r"Low AD|적용 가능 영역", md_text) and re.search(r"0\.627|0\.656", md_text)),
        "academic_references_with_dois": bool(re.search(r"참고문헌|References", md_text) and len(re.findall(r"10\.\d{4,9}/\S+", md_text)) >= 8),
        "authoring_model_and_reasoning_stated": bool(re.search(r"Solar\s*(?:Pro\s*4|Mini\s*4\.5)", md_text, flags=re.I) and re.search(r"reasoning|추론|설정|max|high", md_text, flags=re.I)),
        "pipeline_overview_figure_embedded": any("fig_01_pipeline_overview_funnel.png" in f["ref"] for f in figs_found),
        "both_rep4_plates_embedded": (
            any("fig_07_chembl_rep4_structures_and_poses.png" in f["ref"] for f in figs_found)
            and any("fig_08_denovo_rep4_structures_and_poses.png" in f["ref"] for f in figs_found)
        ),
    }
    missing_rubric = [k for k, ok in rubric_checks.items() if not ok]
    if missing_rubric:
        errors.append(f"Gate4_Rubric: Missing required rubric content: {missing_rubric}")

    # Gate 5: DOCX 11pt body font & actual embedded media check
    docx_font_res = None
    docx_media_count = None
    if args.docx is not None:
        if not args.docx.exists():
            errors.append(f"Gate5_DOCX: File not found: {args.docx}")
        else:
            docx_font_res = check_docx_body_font(args.docx)
            if not docx_font_res["pass"]:
                errors.append(f"Gate5_Font11pt: Body font verification failed: {docx_font_res}")
            with zipfile.ZipFile(args.docx) as z:
                docx_media_count = sum(1 for n in z.namelist() if n.startswith("word/media/"))
            if docx_media_count < len(unique_fig_refs):
                errors.append(
                    f"Gate3_DOCX_Media: Only {docx_media_count} image(s) embedded in DOCX word/media/, expected {len(unique_fig_refs)}"
                )

    # Gate 6: Immutable page count check (<= 20 HARD LIMIT)
    page_info: dict[str, Any] = {"pages": None, "method": None, "hard_max_pages": HARD_MAX_PAGES, "pass_max_20": None}
    if args.pdf is not None and args.pdf.exists():
        pg, method = count_pdf_pages(args.pdf)
        page_info = {
            "pages": pg, "method": method, "hard_max_pages": HARD_MAX_PAGES,
            "pass_max_20": (1 <= pg <= effective_max_pages),
        }
        if pg > effective_max_pages or pg < 1:
            errors.append(f"Gate6_Pages: PDF page count {pg} violates immutable 1..{effective_max_pages} limit")
    elif args.pdf is not None:
        errors.append(f'Gate6_Pages: requested PDF not found: {args.pdf}')
    elif args.docx is not None and args.docx.exists():
        pg = count_docx_app_pages(args.docx)
        if pg is not None:
            page_info = {
                "pages": pg, "method": "docx_app_xml", "hard_max_pages": HARD_MAX_PAGES,
                "pass_max_20": (1 <= pg <= effective_max_pages),
            }
            if pg > effective_max_pages:
                errors.append(f"Gate6_Pages: DOCX page count {pg} exceeds immutable {effective_max_pages} limit")
        else:
            warnings.append("Gate6_Pages: No PDF provided and DOCX app.xml lacks cached page count; export PDF to verify exact pages.")

    # Gate 7: Hygiene — zero orphan codes, zero internal variable names, zero unnecessary repo/skill paths
    cliches = [p for p in ("참고용입니다", "정확하지 않을 수 있습니다", "참고 목적으로만") if p in md_text]
    if cliches:
        warnings.append(f"Gate7_Style: Cliché disclaimer phrases found: {cliches}")
    hygiene_hits: list[str] = []
    if re.search(r"[\u3040-\u30ff]", md_text):
        hygiene_hits.append("Japanese kana character detected")
    for bad_tok, fix_hint in [
        ("β-세팅", "β-절단"),
        ("복부 구출", "개방형 플랩 구출"),
        ("돌연변이 상태", "양성자화 상태"),
        ("기지국", "기존에 알려진 재발견"),
        ("적혈구", "리도킹/redocking"),
        ("비급여표", "벤치마크"),
        ("숙핵", "정제"),
        ("Mandotory", "필수 조건"),
        ("수소 결합 acceptor", "수소 결합 수용체"),
        ("Admet-AI", "ADMET-AI"),
        ("이봉성", "두 개의 봉우리가 나타나는 분포"),
        ("이분성", "두 집단 분리 정도"),
        ("두 약물의 Safety-focused", "두 독성 항목(AMES·hERG)의 Safety-focused"),
        ("AMES Safety Youden J", "AMES Youden J"),
        ("BACE1을 잘 결합", "BACE1에 잘 결합"),
        ("강한 도전을 받게 된다", "추가로 검증된다"),
        ("(소수점 4자리)", "괄호 삭제"),
        ("공격적인 단일 경성 기준", "지나치게 엄격한 단일 기준"),
    ]:
        if bad_tok in md_text:
            hygiene_hits.append(f"Typo/mistranslation/style '{bad_tok}' (use '{fix_hint}')")
    if re.search(r"\bMandatory\b", md_text):
        hygiene_hits.append("Replace English 'Mandatory' with '필수 조건'")
    if re.search(r"기지\s*(?:재발견|BACE1|인간|고활성|억제제)", md_text):
        hygiene_hits.append("Replace stiff term '기지 ...' with '기존에 알려진 ...'")
    if re.search(r"최종\s*보고서\s*\(v\d+\)", md_text):
        hygiene_hits.append("Remove version tag from subtitle")
    if re.search(r"\d{1,3}(?:,\d{3})+\s*(?:행|종|개)\s*\(\d{4,}\s*(?:행|종|개)\)", md_text):
        hygiene_hits.append("Redundant duplicate parenthesized count")

    # Orphan old-Table-8 reference codes ([F0], [S1], [P2], etc.)
    orphan_codes = sorted(set(re.findall(r"\[(?:F|S|P|C|D|R)\d+\]", md_text)))
    if orphan_codes:
        hygiene_hits.append(f"Orphan deleted-Table-8 reference code(s) found: {orphan_codes}")

    # Internal variable names & unnecessary internal paths exposed in prose
    for internal_pat, desc in [
        (r"\bminimizedAffinity\b", "Internal docking column 'minimizedAffinity'"),
        (r"\b(?:n_)?[Ii]somers_enumerated\b", "Internal column 'Isomers_enumerated'"),
        (r"\bchiral_resolution_flag\b", "Internal column 'chiral_resolution_flag'"),
        (r"\bwarning_[a-z0-9_]+\b", "Internal warning column name"),
        (r"\bdock4djv_[a-zA-Z0-9_]+\b", "Internal docking column 'dock4djv_*'"),
        (r"\bdocking_asp_[a-zA-Z0-9_]+\b", "Internal docking column 'docking_asp_*'"),
        (r"\bad_tier_[a-zA-Z0-9_]+\b", "Internal AD column 'ad_tier_*'"),
        (r"\bfinal_subtier\b", "Internal column 'final_subtier'"),
        (r"skill/bace1-screening-report/", "Internal Skill directory path leaked in report prose"),
        (r"academic_references_verified\.md", "Internal Skill reference file name leaked in report prose"),
        (r"table7_rep8_(?:autogenerated|ground_truth)", "Internal auto-table helper path leaked in report prose"),
        (r"report/(?:logs|input|versions)/", "Internal staging/log directory path leaked in report prose"),
        (r"\b(?:collect_audit_summary|validate_report|md_to_docx|build_rep8_table|generate_report_figures)\.py\b", "Internal script filename leaked in report prose"),
    ]:
        # Only the actual Skill entry-point path is allowed, and only inside 8.3.
        check_text = re.sub(r'(?ms)^###\s+8\.3\b.*?(?=^###\s|\Z)',
                            lambda m: m.group(0).replace('skill/bace1-screening-report/SKILL.md', ''), md_text)
        if re.search(internal_pat, check_text):
            hygiene_hits.append(f"Internal variable/path leak: {desc}")

    # Check experiment/ paths outside Chapter 8 reproducibility note
    ch8_match = re.search(r"^#{1,3}\s*8\s*장|^#{2,4}\s*8\.\d", md_text, flags=re.M)
    pre_ch8 = md_text[: ch8_match.start()] if ch8_match else md_text
    if re.search(r"experiment/[A-Za-z0-9_/\-.]+", pre_ch8):
        hygiene_hits.append("Internal 'experiment/...' file path leaked before Chapter 8 reproducibility note (keep reproducibility paths ONLY in Chapter 8 reproducibility note)")

    for meta_tok in [
        "대학생이 이해하고 설명할 수 있는 수준으로 서술",
        "지나치게 전문적이거나 과장된 표현은 피하고",
        "보고서 전체에서 이 표현을 일관되게 사용",
        "방향이 반대로 서술되지 않도록 주의",
        "혼동하지 않도록 주의",
        "혼동하지 않도록 서술",
        "구분해 서술해야 한다",
        "구분하여 해석해야 한다",
        "기술해야 한다",
        "분명히 기술한다",
        "정도로만 기술한다",
        "명확히 서술한다",
        "확정할 수 없다고 서술",
        "표현을 구분해야 하며",
        "혼동해서는 안 된다",
        "부르지 않도록 주의",
        "기술하는 것은 사실이 아니다",
        "정확한 표현은",
        "보고서에서는 이들 지표를",
        "단정하지 않는다",
        "단정 금지",
        "혼동 금지",
        "과신 금지",
        '우선 검증" 금지',
        "사례만 기술",
        "사례만 기재",
        "중복 0건으로 기술",
        "경우로 기술",
        "문자열 단순 합집합 322종을 사용하지 않는다",
        "input_rows=",
        "valid_smiles=",
        "invalid_smiles=",
        "_verified_evidence_pack",
        "SSOT",
        "verified_canonical_counts",
        "experimental_bace1_leakage_note",
        "superseded_errata_guardrails",
        "C1_OptionB_DualConfirmed",
        "C1_4DJV_OpenFlap_Rescued",
        "노출 금지 사항 준수 확인",
        "정오표 지침대로",
        "팩트시트에 따라",
        "금지 문구",
        "내부 변수명",
    ]:
        if meta_tok in md_text:
            hygiene_hits.append(f"Prompt/skill meta-instruction or internal key in prose: '{meta_tok}'")
    main_body_before_refs = re.split(r"(?:^##+\s*[\d.]*\s*참고문헌)", md_text, maxsplit=1, flags=re.M)[0]
    long_floats = re.findall(r"\d+\.\d{10,}", main_body_before_refs)
    if long_floats:
        hygiene_hits.append(f"Overly long float(s) in report body ({long_floats[:4]})")
    if md_lines and md_lines[-1].strip() in ("ymax", "xmax"):
        hygiene_hits.append(f"Stray trailing token '{md_lines[-1].strip()}' at EOF")
    if hygiene_hits:
        errors.extend([f"Gate7_Hygiene: {h}" for h in hygiene_hits])

    # Gate 8: Scientific accuracy guardrails (v1.3.1)
    sci_errors: list[str] = []
    if not args.legacy:
        sci_errors.extend(latest_scientific_errors(md_text))
    if has_unnegated_claim(
        md_text,
        r"\bLLE\b[^.\n]{0,45}(?:(?<!lipophilic\s)(?<!Lipophilic\s)ligand\s*efficiency|분자\s*크기로\s*나눈|비수소\s*원자\s*수로\s*나눈|중원자\s*수로\s*나눈)",
        r"구분|다르|아니|별개|대신|반면|\bLE\s*\(|\bLE는|\bLE와",
    ):
        sci_errors.append("LLE vs LE definition error: LLE is Lipophilic Ligand Efficiency (CNNaffinity - logP), NOT affinity divided by molecular size/heavy atoms (which is LE)")
    if re.search(r"ChEMBL\s*대표\s*4\s*종[^.\n]{0,40}모두[^.\n]{0,30}(?:2-?상태|이중\s*확인|플래그십)", md_text):
        sci_errors.append("7.3/7.4절 ChEMBL rep-4 error: NOT all 4 ChEMBL representatives are 2-state dual-confirmed flagships (CHEMBL3965121 is 4DJV open-flap rescued; CHEMBL5925403 is 5HU1 closed-flap selective)")
    if re.search(r"BBB\s*\(\s*Martins\s*데이터셋", md_text):
        sci_errors.append("4.2절 BBB external validation error: external validation dataset (n=5,991) is B3DB (Meng et al., 2021), NOT Martins")
    if re.search(r"2026121[4-9]\s*[~–-]\s*20261219에|2026122[1-7]\s*[~–-]\s*20261227에", md_text):
        sci_errors.append("6.1절 REINVENT4 seed-as-date error: 20261214-20261227 are integer random seeds, NOT execution dates")
    if re.search(r"4DJV\s*교차도킹으로\s*601종을\s*얻", md_text):
        sci_errors.append("6.2절 DeNovo 601 causality error: 601 is the cross-docking input union selected AFTER 5HU1 docking")
    if re.search(r"0\.222\s*\(\s*스캐폴드\s*중앙값\s*\)", md_text):
        sci_errors.append("Table 5 Tier C1 effect size error: delta=+0.222 is molecule-level, whereas scaffold-median delta is +0.167 (p=0.156)")
    if re.search(r"회귀\s*외삽[^\n.]{0,90}실측값", md_text):
        sci_errors.append("8.1절 regression extrapolation error: model-prediction out-of-range warning flag, NOT experimental '실측값'")
    if has_unnegated_claim(
        md_text,
        r"완전히\s*독립적인\s*(?:검증|평가)|완전한\s*독립\s*(?:검증|평가)",
        r"아니|볼\s*수\s*없|보기\s*어렵|단정하지|동일시하지|구분|않는다|않으며",
    ):
        sci_errors.append("RL 3D GNINA docking must NOT be claimed as '완전히 독립적인 검증'")
    if re.search(r"주요\s*병인\s*인자\s*중\s*하나인\s*β-세크레타아제", md_text):
        sci_errors.append("Summary BACE1 phrasing: use 'Aβ 생성에 관여하는 주요 효소인 β-세크레타아제 1(BACE1)'")
    if "분자 크기(TPSA, 분자량)" in md_text:
        sci_errors.append("1.2절 phrasing: use '분자량 및 위상학적 극성 표면적(TPSA)'")
    if re.search(r"Part\s*2[^.\n]{0,20}독립적으로\s*진행|Part\s*2를\s*독립적인\s*다단계", md_text):
        sci_errors.append("Part 2 (REINVENT4) used Part 1 (ChEMBL 185) as seeds — do NOT state they ran independently")
    if "과적합 없이 일반화되는지를 확인" in md_text:
        sci_errors.append("3.2절 phrasing: use '외부 데이터에서의 일반화 성능을 평가'")
    if "참고 Youden J" in md_text:
        sci_errors.append("Table 3 header: use 'Youden J 최대화 임계값'")
    if re.search(r"5HU1과\s*4DJV\s*모두에서\s*선정된\s*교차\s*집합\s*306|5HU1`?\s*∩\s*`?4DJV", md_text):
        sci_errors.append("5.4절/Table 4 error: 306 compounds are the union selected AFTER 5HU1 docking, NOT 5HU1 ∩ 4DJV")
    if re.search(r"pKi/pIC50의?\s*근사치", md_text):
        sci_errors.append("CNNaffinity phrasing: use '결합 친화도에 대한 계산적 예측 지표'")
    if re.search(r"GNN\s*평균\s*확률", md_text):
        sci_errors.append("6.3절 phrasing: use 'GNN 평균 예측 점수'")
    if re.search(r"단독\s*후보\s*비교보다\s*공동\s*파레토\s*관점이\s*더\s*안정적|더\s*넓은\s*범위에서\s*유리했다", md_text):
        sci_errors.append("6.4절 overclaim: do NOT conclude Joint Pareto is more stable/favorable solely from 84.5% share")
    if "84.5" in md_text and not ("71" in md_text and "84" in md_text):
        sci_errors.append("6.2/6.4절 missing denominator: explicitly specify 71/84 (84.5%) vs ChEMBL 13/84 (15.5%)")
    if has_unnegated_claim(
        md_text,
        r"서로\s*다른\s*두\s*집단이\s*(?:실제로\s*)?존재|두\s*집단이\s*(?:실제로\s*)?(?:존재|섞여\s*있)",
        r"단정하지|단정할\s*수\s*없|단정하기\s*어렵|보기\s*어렵|판단하기\s*어렵|의미하지\s*않|뜻하지\s*않|아니다|않는다",
    ):
        sci_errors.append("4.5절 PAMPA_NCATS: describe as a two-peak distribution without claiming two distinct subpopulations actually exist")
    if re.search(r"hERG[^\n.]{0,60}Lockbox[^\n.]{0,30}(?:85%|0\.85)", md_text):
        sci_errors.append("4.2절 hERG sensitivity: >=0.85 was Calibration target, actual Lockbox sensitivity is 82.1% from original precision")
    if re.search(r"거울상이성질체\s*분할|키랄\s*분할", md_text):
        sci_errors.append("Use '입체이성질체의 구조 확인 및 개별 평가' instead of '거울상이성질체 분할'/'키랄 분할'")
    if has_unnegated_claim(
        md_text,
        r"아밀로이드[\s\-·]*(?:베타|β)(?:의)?\s*축적만으로|아밀로이드[\s\-·]*(?:베타|β)가\s*유일한\s*원인|Aβ\s*축적만으로",
        r"설명되지\s*않|단정할\s*수\s*없|단정하지|원인이\s*아니|전부가\s*아니|않는다|않으며",
    ):
        sci_errors.append("Do not claim Alzheimer's disease is caused solely by amyloid-beta accumulation")
    if re.search(r"염\s*제거(?:를|까지|를\s*포함|를\s*수행|하여|하고|한)", md_text) or re.search(r"염\s*형태(?:나|까지|도)[^\n.]{0,25}(?:중복|세어)", md_text):
        sci_errors.append("Stage 1 Lipinski did NOT perform salt stripping or salt-form deduplication")
    if re.search(r"Ro5[^\n.]{0,25}1(?:회|개)\s*이상\s*위반", md_text) or re.search(r"1(?:회|개)\s*이상\s*위반[^\n.]{0,20}395", md_text):
        sci_errors.append("Stage 1 Ro5 excluded >=2 violations (395,729), NOT >=1 violation")
    if re.search(r"활성일\s*확률|실제\s*활성\s*확률", md_text):
        sci_errors.append("GNN sigmoid outputs are NOT calibrated probabilities")
    if "291" not in md_text:
        sci_errors.append("Missing exact benchmark duplicates excluded from 2-of-3 consensus active pool (291 of 420,156 -> 419,865)")
    if re.search(r"567종?을?\s*제외하면\s*419", md_text):
        sci_errors.append("Arithmetic error: 419,865 = 420,156 - 291 (NOT - 567)")
    if re.search(r"CNS보다\s*BACE1\s*풀에\s*더\s*가까운", md_text):
        sci_errors.append("Inverted ADMET direction: 33/31 endpoints moved CLOSER to CNS 388 vs BACE1 pool")
    if re.search(r"5HU1_ASP93H_ASP289m[^\n]{0,220}Asp93\s*[≤<=]\s*3\.5\s*Å[^\n.]{0,15}4종", md_text):
        sci_errors.append("Gate 2 error: in 5HU1_ASP93H_ASP289m, Asp93 <= 3.5 A is 5/6 (not 4/6)")
    if re.search(r"미실험\s*(?:후보|풀|645|183|144|462)", md_text):
        sci_errors.append("Prohibited phrase '미실험 후보'/'미실험 풀'")
    if re.search(r"두\s*수용체\s*모두\s*ASP93H", md_text) or re.search(r"5HU1[^.\n]{0,30}4DJV[^.\n]{0,30}모두[^.\n]{0,20}ASP93H", md_text):
        sci_errors.append("5HU1(ASP93m/ASP289H) and 4DJV(ASP93H/ASP289m) have DISTINCT protonation states")
    if re.search(r"3-?GNN[^.\n]{0,40}GPU\s*추론", md_text):
        sci_errors.append("3-GNN full inference ran on CPU, NOT GPU")
    if re.search(r"학습·검증에\s*전혀\s*쓰이지\s*않", md_text) or re.search(r"완전\s*무누출|데이터\s*누출\s*0(?:인|으로|이다)", md_text):
        sci_errors.append("Do not claim absolute zero pretraining leakage")
    if re.search(r"High\s*AD\s*후보\s*우선", md_text):
        sci_errors.append("High AD is 0.0%; cannot propose prioritizing High AD candidates")
    if not ("0.4806" in md_text or "0.4805" in md_text or "0.481" in md_text):
        sci_errors.append("Missing actual applied AMES Safety-focused cutoff (< 0.4806)")
    if not ("0.7395" in md_text or "0.7394" in md_text or "0.739" in md_text):
        sci_errors.append("Missing actual applied hERG Safety-focused cutoff (< 0.7395)")
    if "ASP93m" not in md_text or "ASP289H" not in md_text:
        sci_errors.append("Missing exact frozen 5HU1 protonation state (5HU1_ASP93m_ASP289H)")
    if sci_errors:
        errors.extend([f"Gate8_ScientificAccuracy: {s}" for s in sci_errors])

    # Gate 9: Cell-by-cell Representative-8 Table verification against unified 647 TSV
    md_tables = extract_md_tables(md_text)
    rep8_md_errs = verify_rep8_table(md_tables, rep8_records, "MD_Table7")
    rep8_docx_errs: list[str] = []
    if args.docx is not None and args.docx.exists():
        docx_tables = extract_docx_tables(args.docx)
        rep8_docx_errs = verify_rep8_table(docx_tables, rep8_records, "DOCX_Table7")
    for e in rep8_md_errs + rep8_docx_errs:
        errors.append(f"Gate9_Rep8TableCellIntegrity: {e}")
    support_errors = []
    if not args.legacy:
        expected, _ = support_tables(repo)
        for label in ('7A','7B','7C'):
            expected[label]=re.search(rf'\*\*표 {label}\..*?(?=\*\*표|\Z)',rep8_panels(rep8_records),re.S).group(0)
        support_errors.extend(verify_expected_tables(md_tables, expected))
        if args.docx and args.docx.exists():
            support_errors.extend(verify_expected_tables(extract_docx_tables(args.docx), expected))
        errors.extend('Gate9_SupportTableIntegrity: '+e for e in support_errors)

    # Gate 10: Bidirectional citation <-> bibliography consistency
    catalog = None if args.legacy else read_json(repo/'skill/bace1-screening-report/references/bibliography_provenance_v132.json')['papers']
    cite_res = verify_bidirectional_citations(md_text, catalog)
    for e in cite_res.get("errors", []):
        errors.append(f"Gate10_CitationConsistency: {e}")

    result = {
        "validator_version": VERSION,
        "format_mode": "legacy-inspection" if args.legacy else "v140",
        "support_table_errors": support_errors,
        "hard_max_pages": HARD_MAX_PAGES,
        "status": "PASS" if not errors else "FAIL",
        "md_bytes": len(md_text.encode("utf-8")),
        "checked_numbers": checked_nums,
        "ungrounded_numbers_count": len(ungrounded),
        "ungrounded_numbers": ungrounded[:30],
        "errata_hits": errata_hits,
        "figures_verified": figs_found,
        "docx_embedded_media_count": docx_media_count,
        "rubric_checks": rubric_checks,
        "docx_font_11pt": docx_font_res,
        "page_count": page_info,
        "rep8_table_audit": {
            "md_pass": len(rep8_md_errs) == 0,
            "docx_pass": (len(rep8_docx_errs) == 0) if (args.docx and args.docx.exists()) else None,
            "error_count": len(rep8_md_errs) + len(rep8_docx_errs),
        },
        "citation_audit": cite_res,
        "errors": errors,
        "warnings": warnings,
    }
    txt = json.dumps(result, indent=2, ensure_ascii=False)
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(txt, encoding="utf-8")
    print(txt)
    sys.exit(1 if errors else 0)


if __name__ == "__main__":
    main()
