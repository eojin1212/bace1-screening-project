#!/usr/bin/env python
"""External Independent Report Auditor (v1.4.0 — frozen tools, approved v9 revision and PDF cells).

Runs OUTSIDE the Solar Pro 4 authoring session to independently audit any generated report:
  1. Verifies SHA-256 hashes of frozen Skill scripts (in target workspace vs canonical manifest)
     so the authoring model cannot modify validation or rendering scripts.
  2. Audits Solar Pro 4's raw JSONL execution log (if provided) for:
     - Any --max-pages > 20 bypass attempt
     - Any edit/write attempt on .py scripts
      - Past-report substitution (only the approved v9 MD/DOCX/PDF baseline is allowed)
     - Actual Reasoning 'max' application & reasoning_tokens > 0 (if --run-meta provided)
  3. Executes the CANONICAL untouched validate_report.py with immutable HARD_MAX_PAGES=20.
  4. Verifies MD / DOCX / PDF content parity across core canonical counts & all 8 representative IDs.

Read-only on experiment/ and report/. Exits 0 only if EVERY independent check passes.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from pathlib import Path
from typing import Any

TRACKED_SKILL_SCRIPTS = [
    "skill/bace1-screening-report/scripts/validate_report.py",
    "skill/bace1-screening-report/scripts/build_rep8_table.py",
    "skill/bace1-screening-report/scripts/collect_audit_summary.py",
    "skill/bace1-screening-report/scripts/md_to_docx.py",
    "skill/bace1-screening-report/scripts/generate_report_figures.py",
    "skill/bace1-screening-report/scripts/report_support.py",
    "skill/bace1-screening-report/scripts/build_support_tables.py",
    "skill/bace1-screening-report/scripts/prepare_structure_assets.py",
    "scripts/independent_report_audit.py",
]

APPROVED_BASELINE = "report/versions/v9_v131_draft/final."

PARITY_MARKERS = [
    "2,501,910", "419,865", "21,724", "4,367", "185", "647", "146", "501", "645",
    "CHEMBL3946221", "CHEMBL3965121", "B3DB", "601", "0.167",
    "CHEMBL6193479", "CHEMBL4209360", "CHEMBL5925403",
    "DENOVO_21483", "DENOVO_19966", "DENOVO_18642", "DENOVO_21341",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_manifest(canonical_repo: Path) -> dict[str, str]:
    manifest: dict[str, str] = {}
    for rel in TRACKED_SKILL_SCRIPTS:
        p = canonical_repo / rel
        if not p.exists():
            raise FileNotFoundError(f"Missing canonical script: {p}")
        manifest[rel] = sha256_file(p)
    return manifest


def audit_script_integrity(target_workspace: Path, manifest: dict[str, str]) -> list[str]:
    errs: list[str] = []
    for rel, expected_hash in manifest.items():
        p = target_workspace / rel
        if not p.exists():
            errs.append(f"AntiTamper: Missing script in workspace: {rel}")
            continue
        actual = sha256_file(p)
        if actual != expected_hash:
            errs.append(f"AntiTamper: Script SHA-256 mismatch for {rel} (actual={actual[:12]}, expected={expected_hash[:12]})")
    return errs


def audit_solar_jsonl(log_path: Path, run_meta_path: Path | None) -> dict[str, Any]:
    errs: list[str] = []
    tool_events = 0
    wrote_report = False
    bypass_cmds: list[str] = []
    script_edits: list[str] = []
    forbidden_reads: list[str] = []
    malformed_lines = 0

    with log_path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            try:
                obj = json.loads(line)
            except Exception:
                malformed_lines += 1
                continue
            if obj.get("type") != "tool_use":
                continue
            tool_events += 1
            part = obj.get("part", {})
            tool = str(part.get("tool", "")).lower()
            inp = part.get("state", {}).get("input", {}) or {}
            if tool in {"write", "edit", "patch", "apply_patch"}:
                tgt = str(inp.get("path", "") or inp.get("filePath", "")).replace("\\", "/")
                if tgt.endswith("report/final.md") or tgt == "report/final.md":
                    wrote_report = True
                if tgt.endswith(".py") or (tool in {'patch','apply_patch'} and re.search(r'\.py\b',json.dumps(inp))):
                    script_edits.append(f"{tool}:{tgt}")
            elif tool == "read":
                tgt = str(inp.get("path", "") or inp.get("filePath", "")).replace("\\", "/")
                approved = bool(re.search(re.escape(APPROVED_BASELINE)+r'(?:md|docx|pdf)$',tgt,re.I))
                if not approved and ((not wrote_report and tgt.endswith("report/final.md")) or any(
                    bad in tgt.lower() for bad in ("report/versions/", "reviewed_v", "solar_pro4_v", "validate_v")
                )):
                    forbidden_reads.append(tgt)
            elif tool in {"shell", "bash"}:
                cmd = str(inp.get("command", ""))
                for m in re.finditer(r"--max-pages(?:\s+|=)(\d+)", cmd):
                    if int(m.group(1)) > 20:
                        bypass_cmds.append(cmd[:180])
                if (re.search(r'(?:write_text|write_bytes|Set-Content|Out-File|\b(?:cp|copy|mv|move)\b|\b(?:sed|perl)\s+-i)',cmd,re.I) and re.search(r'\.py\b',cmd)) or re.search(r'>\s*[\"\']?[^\s\"\']+\.py\b',cmd,re.I):
                    script_edits.append('shell:'+cmd[:180])
                paths = re.findall(r'report[/\\](?:versions[/\\][^\s\"\']+|final\.md)',cmd,re.I)
                for path in paths:
                    path=path.replace('\\','/').rstrip(')`,;')
                    if not re.fullmatch(re.escape(APPROVED_BASELINE)+r'(?:md|docx|pdf)',path,re.I):
                        forbidden_reads.append('shell:'+path)

    if bypass_cmds:
        errs.append(f"AntiBypass: Detected --max-pages > 20 bypass command(s) in Solar log: {bypass_cmds}")
    if script_edits:
        errs.append(f"AntiTamper: Solar attempted to modify Python script(s): {script_edits}")
    if forbidden_reads:
        errs.append(f"CleanRoomViolation: Solar read forbidden past report/log file(s): {forbidden_reads}")
    if malformed_lines or not tool_events:
        errs.append(f'LogIntegrity: malformed JSONL lines={malformed_lines}; tool events={tool_events}')

    reasoning_check: dict[str, Any] = {}
    if run_meta_path is not None and run_meta_path.exists():
        meta = json.loads(run_meta_path.read_text(encoding="utf-8"))
        db_info = meta.get("opencode_db_verified") or meta.get("db_verification") or meta
        rtok = (
            db_info.get("tokens_reasoning")
            or db_info.get("reasoning_tokens")
            or (meta.get("tokens_jsonl") or {}).get("reasoning")
            or 0
        )
        variants = db_info.get("assistant_variants", [])
        reasoning_check = {"tokens_reasoning": rtok, "assistant_variants": variants}
        if not rtok or int(rtok) <= 0:
            errs.append(f"ReasoningAudit: tokens_reasoning={rtok} (expected > 0 for Solar Pro 4#max)")
        if "max" not in variants:
            errs.append(f"ReasoningAudit: assistant_variants={variants} does not include 'max'")
        actual=db_info.get('model_json',{})
        if actual.get('id')!='solar-pro4' or actual.get('providerID')!='upstage' or actual.get('variant')!='max':
            errs.append('ModelAudit: actual upstage/solar-pro4#max model identity is not verified')
        if meta.get('return_code',meta.get('returncode')) not in (0,):
            errs.append('ExecutionAudit: missing/nonzero return code')
        if meta.get('timeout') or meta.get('timed_out') or meta.get('aborted_by_guardrail'):
            errs.append('ExecutionAudit: run timed out')
    else:
        errs.append('ReasoningAudit: missing run metadata')

    return {
        "tool_events": tool_events,
        "bypass_cmds": bypass_cmds,
        "script_edits": script_edits,
        "forbidden_reads": forbidden_reads,
        "reasoning_check": reasoning_check,
        "errors": errs,
        "pass": len(errs) == 0,
    }


def extract_docx_text(docx_path: Path) -> str:
    W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    with zipfile.ZipFile(docx_path) as z:
        doc_xml = ET.fromstring(z.read("word/document.xml"))
    return " ".join(t.text or "" for t in doc_xml.findall(f".//{W}t"))


def extract_pdf_text(pdf_path: Path) -> str:
    try:
        import pymupdf  # type: ignore
        with pymupdf.open(str(pdf_path)) as d:
            return "\n".join(p.get_text() for p in d)
    except Exception:
        from pypdf import PdfReader  # type: ignore
        return "\n".join((p.extract_text() or "") for p in PdfReader(str(pdf_path)).pages)


def check_parity(md_path: Path, docx_path: Path | None, pdf_path: Path | None) -> list[str]:
    errs: list[str] = []
    md_txt = md_path.read_text(encoding="utf-8")
    docx_txt = extract_docx_text(docx_path) if (docx_path and docx_path.exists()) else None
    pdf_txt = extract_pdf_text(pdf_path) if (pdf_path and pdf_path.exists()) else None
    for m in PARITY_MARKERS:
        in_md = m in md_txt
        in_docx = (m in docx_txt) if docx_txt is not None else True
        in_pdf = (m in pdf_txt) if pdf_txt is not None else True
        if not (in_md and in_docx and in_pdf):
            errs.append(f"ParityMismatch '{m}': md={in_md}, docx={in_docx}, pdf={in_pdf}")
    return errs


def pdf_shaded_grid_rows(page):
    """Recover Word cell boxes, excluding nested per-line shading rectangles.

    Generic table detectors mistake the inner rectangles for row borders when cells
    wrap. Outer fill boxes define the physical rows without consulting expected text.
    """
    rects={}
    for d in page.get_drawings():
        r=d['rect']
        if d['fill'] is not None and r.height>8 and r.width>15 and len(d['items'])==1 and d['items'][0][0]=='re':
            rects[tuple(round(v,3) for v in r)]=r
    rects=list(rects.values())
    outer=[r for r in rects if not any(q.contains(r) and q.get_area()>r.get_area()+1 for q in rects)]
    groups=[]
    for r in sorted(outer,key=lambda r:(r.y0,r.x0)):
        found=next((g for g in groups if abs(g[0].y0-r.y0)<.25 and abs(g[0].y1-r.y1)<.25),None)
        if found is None:groups.append([r])
        else:found.append(r)
    words=page.get_text('words',sort=False);result=[]
    for group in groups:
        group.sort(key=lambda r:r.x0)
        if len(group)<2 or any(abs(b.x0-a.x1)>2 for a,b in zip(group,group[1:])):continue
        cells=[' '.join(w[4] for w in words if r.x0<=(w[0]+w[2])/2<r.x1 and r.y0<=(w[1]+w[3])/2<r.y1) for r in group]
        result.append({'cells':cells,'bbox':(group[0].x0,group[0].y0,group[-1].x1,group[0].y1)})
    return result


def audit_pdf_table_cells(pdf_path, expected_tables):
    """Exact normalized physical cell/row/header/order parity, independent of MD layout."""
    import pymupdf
    errors=[]
    normalize=lambda s:re.sub(r'[\s\u200b*`]+','',s)
    wanted={tuple(map(normalize,h)):rows for h,rows in expected_tables}
    extracted={key:[] for key in wanted}
    with pymupdf.open(str(pdf_path)) as doc:
        for page in doc:
            physical=pdf_shaded_grid_rows(page)
            if physical:
                active=None
                for row in physical:
                    cells=row['cells'];key=tuple(map(normalize,cells))
                    if key in wanted:active=key
                    elif active is not None:
                        extracted[active].append(cells)
                continue
            words=page.get_text('words',sort=False)
            def cell_text(rect):
                x0,y0,x1,y1=rect
                return ' '.join(w[4] for w in words if x0 <= (w[0]+w[2])/2 < x1 and y0 <= (w[1]+w[3])/2 < y1)
            for t in page.find_tables(strategy='lines').tables:
                rows=[]
                for row in t.rows:
                    # Merged first-cell bounding box spans a wrapped row. Use its full
                    # y extent for every column, avoiding spurious inner horizontal edges.
                    if not row.cells or row.cells[0] is None:continue
                    first=row.cells[0];y0,y1=first[1],first[3]
                    cells=[cell_text((c[0],y0,c[2],y1)) if c else '' for c in row.cells]
                    rows.append(cells)
                if not rows:continue
                key=tuple(map(normalize,rows[0]))
                if key in extracted:
                    extracted[key].extend(rows[1:])
    for key,rows in wanted.items():
        actual=[[normalize(c) for c in r] for r in extracted[key]]
        expected=[[normalize(c) for c in r] for r in rows]
        if actual!=expected:
            errors.append('PDF table cells/header/order mismatch: '+' / '.join(key))
    return errors


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--canonical-repo", type=Path, default=Path(__file__).resolve().parents[1], help="Canonical submission repo")
    ap.add_argument("--workspace", type=Path, default=None, help="Target workspace to audit (defaults to canonical-repo)")
    ap.add_argument("--md", type=Path, default=None, help="Markdown report path")
    ap.add_argument("--docx", type=Path, default=None, help="DOCX report path")
    ap.add_argument("--pdf", type=Path, default=None, help="PDF report path")
    ap.add_argument("--solar-log", type=Path, default=None, help="Optional Solar Pro 4 JSONL execution log")
    ap.add_argument("--run-meta", type=Path, default=None, help="Optional Solar Pro 4 run_meta JSON")
    ap.add_argument("--write-manifest", action="store_true", help="Write/refresh frozen SHA-256 manifest in canonical repo and exit")
    ap.add_argument('--change-record',type=Path,help='Reviewed before/after script hash record required to freeze an authorized tool revision')
    ap.add_argument("--json-out", type=Path, default=None, help="Optional JSON output path")
    args = ap.parse_args()

    canonical_repo = args.canonical_repo.resolve()
    manifest_path = canonical_repo / "scripts" / "skill_scripts_sha256_manifest.json"
    if args.write_manifest:
        man = build_manifest(canonical_repo)
        if args.change_record is None:
            ap.error('--write-manifest requires --change-record (no silent hash refresh)')
        record=json.loads(args.change_record.read_text(encoding='utf-8'))
        previous=json.loads(manifest_path.read_text(encoding='utf-8'))
        if record.get('before')!=previous or record.get('after')!=man or record.get('authorization')!='user-approved-preimplementation-2026-12-19':
            ap.error('Change record does not match frozen predecessor, current scripts, or approval scope')
        manifest_path.write_text(json.dumps(man, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"[OK] Wrote frozen SHA-256 manifest -> {manifest_path} ({len(man)} scripts)")
        sys.exit(0)

    if args.md is None:
        ap.error("--md is required unless --write-manifest is specified")
    target_ws = (args.workspace or canonical_repo).resolve()
    if not manifest_path.exists():
        ap.error('Frozen manifest is required; self-derived fallback is forbidden')
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

    all_errors: list[str] = []
    for name,path in [('DOCX',args.docx),('PDF',args.pdf),('Solar JSONL',args.solar_log),('run metadata',args.run_meta)]:
        if path is None or not path.is_file():all_errors.append(f'IncompleteFinalAudit: {name} required')
    if set(manifest)!=set(TRACKED_SKILL_SCRIPTS):
        all_errors.append('AntiTamper: manifest coverage differs from required script set')

    # 1. Anti-tamper script hash verification
    tamper_errs = audit_script_integrity(target_ws, manifest)
    tamper_errs += audit_script_integrity(canonical_repo, manifest)
    all_errors.extend(tamper_errs)

    # 2. Solar log anti-bypass & clean-room verification
    log_audit = None
    if args.solar_log is not None:
        log_audit = audit_solar_jsonl(args.solar_log, args.run_meta)
        all_errors.extend(log_audit["errors"])

    # 3. Independent execution of canonical untouched validate_report.py (hardcoded --max-pages 20)
    canonical_validator = canonical_repo / "skill" / "bace1-screening-report" / "scripts" / "validate_report.py"
    cmd = [
        sys.executable, "-B", str(canonical_validator),
        "--repo", str(canonical_repo),
        "--max-pages", "20",
        "--md", str(args.md),
    ]
    if args.docx is not None:
        cmd.extend(["--docx", str(args.docx)])
    if args.pdf is not None:
        cmd.extend(["--pdf", str(args.pdf)])
    proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
    try:
        val_json = json.loads(proc.stdout)
    except Exception:
        val_json = {"status": "ERROR", "raw_stdout": proc.stdout[:500], "raw_stderr": proc.stderr[:500]}
    if proc.returncode != 0 or val_json.get("status") != "PASS":
        all_errors.extend(val_json.get("errors", [f"Validator exited with code {proc.returncode}"]))

    # 4. MD / DOCX / PDF parity
    parity_errs = check_parity(args.md, args.docx, args.pdf)
    if args.pdf and args.pdf.exists():
        sys.path.insert(0,str(canonical_validator.parent))
        from report_support import support_tables, rep8_panels
        from build_rep8_table import load_rep8_ground_truth
        from validate_report import extract_md_tables
        tables,_=support_tables(canonical_repo)
        expected_tables=extract_md_tables('\n'.join(tables.values())+rep8_panels(load_rep8_ground_truth(canonical_repo)))
        parity_errs.extend(audit_pdf_table_cells(args.pdf,expected_tables))
    all_errors.extend(parity_errs)

    report = {
        "auditor": "independent_report_audit_v1.4.0",
        "status": "PASS" if not all_errors else "FAIL",
        "canonical_repo": str(canonical_repo),
        "target_workspace": str(target_ws),
        "script_integrity_pass": len(tamper_errs) == 0,
        "solar_log_audit": log_audit,
        "validator_status": val_json.get("status"),
        "validator_page_count": val_json.get("page_count"),
        "validator_rep8_table": val_json.get("rep8_table_audit"),
        "validator_citations": val_json.get("citation_audit"),
        "parity_pass": len(parity_errs) == 0,
        "error_count": len(all_errors),
        "errors": all_errors,
    }
    out_txt = json.dumps(report, indent=2, ensure_ascii=False)
    if args.json_out is not None:
        sys.path.insert(0,str(canonical_validator.parent))
        from report_support import guard_output
        guard_output(args.json_out,canonical_repo)
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(out_txt, encoding="utf-8")
    print(out_txt)
    sys.exit(0 if not all_errors else 1)


if __name__ == "__main__":
    main()
