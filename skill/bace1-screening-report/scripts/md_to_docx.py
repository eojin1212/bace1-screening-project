#!/usr/bin/env python
"""Render academic Markdown report (report/final.md) to 11pt A4 DOCX (and optional PDF).

Enforces:
  - Body text: 11.0 pt 맑은 고딕 (explicitly set on Normal, List Bullet, List Number, and runs)
  - A4 page (21.0 x 29.7 cm), balanced margins (top/bottom 1.8 cm, left/right 2.0 cm)
  - Clean academic tables (navy header, subtle alternating row tint, repeating header row)
  - High-DPI figures with explicit {width=cm} scaling and automatic max-height cap
  - Optional PDF export via Microsoft Word COM (Windows) or LibreOffice soffice (Linux/macOS)

Usage:
  python md_to_docx.py report/final.md report/final.docx [--pdf report/final.pdf]
"""
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
import math
import unicodedata
from pathlib import Path

from docx import Document
from docx.enum.table import WD_ALIGN_VERTICAL, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor
from PIL import Image
from report_support import guard_output

FONT = "맑은 고딕"
BODY_PT = 11.0
TABLE_PT = 8.4
CAPTION_PT = 8.8
MAX_IMG_WIDTH_CM = 17.2
MAX_IMG_HEIGHT_CM = 13.0
MAX_PORTRAIT_HEIGHT_CM = 17.8

NAVY = RGBColor(0x16, 0x2B, 0x48)
TEAL = RGBColor(0x00, 0x6D, 0x70)
SLATE = RGBColor(0x33, 0x41, 0x55)
MUTED = RGBColor(0x47, 0x55, 0x69)

IMG_RE = re.compile(r"^`?!\[(.*)\]\(([^)\s]+)\)(?:\{width=([\d.]+)(?:cm)?\})?`?\s*$")


def set_font(style_or_run, name: str = FONT, size_pt: float | None = None) -> None:
    style_or_run.font.name = name
    if size_pt is not None:
        style_or_run.font.size = Pt(size_pt)
    el = style_or_run.element if hasattr(style_or_run, "element") else style_or_run._element
    rpr = el.get_or_add_rPr()
    rfonts = rpr.find(qn("w:rFonts"))
    if rfonts is None:
        rfonts = OxmlElement("w:rFonts")
        rpr.append(rfonts)
    for attr in ("w:ascii", "w:hAnsi", "w:eastAsia", "w:cs"):
        rfonts.set(qn(attr), name)


def add_page_number_footer(sec) -> None:
    footer = sec.footer
    p = footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(0)
    p.paragraph_format.space_after = Pt(0)
    for txt in ("- ", None, " / ", "NUMPAGES", " -"):
        if txt is None or txt == "NUMPAGES":
            fld = OxmlElement("w:fldSimple")
            fld.set(qn("w:instr"), "PAGE" if txt is None else "NUMPAGES")
            r = OxmlElement("w:r")
            rpr = OxmlElement("w:rPr")
            sz = OxmlElement("w:sz")
            sz.set(qn("w:val"), "18")
            rpr.append(sz)
            r.append(rpr)
            fld.append(r)
            p._p.append(fld)
        else:
            run = p.add_run(txt)
            set_font(run, FONT, 9.0)
            run.font.color.rgb = MUTED


def setup_document(doc: Document) -> None:
    sec = doc.sections[0]
    sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
    sec.left_margin = sec.right_margin = Cm(1.75)
    sec.top_margin = sec.bottom_margin = Cm(1.45)
    sec.footer_distance = Cm(0.80)
    add_page_number_footer(sec)

    normal = doc.styles["Normal"]
    set_font(normal, FONT, BODY_PT)
    normal.font.color.rgb = RGBColor(0x11, 0x18, 0x27)
    normal.paragraph_format.space_after = Pt(2.4)
    normal.paragraph_format.line_spacing = 1.08
    normal.paragraph_format.widow_control = True

    for st_name, sz, col, sb, sa in [
        ("Title", 17.0, NAVY, 0, 4.0),
        ("Heading 1", 13.0, TEAL, 8.0, 2.5),
        ("Heading 2", 11.5, NAVY, 5.0, 1.8),
        ("Heading 3", 11.0, SLATE, 3.5, 1.2),
    ]:
        st = doc.styles[st_name]
        set_font(st, FONT, sz)
        st.font.bold = True
        st.font.color.rgb = col
        st.paragraph_format.space_before = Pt(sb)
        st.paragraph_format.space_after = Pt(sa)
        st.paragraph_format.keep_with_next = True
        st.paragraph_format.keep_together = True
        st.paragraph_format.widow_control = True

    for lst in ("List Bullet", "List Number"):
        st = doc.styles[lst]
        set_font(st, FONT, BODY_PT)
        st.paragraph_format.space_after = Pt(1.8)
        st.paragraph_format.line_spacing = 1.08
        st.paragraph_format.widow_control = True


def _emit_code_and_plain(par, text: str, size_pt: float, color, bold: bool, italic: bool) -> None:
    for seg in re.split(r"(`[^`]+`)", text):
        if not seg:
            continue
        if seg.startswith("`") and seg.endswith("`"):
            run = par.add_run(seg[1:-1])
            set_font(run, "Consolas", max(8.5, size_pt - 1.0))
            run._element.get_or_add_rPr().find(qn("w:rFonts")).set(qn("w:eastAsia"), FONT)
            run.bold = bold
            run.italic = italic
        else:
            run = par.add_run(seg)
            set_font(run, FONT, size_pt)
            run.bold = bold
            run.italic = italic
        if color is not None:
            run.font.color.rgb = color


def add_inline_runs(par, text: str, size_pt: float = BODY_PT, color=None, force_bold: bool = False) -> None:
    # Support **bold** (including nested `code`), *italic*, and `code` cleanly without raw Markdown tokens
    token_re = re.compile(r"(\*\*[^*]+\*\*|\*(?!\s)[^*]+(?<!\s)\*|`[^`]+`)")
    for part in token_re.split(text):
        if not part:
            continue
        if part.startswith("**") and part.endswith("**"):
            _emit_code_and_plain(par, part[2:-2], size_pt, color, bold=True, italic=False)
        elif part.startswith("*") and part.endswith("*") and len(part) >= 3:
            _emit_code_and_plain(par, part[1:-1], size_pt, color, bold=force_bold, italic=True)
        elif part.startswith("`") and part.endswith("`"):
            _emit_code_and_plain(par, part, size_pt, color, bold=force_bold, italic=False)
        else:
            _emit_code_and_plain(par, part, size_pt, color, bold=force_bold, italic=False)


def shade_cell(cell, hex_fill: str) -> None:
    tcpr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), hex_fill)
    tcpr.append(shd)


def set_cell_margins(cell, top=55, bottom=55, left=85, right=85) -> None:
    tcpr = cell._tc.get_or_add_tcPr()
    tcMar = OxmlElement("w:tcMar")
    for side, val in (("top", top), ("bottom", bottom), ("left", left), ("right", right)):
        node = OxmlElement(f"w:{side}")
        node.set(qn("w:w"), str(val))
        node.set(qn("w:type"), "dxa")
        tcMar.append(node)
    tcpr.append(tcMar)


def set_table_borders(table) -> None:
    tblPr = table._tbl.tblPr
    borders = OxmlElement("w:tblBorders")
    for edge, sz, col in [
        ("top", "8", "162B48"), ("bottom", "8", "162B48"),
        ("insideH", "4", "CBD5E1"), ("left", "0", "FFFFFF"),
        ("right", "0", "FFFFFF"), ("insideV", "0", "FFFFFF"),
    ]:
        el = OxmlElement(f"w:{edge}")
        el.set(qn("w:val"), "none" if sz == "0" else "single")
        el.set(qn("w:sz"), sz)
        el.set(qn("w:space"), "0")
        el.set(qn("w:color"), col)
        borders.append(el)
    tblPr.append(borders)


def parse_md_table(lines: list[str]) -> tuple[list[str], list[list[str]]]:
    def split_row(ln: str) -> list[str]:
        s = ln.strip().strip("|")
        return [c.strip() for c in s.split("|")]
    header = split_row(lines[0])
    body = [split_row(ln) for ln in lines[2:] if ln.strip() and "|" in ln]
    return header, body


def render_table(doc: Document, lines: list[str]) -> None:
    header, body = parse_md_table(lines)
    ncols = len(header)
    tbl = doc.add_table(rows=1 + len(body), cols=ncols)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_table_borders(tbl)

    # Balanced column widths for special tables so IDs, decimals, and short codes never wrap awkwardly
    col_widths_cm: list[float] | None = None
    if header and header[0] == "후보 ID":
        if ncols == 4:
            col_widths_cm = [3.0, 6.4, 5.0, 3.1]
        elif ncols == 5:
            col_widths_cm = [3.0, 3.8, 3.8, 3.45, 3.45]
        elif ncols == 7 and "GNN 평균" in header:
            col_widths_cm = [3.0, 2.8, 1.7, 2.5, 2.5, 2.5, 2.5]
        if col_widths_cm is not None:
            scale = 17.5 / sum(col_widths_cm)
            col_widths_cm = [x * scale for x in col_widths_cm]
            tbl.autofit = False
    elif ncols == 3 and any("경로" in h for h in header):
        col_widths_cm = [1.8, 10.6, 5.0]
        tbl.autofit = False
    elif ncols == 7 and any("후보 ID" in h or "ID" == h.strip() for h in header) and any("CNN" in h for h in header):
        # Total usable A4 width = 21.0 - 2*1.75 = 17.5 cm
        col_widths_cm = [2.45, 2.55, 3.65, 2.70, 2.25, 1.35, 2.55]
        tbl.autofit = False

    # Keep compact panels together, but let taller tables flow by intact rows.
    # The capped estimate avoids chaining a long table into excessive whitespace.
    widths=col_widths_cm or [17.5/ncols]*ncols
    def row_height(row):
        lines=[]
        for value,width in zip(row,widths):
            text=re.sub(r'[*`]', '', value)
            units=sum(1.0 if unicodedata.east_asian_width(c) in 'WF' else .55 for c in text)
            capacity=max(1,(width*72/2.54-6)/TABLE_PT)
            lines.append(max(1,math.ceil(units/capacity)))
        return max(lines)*max(TABLE_PT*1.04,14.3)+3
    keep_panel=sum(row_height(r) for r in [header,*body])<=230

    # Repeating header row + prevent row split across pages
    trPr = tbl.rows[0]._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:tblHeader"))
    trPr.append(OxmlElement("w:cantSplit"))

    for ci, htxt in enumerate(header):
        cell = tbl.rows[0].cells[ci]
        if col_widths_cm is not None:
            cell.width = Cm(col_widths_cm[ci])
        cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
        shade_cell(cell, "162B48")
        set_cell_margins(cell, top=46, bottom=46, left=55, right=55)
        p = cell.paragraphs[0]
        p.paragraph_format.space_after = Pt(0)
        p.paragraph_format.line_spacing = 1.04
        p.paragraph_format.keep_with_next = True
        add_inline_runs(p, htxt, size_pt=TABLE_PT, color=RGBColor(0xFF, 0xFF, 0xFF), force_bold=True)

    for ri, row in enumerate(body):
        bg = "F8FAFC" if ri % 2 == 1 else "FFFFFF"
        row_trPr = tbl.rows[ri + 1]._tr.get_or_add_trPr()
        row_trPr.append(OxmlElement("w:cantSplit"))
        for ci in range(ncols):
            val = row[ci] if ci < len(row) else ""
            # Allow clean wrapping inside long file paths without breaking narrow sibling columns
            if col_widths_cm is not None and ci == 1 and "/" in val and any("경로" in h for h in header):
                val = val.replace("/", "/\u200b")
            cell = tbl.rows[ri + 1].cells[ci]
            if col_widths_cm is not None:
                cell.width = Cm(col_widths_cm[ci])
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
            shade_cell(cell, bg)
            set_cell_margins(cell, top=22, bottom=22, left=52, right=52)
            p = cell.paragraphs[0]
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.line_spacing = 1.03
            p.paragraph_format.keep_with_next = keep_panel and ri < len(body)-1
            add_inline_runs(p, val, size_pt=TABLE_PT)

    sp = doc.add_paragraph()
    sp.paragraph_format.space_before = Pt(0)
    sp.paragraph_format.space_after = Pt(2)
    sp.paragraph_format.line_spacing = Pt(3)


def resolve_image_path(img_ref: str, md_dir: Path, repo_root: Path) -> Path:
    cands = [md_dir / img_ref, repo_root / img_ref]
    for c in cands:
        if c.exists():
            return c
    raise FileNotFoundError(f"Image not found: {img_ref} (searched {md_dir} and {repo_root})")


def render_image(doc: Document, caption: str, img_ref: str, width_hint: str | None, md_dir: Path, repo_root: Path) -> None:
    img_path = resolve_image_path(img_ref, md_dir, repo_root)
    with Image.open(img_path) as im:
        w_px, h_px = im.size
    ar = h_px / max(1, w_px)
    # Keep internal figure text genuinely legible across all aspect ratios:
    # - Wide landscape figures (ar < 0.85): >= 14.8 cm wide (up to 17.2 cm)
    # - Square-ish multi-panel plates (0.85 <= ar <= 1.25): >= 13.0 cm wide, max_h 13.8 cm
    # - Tall 4-panel portrait plate (ar > 1.25): allow up to 19.2 cm height (~11.5 cm width)
    full_page = bool(re.search(r"fig_0[78]_", img_path.name))
    if full_page:
        section = doc.sections[-1]
        max_h = (section.page_height-section.top_margin-section.bottom_margin)/360000 - 1.5
        min_w = 16.0
    elif ar > 1.25:
        max_h = MAX_PORTRAIT_HEIGHT_CM
        min_w = 11.0
    elif ar >= 0.85:
        max_h = 11.5
        min_w = 12.2
    else:
        max_h = MAX_IMG_HEIGHT_CM
        min_w = 14.8
    req_w = float(width_hint) if width_hint else 16.0
    w_cm = min(max(req_w, min_w), MAX_IMG_WIDTH_CM)
    h_cm = w_cm * ar
    if h_cm > max_h:
        w_cm = w_cm * (max_h / h_cm)

    p_img = doc.add_paragraph()
    if full_page:
        p_img.paragraph_format.page_break_before = True
    p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_img.paragraph_format.space_before = Pt(2)
    p_img.paragraph_format.space_after = Pt(1)
    p_img.paragraph_format.keep_with_next = True
    p_img.add_run().add_picture(str(img_path), width=Cm(w_cm))

    if caption:
        p_cap = doc.add_paragraph()
        p_cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p_cap.paragraph_format.space_after = Pt(3.5)
        add_inline_runs(p_cap, caption, size_pt=CAPTION_PT, color=MUTED)


def convert_docx_to_pdf(docx_path: Path, pdf_path: Path) -> str:
    guard_output(pdf_path, Path.cwd())
    docx_abs = docx_path.resolve()
    pdf_abs = pdf_path.resolve()
    pdf_abs.parent.mkdir(parents=True, exist_ok=True)

    # 1. Windows Microsoft Word COM automation
    if sys.platform == "win32":
        ps = (
            "$w = New-Object -ComObject Word.Application; "
            "$w.Visible = $false; "
            f"try {{ $d = $w.Documents.Open('{str(docx_abs)}'); "
            f"$d.ExportAsFixedFormat('{str(pdf_abs)}',17); $d.Close($false) }} finally {{ $w.Quit() }}"
        )
        proc = subprocess.run(["powershell", "-NoProfile", "-Command", ps], capture_output=True, text=True, timeout=180)
        if proc.returncode == 0 and pdf_abs.exists() and pdf_abs.stat().st_size > 0:
            return "msword_com"

    # 2. Cross-platform LibreOffice headless
    soffice = shutil.which("soffice") or shutil.which("libreoffice")
    if soffice:
        proc = subprocess.run(
            [soffice, "--headless", "--convert-to", "pdf", "--outdir", str(pdf_abs.parent), str(docx_abs)],
            capture_output=True, text=True, timeout=180,
        )
        gen = pdf_abs.parent / (docx_abs.stem + ".pdf")
        if proc.returncode == 0 and gen.exists():
            if gen != pdf_abs:
                gen.replace(pdf_abs)
            return "libreoffice"

    raise RuntimeError("PDF conversion failed: neither Microsoft Word COM nor LibreOffice soffice succeeded.")


def md_to_docx(md_path: Path, docx_path: Path, repo_root: Path) -> None:
    guard_output(docx_path, repo_root)
    lines = md_path.read_text(encoding="utf-8").splitlines()
    doc = Document()
    setup_document(doc)

    i = 0
    n = len(lines)
    after_full_page = False
    in_references = False
    while i < n:
        ln = lines[i]
        s = ln.strip()
        if not s:
            i += 1
            continue
        if s.startswith('<!--') and s != '<!-- pagebreak -->':
            i += 1
            continue
        if re.match(r'^#{1,4}\s',s) and re.search(r'참고문헌|References',s,re.I):
            in_references=True
        if after_full_page and not (s.startswith('![') and re.search(r'fig_0[78]_', s)):
            doc.add_page_break()
        after_full_page = False
        if s == "<!-- pagebreak -->":
            # Ignore trailing pagebreak at end of document so no blank last page is produced
            if any(x.strip() and x.strip() != "<!-- pagebreak -->" for x in lines[i + 1 :]):
                p = doc.add_paragraph()
                p.add_run().add_break(WD_BREAK.PAGE)
            i += 1
            continue
        if s == "---":
            i += 1
            continue
        if s.startswith("# "):
            p = doc.add_paragraph(style="Title")
            p.paragraph_format.keep_with_next = True
            p.paragraph_format.keep_together = True
            add_inline_runs(p, s[2:].strip(), size_pt=17.5, color=NAVY, force_bold=True)
            i += 1
            continue
        if s.startswith("## "):
            p = doc.add_paragraph(style="Heading 1")
            p.paragraph_format.keep_with_next = True
            p.paragraph_format.keep_together = True
            add_inline_runs(p, s[3:].strip(), size_pt=13.0, color=TEAL, force_bold=True)
            i += 1
            continue
        if s.startswith("### "):
            p = doc.add_paragraph(style="Heading 2")
            p.paragraph_format.keep_with_next = True
            p.paragraph_format.keep_together = True
            add_inline_runs(p, s[4:].strip(), size_pt=11.5, color=NAVY, force_bold=True)
            if re.search(r'참고문헌|References', s, re.I):
                in_references = True
            i += 1
            continue
        if s.startswith("#### "):
            p = doc.add_paragraph(style="Heading 3")
            p.paragraph_format.keep_with_next = True
            p.paragraph_format.keep_together = True
            add_inline_runs(p, s[5:].strip(), size_pt=11.0, color=SLATE, force_bold=True)
            i += 1
            continue

        m_img = IMG_RE.match(s)
        if m_img:
            render_image(doc, m_img.group(1), m_img.group(2), m_img.group(3), md_path.parent, repo_root)
            after_full_page = bool(re.search(r'fig_0[78]_', m_img.group(2)))
            i += 1
            continue

        # Markdown pipe table
        if "|" in s and i + 1 < n and re.match(r"^\s*\|?[\s:|-]+\|[\s:|-]*$", lines[i + 1]):
            t_lines = [lines[i], lines[i + 1]]
            i += 2
            while i < n and lines[i].strip() and "|" in lines[i]:
                t_lines.append(lines[i])
                i += 1
            render_table(doc, t_lines)
            continue

        # Blockquote (callout box)
        if s.startswith("> "):
            q_parts = []
            while i < n and lines[i].strip().startswith(">"):
                q_parts.append(lines[i].strip().lstrip(">").strip())
                i += 1
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Cm(0.6)
            p.paragraph_format.space_after = Pt(4.5)
            add_inline_runs(p, " ".join(q_parts), size_pt=BODY_PT, color=SLATE)
            continue

        # Bullet list
        if s.startswith("- ") or s.startswith("* "):
            p = doc.add_paragraph(style="List Bullet")
            add_inline_runs(p, s[2:].strip(), size_pt=BODY_PT)
            i += 1
            continue

        # Numbered list
        m_num = re.match(r"^\d+\.\s+(.*)$", s)
        if m_num and not in_references:
            p = doc.add_paragraph(style="List Number")
            add_inline_runs(p, m_num.group(1).strip(), size_pt=BODY_PT)
            i += 1
            continue

        # Regular paragraph (merge consecutive plain text lines)
        buf = [s]
        i += 1
        while i < n:
            nxt = lines[i].strip()
            if (
                not nxt
                or nxt.startswith(("#", "- ", "* ", "> ", "![", "|", "---", "<!--"))
                or re.match(r"^\d+\.\s+", nxt)
            ):
                break
            buf.append(nxt)
            i += 1
        p = doc.add_paragraph(style="Normal")
        joined = " ".join(buf)
        if re.match(r"^(?:\*\*)?표\s*\d+[A-C]?\.", joined):
            p.paragraph_format.keep_with_next = True
            p.paragraph_format.keep_together = True
            p.paragraph_format.space_before = Pt(5)
            p.paragraph_format.space_after = Pt(2)
        elif re.match(r"^(?:\*\*)?독자 확인 포인트", joined):
            p.paragraph_format.left_indent = Cm(0.35)
            p.paragraph_format.space_before = Pt(1.5)
            p.paragraph_format.space_after = Pt(4.0)
        add_inline_runs(p, joined, size_pt=BODY_PT)

    docx_path.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(docx_path))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("md", type=Path, help="Input Markdown report path")
    ap.add_argument("docx", type=Path, help="Output DOCX report path")
    ap.add_argument("--pdf", type=Path, default=None, help="Optional output PDF path")
    ap.add_argument("--repo", type=Path, default=Path.cwd(), help="Repository root for relative image lookup")
    args = ap.parse_args()

    md_to_docx(args.md, args.docx, args.repo.resolve())
    print(f"[OK] Rendered 11pt DOCX -> {args.docx} ({args.docx.stat().st_size:,} bytes)")
    if args.pdf is not None:
        engine = convert_docx_to_pdf(args.docx, args.pdf)
        print(f"[OK] Exported PDF ({engine}) -> {args.pdf} ({args.pdf.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
