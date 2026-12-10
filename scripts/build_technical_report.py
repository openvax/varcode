#!/usr/bin/env python3
"""Build the living Varcode Technical Report (PDF + DOCX).

Reads ``docs/technical-report.md`` (structured as Main -> Supplement -> Appendices)
and builds:

- ``docs/assets/technical-report/varcode-technical-report.pdf``
- ``docs/assets/technical-report/varcode-technical-report.docx``

This script never touches the frozen preprint snapshot in ``preprint/``;
rebuild the preprint independently via ``python preprint/build_preprint.py``.
"""

from __future__ import annotations

import re
import subprocess
import tempfile
from pathlib import Path

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor
from PIL import Image as PILImage
from reportlab.lib import colors
from reportlab.lib.enums import TA_JUSTIFY
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import inch
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    HRFlowable,
    KeepTogether,
    PageBreak,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)
from reportlab.platypus import (
    Image as RLImage,
)

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
REPORT_MD = DOCS / "technical-report.md"
OUT_REPORT_PDF = DOCS / "assets" / "technical-report" / "varcode-technical-report.pdf"
OUT_REPORT_DOCX = DOCS / "assets" / "technical-report" / "varcode-technical-report.docx"

TAG = "v14.7.4"
GH_DOCS = f"https://github.com/openvax/varcode/blob/{TAG}/docs/"
AUTHORS_META = "Alex Rubinsteyn, Timothy J. O'Donnell, Tavi Nathanson, Arun Ahuja, Julia Kodysh, B. Arman Aksoy, Joshua Kravitz, Lee-kai Wang, Eliza Chang, Jacqueline Buros Novik, Jeffrey Hammerbacher"
TITLE_META = "Varcode: Haplotype- and isoform-aware variant effect prediction for neoantigen discovery and comparative cancer genomics"
SUBTITLE_META = "Unified mutant-transcript modeling, polyploid and germline phasing, structural-variant and noncanonical-ORF translation, and empirical validation across human and canine cancer benchmarks"

SUPPLEMENT_MARKER = "<!-- PART: SUPPLEMENT -->"
APPENDICES_MARKER = "<!-- PART: APPENDICES -->"

# Classic academic preprint palette (monochrome ink + restrained academic blue accent)
NAVY = colors.HexColor("#111111")
ACCENT = colors.HexColor("#1B4F72")
INK = colors.HexColor("#141414")
MUTED = colors.HexColor("#525860")
CODE_INK = colors.HexColor("#26323D")
RULE = colors.HexColor("#D2D7DC")
RULE_DARK = colors.HexColor("#1C1C1C")
TINT = colors.HexColor("#F7F8FA")

SYS_FONT_DIR = Path("/System/Library/Fonts")

_FONTS_REGISTERED = False


def register_fonts() -> None:
    global _FONTS_REGISTERED
    if _FONTS_REGISTERED:
        return
    pal = str(SYS_FONT_DIR / "Palatino.ttc")
    pdfmetrics.registerFont(TTFont("Serif", pal, subfontIndex=0))
    pdfmetrics.registerFont(TTFont("Serif-Italic", pal, subfontIndex=1))
    pdfmetrics.registerFont(TTFont("Serif-Bold", pal, subfontIndex=2))
    pdfmetrics.registerFont(TTFont("Serif-BoldItalic", pal, subfontIndex=3))
    pdfmetrics.registerFontFamily(
        "Serif",
        normal="Serif",
        bold="Serif-Bold",
        italic="Serif-Italic",
        boldItalic="Serif-BoldItalic",
    )
    hn = str(SYS_FONT_DIR / "HelveticaNeue.ttc")
    pdfmetrics.registerFont(TTFont("Sans", hn, subfontIndex=0))
    pdfmetrics.registerFont(TTFont("Sans-Bold", hn, subfontIndex=1))
    pdfmetrics.registerFont(TTFont("Sans-Italic", hn, subfontIndex=2))
    pdfmetrics.registerFont(TTFont("Sans-BoldItalic", hn, subfontIndex=3))
    pdfmetrics.registerFont(TTFont("Sans-Medium", hn, subfontIndex=10))
    pdfmetrics.registerFontFamily(
        "Sans",
        normal="Sans",
        bold="Sans-Bold",
        italic="Sans-Italic",
        boldItalic="Sans-BoldItalic",
    )
    pdfmetrics.registerFont(TTFont("Mono", str(SYS_FONT_DIR / "Menlo.ttc"), subfontIndex=0))
    _FONTS_REGISTERED = True


def render_svg_to_png(svg_path: Path, png_path: Path, zoom: float = 3.0) -> tuple[int, int]:
    subprocess.run(
        ["rsvg-convert", "-z", str(zoom), "-o", str(png_path), str(svg_path)],
        check=True,
    )
    with PILImage.open(png_path) as im:
        return im.size


def resolve_url(href: str) -> str:
    if href.startswith(("http://", "https://", "mailto:")):
        return href
    return GH_DOCS + href.lstrip("./")


def escape_xml(s: str) -> str:
    return (
        s.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
    )


def md_inline_to_rl(text: str) -> str:
    """Convert inline markdown (**bold**, *italic*, `code`, [label](url)) to ReportLab XML."""
    text = text.replace(r"\*", "*")
    tokens: list[str] = []
    pos = 0
    pattern = re.compile(r"\[([^\]]+)\]\(([^)]+)\)|\*\*([^*]+)\*\*|\*([^*]+)\*|`([^`]+)`")
    for m in pattern.finditer(text):
        if m.start() > pos:
            tokens.append(escape_xml(text[pos : m.start()]))
        if m.group(1) is not None:
            label = escape_xml(m.group(1))
            url = escape_xml(resolve_url(m.group(2)))
            tokens.append(f'<a href="{url}" color="#1B4F72">{label}</a>')
        elif m.group(3) is not None:
            inner = re.sub(
                r"`([^`]+)`",
                lambda cm: f'<font face="Mono" size="8.0" color="#26323D">{escape_xml(cm.group(1))}</font>',
                escape_xml(m.group(3)),
            )
            tokens.append(f"<b>{inner}</b>")
        elif m.group(4) is not None:
            tokens.append(f"<i>{escape_xml(m.group(4))}</i>")
        elif m.group(5) is not None:
            tokens.append(f'<font face="Mono" size="8.0" color="#26323D">{escape_xml(m.group(5))}</font>')
        pos = m.end()
    if pos < len(text):
        tokens.append(escape_xml(text[pos:]))
    out = "".join(tokens)
    # Substitute glyphs absent from Palatino / HelveticaNeue using Menlo + native super/sub
    out = out.replace("→", '<font face="Mono" size="8.5">→</font>')
    out = out.replace("∈", '<font face="Mono" size="8.5">∈</font>')
    out = out.replace("∪", '<font face="Mono" size="8.5">∪</font>')
    out = out.replace("★", '<font face="Mono" size="8.5">★</font>')
    out = out.replace("⁺", "<super>+</super>")
    out = out.replace("⁻", "<super>−</super>")
    out = out.replace("³", "<super>3</super>")
    out = out.replace("⁵", "<super>5</super>")
    out = out.replace("₂", "<sub>2</sub>")
    out = out.replace("₀", "<sub>0</sub>")
    out = out.replace("₆", "<sub>6</sub>")
    out = out.replace("₁", "<sub>1</sub>")
    out = out.replace("₄", "<sub>4</sub>")
    return out


def make_styles() -> dict[str, ParagraphStyle]:
    return {
        "eyebrow": ParagraphStyle(
            "eyebrow",
            fontName="Sans-Bold",
            fontSize=7.6,
            leading=10,
            textColor=ACCENT,
            spaceAfter=5,
        ),
        "title": ParagraphStyle(
            "title",
            fontName="Sans-Bold",
            fontSize=17.2,
            leading=21.6,
            textColor=INK,
            spaceAfter=4.5,
        ),
        "subtitle": ParagraphStyle(
            "subtitle",
            fontName="Serif-Italic",
            fontSize=10.6,
            leading=14.2,
            textColor=MUTED,
            spaceAfter=7,
        ),
        "authors": ParagraphStyle(
            "authors",
            fontName="Sans-Bold",
            fontSize=9.6,
            leading=13.0,
            textColor=INK,
            spaceAfter=2.5,
        ),
        "affiliation": ParagraphStyle(
            "affiliation",
            fontName="Serif-Italic",
            fontSize=8.6,
            leading=11.8,
            textColor=MUTED,
            spaceAfter=5,
        ),
        "meta": ParagraphStyle(
            "meta",
            fontName="Sans",
            fontSize=8.1,
            leading=11.2,
            textColor=MUTED,
            spaceAfter=7,
        ),
        "h2": ParagraphStyle(
            "h2",
            fontName="Sans-Bold",
            fontSize=12.4,
            leading=16.0,
            textColor=INK,
            spaceBefore=1.5,
            spaceAfter=5,
            keepWithNext=True,
        ),
        "kicker": ParagraphStyle(
            "kicker",
            fontName="Sans-Medium",
            fontSize=7.4,
            leading=9.5,
            textColor=ACCENT,
            spaceBefore=13,
            spaceAfter=1.5,
            keepWithNext=True,
        ),
        "h3": ParagraphStyle(
            "h3",
            fontName="Sans-Bold",
            fontSize=9.8,
            leading=13.5,
            textColor=INK,
            spaceBefore=9,
            spaceAfter=3.5,
            keepWithNext=True,
        ),
        "abstract_heading": ParagraphStyle(
            "abstract_heading",
            fontName="Sans-Bold",
            fontSize=8.6,
            leading=11.5,
            textColor=ACCENT,
            spaceBefore=1,
            spaceAfter=4,
            keepWithNext=True,
        ),
        "abstract_body": ParagraphStyle(
            "abstract_body",
            fontName="Serif",
            fontSize=9.4,
            leading=13.4,
            textColor=INK,
            alignment=TA_JUSTIFY,
            spaceAfter=5.2,
        ),
        "body": ParagraphStyle(
            "body",
            fontName="Serif",
            fontSize=10.1,
            leading=14.0,
            textColor=INK,
            alignment=TA_JUSTIFY,
            spaceAfter=6.2,
        ),
        "bullet": ParagraphStyle(
            "bullet",
            fontName="Serif",
            fontSize=9.7,
            leading=13.5,
            textColor=INK,
            alignment=TA_JUSTIFY,
            leftIndent=14,
            firstLineIndent=-9,
            spaceAfter=4.0,
        ),
        "caption": ParagraphStyle(
            "caption",
            fontName="Serif",
            fontSize=8.8,
            leading=12.4,
            textColor=MUTED,
            alignment=TA_JUSTIFY,
            spaceBefore=4,
            spaceAfter=9,
        ),
        "table_caption": ParagraphStyle(
            "table_caption",
            fontName="Serif",
            fontSize=8.8,
            leading=12.4,
            textColor=MUTED,
            alignment=TA_JUSTIFY,
            spaceBefore=8,
            spaceAfter=4,
            keepWithNext=True,
        ),
        "ref_item": ParagraphStyle(
            "ref_item",
            fontName="Serif",
            fontSize=8.4,
            leading=11.8,
            textColor=INK,
            leftIndent=20,
            firstLineIndent=-20,
            spaceBefore=1.2,
            spaceAfter=2.6,
        ),
        "footnote": ParagraphStyle(
            "footnote",
            fontName="Serif-Italic",
            fontSize=8.6,
            leading=12.0,
            textColor=MUTED,
            spaceBefore=2,
            spaceAfter=7,
        ),
        "links": ParagraphStyle(
            "links",
            fontName="Serif",
            fontSize=8.9,
            leading=13.6,
            textColor=ACCENT,
            spaceBefore=3,
            spaceAfter=3,
        ),
        "th": ParagraphStyle(
            "th",
            fontName="Sans-Bold",
            fontSize=8.2,
            leading=11.0,
            textColor=INK,
        ),
        "td": ParagraphStyle(
            "td",
            fontName="Serif",
            fontSize=8.5,
            leading=11.6,
            textColor=INK,
        ),
        "methods_box": ParagraphStyle(
            "methods_box",
            fontName="Serif",
            fontSize=9.0,
            leading=13.2,
            textColor=INK,
            alignment=TA_JUSTIFY,
        ),
    }


def build_callout_box(text: str, styles: dict[str, ParagraphStyle], page_width: float) -> Table:
    tbl = Table([[Paragraph(md_inline_to_rl(text), styles["methods_box"])]], colWidths=[page_width])
    tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, -1), TINT),
                ("LINEBEFORE", (0, 0), (0, -1), 1.8, ACCENT),
                ("TOPPADDING", (0, 0), (-1, -1), 7),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 7),
                ("LEFTPADDING", (0, 0), (-1, -1), 10),
                ("RIGHTPADDING", (0, 0), (-1, -1), 10),
            ]
        )
    )
    return tbl


def make_page_callbacks(running_left: str, running_right: str):
    def draw_first_page(canvas, doc) -> None:
        canvas.saveState()
        canvas.setFont("Serif", 8.8)
        canvas.setFillColor(MUTED)
        canvas.drawCentredString(letter[0] / 2.0, 0.50 * inch, f"{doc.page}")
        canvas.restoreState()

    def draw_later_pages(canvas, doc) -> None:
        margin = 0.90 * inch
        canvas.saveState()
        y_hdr = letter[1] - 0.52 * inch
        canvas.setFont("Serif-Italic", 8.4)
        canvas.setFillColor(MUTED)
        canvas.drawString(margin, y_hdr, running_left)
        canvas.setFont("Sans", 7.6)
        canvas.drawRightString(letter[0] - margin, y_hdr, running_right)
        canvas.setStrokeColor(RULE)
        canvas.setLineWidth(0.4)
        canvas.line(margin, y_hdr - 4.5, letter[0] - margin, y_hdr - 4.5)
        canvas.setFont("Serif", 8.8)
        canvas.drawCentredString(letter[0] / 2.0, 0.50 * inch, f"{doc.page}")
        canvas.restoreState()

    return draw_first_page, draw_later_pages


def build_table(rows: list[list[str]], styles: dict[str, ParagraphStyle], page_width: float) -> Table:
    ncols = len(rows[0])
    h0 = rows[0][0]
    if ncols == 3 and h0 == "Period":
        col_widths = [page_width * 0.17, page_width * 0.19, page_width * 0.64]
    elif ncols == 3 and h0 == "Pipeline stage":
        col_widths = [page_width * 0.21, page_width * 0.30, page_width * 0.49]
    elif ncols == 3 and h0 == "Experimental regime":
        col_widths = [page_width * 0.23, page_width * 0.31, page_width * 0.46]
    elif ncols == 3 and h0 == "Tool":
        col_widths = [page_width * 0.22, page_width * 0.24, page_width * 0.54]
    elif ncols == 3:
        col_widths = [page_width * 0.25, page_width * 0.36, page_width * 0.39]
    elif ncols == 2:
        col_widths = [page_width * 0.28, page_width * 0.72]
    elif ncols == 4 and h0 == "Cohort":
        col_widths = [page_width * 0.26, page_width * 0.42, page_width * 0.17, page_width * 0.15]
    elif ncols == 4 and h0 == "Signature":
        col_widths = [page_width * 0.22, page_width * 0.18, page_width * 0.12, page_width * 0.48]
    elif ncols == 4:
        col_widths = [page_width * 0.40, page_width * 0.20, page_width * 0.20, page_width * 0.20]
    elif ncols == 5 and h0 == "Cohort":
        col_widths = [page_width * f for f in (0.17, 0.17, 0.15, 0.22, 0.29)]
    elif ncols == 6 and h0 == "Selection rules":
        col_widths = [page_width * f for f in (0.27, 0.10, 0.12, 0.15, 0.07, 0.29)]
    elif ncols == 8 and h0 == "Culture":
        col_widths = [page_width * f for f in (0.18, 0.10, 0.11, 0.145, 0.145, 0.11, 0.105, 0.105)]
    else:
        col_widths = [page_width / ncols] * ncols

    compact = h0 in {"Culture", "Cohort", "Signature"} and (ncols >= 5 or len(rows) > 10)
    pad_v = 3.0 if compact else (3.8 if h0 in {"Pipeline stage", "Selection rules", "Tool"} else 4.8)
    th_style = ParagraphStyle("th_sm", parent=styles["th"], fontSize=7.4, leading=9.8) if compact else styles["th"]
    td_style = ParagraphStyle("td_sm", parent=styles["td"], fontSize=7.5, leading=10.0) if compact else styles["td"]
    data = [[Paragraph(md_inline_to_rl(cell), th_style) for cell in rows[0]]]
    for r in rows[1:]:
        data.append([Paragraph(md_inline_to_rl(cell), td_style) for cell in r])

    ts = [
        ("BACKGROUND", (0, 0), (-1, -1), colors.white),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("TOPPADDING", (0, 0), (-1, -1), pad_v),
        ("BOTTOMPADDING", (0, 0), (-1, -1), pad_v),
        ("LEFTPADDING", (0, 0), (-1, -1), 4.5),
        ("RIGHTPADDING", (0, 0), (-1, -1), 4.5),
        ("LINEABOVE", (0, 0), (-1, 0), 1.0, RULE_DARK),
        ("LINEBELOW", (0, 0), (-1, 0), 0.55, RULE_DARK),
        ("LINEBELOW", (0, -1), (-1, -1), 1.0, RULE_DARK),
    ]
    for idx in range(1, len(data) - 1):
        ts.append(("LINEBELOW", (0, idx), (-1, idx), 0.25, colors.HexColor("#E6E9EC")))

    tbl = Table(data, colWidths=col_widths, repeatRows=1)
    tbl.setStyle(TableStyle(ts))
    return tbl


def split_parts(raw_md: str) -> tuple[str, str, str]:
    """Split docs/technical-report.md into (main_md, supplement_md, appendices_md)."""
    if SUPPLEMENT_MARKER not in raw_md or APPENDICES_MARKER not in raw_md:
        raise ValueError("docs/technical-report.md must contain SUPPLEMENT and APPENDICES markers")
    main_md, rest = raw_md.split(SUPPLEMENT_MARKER, 1)
    supp_md, app_md = rest.split(APPENDICES_MARKER, 1)
    return main_md.strip(), supp_md.strip(), app_md.strip()


def render_markdown_to_pdf(
    md_text: str,
    out_pdf: Path,
    png_map: dict[str, tuple[Path, int, int]],
    *,
    eyebrow: str,
    meta_line_html: str,
    running_left: str,
    running_right: str,
    doc_title: str = TITLE_META,
    standalone_supplement_header: bool = False,
) -> None:
    register_fonts()
    styles = make_styles()
    margin = 0.90 * inch
    page_w = letter[0] - 2 * margin

    lines = md_text.splitlines()
    story = []

    if standalone_supplement_header:
        story.append(Paragraph(escape_xml(eyebrow), styles["eyebrow"]))
        story.append(Paragraph(escape_xml(TITLE_META), styles["title"]))
        story.append(Paragraph(escape_xml(SUBTITLE_META), styles["subtitle"]))
        story.append(Paragraph("Alex Rubinsteyn¹˒²*, Timothy J. O'Donnell², Tavi Nathanson², Arun Ahuja², Julia Kodysh², B. Arman Aksoy², Joshua Kravitz², Lee-kai Wang², Eliza Chang², Jacqueline Buros Novik², Jeffrey Hammerbacher²", styles["authors"]))
        story.append(
            Paragraph(
                "¹Personalized Immunotherapy Research Lab (PIRL), Lineberger Comprehensive Cancer Center, "
                "University of North Carolina at Chapel Hill, Chapel Hill, NC, USA · "
                "²Hammer Lab, Department of Genetics and Genomic Sciences, Icahn School of Medicine at Mount Sinai, New York, NY, USA · "
                "*Correspondence: alex.rubinsteyn@unc.edu",
                styles["affiliation"],
            )
        )
        story.append(Paragraph(meta_line_html, styles["meta"]))
        story.append(HRFlowable(width="100%", thickness=0.6, color=RULE_DARK, spaceBefore=2, spaceAfter=10))

    i = 0
    seen_first_supp = standalone_supplement_header
    while i < len(lines):
        line = lines[i].strip()
        if not line or line.startswith("<!--"):
            i += 1
            continue

        # Cover title block (# Title, subtitle, authors, affiliation, web download bar)
        if line.startswith("# "):
            story.append(Paragraph(escape_xml(eyebrow), styles["eyebrow"]))
            story.append(Paragraph(escape_xml(line[2:].strip()), styles["title"]))
            i += 1
            while i < len(lines) and not lines[i].strip():
                i += 1
            if i < len(lines):
                story.append(Paragraph(escape_xml(lines[i].strip()), styles["subtitle"]))
                i += 1
            # Optional author + affiliation paragraphs directly below subtitle
            while i < len(lines) and not lines[i].strip():
                i += 1
            if i < len(lines) and lines[i].strip().startswith("**") and "Rubinsteyn" in lines[i]:
                author_txt = lines[i].strip().strip("*").replace(r"\*", "*")
                story.append(Paragraph(escape_xml(author_txt), styles["authors"]))
                i += 1
                while i < len(lines) and not lines[i].strip():
                    i += 1
            if i < len(lines) and lines[i].strip().startswith("*") and "University of North Carolina" in lines[i]:
                aff_txt = lines[i].strip()[1:-1].replace(r"\*", "*")
                story.append(Paragraph(escape_xml(aff_txt), styles["affiliation"]))
                i += 1
                while i < len(lines) and not lines[i].strip():
                    i += 1
            story.append(Paragraph(meta_line_html, styles["meta"]))
            story.append(HRFlowable(width="100%", thickness=0.6, color=RULE_DARK, spaceBefore=2, spaceAfter=10))
            # Skip web-only download bar line ("**December 2026** · [Download ...]...")
            if i < len(lines) and (
                lines[i].strip().startswith("**December 2026**")
                or lines[i].strip().startswith("**November 2026**")
            ):
                i += 1
            continue

        # Framed Abstract block
        if line == "### Abstract":
            i += 1
            abs_paras: list[Paragraph] = [Paragraph("ABSTRACT", styles["abstract_heading"])]
            while i < len(lines):
                nxt = lines[i].strip()
                if nxt.startswith("#"):
                    break
                if nxt:
                    abs_paras.append(Paragraph(md_inline_to_rl(nxt), styles["abstract_body"]))
                i += 1
            abs_tbl = Table([[abs_paras]], colWidths=[page_w])
            abs_tbl.setStyle(
                TableStyle(
                    [
                        ("BACKGROUND", (0, 0), (-1, -1), TINT),
                        ("LINEBEFORE", (0, 0), (0, -1), 1.8, ACCENT),
                        ("LINEABOVE", (0, 0), (-1, 0), 0.4, RULE),
                        ("LINEBELOW", (0, -1), (-1, -1), 0.4, RULE),
                        ("TOPPADDING", (0, 0), (-1, -1), 8),
                        ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
                        ("LEFTPADDING", (0, 0), (-1, -1), 11),
                        ("RIGHTPADDING", (0, 0), (-1, -1), 11),
                    ]
                )
            )
            story.append(abs_tbl)
            story.append(Spacer(1, 8))
            continue

        # Major section heading
        if line.startswith("## "):
            heading_text = line[3:].strip()
            i += 1
            while i < len(lines) and not lines[i].strip():
                i += 1
            kicker_text = None
            if (
                i < len(lines)
                and lines[i].strip().startswith("*")
                and lines[i].strip().endswith("*")
                and not lines[i].strip().startswith("**")
            ):
                kicker_text = re.sub(r"\s*/\s*", "   /   ", lines[i].strip().strip("*"))
                i += 1
            if kicker_text and kicker_text.startswith("Appendix"):
                story.append(PageBreak())
            elif kicker_text == "Supplementary Information":
                if not seen_first_supp:
                    story.append(PageBreak())
                    seen_first_supp = True
                elif heading_text in {"Supplementary Tables", "Supplementary Figures"}:
                    story.append(PageBreak())
            if kicker_text:
                story.append(Paragraph(escape_xml(kicker_text.upper()), styles["kicker"]))
            story.append(Paragraph(md_inline_to_rl(heading_text), styles["h2"]))
            continue

        if line.startswith("### "):
            story.append(Paragraph(md_inline_to_rl(line[4:].strip()), styles["h3"]))
            i += 1
            continue

        # Numbered table caption (**Table 1.** or **Table S1.**) attached to table
        m_tcap = re.match(r"^\*\*(Table\s+[A-Z]?\d+\.)\*\*\s+(.*)", line)
        if m_tcap:
            tcap_html = (
                f'<font face="Sans-Bold" color="#141414">{escape_xml(m_tcap.group(1))}</font>  '
                f"{md_inline_to_rl(m_tcap.group(2))}"
            )
            tcap_para = Paragraph(tcap_html, styles["table_caption"])
            i += 1
            j = i
            while j < len(lines) and not lines[j].strip():
                j += 1
            if j < len(lines) and lines[j].strip().startswith("|"):
                i = j
                rows = []
                while i < len(lines) and lines[i].strip().startswith("|"):
                    raw = lines[i].strip().strip("|")
                    cells = [c.strip() for c in raw.split("|")]
                    if not all(set(c) <= {"-", ":"} for c in cells):
                        rows.append(cells)
                    i += 1
                tbl = build_table(rows, styles, page_w)
                if len(rows) <= 10:
                    story.append(KeepTogether([tcap_para, tbl, Spacer(1, 6)]))
                else:
                    story.append(tcap_para)
                    story.append(tbl)
                    story.append(Spacer(1, 6))
            else:
                story.append(tcap_para)
            continue

        # Bare markdown table
        if line.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                raw = lines[i].strip().strip("|")
                cells = [c.strip() for c in raw.split("|")]
                if not all(set(c) <= {"-", ":"} for c in cells):
                    rows.append(cells)
                i += 1
            tbl = build_table(rows, styles, page_w)
            if len(rows) <= 10:
                story.append(KeepTogether([Spacer(1, 4), tbl, Spacer(1, 6)]))
            else:
                story.append(Spacer(1, 4))
                story.append(tbl)
                story.append(Spacer(1, 6))
            continue

        # Blockquote -> callout box
        if line.startswith("> "):
            quote_lines = []
            while i < len(lines) and lines[i].strip().startswith("> "):
                quote_lines.append(lines[i].strip()[2:].strip())
                i += 1
            story.append(build_callout_box(" ".join(quote_lines), styles, page_w))
            story.append(Spacer(1, 6))
            continue

        # Bullet item ("- ...")
        if line.startswith("- "):
            story.append(Paragraph("•  " + md_inline_to_rl(line[2:].strip()), styles["bullet"]))
            i += 1
            continue

        # Figure image
        m_img = re.match(r"!\[([^\]]*)\]\(([^)]+)\)", line)
        if m_img:
            rel_path = m_img.group(2)
            png_path, pw, ph = png_map[rel_path]
            max_w = page_w * 0.98
            max_h = 3.85 * inch if any(k in rel_path for k in ("fig1_", "fig2_", "fig4_")) else 3.55 * inch
            scale = min(max_w / pw, max_h / ph)
            img = RLImage(str(png_path), width=pw * scale, height=ph * scale)
            img.hAlign = "CENTER"
            fig_block = [Spacer(1, 5), img]
            i += 1
            j = i
            while j < len(lines) and not lines[j].strip():
                j += 1
            if j < len(lines) and lines[j].strip().startswith("*Figure ") and lines[j].strip().endswith("*"):
                cap = lines[j].strip()[1:-1]
                m_cap = re.match(r"(Figure [A-Z]?\d+\.)\s+(.*)", cap)
                if m_cap:
                    cap_html = (
                        f'<font face="Sans-Bold" color="#141414">{escape_xml(m_cap.group(1))}</font>  '
                        f"{md_inline_to_rl(m_cap.group(2))}"
                    )
                else:
                    cap_html = md_inline_to_rl(cap)
                fig_block.append(Paragraph(cap_html, styles["caption"]))
                i = j + 1
            story.append(KeepTogether(fig_block))
            continue

        # Standalone figure caption
        if line.startswith("*Figure ") and line.endswith("*"):
            cap = line[1:-1]
            m_cap = re.match(r"(Figure [A-Z]?\d+\.)\s+(.*)", cap)
            if m_cap:
                cap_html = f"<b>{escape_xml(m_cap.group(1))}</b>  {md_inline_to_rl(m_cap.group(2))}"
            else:
                cap_html = md_inline_to_rl(cap)
            story.append(Paragraph(cap_html, styles["caption"]))
            i += 1
            continue

        # Italic note / table footnote / reviewer comment
        if line.startswith("*") and line.endswith("*") and not line.startswith("**"):
            txt_it = line[1:-1]
            if txt_it.startswith("Reviewer "):
                st = ParagraphStyle("rev_q", parent=styles["footnote"], keepWithNext=True, textColor=NAVY)
                story.append(Paragraph(md_inline_to_rl(txt_it), st))
            else:
                story.append(Paragraph(md_inline_to_rl(txt_it), styles["footnote"]))
            i += 1
            continue

        # Numbered academic reference item ("1. Author et al. ...")
        m_ref = re.match(r"^(\d+\.)\s+(.*)", line)
        if m_ref:
            ref_html = (
                f'<font face="Sans-Bold" color="#141414">{escape_xml(m_ref.group(1))}</font>  '
                f"{md_inline_to_rl(m_ref.group(2))}"
            )
            story.append(Paragraph(ref_html, styles["ref_item"]))
            i += 1
            continue

        # Link footer row
        if line.startswith("[") and "](" in line:
            clean = re.sub(r"\s*·\s*", "   ·   ", line)
            story.append(Paragraph(md_inline_to_rl(clean), styles["links"]))
            i += 1
            continue

        # Regular paragraph
        story.append(Paragraph(md_inline_to_rl(line), styles["body"]))
        i += 1

    out_pdf.parent.mkdir(parents=True, exist_ok=True)
    doc = SimpleDocTemplate(
        str(out_pdf),
        pagesize=letter,
        leftMargin=margin,
        rightMargin=margin,
        topMargin=0.86 * inch,
        bottomMargin=0.80 * inch,
        title=doc_title,
        author=AUTHORS_META,
        subject=SUBTITLE_META,
    )
    on_first, on_later = make_page_callbacks(running_left, running_right)
    doc.build(story, onFirstPage=on_first, onLaterPages=on_later)



def _docx_add_inline(paragraph, text: str, *, base_size: float = 10.5, base_font: str = "Palatino", base_color: RGBColor = RGBColor(0x14, 0x14, 0x14)) -> None:
    """Append markdown inline-formatted runs (links, bold, italic, code) to a docx paragraph."""
    # Strip markdown link syntax while preserving link text
    text = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r"\1", text)
    tokens = re.split(r"(`[^`]+`|\*\*[^*]+\*\*|\*[^*]+\*)", text)
    for tok in tokens:
        if not tok:
            continue
        run = paragraph.add_run()
        if tok.startswith("`") and tok.endswith("`"):
            run.text = tok[1:-1]
            run.font.name = "Menlo"
            run.font.size = Pt(max(8.0, base_size - 1.5))
            run.font.color.rgb = RGBColor(0x26, 0x32, 0x3D)
        elif tok.startswith("**") and tok.endswith("**"):
            run.text = tok[2:-2]
            run.bold = True
            run.font.name = base_font
            run.font.size = Pt(base_size)
            run.font.color.rgb = base_color
        elif tok.startswith("*") and tok.endswith("*"):
            run.text = tok[1:-1]
            run.italic = True
            run.font.name = base_font
            run.font.size = Pt(base_size)
            run.font.color.rgb = base_color
        else:
            run.text = tok
            run.font.name = base_font
            run.font.size = Pt(base_size)
            run.font.color.rgb = base_color


def _set_cell_border(cell, **kwargs) -> None:
    tcPr = cell._tc.get_or_add_tcPr()
    tcBorders = tcPr.first_child_found_in("w:tcBorders")
    if tcBorders is None:
        tcBorders = OxmlElement("w:tcBorders")
        tcPr.append(tcBorders)
    for edge in ("top", "bottom", "left", "right"):
        spec = kwargs.get(edge)
        if spec is None:
            continue
        el = tcBorders.find(qn(f"w:{edge}"))
        if el is None:
            el = OxmlElement(f"w:{edge}")
            tcBorders.append(el)
        for k, v in spec.items():
            el.set(qn(f"w:{k}"), str(v))


def build_docx_from_md(
    md_text: str,
    out_docx: Path,
    png_map: dict[str, tuple[Path, int, int]],
) -> None:
    """Build a styled Word (.docx) edition of the living Technical Report."""
    doc = Document()
    for section in doc.sections:
        section.top_margin = Inches(0.85)
        section.bottom_margin = Inches(0.85)
        section.left_margin = Inches(0.90)
        section.right_margin = Inches(0.90)

    ink = RGBColor(0x14, 0x14, 0x14)
    muted = RGBColor(0x52, 0x58, 0x60)
    accent = RGBColor(0x1B, 0x4F, 0x72)

    lines = md_text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if not line or line.startswith("<!--"):
            i += 1
            continue

        if line.startswith("# "):
            p_eye = doc.add_paragraph()
            p_eye.paragraph_format.space_after = Pt(2)
            r = p_eye.add_run("TECHNICAL REPORT  ·  METHODS & VALIDATION")
            r.font.name = "Helvetica Neue"
            r.font.size = Pt(8.5)
            r.font.bold = True
            r.font.color.rgb = accent

            p_title = doc.add_paragraph()
            p_title.paragraph_format.space_after = Pt(4)
            rt = p_title.add_run(line[2:].strip())
            rt.font.name = "Helvetica Neue"
            rt.font.size = Pt(17)
            rt.font.bold = True
            rt.font.color.rgb = RGBColor(0x11, 0x11, 0x11)
            i += 1
            while i < len(lines) and not lines[i].strip():
                i += 1
            if i < len(lines):
                p_sub = doc.add_paragraph()
                p_sub.paragraph_format.space_after = Pt(6)
                rs = p_sub.add_run(lines[i].strip())
                rs.font.name = "Palatino"
                rs.font.size = Pt(11)
                rs.font.italic = True
                rs.font.color.rgb = muted
                i += 1
            while i < len(lines) and not lines[i].strip():
                i += 1
            if i < len(lines) and lines[i].strip().startswith("**") and "Rubinsteyn" in lines[i]:
                p_au = doc.add_paragraph()
                p_au.paragraph_format.space_after = Pt(2)
                ra = p_au.add_run(lines[i].strip().strip("*").replace(r"\*", "*"))
                ra.font.name = "Helvetica Neue"
                ra.font.size = Pt(10)
                ra.font.bold = True
                ra.font.color.rgb = ink
                i += 1
                while i < len(lines) and not lines[i].strip():
                    i += 1
            if i < len(lines) and lines[i].strip().startswith("*") and "University of North Carolina" in lines[i]:
                p_af = doc.add_paragraph()
                p_af.paragraph_format.space_after = Pt(6)
                raf = p_af.add_run(lines[i].strip()[1:-1].replace(r"\*", "*"))
                raf.font.name = "Palatino"
                raf.font.size = Pt(9)
                raf.font.italic = True
                raf.font.color.rgb = muted
                i += 1
                while i < len(lines) and not lines[i].strip():
                    i += 1
            if i < len(lines) and lines[i].strip().startswith("**December 2026**"):
                i += 1
            p_meta = doc.add_paragraph()
            p_meta.paragraph_format.space_after = Pt(10)
            rm = p_meta.add_run(f"Varcode {TAG}  ·  Living Technical Report (December 2026)  ·  github.com/openvax/varcode")
            rm.font.name = "Helvetica Neue"
            rm.font.size = Pt(8.5)
            rm.font.color.rgb = muted
            continue

        if line == "### Abstract":
            i += 1
            tbl = doc.add_table(rows=1, cols=1)
            tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
            cell = tbl.cell(0, 0)
            shading = parse_xml(f'<w:shd {nsdecls("w")} w:fill="F7F8FA"/>')
            cell._tc.get_or_add_tcPr().append(shading)
            _set_cell_border(
                cell,
                left={"val": "single", "sz": 18, "color": "1B4F72"},
                top={"val": "single", "sz": 4, "color": "D2D7DC"},
                bottom={"val": "single", "sz": 4, "color": "D2D7DC"},
                right={"val": "none"},
            )
            p0 = cell.paragraphs[0]
            p0.paragraph_format.space_after = Pt(3)
            rh = p0.add_run("ABSTRACT")
            rh.font.name = "Helvetica Neue"
            rh.font.size = Pt(8.5)
            rh.font.bold = True
            rh.font.color.rgb = accent
            while i < len(lines):
                nxt = lines[i].strip()
                if nxt.startswith("#"):
                    break
                if nxt:
                    pa = cell.add_paragraph()
                    pa.paragraph_format.space_after = Pt(4)
                    pa.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
                    _docx_add_inline(pa, nxt, base_size=9.5)
                i += 1
            doc.add_paragraph().paragraph_format.space_after = Pt(2)
            continue

        if line.startswith("## "):
            heading_text = line[3:].strip()
            i += 1
            while i < len(lines) and not lines[i].strip():
                i += 1
            if (
                i < len(lines)
                and lines[i].strip().startswith("*")
                and lines[i].strip().endswith("*")
                and not lines[i].strip().startswith("**")
            ):
                kicker = lines[i].strip().strip("*").upper()
                pk = doc.add_paragraph()
                pk.paragraph_format.space_before = Pt(10)
                pk.paragraph_format.space_after = Pt(1)
                pk.paragraph_format.keep_with_next = True
                rk = pk.add_run(kicker)
                rk.font.name = "Helvetica Neue"
                rk.font.size = Pt(8)
                rk.font.bold = True
                rk.font.color.rgb = accent
                i += 1
            ph = doc.add_paragraph()
            ph.paragraph_format.space_before = Pt(2)
            ph.paragraph_format.space_after = Pt(4)
            ph.paragraph_format.keep_with_next = True
            rh = ph.add_run(heading_text)
            rh.font.name = "Helvetica Neue"
            rh.font.size = Pt(13)
            rh.font.bold = True
            rh.font.color.rgb = RGBColor(0x11, 0x11, 0x11)
            continue

        if line.startswith("### "):
            ph = doc.add_paragraph()
            ph.paragraph_format.space_before = Pt(8)
            ph.paragraph_format.space_after = Pt(3)
            ph.paragraph_format.keep_with_next = True
            rh = ph.add_run(line[4:].strip())
            rh.font.name = "Helvetica Neue"
            rh.font.size = Pt(10.5)
            rh.font.bold = True
            rh.font.color.rgb = RGBColor(0x11, 0x11, 0x11)
            i += 1
            continue

        if line.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not all(set(c) <= {"-", ":"} for c in cells):
                    rows.append(cells)
                i += 1
            if rows:
                ncols = max(len(r) for r in rows)
                tbl = doc.add_table(rows=len(rows), cols=ncols)
                tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
                for r_idx, row in enumerate(rows):
                    for c_idx in range(ncols):
                        val = row[c_idx] if c_idx < len(row) else ""
                        cell = tbl.cell(r_idx, c_idx)
                        p = cell.paragraphs[0]
                        p.paragraph_format.space_before = Pt(2)
                        p.paragraph_format.space_after = Pt(2)
                        if r_idx == 0:
                            _docx_add_inline(p, f"**{val}**", base_size=8.5, base_font="Helvetica Neue")
                            _set_cell_border(
                                cell,
                                top={"val": "single", "sz": 12, "color": "1C1C1C"},
                                bottom={"val": "single", "sz": 6, "color": "1C1C1C"},
                                left={"val": "none"},
                                right={"val": "none"},
                            )
                        else:
                            _docx_add_inline(p, val, base_size=8.5, base_font="Palatino")
                            _set_cell_border(
                                cell,
                                top={"val": "none"},
                                bottom={"val": "single", "sz": 12 if r_idx == len(rows) - 1 else 2, "color": "1C1C1C" if r_idx == len(rows) - 1 else "E6E9EC"},
                                left={"val": "none"},
                                right={"val": "none"},
                            )
                doc.add_paragraph().paragraph_format.space_after = Pt(2)
            continue

        m_img = re.match(r"!\[([^\]]*)\]\(([^)]+)\)", line)
        if m_img:
            rel_path = m_img.group(2)
            png_path, pw, ph = png_map[rel_path]
            p_img = doc.add_paragraph()
            p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p_img.paragraph_format.space_before = Pt(6)
            p_img.paragraph_format.space_after = Pt(3)
            max_w_in = 6.5
            max_h_in = 4.2
            aspect = ph / max(1, pw)
            width_in = min(max_w_in, max_h_in / max(aspect, 0.1))
            p_img.add_run().add_picture(str(png_path), width=Inches(width_in))
            i += 1
            continue

        if line.startswith("*Figure ") and line.endswith("*"):
            p_cap = doc.add_paragraph()
            p_cap.paragraph_format.space_after = Pt(8)
            _docx_add_inline(p_cap, line[1:-1], base_size=8.8, base_color=muted)
            i += 1
            continue

        if line.startswith("- "):
            p = doc.add_paragraph(style="List Bullet")
            p.paragraph_format.space_after = Pt(2)
            _docx_add_inline(p, line[2:].strip(), base_size=10.0)
            i += 1
            continue

        if line.startswith("> "):
            quote_lines = []
            while i < len(lines) and lines[i].strip().startswith("> "):
                quote_lines.append(lines[i].strip()[2:].strip())
                i += 1
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Inches(0.25)
            p.paragraph_format.space_after = Pt(6)
            _docx_add_inline(p, " ".join(quote_lines), base_size=9.5, base_color=muted)
            continue

        p = doc.add_paragraph()
        p.paragraph_format.space_after = Pt(5)
        if not re.match(r"^\d+\.\s+", line):
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        _docx_add_inline(p, line, base_size=10.0)
        i += 1

    out_docx.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(out_docx))


def main() -> None:
    raw_md = REPORT_MD.read_text(encoding="utf-8")
    # Ensure markers exist if structured with Supplement / Appendices
    img_paths = sorted(set(re.findall(r"!\[[^\]]*\]\(([^)]+)\)", raw_md)))
    with tempfile.TemporaryDirectory(prefix="varcode-report-") as tmp:
        tmp_dir = Path(tmp)
        png_map: dict[str, tuple[Path, int, int]] = {}
        for idx, rel in enumerate(img_paths):
            src = DOCS / rel
            if not src.is_file():
                raise FileNotFoundError(f"Missing figure referenced by {REPORT_MD}: {src}")
            png_path = tmp_dir / f"fig_{idx:02d}_{src.stem}.png"
            if src.suffix.lower() == ".svg":
                pw, ph = render_svg_to_png(src, png_path, zoom=3.0)
            else:
                with PILImage.open(src) as im:
                    pw, ph = im.size
                    im.save(png_path)
            png_map[rel] = (png_path, pw, ph)

        render_markdown_to_pdf(
            raw_md,
            OUT_REPORT_PDF,
            png_map,
            eyebrow="TECHNICAL REPORT  ·  METHODS & VALIDATION",
            meta_line_html=(
                f'Varcode {TAG}  ·  Living Technical Report (December 2026)  ·  Code &amp; benchmarks: '
                '<a href="https://github.com/openvax/varcode" color="#1B4F72">github.com/openvax/varcode</a>'
            ),
            running_left="Rubinsteyn et al.  ·  Varcode Technical Report",
            running_right=f"Varcode {TAG}  ·  December 2026",
            doc_title=TITLE_META,
        )
        print(f"Built PDF:  {OUT_REPORT_PDF.relative_to(ROOT)} ({OUT_REPORT_PDF.stat().st_size / 1e6:.2f} MB)")

        build_docx_from_md(raw_md, OUT_REPORT_DOCX, png_map)
        print(f"Built DOCX: {OUT_REPORT_DOCX.relative_to(ROOT)} ({OUT_REPORT_DOCX.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
