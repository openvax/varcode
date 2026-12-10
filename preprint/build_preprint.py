#!/usr/bin/env python3
"""Standalone XeLaTeX builder for the frozen Varcode preprint snapshot.

Reads ``preprint/manuscript.md`` (Main + Supplementary Information; 100% public
data, completely decoupled from ``docs/technical-report.md``), ensures crisp
vector PDF figures exist in ``preprint/figures/``, emits inspectable LaTeX
sources in ``preprint/latex/``, and compiles via ``xelatex``:

- ``preprint/varcode-preprint-main.pdf``
- ``preprint/varcode-preprint-supplement.pdf``
- ``preprint/varcode-preprint-combined.pdf``

Usage:
    python preprint/build_preprint.py
    python preprint/build_preprint.py --sync-figures
    python preprint/build_preprint.py --line-numbers
    python preprint/build_preprint.py --twocolumn
"""

from __future__ import annotations

import argparse
import re
import shutil
import subprocess
from pathlib import Path

import yaml

PREPRINT_DIR = Path(__file__).resolve().parent
REPO_ROOT = PREPRINT_DIR.parent
DOCS_DIR = REPO_ROOT / "docs"
MANUSCRIPT_MD = PREPRINT_DIR / "manuscript.md"
FIG_DIR = PREPRINT_DIR / "figures"
LATEX_DIR = PREPRINT_DIR / "latex"

OUT_MAIN_PDF = PREPRINT_DIR / "varcode-preprint-main.pdf"
OUT_SUPP_PDF = PREPRINT_DIR / "varcode-preprint-supplement.pdf"
OUT_COMBINED_PDF = PREPRINT_DIR / "varcode-preprint-combined.pdf"

SUPPLEMENT_MARKER = "<!-- PART: SUPPLEMENT -->"
TAG = "v14.7.4"
TITLE_TEXT = "Varcode: Haplotype- and isoform-aware variant effect prediction for neoantigen discovery and comparative cancer genomics"
SUBTITLE_TEXT = "Unified mutant-transcript modeling, polyploid and germline phasing, structural-variant and noncanonical-ORF translation, and empirical validation across human and canine cancer benchmarks"
AUTHORS_TEXT = (
    "Alex Rubinsteyn, Timothy J. O'Donnell, Tavi Nathanson, Arun Ahuja, "
    "Julia Kodysh, B. Arman Aksoy, Joshua Kravitz, Lee-kai Wang, Eliza Chang, "
    "Jacqueline Buros Novik, Jeffrey Hammerbacher"
)
AUTHORS_TEX = (
    r"Alex Rubinsteyn\textsuperscript{1,2}*, "
    r"Timothy J. O'Donnell\textsuperscript{2}, "
    r"Tavi Nathanson\textsuperscript{2}, "
    r"Arun Ahuja\textsuperscript{2}, "
    r"Julia Kodysh\textsuperscript{2}, "
    r"B. Arman Aksoy\textsuperscript{2}, "
    r"Joshua Kravitz\textsuperscript{2}, "
    r"Lee-kai Wang\textsuperscript{2}, "
    r"Eliza Chang\textsuperscript{2}, "
    r"Jacqueline Buros Novik\textsuperscript{2}, "
    r"Jeffrey Hammerbacher\textsuperscript{2}"
)
AFFILIATION_TEX = (
    r"\textsuperscript{1}Personalized Immunotherapy Research Lab (PIRL), Lineberger Comprehensive Cancer Center, "
    r"University of North Carolina at Chapel Hill, Chapel Hill, NC, USA; "
    r"\textsuperscript{2}Hammer Lab, Department of Genetics and Genomic Sciences, "
    r"Icahn School of Medicine at Mount Sinai, New York, NY, USA"
)
CORRESPONDENCE_TEXT = "*Correspondence: alex.rubinsteyn@unc.edu"

SVG_SEARCH_DIRS = [
    DOCS_DIR / "assets" / "technical-report" / "figures",
]


def find_xelatex() -> str:
    found = shutil.which("xelatex")
    if found:
        return found
    mac_tex = Path("/Library/TeX/texbin/xelatex")
    if mac_tex.exists():
        return str(mac_tex)
    raise FileNotFoundError("xelatex not found in PATH or /Library/TeX/texbin/xelatex")


def sync_vector_figures(md_text: str, *, force: bool = False) -> None:
    """Convert referenced SVGs to frozen vector PDFs in preprint/figures/."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    needed = sorted(set(re.findall(r"figures/([A-Za-z0-9_.-]+\.pdf)", md_text)))
    for pdf_name in needed:
        dest_pdf = FIG_DIR / pdf_name
        if dest_pdf.exists() and not force:
            continue
        svg_name = Path(pdf_name).with_suffix(".svg").name
        src_svg = None
        for d in SVG_SEARCH_DIRS:
            cand = d / svg_name
            if cand.exists():
                src_svg = cand
                break
        if src_svg is None:
            if dest_pdf.exists():
                continue
            raise FileNotFoundError(f"Could not find source SVG {svg_name} for {dest_pdf}")
        subprocess.run(
            ["rsvg-convert", "-f", "pdf", "-o", str(dest_pdf), str(src_svg)],
            check=True,
        )


def escape_tex(text: str) -> str:
    """Escape plain prose characters for XeLaTeX."""
    replacements = [
        ("\\", r"\textbackslash{}"),
        ("&", r"\&"),
        ("%", r"\%"),
        ("$", r"\$"),
        ("#", r"\#"),
        ("_", r"\_"),
        ("{", r"\{"),
        ("}", r"\}"),
        ("~", r"\textasciitilde{}"),
        ("^", r"\textasciicircum{}"),
    ]
    for old, new in replacements:
        text = text.replace(old, new)
    # Clean Unicode fallbacks
    text = text.replace("®", r"\textregistered{}")
    text = text.replace("≤", r"$\le$")
    text = text.replace("≥", r"$\ge$")
    text = text.replace("×", r"$\times$")
    text = text.replace("→", r"$\to$")
    text = text.replace("α", r"$\alpha$")
    text = text.replace("β", r"$\beta$")
    text = text.replace("γ", r"$\gamma$")
    text = text.replace("∈", r"$\in$")
    text = text.replace("−", r"$-$")
    return text


def escape_code(text: str) -> str:
    """Escape monospace code tokens and allow clean line breaks after underscores/slashes."""
    out = escape_tex(text)
    out = out.replace(r"\_", r"\_\allowbreak{}")
    out = out.replace("/", r"/\allowbreak{}")
    return out


def linkify_citations(tex: str) -> str:
    """Turn plain numeric citation brackets like [11], [11–25], [5, 6] into clickable hyperlinks."""

    def _repl(m: re.Match[str]) -> str:
        inner = m.group(1)
        parts = re.split(r"(,\s*)", inner)
        rendered: list[str] = []
        for part in parts:
            if re.fullmatch(r",\s*", part):
                rendered.append(part)
            elif "–" in part or "--" in part:
                sep = "–" if "–" in part else "--"
                a, b = part.split(sep, 1)
                rendered.append(
                    rf"\hyperlink{{ref-{a.strip()}}}{{{a.strip()}}}--\hyperlink{{ref-{b.strip()}}}{{{b.strip()}}}"
                )
            else:
                n = part.strip()
                rendered.append(rf"\hyperlink{{ref-{n}}}{{{n}}}")
        return "[" + "".join(rendered) + "]"

    return re.sub(r"\[(\d+(?:(?:–|--)\d+)?(?:,\s*\d+(?:(?:–|--)\d+)?)*)\]", _repl, tex)


def md_inline_to_tex(text: str, *, link_refs: bool = True) -> str:
    """Convert inline Markdown + LaTeX math ($...$) into clean XeLaTeX."""
    text = text.replace(r"\*", "*")
    tokens: list[str] = []
    pos = 0
    pattern = re.compile(
        r"(\$[^$\n]+\$)"  # 1: inline math
        r"|\[([^\]]+)\]\(([^)]+)\)"  # 2,3: markdown link
        r"|\*\*([^*]+)\*\*"  # 4: bold
        r"|\*([^*]+)\*"  # 5: italic
        r"|`([^`]+)`"  # 6: inline code
    )
    for m in pattern.finditer(text):
        if m.start() > pos:
            seg = escape_tex(text[pos : m.start()])
            tokens.append(linkify_citations(seg) if link_refs else seg)
        if m.group(1) is not None:
            tokens.append(m.group(1))
        elif m.group(2) is not None:
            label = escape_tex(m.group(2))
            url = m.group(3).replace("%", r"\%").replace("#", r"\#")
            tokens.append(rf"\href{{{url}}}{{{label}}}")
        elif m.group(4) is not None:
            # Allow inline code and math inside bold
            inner = md_inline_to_tex(m.group(4), link_refs=link_refs)
            tokens.append(rf"\textbf{{{inner}}}")
        elif m.group(5) is not None:
            inner = md_inline_to_tex(m.group(5), link_refs=link_refs)
            tokens.append(rf"\textit{{{inner}}}")
        elif m.group(6) is not None:
            tokens.append(rf"\code{{{escape_code(m.group(6))}}}")
        pos = m.end()
    if pos < len(text):
        seg = escape_tex(text[pos:])
        tokens.append(linkify_citations(seg) if link_refs else seg)
    return "".join(tokens)


def table_colspec(rows: list[list[str]]) -> tuple[str, str]:
    """Choose booktabs tabularx column spec and font size command for each table."""
    ncols = len(rows[0])
    h0 = rows[0][0]
    if ncols == 6 and h0 == "Capability":
        return (
            r">{\raggedright\arraybackslash}p{0.20\linewidth} "
            r">{\raggedright\arraybackslash}p{0.22\linewidth} "
            r">{\raggedright\arraybackslash}p{0.16\linewidth} "
            r">{\raggedright\arraybackslash}p{0.12\linewidth} "
            r">{\raggedright\arraybackslash}p{0.12\linewidth} "
            r">{\raggedright\arraybackslash}X"
        ), r"\scriptsize"
    if ncols == 8 and h0 in ("Public cohort", "Cohort"):
        return (
            r">{\raggedright\arraybackslash}X "
            r">{\raggedright\arraybackslash}p{0.17\linewidth} "
            r"r r r r r r"
        ), r"\scriptsize"
    if ncols == 5 and h0 == "Benchmark contrast":
        return (
            r">{\raggedright\arraybackslash}p{0.31\linewidth} "
            r"r r r "
            r">{\raggedright\arraybackslash}X"
        ), r"\scriptsize"
    if ncols == 5 and h0.startswith("Gene"):
        return (
            r">{\raggedright\arraybackslash}p{0.16\linewidth} "
            r">{\raggedright\arraybackslash}p{0.19\linewidth} "
            r">{\raggedright\arraybackslash}p{0.16\linewidth} "
            r">{\raggedright\arraybackslash}p{0.17\linewidth} "
            r">{\raggedright\arraybackslash}X"
        ), r"\scriptsize"
    if ncols == 5 and h0 == "Dataset / fixture":
        return (
            r">{\raggedright\arraybackslash}p{0.24\linewidth} "
            r">{\raggedright\arraybackslash}p{0.14\linewidth} "
            r">{\raggedright\arraybackslash}p{0.13\linewidth} "
            r">{\raggedright\arraybackslash}p{0.27\linewidth} "
            r">{\raggedright\arraybackslash}X"
        ), r"\scriptsize"
    if ncols == 8 and h0 == "Benchmark slice":
        return (
            r">{\raggedright\arraybackslash}p{0.22\linewidth} "
            r"r r r r r "
            r">{\raggedright\arraybackslash}p{0.15\linewidth} "
            r">{\raggedright\arraybackslash}X"
        ), r"\scriptsize"
    if ncols == 2 and h0 == "Metric / category":
        return r">{\raggedright\arraybackslash}p{0.34\linewidth} >{\raggedright\arraybackslash}X", r"\footnotesize"
    return " ".join([r">{\raggedright\arraybackslash}X"] * ncols), r"\small"


def render_table_tex(
    rows: list[list[str]],
    caption: str | None,
    tab_id: str | None,
    footnote: str | None,
    *,
    twocolumn: bool = False,
) -> str:
    env = "table*" if twocolumn else "table"
    colspec, fsize = table_colspec(rows)
    out = [rf"\begin{{{env}}}[tbp]", r"\centering"]
    if caption:
        out.append(rf"\caption{{{md_inline_to_tex(caption, link_refs=False)}}}")
        if tab_id:
            out.append(rf"\label{{tab:{tab_id}}}")
    out.append(r"\vspace{2pt}")
    out.append(f"{{{fsize}")
    out.append(r"\renewcommand{\arraystretch}{1.22}")
    out.append(rf"\begin{{tabularx}}{{\textwidth}}{{{colspec}}}")
    out.append(r"\toprule")
    hdr = " & ".join(rf"\textbf{{\textsf{{{md_inline_to_tex(c)}}}}}" for c in rows[0])
    out.append(hdr + r" \\")
    out.append(r"\midrule")
    for r in rows[1:]:
        out.append(" & ".join(md_inline_to_tex(c) for c in r) + r" \\")
    out.append(r"\bottomrule")
    out.append(r"\end{tabularx}}")
    if footnote:
        out.append(r"\vspace{3pt}")
        out.append(rf"\parbox{{\textwidth}}{{\footnotesize\textit{{{md_inline_to_tex(footnote)}}}}}")
    out.append(rf"\end{{{env}}}")
    return "\n".join(out)


def render_single_figure_tex(
    pdf_rel: str,
    caption: str,
    fig_id: str,
    *,
    twocolumn: bool = False,
) -> str:
    env = "figure*" if twocolumn else "figure"
    is_wide = any(k in pdf_rel for k in ("fig1_architecture", "fig2_somatic_landscape", "fig4_phasing_germline_impact"))
    if is_wide:
        dims = r"width=0.98\textwidth,height=0.48\textheight,keepaspectratio"
    else:
        dims = r"width=0.94\textwidth,height=0.44\textheight,keepaspectratio"
    return "\n".join(
        [
            rf"\begin{{{env}}}[tbp]",
            r"\centering",
            rf"\includegraphics[{dims}]{{../{pdf_rel}}}",
            rf"\caption{{{md_inline_to_tex(caption, link_refs=False)}}}",
            rf"\label{{fig:{fig_id}}}",
            rf"\end{{{env}}}",
        ]
    )


def _panel_box(pdf_rel: str, label: str, width_spec: str, max_h: str) -> str:
    header = (
        rf"\noindent\textbf{{\textsf{{\small {label}}}}}\par\vspace{{1pt}}"
        if label
        else ""
    )
    return "\n".join(
        [
            rf"\begin{{minipage}}[t]{{{width_spec}}}",
            header,
            rf"\centering\includegraphics[width=\linewidth,height={max_h},keepaspectratio]{{../{pdf_rel}}}",
            r"\end{minipage}",
        ]
    )


def render_multipanel_figure_tex(spec: dict, *, twocolumn: bool = False, here_first: bool = False) -> str:
    env = "figure*" if twocolumn else "figure"
    pos_opt = "[!hbp]" if here_first else "[tbp]"
    fig_id = str(spec["id"])
    layout = spec["layout"]
    panels = spec["panels"]
    caption = spec["caption"]

    body: list[str] = [rf"\begin{{{env}}}{pos_opt}", r"\centering"]
    if layout == "methods5":
        # 2x2 grid (A,B; C,D) + centered bottom panel E
        body.append(_panel_box(panels[0]["file"], panels[0]["label"], r"0.485\textwidth", r"0.23\textheight"))
        body.append(r"\hfill")
        body.append(_panel_box(panels[1]["file"], panels[1]["label"], r"0.485\textwidth", r"0.23\textheight"))
        body.append(r"\par\vspace{6pt}")
        body.append(_panel_box(panels[2]["file"], panels[2]["label"], r"0.485\textwidth", r"0.23\textheight"))
        body.append(r"\hfill")
        body.append(_panel_box(panels[3]["file"], panels[3]["label"], r"0.485\textwidth", r"0.23\textheight"))
        body.append(r"\par\vspace{6pt}")
        body.append(_panel_box(panels[4]["file"], panels[4]["label"], r"0.68\textwidth", r"0.22\textheight"))
    elif layout == "row2":
        body.append(_panel_box(panels[0]["file"], panels[0]["label"], r"0.485\textwidth", r"0.34\textheight"))
        body.append(r"\hfill")
        body.append(_panel_box(panels[1]["file"], panels[1]["label"], r"0.485\textwidth", r"0.34\textheight"))
    elif layout == "top1_bot2":
        body.append(_panel_box(panels[0]["file"], panels[0]["label"], r"0.74\textwidth", r"0.31\textheight"))
        body.append(r"\par\vspace{8pt}")
        body.append(_panel_box(panels[1]["file"], panels[1]["label"], r"0.485\textwidth", r"0.29\textheight"))
        body.append(r"\hfill")
        body.append(_panel_box(panels[2]["file"], panels[2]["label"], r"0.485\textwidth", r"0.29\textheight"))
    elif layout == "single":
        body.append(_panel_box(panels[0]["file"], panels[0].get("label", ""), r"0.76\textwidth", r"0.38\textheight"))
    else:
        raise ValueError(f"Unknown figure layout: {layout}")

    body.append(rf"\caption{{{md_inline_to_tex(caption)}}}")
    body.append(rf"\label{{fig:{fig_id}}}")
    body.append(rf"\end{{{env}}}")
    return "\n".join(body)


def md_body_to_tex(
    md_text: str,
    *,
    is_supplement: bool = False,
    twocolumn: bool = False,
) -> tuple[str, str]:
    """Convert manuscript markdown body into (abstract_tex, body_tex)."""
    lines = md_text.splitlines()
    abstract_paras: list[str] = []
    out: list[str] = []
    i = 0
    in_references = False
    in_itemize = False

    def close_itemize() -> None:
        nonlocal in_itemize
        if in_itemize:
            out.append(r"\end{itemize}")
            in_itemize = False

    def close_refs() -> None:
        nonlocal in_references
        if in_references:
            out.append(r"\end{enumerate}")
            out.append(r"\endgroup")
            in_references = False

    while i < len(lines):
        raw_line = lines[i]
        line = raw_line.strip()

        if not line or line.startswith("<!--"):
            i += 1
            continue

        # Skip cover block lines (emitted by template header)
        if line.startswith("# "):
            i += 1
            # skip subtitle, authors, affiliation lines
            for _ in range(3):
                while i < len(lines) and not lines[i].strip():
                    i += 1
                if i < len(lines) and not lines[i].strip().startswith("#"):
                    i += 1
            continue

        # Abstract block (extracted for framed tcolorbox)
        if line == "### Abstract":
            i += 1
            while i < len(lines):
                nxt = lines[i].strip()
                if nxt.startswith("#"):
                    break
                if nxt:
                    abstract_paras.append(md_inline_to_tex(nxt, link_refs=False))
                i += 1
            continue

        # Multi-panel :::figure ... ::: block
        if line == ":::figure":
            close_itemize()
            i += 1
            yaml_lines: list[str] = []
            while i < len(lines) and lines[i].strip() != ":::":
                yaml_lines.append(lines[i])
                i += 1
            i += 1  # consume closing :::
            spec = yaml.safe_load("\n".join(yaml_lines))
            here_first = str(spec.get("id", "")) == "S1"
            out.append(render_multipanel_figure_tex(spec, twocolumn=twocolumn, here_first=here_first))
            continue

        # Major section heading (## ...)
        if line.startswith("## "):
            close_itemize()
            close_refs()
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
                kicker_text = lines[i].strip()[1:-1]
                i += 1
            if heading_text in {"Supplementary Tables", "Supplementary Figures"}:
                out.append(r"\clearpage")
            if kicker_text:
                out.append(rf"\sectionkicker{{{escape_tex(kicker_text.upper())}}}")
            out.append(rf"\section*{{{md_inline_to_tex(heading_text, link_refs=False)}}}")
            if heading_text == "References":
                out.append(r"\begingroup\footnotesize\setlength{\parskip}{1.5pt}")
                out.append(r"\begin{enumerate}[leftmargin=2.1em, itemsep=2.2pt, topsep=3pt, parsep=0pt]")
                in_references = True
            continue

        # Subsection heading (### ...)
        if line.startswith("### "):
            close_itemize()
            close_refs()
            heading_text = line[4:].strip()
            if heading_text == "Introduction":
                out.append(r"\sectionkicker{INTRODUCTION}")
                out.append(r"\section*{Introduction}")
            else:
                out.append(rf"\subsection*{{{md_inline_to_tex(heading_text, link_refs=False)}}}")
            i += 1
            continue

        # Display equation block ($$ ... $$)
        if line.startswith("$$") and line.endswith("$$") and len(line) > 4:
            eq = line[2:-2].strip()
            out.append(f"\\begin{{equation*}}\n{eq}\n\\end{{equation*}}")
            i += 1
            continue

        # Indented continuation line inside bullet list (e.g., display equation or note under "- ...")
        if in_itemize and raw_line.startswith("  ") and not line.startswith("- "):
            if line.startswith("$$") and line.endswith("$$"):
                out.append(r"\[" + line[2:-2].strip() + r"\]")
            else:
                out.append(md_inline_to_tex(line))
            i += 1
            continue

        # Bullet item ("- ...")
        if line.startswith("- "):
            if not in_itemize:
                out.append(r"\begin{itemize}[leftmargin=1.4em, itemsep=3pt, topsep=4pt]")
                in_itemize = True
            out.append(r"\item " + md_inline_to_tex(line[2:].strip()))
            i += 1
            continue

        close_itemize()

        # Numbered table caption (**Table 1.** / **Table S1.**) + following table + optional italic footnote
        m_tcap = re.match(r"^\*\*Table\s+([A-Z]?\d+)\.\*\*\s+(.*)", line)
        if m_tcap:
            tab_id = m_tcap.group(1)
            tab_cap = m_tcap.group(2)
            i += 1
            while i < len(lines) and not lines[i].strip():
                i += 1
            rows: list[list[str]] = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                raw = lines[i].strip().strip("|")
                cells = [c.strip() for c in raw.split("|")]
                if not all(set(c) <= {"-", ":"} for c in cells):
                    rows.append(cells)
                i += 1
            # Optional italic footnote immediately after table
            footnote = None
            j = i
            while j < len(lines) and not lines[j].strip():
                j += 1
            if (
                j < len(lines)
                and lines[j].strip().startswith("*")
                and lines[j].strip().endswith("*")
                and not lines[j].strip().startswith("**")
                and not lines[j].strip().startswith("*Figure ")
            ):
                footnote = lines[j].strip()[1:-1]
                i = j + 1
            out.append(render_table_tex(rows, tab_cap, tab_id, footnote, twocolumn=twocolumn))
            continue

        # Single-panel figure (![alt](figures/foo.pdf) + *Figure N. ...*)
        m_img = re.match(r"!\[([^\]]*)\]\(([^)]+)\)", line)
        if m_img:
            pdf_rel = m_img.group(2)
            i += 1
            j = i
            while j < len(lines) and not lines[j].strip():
                j += 1
            fig_id = ""
            cap_text = m_img.group(1)
            if j < len(lines) and lines[j].strip().startswith("*Figure ") and lines[j].strip().endswith("*"):
                raw_cap = lines[j].strip()[1:-1]
                m_cap = re.match(r"Figure\s+([A-Z]?\d+)\.\s+(.*)", raw_cap)
                if m_cap:
                    fig_id = m_cap.group(1)
                    cap_text = m_cap.group(2)
                i = j + 1
            out.append(render_single_figure_tex(pdf_rel, cap_text, fig_id, twocolumn=twocolumn))
            continue

        # Numbered Reference item inside References section
        if in_references:
            m_ref = re.match(r"^(\d+)\.\s+(.*)", line)
            if m_ref:
                rnum = m_ref.group(1)
                rbody = md_inline_to_tex(m_ref.group(2), link_refs=False)
                out.append(rf"\item \hypertarget{{ref-{rnum}}}{{}}{rbody}")
                i += 1
                continue

        # Regular paragraph
        out.append(md_inline_to_tex(line) + "\n")
        i += 1

    close_itemize()
    close_refs()
    return "\n\n".join(abstract_paras), "\n\n".join(out)


def build_latex_document(
    *,
    eyebrow: str,
    meta_tex: str,
    running_left: str,
    running_right: str,
    abstract_tex: str,
    main_body_tex: str,
    supp_body_tex: str | None = None,
    standalone_supplement: bool = False,
    twocolumn: bool = False,
    line_numbers: bool = False,
) -> str:
    doc_opts = "10pt,letterpaper" + (",twocolumn" if twocolumn else "")
    margin_spec = "margin=0.72in,headheight=20pt,headsep=14pt,footskip=26pt" if twocolumn else "left=0.88in,right=0.88in,top=0.88in,bottom=0.84in,headheight=20pt,headsep=16pt,footskip=26pt"

    title_block = rf"""
{{\raggedright
\noindent\textsf{{\textbf{{\fontsize{{7.8}}{{10}}\selectfont\color{{accent}}{eyebrow}}}}}\par\vspace{{4pt}}
\noindent\textsf{{\textbf{{\fontsize{{16.5}}{{20.5}}\selectfont\color{{ink}}{escape_tex(TITLE_TEXT)}}}}}\par\vspace{{4pt}}
\noindent\textit{{\fontsize{{10.6}}{{14}}\selectfont\color{{muted}}{escape_tex(SUBTITLE_TEXT)}}}\par\vspace{{7pt}}
\noindent\textsf{{\textbf{{\fontsize{{9.6}}{{13}}\selectfont\color{{ink}}{AUTHORS_TEX}}}}}\par\vspace{{2pt}}
\noindent\textit{{\fontsize{{8.6}}{{11.8}}\selectfont\color{{muted}}{AFFILIATION_TEX} $\cdot$ {escape_tex(CORRESPONDENCE_TEXT)}}}\par\vspace{{5pt}}
\noindent\textsf{{\fontsize{{8.0}}{{10.5}}\selectfont\color{{muted}}{meta_tex}}}\par\vspace{{6pt}}
}}
\noindent\textcolor{{ink}}{{\rule{{\textwidth}}{{0.65pt}}}}\par\vspace{{10pt}}
"""

    abstract_block = ""
    if abstract_tex:
        abstract_block = rf"""
\begin{{tcolorbox}}[
  colback=tint,
  colframe=rulegray,
  boxrule=0.4pt,
  leftrule=2.0pt,
  borderline west={{2.0pt}}{{0pt}}{{accent}},
  arc=0pt,
  left=10pt,
  right=10pt,
  top=8pt,
  bottom=8pt
]
\noindent\textsf{{\textbf{{\fontsize{{8.4}}{{11}}\selectfont\color{{accent}}ABSTRACT}}}}\par\vspace{{4pt}}
{{\fontsize{{9.3}}{{13.2}}\selectfont\setlength{{\parskip}}{{4.5pt}}
{abstract_tex}
}}
\end{{tcolorbox}}
\vspace{{8pt}}
"""

    if twocolumn:
        frontmatter = rf"\twocolumn[\begin{{@twocolumnfalse}}{title_block}{abstract_block}\end{{@twocolumnfalse}}]"
    else:
        frontmatter = title_block + abstract_block

    supp_setup = r"""
\setcounter{figure}{0}
\setcounter{table}{0}
\renewcommand{\thefigure}{S\arabic{figure}}
\renewcommand{\thetable}{S\arabic{table}}
"""

    body_parts: list[str] = []
    if standalone_supplement:
        body_parts.append(supp_setup)
        body_parts.append(main_body_tex)
    else:
        body_parts.append(main_body_tex)
        if supp_body_tex:
            body_parts.append(r"\clearpage")
            body_parts.append(supp_setup)
            body_parts.append(supp_body_tex)

    lineno_pkg = r"\usepackage{lineno}" if line_numbers else ""
    lineno_on = r"\linenumbers" if line_numbers else ""

    return rf"""\documentclass[{doc_opts}]{{article}}

\usepackage[{margin_spec}]{{geometry}}
\usepackage{{fontspec}}
\usepackage{{microtype}}
\usepackage{{amsmath,amssymb}}
\usepackage{{graphicx}}
\usepackage{{booktabs}}
\usepackage{{tabularx}}
\usepackage{{xcolor}}
\usepackage{{tcolorbox}}
\tcbuselibrary{{skins}}
\usepackage{{titlesec}}
\usepackage{{fancyhdr}}
\usepackage{{caption}}
\usepackage{{enumitem}}
\usepackage{{setspace}}
\usepackage{{needspace}}
{lineno_pkg}
\usepackage[
  colorlinks=true,
  linkcolor=accent,
  urlcolor=accent,
  citecolor=accent,
  pdftitle={{{escape_tex(TITLE_TEXT)}}},
  pdfauthor={{{escape_tex(AUTHORS_TEXT)}}}
]{{hyperref}}

% Typography: Palatino serif body, Helvetica Neue sans headings, Menlo code
\setmainfont{{Palatino}}[Ligatures=TeX]
\setsansfont{{Helvetica Neue}}[Scale=0.92]
\setmonofont{{Menlo}}[Scale=0.78]

% Palette
\definecolor{{ink}}{{HTML}}{{141414}}
\definecolor{{accent}}{{HTML}}{{1B4F72}}
\definecolor{{muted}}{{HTML}}{{525860}}
\definecolor{{codeink}}{{HTML}}{{26323D}}
\definecolor{{rulegray}}{{HTML}}{{D2D7DC}}
\definecolor{{tint}}{{HTML}}{{F7F8FA}}

\color{{ink}}
\setstretch{{1.14}}
\setlength{{\parindent}}{{0pt}}
\setlength{{\parskip}}{{5.2pt}}
\setlength{{\columnsep}}{{18pt}}
\emergencystretch=1.5em

% Inline code styling
\newcommand{{\code}}[1]{{\texttt{{\color{{codeink}}#1}}}}

% Section kickers & headings
\newcommand{{\sectionkicker}}[1]{{%
  \par\addvspace{{12pt}}%
  \Needspace{{8\baselineskip}}%
  \noindent\textsf{{\textbf{{\fontsize{{7.2}}{{9}}\selectfont\color{{accent}}#1}}}}\par\nobreak\vspace{{1.5pt}}%
}}
\titleformat{{\section}}
  {{\sffamily\bfseries\fontsize{{12.0}}{{15.0}}\selectfont\color{{ink}}}}
  {{}}{{0pt}}{{}}
\titlespacing*{{\section}}{{0pt}}{{2pt}}{{4.5pt}}

\titleformat{{\subsection}}
  {{\sffamily\bfseries\fontsize{{9.7}}{{13.0}}\selectfont\color{{ink}}}}
  {{}}{{0pt}}{{}}
\titlespacing*{{\subsection}}{{0pt}}{{8.5pt}}{{3pt}}

% Float & caption tuning
\renewcommand{{\topfraction}}{{0.92}}
\renewcommand{{\bottomfraction}}{{0.85}}
\renewcommand{{\textfraction}}{{0.07}}
\renewcommand{{\floatpagefraction}}{{0.80}}
\captionsetup{{
  font={{small,color=muted}},
  labelfont={{sf,bf,color=ink}},
  labelsep=period,
  justification=justified,
  singlelinecheck=false,
  skip=5pt
}}

% Running headers & footers
\pagestyle{{fancy}}
\fancyhf{{}}
\fancyhead[L]{{\fontsize{{8.2}}{{10}}\selectfont\color{{muted}}\textit{{{running_left}}}}}
\fancyhead[R]{{\fontsize{{7.5}}{{10}}\selectfont\color{{muted}}\textsf{{{running_right}}}}}
\fancyfoot[C]{{\fontsize{{8.6}}{{10}}\selectfont\color{{muted}}\thepage}}
\renewcommand{{\headrulewidth}}{{0.4pt}}
\renewcommand{{\headrule}}{{\hbox to\headwidth{{\color{{rulegray}}\leaders\hrule height \headrulewidth\hfill}}}}
\renewcommand{{\footrulewidth}}{{0pt}}

\fancypagestyle{{plain}}{{
  \fancyhf{{}}
  \fancyfoot[C]{{\fontsize{{8.6}}{{10}}\selectfont\color{{muted}}\thepage}}
  \renewcommand{{\headrulewidth}}{{0pt}}
}}

\begin{{document}}
\thispagestyle{{plain}}
{frontmatter}
{lineno_on}

{"".join(body_parts)}

\end{{document}}
"""


def compile_xelatex(tex_path: Path, out_pdf: Path, xelatex_bin: str) -> None:
    """Run XeLaTeX twice so labels, citations, and float pages settle cleanly."""
    for run_idx in range(2):
        res = subprocess.run(
            [xelatex_bin, "-interaction=nonstopmode", "-halt-on-error", tex_path.name],
            cwd=tex_path.parent,
            capture_output=True,
            text=True,
            check=False,
        )
        if res.returncode != 0:
            tail = "\n".join(res.stdout.splitlines()[-45:])
            raise RuntimeError(f"xelatex failed on {tex_path.name} (pass {run_idx + 1}):\n{tail}")
    built_pdf = tex_path.with_suffix(".pdf")
    shutil.copy2(built_pdf, out_pdf)
    print(f"Compiled: {out_pdf.relative_to(REPO_ROOT)} ({out_pdf.stat().st_size / 1e6:.2f} MB)")


def main() -> None:
    parser = argparse.ArgumentParser(description="Build frozen XeLaTeX preprint PDFs.")
    parser.add_argument("--sync-figures", action="store_true", help="Re-export vector PDFs from source SVGs.")
    parser.add_argument("--twocolumn", action="store_true", help="Compile in two-column layout.")
    parser.add_argument("--line-numbers", action="store_true", help="Add margin line numbers for peer review.")
    args = parser.parse_args()

    xelatex_bin = find_xelatex()
    raw_md = MANUSCRIPT_MD.read_text(encoding="utf-8")
    if SUPPLEMENT_MARKER not in raw_md:
        raise ValueError(f"Expected {SUPPLEMENT_MARKER} in {MANUSCRIPT_MD}")

    main_md, supp_md = (s.strip() for s in raw_md.split(SUPPLEMENT_MARKER, 1))
    sync_vector_figures(raw_md, force=args.sync_figures)

    LATEX_DIR.mkdir(parents=True, exist_ok=True)
    abstract_tex, main_body_tex = md_body_to_tex(main_md, is_supplement=False, twocolumn=args.twocolumn)
    _, supp_body_tex = md_body_to_tex(supp_md, is_supplement=True, twocolumn=args.twocolumn)

    # 1. Main Manuscript PDF
    main_tex = build_latex_document(
        eyebrow=r"PREPRINT $\cdot$ BIOINFORMATICS / CANCER GENOMICS",
        meta_tex=rf"Varcode {TAG} $\cdot$ December 2026 $\cdot$ Code \& reproducible public benchmarks: \href{{https://github.com/openvax/varcode}}{{github.com/openvax/varcode}}",
        running_left=r"Rubinsteyn et al. $\cdot$ Varcode",
        running_right=r"Preprint $\cdot$ December 2026",
        abstract_tex=abstract_tex,
        main_body_tex=main_body_tex,
        supp_body_tex=None,
        standalone_supplement=False,
        twocolumn=args.twocolumn,
        line_numbers=args.line_numbers,
    )
    main_tex_path = LATEX_DIR / "main.tex"
    main_tex_path.write_text(main_tex, encoding="utf-8")
    compile_xelatex(main_tex_path, OUT_MAIN_PDF, xelatex_bin)

    # 2. Supplementary Information PDF
    supp_tex = build_latex_document(
        eyebrow=r"SUPPLEMENTARY INFORMATION $\cdot$ PREPRINT",
        meta_tex=rf"Supplementary Methods and Tables S1--S3 $\cdot$ Varcode {TAG} $\cdot$ \href{{https://github.com/openvax/varcode}}{{github.com/openvax/varcode}}",
        running_left=r"Rubinsteyn et al. $\cdot$ Varcode (Supplementary Information)",
        running_right=r"Supplement $\cdot$ December 2026",
        abstract_tex="",
        main_body_tex=supp_body_tex,
        supp_body_tex=None,
        standalone_supplement=True,
        twocolumn=args.twocolumn,
        line_numbers=args.line_numbers,
    )
    supp_tex_path = LATEX_DIR / "supplement.tex"
    supp_tex_path.write_text(supp_tex, encoding="utf-8")
    compile_xelatex(supp_tex_path, OUT_SUPP_PDF, xelatex_bin)

    # 3. Combined Main + Supplement PDF (single-file upload option)
    combined_tex = build_latex_document(
        eyebrow=r"PREPRINT $\cdot$ BIOINFORMATICS / CANCER GENOMICS",
        meta_tex=rf"Varcode {TAG} $\cdot$ December 2026 $\cdot$ Main Manuscript + Supplementary Information $\cdot$ \href{{https://github.com/openvax/varcode}}{{github.com/openvax/varcode}}",
        running_left=r"Rubinsteyn et al. $\cdot$ Varcode",
        running_right=r"Preprint $\cdot$ December 2026",
        abstract_tex=abstract_tex,
        main_body_tex=main_body_tex,
        supp_body_tex=supp_body_tex,
        standalone_supplement=False,
        twocolumn=args.twocolumn,
        line_numbers=args.line_numbers,
    )
    combined_tex_path = LATEX_DIR / "combined.tex"
    combined_tex_path.write_text(combined_tex, encoding="utf-8")
    compile_xelatex(combined_tex_path, OUT_COMBINED_PDF, xelatex_bin)


if __name__ == "__main__":
    main()
