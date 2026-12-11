"""Integrity checks for the living Technical Report and decoupled Preprint Snapshot."""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DOCS_DIR = ROOT / "docs"
REPORT_MD = DOCS_DIR / "technical-report.md"
REPORT_ASSETS = DOCS_DIR / "assets" / "technical-report"
PREPRINT_DIR = ROOT / "preprint"
BENCHMARK_RESULTS = ROOT / "benchmarks" / "technical_report" / "results"

EXPECTED_COAUTHORS = [
    "Alex Rubinsteyn",
    "Timothy J. O’Donnell",
    "Tavi Nathanson",
    "Arun Ahuja",
    "Jeffrey Hammerbacher",
]

EXPECTED_ACKNOWLEDGEMENTS = [
    "Julia Kodysh",
    "B. Arman Aksoy",
    "Joshua Kravitz",
    "Lee-kai Wang",
    "Eliza Chang",
    "Jacqueline Buros Novik",
    "Tuomas Tikkanen",
    "Ye Chang",
    "Georges Bedran",
]


def test_technical_report_markdown_structure():
    assert REPORT_MD.is_file()
    text = REPORT_MD.read_text(encoding="utf-8")
    assert "<!-- PART: SUPPLEMENT -->" in text
    assert "<!-- PART: APPENDICES -->" in text
    byline = text.splitlines()[4]
    for author in EXPECTED_COAUTHORS:
        assert author in byline, f"Missing co-author in technical report byline: {author}"
    for person in EXPECTED_ACKNOWLEDGEMENTS:
        assert person not in byline, f"Smaller contributor should be in Acknowledgements, not byline: {person}"
        assert person in text, f"Missing acknowledged contributor in technical report: {person}"
    # No unrendered raw LaTeX display math in MkDocs / ReportLab Markdown
    assert "$$" not in text
    assert "\\mathcal{" not in text


def test_technical_report_figures_and_compiled_outputs():
    if not REPORT_ASSETS.exists():
        pytest.skip("docs/assets/technical-report is excluded from source distributions")
    text = REPORT_MD.read_text(encoding="utf-8")
    figs = re.findall(r"\((assets/technical-report/figures/[^)]+\.svg)\)", text)
    assert len(figs) == 6
    for rel in figs:
        fig_path = DOCS_DIR / rel
        assert fig_path.is_file() and fig_path.stat().st_size > 1_000, rel

    pdf = REPORT_ASSETS / "varcode-technical-report.pdf"
    docx = REPORT_ASSETS / "varcode-technical-report.docx"
    assert pdf.is_file() and pdf.stat().st_size > 100_000
    assert docx.is_file() and docx.stat().st_size > 100_000


def test_preprint_snapshot_decoupled_and_complete():
    if not PREPRINT_DIR.exists():
        pytest.skip("preprint/ is excluded from source distributions")
    manuscript = (PREPRINT_DIR / "manuscript.md").read_text(encoding="utf-8")
    assert "<!-- PART: SUPPLEMENT -->" in manuscript
    assert "<!-- PART: APPENDICES -->" not in manuscript
    byline = manuscript.splitlines()[4]
    for author in EXPECTED_COAUTHORS:
        assert author in byline, f"Missing co-author in preprint byline: {author}"
    for person in EXPECTED_ACKNOWLEDGEMENTS:
        assert person not in byline, f"Smaller contributor should be in Acknowledgements, not byline: {person}"
        assert person in manuscript, f"Missing acknowledged contributor in preprint: {person}"

    figs = re.findall(r"\((figures/[^)]+\.pdf)\)", manuscript)
    assert len(figs) == 6
    for rel in figs:
        fig_path = PREPRINT_DIR / rel
        assert fig_path.is_file() and fig_path.stat().st_size > 1_000, rel

    for pdf_name in (
        "varcode-preprint-main.pdf",
        "varcode-preprint-supplement.pdf",
        "varcode-preprint-combined.pdf",
    ):
        p = PREPRINT_DIR / pdf_name
        assert p.is_file() and p.stat().st_size > 20_000, pdf_name

    for tex_name in ("main.tex", "supplement.tex", "combined.tex"):
        t = PREPRINT_DIR / "latex" / tex_name
        assert t.is_file() and t.stat().st_size > 1_000, tex_name


def test_benchmark_results_json_complete():
    if not BENCHMARK_RESULTS.exists():
        pytest.skip("benchmarks/ is excluded from source distributions")
    expected_jsons = [
        "benchmark_1_somatic_cohorts.json",
        "benchmark_2_vep_concordance.json",
        "benchmark_3_phasing_germline.json",
        "benchmark_4_structural_variants.json",
        "benchmark_5_ncorfs_created_orfs.json",
        "benchmark_6_multispecies_native.json",
    ]
    for name in expected_jsons:
        path = BENCHMARK_RESULTS / name
        assert path.is_file(), name
        data = json.loads(path.read_text(encoding="utf-8"))
        assert isinstance(data, dict) and data
