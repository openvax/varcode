# Varcode Preprint Snapshot (`v14.7.4`)

This directory is a **frozen, self-contained, XeLaTeX-compiled preprint snapshot** of **Varcode** (`v14.7.4`). It evaluates 100% public human, canine, murine, and viral benchmark datasets (zero private patient cohorts, zero internal engineering Appendices) and is **completely decoupled** from the living Technical Report in [`docs/technical-report.md`](../docs/technical-report.md).

## Output Files

| File | Purpose | Contents |
| --- | --- | --- |
| [`varcode-preprint-main.pdf`](varcode-preprint-main.pdf) | **Main Manuscript** | Title, Authors, Abstract, Introduction (Table 1, Fig. 1), Results (Figs. 2–6, Tables 2–4), Discussion, Methods, Declarations, References (1–22) — compiled via XeLaTeX with vector PDF figures |
| [`varcode-preprint-supplement.pdf`](varcode-preprint-supplement.pdf) | **Supplementary Information** | Supplementary Methods (display equations for per-copy polyploid slot partitioning and disjoint altered intervals), Supplementary Tables S1–S3 |
| [`varcode-preprint-combined.pdf`](varcode-preprint-combined.pdf) | **Combined single-PDF** | Main Manuscript + Supplementary Information in one file (zero Appendices) |
| [`manuscript.md`](manuscript.md) | **Frozen Markdown source** | Edit this file to refine the preprint without affecting the living Technical Report |
| [`figures/`](figures/) | **Frozen vector PDF figures** | Crisp vector PDFs converted from SVGs (`rsvg-convert -f pdf`) |
| [`latex/`](latex/) | **Generated `.tex` sources** | `main.tex`, `supplement.tex`, `combined.tex` (ready if a journal requests LaTeX source) |

## Rebuilding the Preprint

```bash
python preprint/build_preprint.py                   # standard 1-column preprint
python preprint/build_preprint.py --line-numbers    # with margin line numbers for journal review
python preprint/build_preprint.py --twocolumn       # 2-column layout variant
python preprint/build_preprint.py --sync-figures    # re-export vector PDFs from source SVGs
```

Rebuilding the living Technical Report (`python scripts/build_technical_report.py`) **never modifies** `preprint/`.

## Submission Metadata (Draft for bioRxiv)

- **Title:** Varcode: Haplotype- and isoform-aware variant effect prediction for neoantigen discovery and comparative cancer genomics
- **Subject Area:** Bioinformatics *(secondary / alternative: Cancer Biology, Genomics)*
- **Article Type:** New Results *(or Tools and Resources)*
- **Authors:**
  1. **Alex Rubinsteyn**\* — Personalized Immunotherapy Research Lab (PIRL), Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA; Hammer Lab, Department of Genetics and Genomic Sciences, Icahn School of Medicine at Mount Sinai, New York, NY, USA (`alex.rubinsteyn@unc.edu`)
  2. **Timothy J. O’Donnell** — Hammer Lab, Department of Genetics and Genomic Sciences, Icahn School of Medicine at Mount Sinai, New York, NY, USA
  3. **Tavi Nathanson** — Hammer Lab, Department of Genetics and Genomic Sciences, Icahn School of Medicine at Mount Sinai, New York, NY, USA
  4. **Arun Ahuja** — Hammer Lab, Department of Genetics and Genomic Sciences, Icahn School of Medicine at Mount Sinai, New York, NY, USA
  5. **Julia Kodysh** — Hammer Lab, Department of Genetics and Genomic Sciences, Icahn School of Medicine at Mount Sinai, New York, NY, USA
  6. **B. Arman Aksoy** — Hammer Lab, Department of Genetics and Genomic Sciences, Icahn School of Medicine at Mount Sinai, New York, NY, USA
  7. **Joshua Kravitz** — Hammer Lab, Department of Genetics and Genomic Sciences, Icahn School of Medicine at Mount Sinai, New York, NY, USA
  8. **Lee-kai Wang** — Hammer Lab, Department of Genetics and Genomic Sciences, Icahn School of Medicine at Mount Sinai, New York, NY, USA
  9. **Eliza Chang** — Hammer Lab, Department of Genetics and Genomic Sciences, Icahn School of Medicine at Mount Sinai, New York, NY, USA
  10. **Jacqueline Buros Novik** — Hammer Lab, Department of Genetics and Genomic Sciences, Icahn School of Medicine at Mount Sinai, New York, NY, USA
  11. **Jeffrey Hammerbacher** — Hammer Lab, Department of Genetics and Genomic Sciences, Icahn School of Medicine at Mount Sinai, New York, NY, USA
- **License (recommended):** CC-BY 4.0
- **Data Availability:** All public cancer cohorts, reference assemblies, and viral fixtures are publicly available via NCBI, Zenodo, Ensembl, and published supplements (Supplementary Table S1). Code is open-source under Apache-2.0 at `https://github.com/openvax/varcode` (`v14.7.4`).
- **Human Subjects / Ethics:** Secondary analysis of publicly available, de-identified reference cell-line and published benchmark datasets only.

## Pre-Upload Checklist

- [ ] Confirm spelling, current affiliations (if any co-authors prefer listing both historical Hammer Lab and current affiliations), ORCIDs, and manuscript submission consent with all Hammer Lab co-authors.
- [ ] Finalize the **Competing Interests** and **Funding** statements in `preprint/manuscript.md` and re-run `python preprint/build_preprint.py`.
- [ ] Optionally mint a **Zenodo DOI** for the tagged `v14.7.4` GitHub release and insert it into `Data and code availability`.
- [ ] Verify all 22 reference DOIs resolve cleanly before uploading to bioRxiv.
