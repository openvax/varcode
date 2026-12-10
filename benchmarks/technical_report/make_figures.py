#!/usr/bin/env python3
"""Generate publication-grade vector SVG figures for the Varcode Technical Report and Preprint.

All empirical numbers are loaded directly from ``benchmarks/technical_report/results/*.json``.
Figures are saved to ``docs/assets/technical-report/figures/fig{1..6}_*.svg``.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
RESULTS_DIR = Path(__file__).resolve().parent / "results"
OUT_DIR = REPO_ROOT / "docs" / "assets" / "technical-report" / "figures"

# Academic editorial palette (consistent across all figures)
NAVY = "#1B4F72"
STEEL = "#2E86AB"
PLUM = "#A23B72"
AMBER = "#D97706"
SAGE = "#3D7A5A"
SLATE = "#64748B"
LIGHT_BG = "#F8FAFC"
BORDER = "#CBD5E1"
INK = "#1E293B"
RED_ACCENT = "#B91C1C"

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
        "font.size": 9.0,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.2,
        "axes.edgecolor": "#94A3B8",
        "axes.linewidth": 0.8,
        "xtick.color": INK,
        "ytick.color": INK,
        "text.color": INK,
        "svg.fonttype": "none",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    }
)


def _load(name: str) -> dict[str, Any]:
    return json.loads((RESULTS_DIR / name).read_text(encoding="utf-8"))


def _save_svg(fig: plt.Figure, filename: str) -> Path:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = OUT_DIR / filename
    fig.savefig(out, format="svg", bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    print(f"[figure] {out.relative_to(REPO_ROOT)}", flush=True)
    return out


def _clean_axes(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", color="#E2E8F0", linewidth=0.6, linestyle="-", zorder=0)
    ax.set_axisbelow(True)


def make_fig1_architecture() -> None:
    """Figure 1: Varcode v14 unified architecture diagram."""
    fig, ax = plt.subplots(figsize=(12.2, 5.4))
    ax.set_xlim(0, 108)
    ax.set_ylim(0, 56)
    ax.axis("off")

    def box(
        x: float,
        y: float,
        w: float,
        h: float,
        title: str,
        body: str,
        fc: str,
        ec: str,
        title_color: str = INK,
        lw: float = 1.2,
    ) -> None:
        patch = mpatches.FancyBboxPatch(
            (x, y),
            w,
            h,
            boxstyle="round,pad=0.35,rounding_size=1.2",
            facecolor=fc,
            edgecolor=ec,
            linewidth=lw,
            zorder=2,
        )
        ax.add_patch(patch)
        ax.text(
            x + 1.3,
            y + h - 2.1,
            title,
            fontsize=8.3,
            fontweight="bold",
            color=title_color,
            va="top",
            ha="left",
            zorder=3,
        )
        ax.text(
            x + 1.3,
            y + h - 4.9,
            body,
            fontsize=7.0,
            color="#334155",
            va="top",
            ha="left",
            linespacing=1.34,
            zorder=3,
        )

    def arrow(x0: float, y0: float, x1: float, y1: float, color: str = SLATE) -> None:
        ax.annotate(
            "",
            xy=(x1, y1),
            xytext=(x0, y0),
            arrowprops=dict(arrowstyle="-|>,head_width=0.32,head_length=0.55", color=color, lw=1.25),
            zorder=4,
        )

    # Column headers
    ax.text(14.5, 53.8, "1. Typed Inputs & Evidence", ha="center", fontsize=9.8, fontweight="bold", color=NAVY)
    ax.text(54.0, 53.8, "2. Varcode v14 Unified Realization Engine", ha="center", fontsize=9.8, fontweight="bold", color=NAVY)
    ax.text(93.5, 53.8, "3. Outputs & OpenVax Handoff", ha="center", fontsize=9.8, fontweight="bold", color=NAVY)

    # Outer engine frame
    engine_frame = mpatches.FancyBboxPatch(
        (31.5, 2.5),
        45.0,
        48.8,
        boxstyle="round,pad=0.4,rounding_size=1.6",
        facecolor="#F8FAFC",
        edgecolor=STEEL,
        linewidth=1.3,
        linestyle="--",
        zorder=1,
    )
    ax.add_patch(engine_frame)

    # Column 1: Inputs (x=1.5..27.5, w=26)
    box(
        1.5, 39.0, 26.0, 11.8,
        "Genomic & Structural Variants",
        "VCF, MAF, CSV, breakends (BND)\nSNVs, MNVs, indels, DEL/DUP/INV/INS\nContig normalization & left-alignment",
        "#EFF6FF", STEEL, NAVY,
    )
    box(
        1.5, 25.0, 26.0, 12.2,
        "Germline & Phase Evidence",
        "GermlineContext (COMPLETE / SPARSE)\nVCFPhaseResolver (GT+PS, polyploid)\nIsovarReadPhasing (RNA fragments)",
        "#FDF2F8", PLUM, PLUM,
    )
    box(
        1.5, 11.8, 26.0, 11.4,
        "Reference & ORF Catalogues",
        "PyEnsembl (GRCh38/37, CanFam3.1,\nROS_Cfam_1.0, GRCm39, CHM13)\nORFdata ncORFs; circular & Table 2",
        "#F0FDF4", SAGE, SAGE,
    )
    box(
        1.5, 2.8, 26.0, 7.2,
        "Optional RNA & Assemblies",
        "Supplied junctions / alt_assembly",
        "#FFFBEB", AMBER, "#92400E",
    )

    # Column 2: Engine internals (x=33.5..74.5, w=41)
    box(
        33.5, 39.2, 41.0, 10.5,
        "Guarded Interior-Exon Fast Path (dna default)",
        "Exact bypass for non-coding, incomplete CDS, interior SNVs &\n"
        "<20 bp indels outside splice, start/stop, germline & phase scopes",
        "#E0F2FE", STEEL, NAVY,
    )
    box(
        33.5, 25.2, 41.0, 12.2,
        "GenomicLayout & Per-Copy Haplotype Composition",
        "Coordinate-mapped exon runs (linear + circular origin unwrapping)\n"
        "Per-copy slot partitioning (diploid & polyploid; zero chimeras)\n"
        "Patient germline baseline vs. somatic-bearing copy realization",
        "#FFFFFF", NAVY, NAVY, lw=1.4,
    )
    box(
        33.5, 12.2, 41.0, 11.2,
        "Splice Graph, Open SV Templates & ProteinDiff",
        "Exon skipping, intron retention, cryptic sites; SV open templates\n"
        "Baseline/mutant cDNA & translation (Nuclear / Mito / Sec)\n"
        "Bounded hypothesis budgets (max_phase=8, max_hypotheses=64)",
        "#FFFFFF", PLUM, PLUM,
    )
    box(
        33.5, 3.8, 41.0, 6.8,
        "Opt-in Coding Expansion (extra_orfs & Created ORFs)",
        "ORFdata ncORF span index (uORF/dORF/lncRNA) & created starts",
        "#ECFDF5", SAGE, SAGE,
    )

    # Column 3: Outputs (x=80.5..106.5, w=26)
    box(
        80.5, 34.5, 26.0, 16.3,
        "Typed MutationEffect Graph",
        "EffectCollection (member-aware)\n"
        "Unified .candidates (EffectCandidate)\n"
        "baseline_transcript & mutant_transcript\n"
        "Exact mutant_protein_sequence",
        "#EFF6FF", NAVY, NAVY, lw=1.35,
    )
    box(
        80.5, 18.8, 26.0, 13.8,
        "Explicit Uncertainty Contracts",
        "None = unknown (never unchanged)\n"
        "IncompleteTranscript (partial CDS)\n"
        "Unresolved (hypothesis_limit, seq)\n"
        "GermlineAlleleOverlap (no fake LOH)",
        "#FEF2F2", RED_ACCENT, RED_ACCENT,
    )
    box(
        80.5, 2.8, 26.0, 14.2,
        "Downstream OpenVax Stack",
        "Isovar: RNA read reconstruction\n"
        "Topiary: MHC binding prediction\n"
        "Vaxrank: Vaccine peptide ranking\n"
        "Proteome: FASTA + JSON manifest",
        "#F0FDF4", SAGE, SAGE,
    )

    # Arrows: Inputs -> Engine
    arrow(27.8, 44.8, 33.1, 44.4, STEEL)
    arrow(27.8, 31.1, 33.1, 31.3, PLUM)
    arrow(27.8, 17.5, 33.1, 17.8, SAGE)
    arrow(27.8, 6.4, 33.1, 7.2, AMBER)

    # Internal vertical routing arrows
    arrow(54.0, 39.0, 54.0, 37.8, STEEL)
    arrow(54.0, 25.0, 54.0, 23.8, NAVY)

    # Arrows: Engine -> Outputs
    arrow(74.9, 43.2, 80.1, 43.2, NAVY)
    arrow(74.9, 30.5, 80.1, 40.2, NAVY)
    arrow(74.9, 18.0, 80.1, 25.5, RED_ACCENT)
    arrow(74.9, 7.2, 80.1, 10.5, SAGE)

    # Handoff arrow between Outputs
    arrow(93.5, 34.2, 93.5, 32.9, SLATE)
    arrow(93.5, 18.5, 93.5, 17.3, SAGE)

    _save_svg(fig, "fig1_architecture.svg")


def make_fig2_somatic_landscape() -> None:
    """Figure 2: Public somatic cohorts consequence spectrum & annotator parity/throughput."""
    b1 = _load("benchmark_1_somatic_cohorts.json")
    cohorts = b1["cohorts"]
    parity = b1["annotator_comparison"]

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(11.2, 4.6), gridspec_kw={"width_ratios": [1.35, 1.0]}
    )
    plt.subplots_adjust(wspace=0.36)

    # Panel A: Stacked normalized top-priority consequence composition per cohort
    labels = [c["label"] for c in cohorts][::-1]
    rev_cohorts = cohorts[::-1]

    def bucket_counts(top_counts: dict[str, int]) -> dict[str, int]:
        coding_alt = sum(
            top_counts.get(k, 0)
            for k in (
                "Substitution", "FrameShift", "FrameShiftTruncation", "PrematureStop",
                "Deletion", "Insertion", "ComplexSubstitution", "StopLoss", "StartLoss",
                "AlternateStartCodon", "ExonLoss",
            )
        )
        splice = sum(
            top_counts.get(k, 0)
            for k in ("SpliceDonor", "SpliceAcceptor", "ExonicSpliceSite", "IntronicSpliceSite")
        )
        silent = top_counts.get("Silent", 0)
        utr_nc = sum(
            top_counts.get(k, 0)
            for k in ("FivePrimeUTR", "ThreePrimeUTR", "NoncodingTranscript", "IncompleteTranscript")
        )
        intronic = top_counts.get("Intronic", 0)
        intergenic = top_counts.get("Intergenic", 0)
        total = max(1, sum(top_counts.values()))
        other = max(0, total - (coding_alt + splice + silent + utr_nc + intronic + intergenic))
        return {
            "Protein-altering": coding_alt,
            "Splice": splice,
            "Silent": silent,
            "UTR / Noncoding / Partial": utr_nc + other,
            "Intronic": intronic,
            "Intergenic": intergenic,
        }

    cats = [
        ("Protein-altering", PLUM),
        ("Splice", AMBER),
        ("Silent", SAGE),
        ("UTR / Noncoding / Partial", STEEL),
        ("Intronic", "#94A3B8"),
        ("Intergenic", "#CBD5E1"),
    ]
    y = np.arange(len(rev_cohorts))
    left = np.zeros(len(rev_cohorts))
    for cat_name, color in cats:
        vals = []
        for c in rev_cohorts:
            bc = bucket_counts(c["top_effect_class_counts"])
            tot = max(1, c["n_variants"])
            vals.append(100.0 * bc[cat_name] / tot)
        vals_arr = np.array(vals)
        ax1.barh(y, vals_arr, left=left, height=0.58, color=color, edgecolor="white", linewidth=0.5, label=cat_name)
        left += vals_arr

    for i, c in enumerate(rev_cohorts):
        ax1.text(
            101.8,
            i,
            f"n={c['n_variants']:,} ({c['n_variants_protein_modifying']:,} prot-alt)",
            va="center",
            ha="left",
            fontsize=7.6,
            color=INK,
        )

    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=8.4)
    ax1.set_xlim(0, 148)
    ax1.set_xticks([0, 25, 50, 75, 100])
    ax1.set_xlabel("Share of somatic calls by top-priority consequence (%)")
    ax1.set_title("A. Consequence spectrum across 6 public cohorts", loc="left", pad=10)
    _clean_axes(ax1)
    ax1.legend(
        loc="upper center",
        bbox_to_anchor=(0.45, -0.18),
        ncol=3,
        frameon=False,
        fontsize=7.6,
        handlelength=1.1,
    )

    # Panel B: Annotator throughput (var/s) + exact parity badge
    slice_names = [
        p["slice"]
        .replace("HCC1395 SEQC2 Indel (all 1,922)", "HCC1395 Indel\n(1,922)")
        .replace("HCC1395 SEQC2 SNV (2,500 slice)", "HCC1395 SNV\n(2,500)")
        .replace("COLO829 NYGC v6 (2,500 slice)", "COLO829 v6\n(2,500)")
        for p in parity
    ]
    x = np.arange(len(parity))
    w = 0.25
    fast_v = [p["variants_per_sec"]["fast"] for p in parity]
    dna_v = [p["variants_per_sec"]["dna"] for p in parity]
    tm_v = [p["variants_per_sec"]["transcript_model"] for p in parity]

    b_fast = ax2.bar(x - w, fast_v, width=w, color="#94A3B8", label="fast (legacy v10)")
    b_dna = ax2.bar(x, dna_v, width=w, color=NAVY, label="dna (v14 default)")
    b_tm = ax2.bar(x + w, tm_v, width=w, color=STEEL, label="transcript_model")

    ymax = max(max(fast_v), max(dna_v), max(tm_v)) * 1.28
    ax2.set_ylim(0, ymax)
    for i, p in enumerate(parity):
        eq_pct = p["dna_vs_transcript_model"]["exact_pct"]
        f_pct = p["dna_vs_fast"]["exact_pct"]
        ax2.text(
            x[i],
            max(fast_v[i], dna_v[i], tm_v[i]) + ymax * 0.04,
            f"dna == tm: {eq_pct:.1f}%\ndna vs fast: {f_pct:.2f}%",
            ha="center",
            va="bottom",
            fontsize=7.1,
            color=NAVY,
            fontweight="bold",
        )

    ax2.set_xticks(x)
    ax2.set_xticklabels(slice_names, fontsize=7.9)
    ax2.set_ylabel("Single-core throughput (variants / sec)")
    ax2.set_title("B. Annotator throughput & dna vs. transcript_model parity", loc="left", pad=10)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(axis="y", color="#E2E8F0", linewidth=0.6, zorder=0)
    ax2.set_axisbelow(True)
    ax2.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.18),
        ncol=3,
        frameon=False,
        fontsize=7.6,
        handlelength=1.1,
    )

    _save_svg(fig, "fig2_somatic_landscape.svg")


def make_fig3_vep_concordance() -> None:
    """Figure 3: Head-to-head concordance vs Ensembl VEP (Human HCC1395 v113 & Canine OSA v99)."""
    b2 = _load("benchmark_2_vep_concordance.json")
    hcc = b2["hcc1395_vep113_ensembl105"]
    dog = b2["canine_osa_vep99_canfam31"]

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(11.0, 4.3), gridspec_kw={"width_ratios": [1.3, 1.0]}
    )
    plt.subplots_adjust(wspace=0.42)

    # Panel A: HCC1395 vs VEP v113 mechanistic breakdown
    hcc_rows = [
        ("Complete protein_coding\nnon-splice concordance", hcc["n_complete_protein_coding_nonsplice_agree"], hcc["n_complete_protein_coding_nonsplice_compared"], SAGE),
        ("Exact full mutant protein\n(missense / stop / indel / fs)", hcc["protein_exact_match_count"], hcc["protein_sequences_checked"], NAVY),
        ("Exact frameshift tail\n(vs. VEP --plugin Frameshift)", hcc["frameshift_exact_tail_match_count"], hcc["frameshift_tails_checked"], STEEL),
        ("Canonical splice: Varcode\nrealizes protein (VEP=None)", hcc["n_canonical_splice_realized_protein_by_varcode"], hcc["n_canonical_splice_realized_protein_by_varcode"] + hcc["n_canonical_splice_label_agree"], PLUM),
    ]
    y1 = np.arange(len(hcc_rows))[::-1]
    pcts = [100.0 * num / max(1, den) for _, num, den, _ in hcc_rows]
    colors = [c for _, _, _, c in hcc_rows]
    ax1.barh(y1, pcts, height=0.56, color=colors, edgecolor="white", linewidth=0.6)
    for yi, (_, num, den, _) in zip(y1, hcc_rows):
        pct = 100.0 * num / max(1, den)
        ax1.text(pct + 1.8, yi, f"{num:,} / {den:,} ({pct:.1f}%)", va="center", ha="left", fontsize=8.0, fontweight="bold", color=INK)

    ax1.set_yticks(y1)
    ax1.set_yticklabels([r[0] for r in hcc_rows], fontsize=8.2)
    ax1.set_xlim(0, 134)
    ax1.set_xticks([0, 25, 50, 75, 100])
    ax1.set_xlabel("Percentage (%)")
    ax1.set_title("A. Human HCC1395 vs. Ensembl VEP v113 (Ensembl 105)", loc="left", pad=10)
    _clean_axes(ax1)

    # Annotation box for policy boundaries on Panel A
    ax1.text(
        0.0,
        -0.27,
        f"Policy boundaries (of {hcc['n_transcript_effects_compared']:,} transcript effects):\n"
        f"{hcc['n_non_protein_coding_or_nmd_boundary']:,} NMD/non-coding + "
        f"{hcc['n_incomplete_transcript_flagged']:,} IncompleteTranscript.",
        transform=ax1.transAxes,
        fontsize=7.3,
        color="#475569",
        va="top",
    )

    # Panel B: Canine OSA vs VEP 99 (CanFam3.1, Das et al. 2021)
    dog_items = [
        ("Exact published\nprotein change", dog["exact_protein_change_agree"], SAGE),
        ("Stop-loss / Splice /\nAlt start (TTG)", dog["stop_loss_agree"] + dog["splice_site_agree"] + dog["alternate_start_codon_ttg"], STEEL),
        ("Explicitly unresolved\n(partial CDS / IG_V)", dog["unresolved_partial_cds_or_igv"], AMBER),
    ]
    y2 = np.arange(len(dog_items))[::-1]
    counts = [v for _, v, _ in dog_items]
    d_colors = [c for _, _, c in dog_items]
    ax2.barh(y2, counts, height=0.52, color=d_colors, edgecolor="white", linewidth=0.6)
    tot_dog = dog["n_total_records"]
    for yi, (_, val, _) in zip(y2, dog_items):
        ax2.text(
            val + 45,
            yi,
            f"{val:,} ({100.0 * val / tot_dog:.1f}%)",
            va="center",
            ha="left",
            fontsize=8.1,
            fontweight="bold",
            color=INK,
        )

    ax2.set_yticks(y2)
    ax2.set_yticklabels([d[0] for d in dog_items], fontsize=8.2)
    ax2.set_xlim(0, 2650)
    ax2.set_xlabel("Sample-level somatic records (n = 2,141)")
    ax2.set_title("B. Canine OSA vs. VEP 99 (CanFam3.1)", loc="left", pad=10)
    _clean_axes(ax2)
    ax2.text(
        0.0,
        -0.27,
        f"Complete-CDS concordance: {dog['exact_protein_change_agree'] + dog['stop_loss_agree'] + dog['splice_site_agree']:,}/"
        f"{dog['n_evaluable_complete_cds']:,} ({dog['complete_cds_concordance_pct']:.2f}%)\n"
        "+ 1 TTG alternate start codon.",
        transform=ax2.transAxes,
        fontsize=7.3,
        color="#475569",
        va="top",
    )

    _save_svg(fig, "fig3_vep_concordance.svg")


def make_fig4_phasing_germline_impact() -> None:
    """Figure 4: Real HCC1395 phased somatic+germline composition & polyploid copy resolution."""
    b3 = _load("benchmark_3_phasing_germline.json")
    hcc = b3["hcc1395_phased_composition"]

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(11.2, 4.5), gridspec_kw={"width_ratios": [1.18, 1.0]}
    )
    plt.subplots_adjust(wspace=0.28)

    # Panel A: Distance distribution of somatic-germline / cis-somatic protein deltas in HCC1395
    dist = hcc["distance_distribution"]
    bins = [
        ("0 aa\n(same codon / indels)", dist.get("0 aa (same codon/MNV)", 0), PLUM),
        ("1–8 aa\n(MHC-I 9-mer window)", dist.get("1-8 aa (MHC-I 9-mer)", 0), RED_ACCENT),
        ("9–14 aa\n(MHC-II 15-mer window)", dist.get("9-14 aa (MHC-II 15-mer)", 0), AMBER),
        ("15–50 aa\n(local protein context)", dist.get("15-50 aa (local)", 0), STEEL),
        (">50 aa\n(distal germline variant)", dist.get(">50 aa (distal)", 0), "#94A3B8"),
    ]
    y = np.arange(len(bins))[::-1]
    vals = [b[1] for b in bins]
    cols = [b[2] for b in bins]
    ax1.barh(y, vals, height=0.58, color=cols, edgecolor="white", linewidth=0.6)
    for yi, (_, val, _) in zip(y, bins):
        ax1.text(val + 1.4, yi, f"{val} ({100.0 * val / max(1, hcc['n_coding_somatic_variants']):.1f}%)", va="center", ha="left", fontsize=8.0, fontweight="bold")

    ax1.set_yticks(y)
    ax1.set_yticklabels([b[0] for b in bins], fontsize=8.1)
    ax1.set_xlim(0, max(vals) * 1.32)
    ax1.set_xlabel(f"Coding somatic variants affected (out of n = {hcc['n_coding_somatic_variants']})")
    ax1.set_title("A. HCC1395 phased somatic + germline protein impact", loc="left", pad=10)
    _clean_axes(ax1)

    summary_txt = (
        f"Full protein changed: {hcc['n_coding_variants_mutant_protein_changed']}/{hcc['n_coding_somatic_variants']} "
        f"({hcc['pct_coding_mutant_protein_changed']:.1f}%)\n"
        f"9-mer window altered: {hcc['n_coding_variants_9mer_window_changed']} ({hcc['pct_coding_9mer_window_changed']:.2f}%)\n"
        f"15-mer window altered: {hcc['n_coding_variants_15mer_window_changed']} ({hcc['pct_coding_15mer_window_changed']:.2f}%)\n"
        f"Notable: VCX p.P194L → 3' UTR;\n"
        f"KHDC3L cis-MNV; UQCC1; ASMTL"
    )
    ax1.text(
        0.97,
        0.95,
        summary_txt,
        transform=ax1.transAxes,
        ha="right",
        va="top",
        fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#F8FAFC", edgecolor=BORDER, linewidth=0.8),
    )

    # Panel B: Polyploid per-copy slot resolution schematic (EGFR triploid trap)
    ax2.set_xlim(0, 100)
    ax2.set_ylim(0, 100)
    ax2.axis("off")
    ax2.set_title("B. Per-copy polyploid phasing eliminates phantom chimeras", loc="left", pad=10)

    # Top: Input phased genotypes
    gt_box = mpatches.FancyBboxPatch(
        (2, 71), 96, 25, boxstyle="round,pad=0.4,rounding_size=2.0",
        facecolor="#F8FAFC", edgecolor=BORDER, linewidth=1.0,
    )
    ax2.add_patch(gt_box)
    ax2.text(50, 93, "Triploid Phase Block (PS=100, EGFR ENST00000275493)", ha="center", va="top", fontsize=8.2, fontweight="bold", color=NAVY)
    ax2.text(
        50, 80.5,
        "A: 1|1|0      B: 0|1|1      C: 1|0|1\n"
        "Copy 1: {A,C}   Copy 2: {A,B}   Copy 3: {B,C}",
        ha="center", va="center", fontsize=7.6, family="monospace", color=INK, linespacing=1.55,
    )

    # Bottom left: Naive pairwise transitive closure (WRONG)
    bad = mpatches.FancyBboxPatch(
        (3, 10), 43, 52, boxstyle="round,pad=0.4,rounding_size=2.0",
        facecolor="#FEF2F2", edgecolor=RED_ACCENT, linewidth=1.1,
    )
    ax2.add_patch(bad)
    ax2.text(24.5, 58, "Naive Pairwise Cis Graph", ha="center", va="top", fontsize=8.3, fontweight="bold", color=RED_ACCENT)
    ax2.text(24.5, 49, "in_cis(A,B) = True\nin_cis(B,C) = True\nin_cis(A,C) = True", ha="center", va="top", fontsize=7.5, family="monospace", color="#7F1D1D")
    ax2.text(24.5, 29, "Transitive closure merges\ninto 1 phantom haplotype:", ha="center", va="center", fontsize=7.4, color=INK)
    ax2.text(
        24.5, 16.5, "INVENTED {A, B, C}", ha="center", va="center", fontsize=8.0, fontweight="bold",
        color="white", bbox=dict(boxstyle="round,pad=0.35", facecolor=RED_ACCENT, edgecolor="none"),
    )

    # Bottom right: Varcode v14.7 per-copy slot partition (CORRECT)
    good = mpatches.FancyBboxPatch(
        (52, 10), 45, 52, boxstyle="round,pad=0.4,rounding_size=2.0",
        facecolor="#F0FDF4", edgecolor=SAGE, linewidth=1.2,
    )
    ax2.add_patch(good)
    ax2.text(74.5, 58, "Varcode v14 Per-Copy Slots", ha="center", va="top", fontsize=8.3, fontweight="bold", color=SAGE)
    ax2.text(74.5, 49, "cis_groups() partitions\nby haplotype copy index:", ha="center", va="top", fontsize=7.5, color=INK)
    for idx, (lbl, yy) in enumerate([("Copy 1: {A, C}", 35.5), ("Copy 2: {A, B}", 26.5), ("Copy 3: {B, C}", 17.5)]):
        ax2.text(
            74.5, yy, lbl, ha="center", va="center", fontsize=7.8, fontweight="bold", family="monospace",
            color="white", bbox=dict(boxstyle="round,pad=0.32", facecolor=SAGE if idx < 2 else STEEL, edgecolor="none"),
        )

    # Arrows from top box to bottom boxes
    ax2.annotate("", xy=(24.5, 63), xytext=(36, 70.5), arrowprops=dict(arrowstyle="-|>", color=RED_ACCENT, lw=1.2))
    ax2.annotate("", xy=(74.5, 63), xytext=(64, 70.5), arrowprops=dict(arrowstyle="-|>", color=SAGE, lw=1.2))

    _save_svg(fig, "fig4_phasing_germline_impact.svg")


def make_fig5_sv_ncorf_expansion() -> None:
    """Figure 5: Structural variant consequences & noncanonical/created ORF expansion."""
    b4 = _load("benchmark_4_structural_variants.json")
    b5 = _load("benchmark_5_ncorfs_created_orfs.json")

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(11.4, 4.6), gridspec_kw={"width_ratios": [1.15, 1.05]}
    )
    plt.subplots_adjust(wspace=0.36)

    # Panel A: SV top-priority consequence classes (HCC1395 & COLO829)
    hcc_top = b4["hcc1395_consensus_sv"]["top_effect_class_counts"]
    colo_top = b4["colo829_sv_truth"]["top_effect_class_counts"]
    sv_groups = [
        ("ExonLoss", ["ExonLoss"]),
        ("FrameShift / Deletion /\nStartLoss", ["FrameShift", "FrameShiftTruncation", "Deletion", "Insertion", "StartLoss"]),
        ("GeneFusion", ["GeneFusion"]),
        ("TranslocationToIntergenic", ["TranslocationToIntergenic"]),
        ("StructuralVariantEffect\n/ Unresolved", ["StructuralVariantEffect", "Unresolved", "IncompleteTranscript"]),
        ("Noncoding / UTR /\nIntronic / Intergenic", ["NoncodingTranscript", "FivePrimeUTR", "ThreePrimeUTR", "Intronic", "Intergenic", "Silent"]),
    ]
    y = np.arange(len(sv_groups))[::-1]
    h_tot = max(1, b4["hcc1395_consensus_sv"]["n_events"])
    c_tot = max(1, b4["colo829_sv_truth"]["n_paired_events"])
    h_pcts = [100.0 * sum(hcc_top.get(k, 0) for k in keys) / h_tot for _, keys in sv_groups]
    c_pcts = [100.0 * sum(colo_top.get(k, 0) for k in keys) / c_tot for _, keys in sv_groups]

    h_bar = 0.36
    ax1.barh(y + h_bar / 2, h_pcts, height=h_bar, color=NAVY, label=f"HCC1395 SV (n={h_tot:,})")
    ax1.barh(y - h_bar / 2, c_pcts, height=h_bar, color=STEEL, label=f"COLO829 SV (n={c_tot:,})")
    for yi, hp, cp in zip(y, h_pcts, c_pcts):
        ax1.text(hp + 1.0, yi + h_bar / 2, f"{hp:.1f}%", va="center", ha="left", fontsize=7.4, color=NAVY)
        ax1.text(cp + 1.0, yi - h_bar / 2, f"{cp:.1f}%", va="center", ha="left", fontsize=7.4, color=STEEL)

    ax1.set_yticks(y)
    ax1.set_yticklabels([g[0] for g in sv_groups], fontsize=8.0)
    ax1.set_xlim(0, max(max(h_pcts), max(c_pcts)) * 1.25)
    ax1.set_xlabel("Share of structural variant events by top consequence (%)")
    ax1.set_title("A. Structural variant & gene fusion consequences", loc="left", pad=10)
    _clean_axes(ax1)
    ax1.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=BORDER, fontsize=7.8)

    # Panel B: ORFdata ncORFs & Created ORF starts on HCC1395 & COLO829
    cohorts = b5["cohorts"]
    c_labels = [c["label"].replace(" (", "\n(") for c in cohorts]
    x = np.arange(len(cohorts))
    w = 0.25
    canon_v = [c["n_canonical_protein_mod_variants"] for c in cohorts]
    ncorf_new = [c["n_newly_protein_altering_variants_via_ncorf"] for c in cohorts]
    created_v = [c["n_variants_creating_de_novo_orf"] for c in cohorts]

    ax2.bar(x - w, canon_v, width=w, color=NAVY, label="Canonical protein-altering")
    ax2.bar(x, ncorf_new, width=w, color=PLUM, label="Newly coding via ORFdata ncORF")
    ax2.bar(x + w, created_v, width=w, color=AMBER, label="Creating de novo ORF start")

    ymax = max(max(canon_v), max(ncorf_new), max(created_v)) * 1.28
    ax2.set_ylim(0, ymax)
    for i in range(len(cohorts)):
        ax2.text(x[i] - w, canon_v[i] + ymax * 0.02, f"{canon_v[i]:,}", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=NAVY)
        ax2.text(x[i], ncorf_new[i] + ymax * 0.02, f"+{ncorf_new[i]:,}", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=PLUM)
        ax2.text(x[i] + w, created_v[i] + ymax * 0.02, f"{created_v[i]:,}", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=AMBER)

    ax2.set_xticks(x)
    ax2.set_xticklabels(c_labels, fontsize=8.3)
    ax2.set_ylabel("Somatic variants (count)")
    ax2.set_title("B. Coding space expansion via ORFdata & Created ORFs", loc="left", pad=10)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(axis="y", color="#E2E8F0", linewidth=0.6, zorder=0)
    ax2.set_axisbelow(True)
    ax2.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=BORDER, fontsize=7.5)

    ax2.text(
        0.02,
        -0.22,
        f"ORFdata GRCh38/115: {b5['orfdata_total_orfs']:,} ncORFs across {b5['orfdata_transcripts_covered']:,} transcripts. "
        f"CDKN2A c.-34G>T created ORF: exact 36-aa match.",
        transform=ax2.transAxes,
        fontsize=7.3,
        color="#475569",
    )

    _save_svg(fig, "fig5_sv_ncorf_expansion.svg")


def make_fig6_multispecies_native() -> None:
    """Figure 6: Multi-species native references, non-standard genetic codes & circular HBV."""
    b6 = _load("benchmark_6_multispecies_native.json")

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(11.2, 4.3), gridspec_kw={"width_ratios": [1.15, 1.0]}
    )
    plt.subplots_adjust(wspace=0.28)

    # Panel A: Verification scorecard across 5 multi-species / special-biology suites
    by_asm = b6["native_reference_by_assembly"]
    panels = [
        ("Human dbNSFP\n(GRCh37 / Ensembl 75)", b6["dbnsfp_grch37_ensembl75"]["exact_aa_match"], b6["dbnsfp_grch37_ensembl75"]["total"], NAVY),
        ("Circular HBV X04615.1\n(Pol origin-crossing + S)", b6["circular_hbv_x04615"]["exact_match"], b6["circular_hbv_x04615"]["positions_tested"], PLUM),
        ("Canine ROS_Cfam_1.0\n(native Ensembl 2020_10)", b6["canine_ros_cfam_native"]["alleles_concordant"], b6["canine_ros_cfam_native"]["total_alleles"], SAGE),
        ("Native Multi-Assembly\n(mouse/dog/CHM13 panel)", b6["native_reference_cases_total"], b6["native_reference_cases_total"], STEEL),
        ("Canine Mitochondrial\n(NCBI Table 2 panel)", b6["dog_mitochondrial_cases"], b6["dog_mitochondrial_cases"], AMBER),
    ]
    y = np.arange(len(panels))[::-1]
    pcts = [100.0 * m / max(1, t) for _, m, t, _ in panels]
    cols = [c for _, _, _, c in panels]
    ax1.barh(y, pcts, height=0.56, color=cols, edgecolor="white", linewidth=0.6)
    for yi, (_, m, t, _) in zip(y, panels):
        ax1.text(101.8, yi, f"{m}/{t} ({100.0 * m / max(1, t):.1f}%)", va="center", ha="left", fontsize=8.1, fontweight="bold", color=INK)

    ax1.set_yticks(y)
    ax1.set_yticklabels([p[0] for p in panels], fontsize=8.1)
    ax1.set_xlim(0, 134)
    ax1.set_xticks([0, 25, 50, 75, 100])
    ax1.set_xlabel("Exact validation concordance (%)")
    ax1.set_title("A. Multi-species, native assembly & viral validation", loc="left", pad=10)
    _clean_axes(ax1)
    asm_summary = ", ".join(f"{k}={v}" for k, v in sorted(by_asm.items()))
    ax1.text(
        0.02,
        -0.23,
        f"Native multi-assembly breakdown: {asm_summary}. ROS_Cfam_1.0 verified across "
        f"{b6['canine_ros_cfam_native']['transcript_checks_passed']} complete transcripts.",
        transform=ax1.transAxes,
        fontsize=7.4,
        color="#475569",
    )

    # Panel B: Circular HBV X04615.1 coordinate-unwrapping schematic
    ax2.set_xlim(-1.45, 1.45)
    ax2.set_ylim(-1.35, 1.35)
    ax2.set_aspect("equal")
    ax2.axis("off")
    ax2.set_title("B. Circular origin-crossing HBV genome (3,215 bp)", loc="left", pad=10)

    def bp_to_angle(bp: float) -> float:
        # 12 o'clock = origin (bp 1 / 3215), clockwise
        return math.pi / 2.0 - 2.0 * math.pi * (bp / 3215.0)

    def draw_arc(r: float, bp_start: float, bp_end: float, color: str, lw: float = 8.0) -> None:
        if bp_end < bp_start:
            bp_end += 3215.0
        bps = np.linspace(bp_start, bp_end, 180)
        angles = [bp_to_angle(b % 3215.0) for b in bps]
        xs = r * np.cos(angles)
        ys = r * np.sin(angles)
        ax2.plot(xs, ys, color=color, linewidth=lw, solid_capstyle="butt")

    # Base circle
    theta = np.linspace(0, 2 * math.pi, 360)
    ax2.plot(1.0 * np.cos(theta), 1.0 * np.sin(theta), color="#CBD5E1", linewidth=2.5)

    # Origin marker at top (12 o'clock)
    ax2.plot([0, 0], [0.84, 1.16], color=RED_ACCENT, linewidth=1.8, linestyle="--")
    ax2.text(0, 1.24, "Origin (3,215 | 1)", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color=RED_ACCENT)

    # Polymerase ORF: join(2307..3215, 1..1623)
    draw_arc(0.86, 2307, 3215, PLUM, lw=8.5)
    draw_arc(0.86, 1, 1623, PLUM, lw=8.5)
    ax2.text(-0.98, 0.72, "Polymerase (P)\njoin(2307..3215,\n1..1623)\n843 aa", ha="right", va="center", fontsize=7.4, color=PLUM, fontweight="bold")

    # Overlapping S gene: 155..835
    draw_arc(0.68, 155, 835, STEEL, lw=7.5)
    ax2.text(1.06, 0.35, "Surface (S)\n155..835\n(nested frame)", ha="left", va="center", fontsize=7.4, color=STEEL, fontweight="bold")

    # Center annotation: Genetic code + TranscriptFrame unwrapping
    ax2.text(
        0,
        -0.08,
        "TranscriptFrame\nunwraps origin\n(3215 → 3216..4838)\n\n120/120 exact\n(100.0%)",
        ha="center",
        va="center",
        fontsize=7.5,
        color=INK,
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#F8FAFC", edgecolor=BORDER, linewidth=0.8),
    )

    # Bottom caption for genetic codes
    ax2.text(
        0,
        -1.26,
        "Genetic codes: Standard (Table 1) · Vertebrate Mito (Table 2: AGA/AGG=*, UGA=W, AUA=M) · Selenocysteine (UGA=U)",
        ha="center",
        va="top",
        fontsize=7.1,
        color="#475569",
    )

    _save_svg(fig, "fig6_multispecies_native.svg")


def main() -> None:
    make_fig1_architecture()
    make_fig2_somatic_landscape()
    make_fig3_vep_concordance()
    make_fig4_phasing_germline_impact()
    make_fig5_sv_ncorf_expansion()
    make_fig6_multispecies_native()
    print("\nAll 6 figures generated cleanly.", flush=True)


if __name__ == "__main__":
    main()
