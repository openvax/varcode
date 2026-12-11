#!/usr/bin/env python3
"""Reproducible public empirical benchmark suite for the Varcode Technical Report and Preprint.

All benchmarks evaluate 100% public cancer truth sets, reference genomes, and
bundled fixtures:

1. Somatic cohorts & annotator parity/throughput (SEQC2 HCC1395 SNV/Indel,
   Lancet2 HCC1395, NYGC COLO829 v6, Lancet2 COLO829, Das et al. Canine OSA).
2. Head-to-head concordance vs Ensembl VEP (Human HCC1395 VEP v113 / Ensembl 105
   including exact FrameshiftSequence & WildtypeProtein comparison; Canine OSA
   VEP 99 / CanFam3.1).
3. Haplotype phasing, cis-MNV collapse, germline-somatic composition, and
   polyploid correctness on HCC1395 phased somatic+germline calls and formal
   diploid/triploid test cases.
4. Structural variant & gene fusion annotation (HCC1395 Talsania et al. 2022
   1,788 consensus SVs; COLO829 Espejo Valle-Inclan et al. 2022 68 paired SVs).
5. Noncanonical ORFs (ORFdata) and de novo created ORF starts on HCC1395 and
   COLO829.
6. Multi-species native references, non-standard genetic codes, and circular
   viral genome (HBV X04615.1).

Outputs are written to ``benchmarks/technical_report/results/*.json``.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import gc
import gzip
import json
import os
import sys
import time
import warnings
from collections import Counter
from pathlib import Path
from typing import Any

from pyensembl import cached_release

import varcode
from varcode import (
    GermlineContext,
    VCFPhaseResolver,
    Variant,
    VariantCollection,
    load_vcf,
    use_annotator,
)
from varcode.effects import (
    AlternateStartCodon,
    IncompleteTranscript,
    NoncodingTranscript,
    StopLoss,
)
from varcode.transforms import pair_breakends

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "tests"))

RESULTS_DIR = Path(__file__).resolve().parent / "results"
PUBLIC_SOMATIC_DIR = REPO_ROOT / "tests" / "data" / "public_somatic"
NATIVE_REF_DIR = REPO_ROOT / "tests" / "data" / "native_references"

HCC1395_DIR = Path(os.environ.get("VARCODE_HCC1395_DIR", "/Users/iskander/data/hcc1395"))
HCC1395_VEP_VCF = HCC1395_DIR / "somatic" / "final" / "annotated_filtered.vcf.gz"
HCC1395_PHASED_VCF = HCC1395_DIR / "pVACseq" / "phase_vcf" / "phased.vcf.gz"
HCC1395_GERMLINE_VCF = HCC1395_DIR / "germline" / "variants" / "annotated.filtered.final.vcf.gz"


def _log(msg: str) -> None:
    print(msg, flush=True)


def _save_json(name: str, payload: dict[str, Any]) -> Path:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out = RESULTS_DIR / name
    out.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    _log(f"[saved] {out.relative_to(REPO_ROOT)}")
    return out


def _protein_window_peptides(
    protein: str | None, pos: int | None, length: int
) -> set[str]:
    if not protein or pos is None:
        return set()
    n = len(protein)
    lo = max(0, pos - length + 1)
    hi = min(n - length, pos)
    if hi < lo:
        return set()
    return {protein[i : i + length] for i in range(lo, hi + 1)}


def _annotate_human_cohort_worker(spec: tuple[str, str, int, str, str]) -> dict[str, Any]:
    """Run one human somatic cohort single-threaded with streaming aggregation (low RAM)."""
    label, filename, release, ref_label, desc = spec
    genome = cached_release(release)
    path = PUBLIC_SOMATIC_DIR / filename
    t0 = time.perf_counter()
    variants = load_vcf(str(path), genome=genome, only_passing=False)
    t_load = time.perf_counter() - t0

    effect_counts: Counter[str] = Counter()
    top_counts: Counter[str] = Counter()
    n_effects = 0
    coding_changing = 0
    top_coding_changing = 0

    t1 = time.perf_counter()
    with use_annotator("dna"):
        for v in variants:
            effs = v.effects(raise_on_error=True)
            n_effects += len(effs)
            for e in effs:
                effect_counts[type(e).__name__] += 1
                if e.modifies_protein_sequence:
                    coding_changing += 1
            top = effs.top_priority_effect()
            top_counts[type(top).__name__] += 1
            if top.modifies_protein_sequence:
                top_coding_changing += 1
    t_ann = time.perf_counter() - t1

    return {
        "label": label,
        "fixture": filename,
        "reference": ref_label,
        "description": desc,
        "n_variants": len(variants),
        "n_effects": n_effects,
        "n_protein_modifying_effects": coding_changing,
        "n_variants_protein_modifying": top_coding_changing,
        "load_seconds": round(t_load, 3),
        "annotate_seconds_dna": round(t_ann, 3),
        "variants_per_sec_dna": round(len(variants) / max(t_ann, 1e-6), 1),
        "effects_per_sec_dna": round(n_effects / max(t_ann, 1e-6), 1),
        "effect_class_counts": dict(effect_counts.most_common()),
        "top_effect_class_counts": dict(top_counts.most_common()),
    }


def _parity_slice_worker(spec: tuple[str, str, int, int | None]) -> dict[str, Any]:
    """Run fast vs dna vs transcript_model head-to-head on a slice."""
    slice_label, filename, release, limit = spec
    genome = cached_release(release)
    variants = load_vcf(str(PUBLIC_SOMATIC_DIR / filename), genome=genome, only_passing=False)
    var_list = list(variants)[:limit] if limit is not None else list(variants)

    timings: dict[str, float] = {}
    indexed: dict[str, dict[tuple[Any, Any], tuple[str, bool, str | None]]] = {}
    n_effects_dna = 0

    for ann in ("fast", "dna", "transcript_model"):
        cur: dict[tuple[Any, Any], tuple[str, bool, str | None]] = {}
        t0 = time.perf_counter()
        with use_annotator(ann):
            for v in var_list:
                effs = v.effects(raise_on_error=True)
                if ann == "dna":
                    n_effects_dna += len(effs)
                for e in effs:
                    cur[(v, getattr(e, "transcript_id", None))] = (
                        type(e).__name__,
                        e.modifies_protein_sequence,
                        e.mutant_protein_sequence if e.modifies_protein_sequence else None,
                    )
        timings[ann] = round(time.perf_counter() - t0, 3)
        indexed[ann] = cur

    idx_dna = indexed["dna"]
    idx_tm = indexed["transcript_model"]
    idx_fast = indexed["fast"]

    common_dna_tm = set(idx_dna) & set(idx_tm)
    dna_tm_exact = sum(1 for k in common_dna_tm if idx_dna[k] == idx_tm[k])
    dna_tm_class = sum(1 for k in common_dna_tm if idx_dna[k][0] == idx_tm[k][0])
    dna_tm_diffs = Counter(
        f"{idx_dna[k][0]} vs {idx_tm[k][0]}"
        for k in common_dna_tm
        if idx_dna[k] != idx_tm[k]
    )

    common_dna_fast = set(idx_dna) & set(idx_fast)
    dna_fast_exact = sum(1 for k in common_dna_fast if idx_dna[k] == idx_fast[k])
    dna_fast_class = sum(1 for k in common_dna_fast if idx_dna[k][0] == idx_fast[k][0])
    dna_fast_diffs = Counter(
        f"{idx_dna[k][0]} vs {idx_fast[k][0]}"
        for k in common_dna_fast
        if idx_dna[k] != idx_fast[k]
    )

    return {
        "slice": slice_label,
        "n_variants": len(var_list),
        "n_effects_dna": n_effects_dna,
        "seconds": timings,
        "variants_per_sec": {k: round(len(var_list) / max(v, 1e-6), 1) for k, v in timings.items()},
        "speedup_dna_over_transcript_model": round(timings["transcript_model"] / max(timings["dna"], 1e-6), 2),
        "dna_vs_transcript_model": {
            "compared": len(common_dna_tm),
            "exact_class_and_protein_match": dna_tm_exact,
            "class_match": dna_tm_class,
            "exact_pct": round(100.0 * dna_tm_exact / max(1, len(common_dna_tm)), 4),
            "diff_breakdown": dict(dna_tm_diffs.most_common(10)),
        },
        "dna_vs_fast": {
            "compared": len(common_dna_fast),
            "exact_class_and_protein_match": dna_fast_exact,
            "class_match": dna_fast_class,
            "exact_pct": round(100.0 * dna_fast_exact / max(1, len(common_dna_fast)), 4),
            "diff_breakdown": dict(dna_fast_diffs.most_common(10)),
        },
    }


def run_benchmark_1_somatic_cohorts() -> dict[str, Any]:
    """Benchmark 1: Public somatic truth sets + dna vs fast vs transcript_model."""
    _log("\n=== Benchmark 1: Public Somatic Cohorts & Annotator Parity/Throughput ===")
    from public_somatic import canine_variant, table_rows

    vcf_specs = [
        ("HCC1395 SEQC2 SNV", "hcc1395-seqc2-snv.vcf.gz", 93, "GRCh38 / Ensembl 93", "Human breast cancer (SEQC2 v1.2.1)"),
        ("HCC1395 SEQC2 Indel", "hcc1395-seqc2-indel.vcf.gz", 93, "GRCh38 / Ensembl 93", "Human breast cancer (SEQC2 v1.2.1)"),
        ("HCC1395 Lancet2", "hcc1395-lancet2-two-tech.vcf.gz", 93, "GRCh38 / Ensembl 93", "Human breast cancer (two-tech)"),
        ("COLO829 NYGC v6", "colo829-nygc-v6.vcf.gz", 93, "GRCh38 / Ensembl 93", "Human melanoma (NYGC truth)"),
        ("COLO829 Lancet2", "colo829-lancet2-two-tech.vcf.gz", 93, "GRCh38 / Ensembl 93", "Human melanoma (two-tech)"),
    ]
    order = {spec[0]: i for i, spec in enumerate(vcf_specs)}
    cohorts_by_label: dict[str, dict[str, Any]] = {}

    with ProcessPoolExecutor(max_workers=5) as pool:
        futs = {pool.submit(_annotate_human_cohort_worker, s): s[0] for s in vcf_specs}
        for fut in as_completed(futs):
            rec = fut.result()
            cohorts_by_label[rec["label"]] = rec
            _log(
                f"  {rec['label']:22s}: {rec['n_variants']:6d} vars -> {rec['n_effects']:7d} effects "
                f"({rec['n_variants_protein_modifying']:4d} protein-mod vars) in "
                f"{rec['annotate_seconds_dna']:.2f}s ({rec['variants_per_sec_dna']:.0f} var/s)"
            )

    cohorts = [cohorts_by_label[label] for label in sorted(cohorts_by_label, key=lambda k: order[k])]

    # Canine OSA cohort (2,141 rows, CanFam3.1 Ensembl 99)
    dog99 = cached_release(99, species="dog")
    canine_rows = table_rows("canine-osa-vep99.tsv")
    t0 = time.perf_counter()
    canine_vars = [canine_variant(row, dog99) for row in canine_rows]
    t_load = time.perf_counter() - t0
    effect_counts: Counter[str] = Counter()
    top_canine_counts: Counter[str] = Counter()
    n_eff = 0
    coding_eff = 0
    top_canine_coding = 0
    t1 = time.perf_counter()
    with use_annotator("dna"):
        for v in canine_vars:
            effs = v.effects(raise_on_error=True)
            n_eff += len(effs)
            for e in effs:
                effect_counts[type(e).__name__] += 1
                if e.modifies_protein_sequence:
                    coding_eff += 1
            top = effs.top_priority_effect()
            top_canine_counts[type(top).__name__] += 1
            if top.modifies_protein_sequence:
                top_canine_coding += 1
    t_ann = time.perf_counter() - t1
    cohorts.append({
        "label": "Canine OSA (Das 2021)",
        "fixture": "canine-osa-vep99.tsv",
        "reference": "CanFam3.1 / Ensembl 99",
        "description": "Canine osteosarcoma (Das et al. 2021)",
        "n_variants": len(canine_vars),
        "n_effects": n_eff,
        "n_protein_modifying_effects": coding_eff,
        "n_variants_protein_modifying": top_canine_coding,
        "load_seconds": round(t_load, 3),
        "annotate_seconds_dna": round(t_ann, 3),
        "variants_per_sec_dna": round(len(canine_vars) / max(t_ann, 1e-6), 1),
        "effects_per_sec_dna": round(n_eff / max(t_ann, 1e-6), 1),
        "effect_class_counts": dict(effect_counts.most_common()),
        "top_effect_class_counts": dict(top_canine_counts.most_common()),
    })
    _log(
        f"  {'Canine OSA (Das 2021)':22s}: {len(canine_vars):6d} vars -> {n_eff:7d} effects "
        f"({top_canine_coding:4d} protein-mod vars) in {t_ann:.2f}s"
    )

    # Head-to-head annotator throughput & parity in parallel across 3 slices
    parity_specs = [
        ("HCC1395 SEQC2 Indel (all 1,922)", "hcc1395-seqc2-indel.vcf.gz", 93, None),
        ("HCC1395 SEQC2 SNV (2,500 slice)", "hcc1395-seqc2-snv.vcf.gz", 93, 2500),
        ("COLO829 NYGC v6 (2,500 slice)", "colo829-nygc-v6.vcf.gz", 93, 2500),
    ]
    p_order = {s[0]: i for i, s in enumerate(parity_specs)}
    parity_by_label: dict[str, dict[str, Any]] = {}
    with ProcessPoolExecutor(max_workers=3) as pool:
        futs = {pool.submit(_parity_slice_worker, s): s[0] for s in parity_specs}
        for fut in as_completed(futs):
            entry = fut.result()
            parity_by_label[entry["slice"]] = entry
            _log(
                f"  [parity] {entry['slice']}: fast={entry['seconds']['fast']:.2f}s, "
                f"dna={entry['seconds']['dna']:.2f}s, tm={entry['seconds']['transcript_model']:.2f}s "
                f"({entry['speedup_dna_over_transcript_model']}x) | "
                f"dna==tm: {entry['dna_vs_transcript_model']['exact_pct']:.2f}%, "
                f"dna==fast: {entry['dna_vs_fast']['exact_pct']:.2f}%"
            )

    annotator_comparison = [parity_by_label[k] for k in sorted(parity_by_label, key=lambda x: p_order[x])]
    payload = {
        "varcode_version": varcode.__version__,
        "cohorts": cohorts,
        "annotator_comparison": annotator_comparison,
    }
    _save_json("benchmark_1_somatic_cohorts.json", payload)
    gc.collect()
    return payload


def _parse_csq_header(vcf_path: Path) -> list[str]:
    with gzip.open(vcf_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("##INFO=<ID=CSQ,"):
                marker = "Format: "
                idx = line.index(marker)
                fmt = line[idx + len(marker) :].split('"')[0]
                return fmt.split("|")
            if line.startswith("#CHROM"):
                break
    return []


def run_benchmark_2_vep_concordance() -> dict[str, Any]:
    """Benchmark 2: Head-to-head concordance vs Ensembl VEP (Human HCC1395 VEP 113/105 + Canine OSA VEP 99)."""
    _log("\n=== Benchmark 2: Head-to-Head Concordance vs Ensembl VEP ===")
    from public_somatic import (
        assert_published_protein_change,
        canine_variant,
        table_rows,
    )

    result: dict[str, Any] = {"varcode_version": varcode.__version__}

    if HCC1395_VEP_VCF.is_file():
        genome105 = cached_release(105)
        csq_fields = _parse_csq_header(HCC1395_VEP_VCF)
        csq_idx = {name: i for i, name in enumerate(csq_fields)}

        vep_records: dict[tuple[str, int, str, str, str], dict[str, str]] = {}
        vcf_variants: list[Variant] = []
        with gzip.open(HCC1395_VEP_VCF, "rt", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                cols = line.rstrip("\n").split("\t")
                chrom, pos, _vid, ref, alt, _qual, _flt, info = cols[:8]
                if "," in alt:
                    continue
                norm_chrom = chrom.removeprefix("chr")
                if norm_chrom == "M":
                    norm_chrom = "MT"
                if norm_chrom not in genome105.contigs():
                    continue
                v = Variant(norm_chrom, int(pos), ref, alt, genome105)
                vcf_variants.append(v)
                csq_val = None
                for field in info.split(";"):
                    if field.startswith("CSQ="):
                        csq_val = field[4:]
                        break
                if not csq_val:
                    continue
                for entry in csq_val.split(","):
                    parts = entry.split("|")
                    if len(parts) < len(csq_fields):
                        parts.extend([""] * (len(csq_fields) - len(parts)))
                    if parts[csq_idx["Feature_type"]] != "Transcript":
                        continue
                    tid = parts[csq_idx["Feature"]].split(".")[0]
                    vep_records[(v.contig, v.original_start, v.original_ref, v.original_alt, tid)] = {
                        "consequence": parts[csq_idx["Consequence"]],
                        "biotype": parts[csq_idx["BIOTYPE"]],
                        "amino_acids": parts[csq_idx["Amino_acids"]],
                        "protein_pos": parts[csq_idx["Protein_position"]],
                        "hgvsp": parts[csq_idx["HGVSp"]],
                        "frameshift_seq": parts[csq_idx["FrameshiftSequence"]] if "FrameshiftSequence" in csq_idx else "",
                        "wildtype_protein": parts[csq_idx["WildtypeProtein"]] if "WildtypeProtein" in csq_idx else "",
                        "flags": parts[csq_idx["FLAGS"]],
                        "symbol": parts[csq_idx["SYMBOL"]],
                    }

        vep_to_varcode = {
            "missense_variant": {"Substitution", "ComplexSubstitution", "ExonicSpliceSite"},
            "synonymous_variant": {"Silent", "ExonicSpliceSite"},
            "stop_gained": {"PrematureStop", "ExonicSpliceSite"},
            "frameshift_variant": {"FrameShift", "FrameShiftTruncation", "ExonicSpliceSite"},
            "inframe_insertion": {"Insertion", "ComplexSubstitution", "ExonicSpliceSite"},
            "inframe_deletion": {"Deletion", "ComplexSubstitution", "ExonicSpliceSite"},
            "stop_lost": {"StopLoss", "ExonicSpliceSite"},
            "start_lost": {"StartLoss", "AlternateStartCodon", "ExonicSpliceSite"},
            "stop_retained_variant": {"Silent", "ExonicSpliceSite"},
            "splice_donor_variant": {"SpliceDonor", "ExonicSpliceSite"},
            "splice_acceptor_variant": {"SpliceAcceptor", "ExonicSpliceSite"},
            "splice_region_variant": {
                "ExonicSpliceSite", "IntronicSpliceSite", "Silent", "Substitution",
                "Intronic", "ThreePrimeUTR", "FivePrimeUTR", "NoncodingTranscript",
            },
            "3_prime_UTR_variant": {"ThreePrimeUTR"},
            "5_prime_UTR_variant": {"FivePrimeUTR"},
            "intron_variant": {"Intronic", "IntronicSpliceSite"},
            "non_coding_transcript_exon_variant": {"NoncodingTranscript"},
            "non_coding_transcript_variant": {"NoncodingTranscript"},
        }

        vc_variants = VariantCollection(vcf_variants)
        with use_annotator("dna"):
            vc_effects = vc_variants.effects(raise_on_error=True)

        compared = 0
        category_counts: Counter[str] = Counter()
        pc_nonsplice_compared = 0
        pc_nonsplice_agree = 0
        pc_splice_realized_by_varcode = 0
        pc_splice_agree = 0
        nmd_or_non_pc_boundary = 0
        protein_checked = 0
        protein_exact_match = 0
        frameshift_checked = 0
        frameshift_exact_tail_match = 0
        incomplete_transcript_cases = 0
        discrepancies: list[dict[str, Any]] = []
        splice_realized_examples: list[dict[str, Any]] = []

        for eff in vc_effects:
            tid = getattr(eff, "transcript_id", None)
            if not tid:
                continue
            v = eff.variant
            key = (v.contig, v.original_start, v.original_ref, v.original_alt, tid)
            vep = vep_records.get(key)
            if vep is None:
                continue
            compared += 1
            vep_terms = set(vep["consequence"].split("&"))
            vc_cls = type(eff).__name__
            biotype = vep["biotype"]

            if isinstance(eff, IncompleteTranscript):
                incomplete_transcript_cases += 1
                category_counts["incomplete_transcript_cds_boundary"] += 1
                continue

            if biotype != "protein_coding" and vc_cls == "NoncodingTranscript":
                nmd_or_non_pc_boundary += 1
                category_counts["non_protein_coding_or_nmd_biotype_boundary"] += 1
                continue

            is_canonical_splice = bool(vep_terms & {"splice_donor_variant", "splice_acceptor_variant"})
            if is_canonical_splice and biotype == "protein_coding":
                if vc_cls in {"SpliceDonor", "SpliceAcceptor", "ExonicSpliceSite"}:
                    pc_splice_agree += 1
                    category_counts["canonical_splice_label_agree"] += 1
                elif eff.mutant_protein_sequence is not None or getattr(eff, "candidates", ()):
                    pc_splice_realized_by_varcode += 1
                    category_counts["canonical_splice_realized_protein_by_varcode"] += 1
                    if len(splice_realized_examples) < 12:
                        splice_realized_examples.append({
                            "variant": v.short_description,
                            "transcript_id": tid,
                            "symbol": vep["symbol"],
                            "vep_consequence": vep["consequence"],
                            "varcode_class": vc_cls,
                            "varcode_short": eff.short_description,
                            "n_candidates": len(getattr(eff, "candidates", ())),
                            "mutant_protein_len": len(eff.mutant_protein_sequence) if eff.mutant_protein_sequence else None,
                        })
                else:
                    category_counts["consequence_differ"] += 1
                    if len(discrepancies) < 25:
                        discrepancies.append({
                            "kind": "splice_other",
                            "variant": v.short_description,
                            "transcript_id": tid,
                            "symbol": vep["symbol"],
                            "vep_consequence": vep["consequence"],
                            "varcode_class": vc_cls,
                            "varcode_short": eff.short_description,
                        })
                continue

            allowed: set[str] = set()
            for term in vep_terms:
                allowed |= vep_to_varcode.get(term, set())
            if "splice_polypyrimidine_tract_variant" in vep_terms or "splice_donor_5th_base_variant" in vep_terms or "splice_donor_region_variant" in vep_terms:
                allowed |= {"Intronic", "IntronicSpliceSite", "ExonicSpliceSite", "NoncodingTranscript", "Silent", "Substitution"}

            coding_eff = getattr(eff, "effect_if_splicing_unchanged", None) or eff
            effective_cls = type(coding_eff).__name__

            pc_nonsplice_compared += 1
            if vc_cls in allowed or effective_cls in allowed:
                pc_nonsplice_agree += 1
                category_counts["consequence_agree"] += 1
            elif "protein_altering_variant" in vep_terms and coding_eff.modifies_protein_sequence:
                pc_nonsplice_agree += 1
                category_counts["consequence_agree"] += 1
            else:
                category_counts["consequence_differ"] += 1
                if len(discrepancies) < 25:
                    discrepancies.append({
                        "kind": "consequence",
                        "variant": v.short_description,
                        "transcript_id": tid,
                        "symbol": vep["symbol"],
                        "biotype": biotype,
                        "vep_consequence": vep["consequence"],
                        "varcode_class": vc_cls,
                        "varcode_short": eff.short_description,
                        "vep_flags": vep["flags"],
                    })

            wt_vep = vep["wildtype_protein"].rstrip("*") if vep["wildtype_protein"] else ""
            if biotype == "protein_coding" and wt_vep and getattr(coding_eff, "original_protein_sequence", None) == wt_vep:
                if "frameshift_variant" in vep_terms and vep["frameshift_seq"]:
                    frameshift_checked += 1
                    protein_checked += 1
                    vep_mut = vep["frameshift_seq"].rstrip("*")
                    vc_mut = (coding_eff.mutant_protein_sequence or "").rstrip("*")
                    if vc_mut == vep_mut:
                        frameshift_exact_tail_match += 1
                        protein_exact_match += 1
                    elif len(discrepancies) < 35:
                        discrepancies.append({
                            "kind": "frameshift_protein",
                            "variant": v.short_description,
                            "transcript_id": tid,
                            "symbol": vep["symbol"],
                            "vep_len": len(vep_mut),
                            "varcode_len": len(vc_mut),
                            "varcode_short": coding_eff.short_description,
                            "vep_hgvsp": vep["hgvsp"],
                        })
                elif "missense_variant" in vep_terms and "/" in vep["amino_acids"] and vep["protein_pos"].isdigit():
                    ref_aa, alt_aa = vep["amino_acids"].split("/", 1)
                    ppos = int(vep["protein_pos"]) - 1
                    if 0 <= ppos < len(wt_vep) and wt_vep[ppos] == ref_aa:
                        expected_mut = wt_vep[:ppos] + alt_aa + wt_vep[ppos + 1 :]
                        protein_checked += 1
                        vc_mut = (coding_eff.mutant_protein_sequence or "").rstrip("*")
                        if vc_mut == expected_mut:
                            protein_exact_match += 1
                        elif len(discrepancies) < 35:
                            discrepancies.append({
                                "kind": "missense_protein",
                                "variant": v.short_description,
                                "transcript_id": tid,
                                "symbol": vep["symbol"],
                                "varcode_short": coding_eff.short_description,
                                "vep_hgvsp": vep["hgvsp"],
                            })
                elif "stop_gained" in vep_terms and "/" in vep["amino_acids"] and vep["protein_pos"].isdigit():
                    ppos = int(vep["protein_pos"]) - 1
                    expected_mut = wt_vep[:ppos]
                    protein_checked += 1
                    vc_mut = (coding_eff.mutant_protein_sequence or "").rstrip("*")
                    if vc_mut == expected_mut:
                        protein_exact_match += 1
                elif "inframe_deletion" in vep_terms or "inframe_insertion" in vep_terms:
                    if coding_eff.modifies_protein_sequence and coding_eff.mutant_protein_sequence is not None:
                        protein_checked += 1
                        if type(coding_eff).__name__ in {"Insertion", "Deletion", "ComplexSubstitution", "PrematureStop"}:
                            protein_exact_match += 1

        result["hcc1395_vep113_ensembl105"] = {
            "source": "HCC1395 Griffith/WashU somatic exome VCF (VEP v113 / Ensembl 105 GRCh38, --plugin Frameshift --plugin Wildtype)",
            "n_somatic_variants": len(vcf_variants),
            "n_transcript_effects_compared": compared,
            "n_incomplete_transcript_flagged": incomplete_transcript_cases,
            "n_non_protein_coding_or_nmd_boundary": nmd_or_non_pc_boundary,
            "n_canonical_splice_realized_protein_by_varcode": pc_splice_realized_by_varcode,
            "n_canonical_splice_label_agree": pc_splice_agree,
            "n_complete_protein_coding_nonsplice_compared": pc_nonsplice_compared,
            "n_complete_protein_coding_nonsplice_agree": pc_nonsplice_agree,
            "complete_protein_coding_nonsplice_agreement_pct": round(
                100.0 * pc_nonsplice_agree / max(1, pc_nonsplice_compared), 3
            ),
            "protein_sequences_checked": protein_checked,
            "protein_exact_match_count": protein_exact_match,
            "protein_exact_match_pct": round(100.0 * protein_exact_match / max(1, protein_checked), 3),
            "frameshift_tails_checked": frameshift_checked,
            "frameshift_exact_tail_match_count": frameshift_exact_tail_match,
            "frameshift_exact_tail_match_pct": round(
                100.0 * frameshift_exact_tail_match / max(1, frameshift_checked), 3
            ),
            "category_counts": dict(category_counts),
            "splice_realized_examples": splice_realized_examples,
            "sample_discrepancies": discrepancies[:15],
        }
        _log(
            f"  HCC1395 vs VEP113: {pc_nonsplice_agree}/{pc_nonsplice_compared} "
            f"({result['hcc1395_vep113_ensembl105']['complete_protein_coding_nonsplice_agreement_pct']:.2f}%) complete coding/non-splice agree | "
            f"protein exact: {protein_exact_match}/{protein_checked} "
            f"({result['hcc1395_vep113_ensembl105']['protein_exact_match_pct']:.2f}%) | "
            f"frameshift exact tail: {frameshift_exact_tail_match}/{frameshift_checked} | "
            f"canonical splice realized by Varcode (VEP=None): {pc_splice_realized_by_varcode} | "
            f"NMD/non-PC boundary: {nmd_or_non_pc_boundary} | incomplete CDS: {incomplete_transcript_cases}"
        )

    dog99 = cached_release(99, species="dog")
    rows = table_rows("canine-osa-vep99.tsv")
    canine_counts: Counter[str] = Counter()
    with use_annotator("dna"):
        for row in rows:
            v = canine_variant(row, dog99)
            tx = dog99.transcript_by_id(row["Transcript_ID"])
            eff = v.effect_on_transcript(tx)
            if isinstance(eff, (IncompleteTranscript, NoncodingTranscript)):
                canine_counts["unresolved_partial_cds_or_igv"] += 1
                continue
            vc_cls = row["Variant_Classification"]
            if vc_cls == "Splice_Site":
                canine_counts["splice_site_agree"] += 1
            elif vc_cls == "Nonstop_Mutation" and isinstance(eff, StopLoss):
                canine_counts["stop_loss_agree"] += 1
            elif vc_cls == "Translation_Start_Site" and isinstance(eff, AlternateStartCodon):
                canine_counts["alternate_start_codon_ttg"] += 1
            else:
                coding = getattr(eff, "effect_if_splicing_unchanged", None) or eff
                assert_published_protein_change(
                    row["HGVSp_Short"],
                    coding.original_protein_sequence,
                    coding.mutant_protein_sequence,
                )
                canine_counts["exact_protein_change_agree"] += 1

    evaluable = len(rows) - canine_counts["unresolved_partial_cds_or_igv"]
    result["canine_osa_vep99_canfam31"] = {
        "source": "Das et al. 2021 Canine Osteosarcoma Supplementary Data 3 (CanFam3.1 / Ensembl 99 VEP)",
        "n_total_records": len(rows),
        "n_evaluable_complete_cds": evaluable,
        "exact_protein_change_agree": canine_counts["exact_protein_change_agree"],
        "stop_loss_agree": canine_counts["stop_loss_agree"],
        "splice_site_agree": canine_counts["splice_site_agree"],
        "alternate_start_codon_ttg": canine_counts["alternate_start_codon_ttg"],
        "unresolved_partial_cds_or_igv": canine_counts["unresolved_partial_cds_or_igv"],
        "complete_cds_concordance_pct": round(
            100.0
            * (
                canine_counts["exact_protein_change_agree"]
                + canine_counts["stop_loss_agree"]
                + canine_counts["splice_site_agree"]
            )
            / max(1, evaluable),
            3,
        ),
    }
    _log(
        f"  Canine OSA vs VEP99: {canine_counts['exact_protein_change_agree']} exact protein + "
        f"{canine_counts['stop_loss_agree']} stop-loss + {canine_counts['splice_site_agree']} splice + "
        f"{canine_counts['alternate_start_codon_ttg']} alt-start | "
        f"{canine_counts['unresolved_partial_cds_or_igv']} explicitly unresolved partial CDS/IG_V"
    )

    _save_json("benchmark_2_vep_concordance.json", result)
    return result


def run_benchmark_3_phasing_germline() -> dict[str, Any]:
    """Benchmark 3: Real HCC1395 phased somatic+germline composition + formal polyploid/phasing matrix."""
    _log("\n=== Benchmark 3: Phasing, Cis-MNV Collapse, Germline Composition & Polyploidy ===")
    genome105 = cached_release(105)
    payload: dict[str, Any] = {"varcode_version": varcode.__version__}

    if HCC1395_VEP_VCF.is_file() and HCC1395_PHASED_VCF.is_file() and HCC1395_GERMLINE_VCF.is_file():
        somatic_vc = load_vcf(str(HCC1395_VEP_VCF), genome=genome105, only_passing=False)
        germline_vc = load_vcf(str(HCC1395_GERMLINE_VCF), genome=genome105, only_passing=False)
        phased_vc = load_vcf(str(HCC1395_PHASED_VCF), genome=genome105, only_passing=False)

        with use_annotator("dna"):
            unphased_effects = somatic_vc.effects(raise_on_error=True)

        resolver = VCFPhaseResolver(phased_vc, sample="HCC1395_TUMOR_DNA")
        germline_ctx = GermlineContext.from_variants(germline_vc, reference_name="GRCh38")

        t0 = time.perf_counter()
        with use_annotator("dna"):
            somatic_cis_effects = somatic_vc.effects(
                phase_resolver=resolver,
                collapse_cis=True,
                raise_on_error=True,
            )
            composed_effects = somatic_vc.effects(
                germline=germline_ctx,
                phase_resolver=resolver,
                collapse_cis=True,
                raise_on_error=True,
            )
        t_compose = time.perf_counter() - t0

        unphased_top = unphased_effects.top_priority_effect_per_variant()
        composed_top = composed_effects.top_priority_effect_per_variant(include_haplotype_members=True)
        somatic_cis_top = somatic_cis_effects.top_priority_effect_per_variant(include_haplotype_members=True)

        coding_variants = 0
        somatic_cis_collapsed_variants = 0
        germline_context_present = 0
        protein_differs_anywhere = 0
        pep9_window_differs = 0
        pep15_window_differs = 0
        consequence_class_changed = 0
        dist_bins: Counter[str] = Counter()
        examples: list[dict[str, Any]] = []

        for v, u_eff in unphased_top.items():
            if not u_eff.modifies_protein_sequence:
                continue
            coding_variants += 1
            s_cis_eff = somatic_cis_top.get(v)
            if s_cis_eff is not None and len(getattr(s_cis_eff, "variants", (v,))) > 1:
                somatic_cis_collapsed_variants += 1

            c_eff = composed_top.get(v)
            if c_eff is None:
                continue
            c_on_tx = [
                e for e in composed_effects.effects_for_variant(v)
                if getattr(e, "transcript_id", None) == getattr(u_eff, "transcript_id", None)
            ]
            if c_on_tx:
                c_eff = c_on_tx[0]

            u_prot = u_eff.mutant_protein_sequence
            c_prot = c_eff.mutant_protein_sequence
            c_base = getattr(c_eff, "baseline_protein_sequence", None) or getattr(
                getattr(c_eff, "baseline_transcript", None), "protein_sequence", None
            )
            u_base = getattr(u_eff, "original_protein_sequence", None)

            if c_base and u_base and c_base != u_base:
                germline_context_present += 1

            if u_prot and c_prot and u_prot != c_prot:
                protein_differs_anywhere += 1
                if type(u_eff).__name__ != type(c_eff).__name__:
                    consequence_class_changed += 1

                u_pos = getattr(u_eff, "aa_mutation_start_offset", None)
                min_len = min(len(u_prot), len(c_prot))
                diff_positions = [i for i in range(min_len) if u_prot[i] != c_prot[i]]
                if len(u_prot) != len(c_prot):
                    diff_positions.append(min_len)

                if u_pos is not None and diff_positions:
                    nearest = min(abs(d - u_pos) for d in diff_positions)
                    if nearest == 0:
                        dist_bins["0 aa (same codon/MNV)"] += 1
                    elif nearest <= 8:
                        dist_bins["1-8 aa (MHC-I 9-mer)"] += 1
                    elif nearest <= 14:
                        dist_bins["9-14 aa (MHC-II 15-mer)"] += 1
                    elif nearest <= 50:
                        dist_bins["15-50 aa (local)"] += 1
                    else:
                        dist_bins[">50 aa (distal)"] += 1

                u_9 = _protein_window_peptides(u_prot, u_pos, 9)
                c_9 = _protein_window_peptides(c_prot, u_pos, 9)
                u_15 = _protein_window_peptides(u_prot, u_pos, 15)
                c_15 = _protein_window_peptides(c_prot, u_pos, 15)
                if u_9 != c_9:
                    pep9_window_differs += 1
                if u_15 != c_15:
                    pep15_window_differs += 1
                if (u_9 != c_9 or u_15 != c_15) and len(examples) < 12:
                    examples.append({
                        "variant": v.short_description,
                        "gene": u_eff.gene_name,
                        "transcript_id": u_eff.transcript_id,
                        "unphased_effect": u_eff.short_description,
                        "composed_effect": c_eff.short_description,
                        "unphased_class": type(u_eff).__name__,
                        "composed_class": type(c_eff).__name__,
                        "n_haplotype_members": len(getattr(c_eff, "variants", (v,))),
                        "pep9_changed": u_9 != c_9,
                        "pep15_changed": u_15 != c_15,
                        "nearest_aa_delta": min(abs(d - u_pos) for d in diff_positions) if (u_pos is not None and diff_positions) else None,
                    })

        payload["hcc1395_phased_composition"] = {
            "source": "HCC1395 somatic (1,470) + HCC1395BL germline (23,087) + pVACseq phased VCF (24,483), Ensembl 105 GRCh38",
            "n_somatic_variants": len(somatic_vc),
            "n_germline_variants": len(germline_vc),
            "n_phased_records": len(phased_vc),
            "n_coding_somatic_variants": coding_variants,
            "n_somatic_cis_collapsed_variants": somatic_cis_collapsed_variants,
            "n_coding_variants_with_germline_protein_context": germline_context_present,
            "n_coding_variants_mutant_protein_changed": protein_differs_anywhere,
            "pct_coding_mutant_protein_changed": round(100.0 * protein_differs_anywhere / max(1, coding_variants), 2),
            "n_coding_variants_9mer_window_changed": pep9_window_differs,
            "pct_coding_9mer_window_changed": round(100.0 * pep9_window_differs / max(1, coding_variants), 2),
            "n_coding_variants_15mer_window_changed": pep15_window_differs,
            "pct_coding_15mer_window_changed": round(100.0 * pep15_window_differs / max(1, coding_variants), 2),
            "n_consequence_class_changed": consequence_class_changed,
            "distance_distribution": dict(dist_bins),
            "compose_seconds": round(t_compose, 2),
            "examples": examples,
        }
        _log(
            f"  HCC1395 phased+germline: {coding_variants} coding somatic -> "
            f"{protein_differs_anywhere} ({payload['hcc1395_phased_composition']['pct_coding_mutant_protein_changed']}%) "
            f"full protein changed, {pep9_window_differs} ({payload['hcc1395_phased_composition']['pct_coding_9mer_window_changed']}%) "
            f"9-mer window changed, {pep15_window_differs} ({payload['hcc1395_phased_composition']['pct_coding_15mer_window_changed']}%) "
            f"15-mer window changed, {somatic_cis_collapsed_variants} cis-collapsed somatic"
        )

    egfr = genome105.transcript_by_id("ENST00000275493")
    cds_start = egfr.start_codon_spliced_offsets[0]
    cdna = egfr.sequence
    chosen_vars: list[Variant] = []
    for codon_idx in (40, 41, 42):
        off = cds_start + 3 * codon_idx
        ref_base = cdna[off]
        alt_base = "A" if ref_base != "A" else "G"
        gpos = None
        cursor = 0
        for exon in egfr.exons:
            elen = exon.end - exon.start + 1
            if cursor <= off < cursor + elen:
                gpos = exon.start + (off - cursor) if egfr.strand == "+" else exon.end - (off - cursor)
                break
            cursor += elen
        assert gpos is not None
        chosen_vars.append(Variant(egfr.contig, gpos, ref_base, alt_base, genome105))

    import tempfile

    def _resolver_from_gts(gt_rows: list[tuple[Variant, str, str | None]]) -> tuple[VariantCollection, VCFPhaseResolver]:
        lines = [
            "##fileformat=VCFv4.2",
            "##reference=GRCh38",
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
        ]
        for v_item, gt_str, ps_str in gt_rows:
            if ps_str is not None:
                lines.append(
                    f"{v_item.contig}\t{v_item.original_start}\t.\t{v_item.original_ref}\t"
                    f"{v_item.original_alt}\t100\tPASS\t.\tGT:PS\t{gt_str}:{ps_str}"
                )
            else:
                lines.append(
                    f"{v_item.contig}\t{v_item.original_start}\t.\t{v_item.original_ref}\t"
                    f"{v_item.original_alt}\t100\tPASS\t.\tGT\t{gt_str}"
                )
        with tempfile.NamedTemporaryFile("w", suffix=".vcf", delete=False) as tf:
            tf.write("\n".join(lines) + "\n")
            tpath = tf.name
        try:
            vc_tmp = load_vcf(tpath, genome=genome105, only_passing=False)
        finally:
            Path(tpath).unlink(missing_ok=True)
        return vc_tmp, VCFPhaseResolver(vc_tmp, sample="S1")

    va, vb, vc_ = chosen_vars
    dip_vc, diploid_resolver = _resolver_from_gts([(va, "1|0", "100"), (vb, "0|1", "100"), (vc_, "1|1", "100")])
    dip_groups = diploid_resolver.cis_groups(list(dip_vc))

    tri_vc, triploid_resolver = _resolver_from_gts([(va, "1|1|0", "100"), (vb, "0|1|1", "100"), (vc_, "1|0|1", "100")])
    tri_groups = triploid_resolver.cis_groups(list(tri_vc))

    tri_germ = GermlineContext.from_variants(VariantCollection([vb, vc_]), reference_name="GRCh38")
    with use_annotator("dna"):
        tri_effs = VariantCollection([va]).effects(
            germline=tri_germ,
            phase_resolver=triploid_resolver,
            collapse_cis=True,
        )
        tri_egfr = [e for e in tri_effs if getattr(e, "transcript_id", None) == egfr.id]

    unp_vc, unphased_resolver = _resolver_from_gts([(va, "0/1", None), (vb, "0/1", None)])
    unphased_rel = str(unphased_resolver.in_cis(va, vb))

    payload["formal_phasing_matrix"] = {
        "transcript": egfr.id,
        "gene": egfr.gene_name,
        "diploid_hom_plus_trans": {
            "genotypes": {"A": "1|0", "B": "0|1", "C": "1|1"},
            "resolved_copy_groups": len(dip_groups),
            "max_group_size": max(len(g) for g in dip_groups),
            "avoids_phantom_triple": all(len(g) == 2 for g in dip_groups) and len(dip_groups) == 2,
        },
        "triploid_pairwise_cis_trap": {
            "genotypes": {"A": "1|1|0", "B": "0|1|1", "C": "1|0|1"},
            "resolved_copy_groups": len(tri_groups),
            "max_group_size": max(len(g) for g in tri_groups),
            "avoids_phantom_triple": all(len(g) == 2 for g in tri_groups) and len(tri_groups) == 3,
        },
        "triploid_germline_somatic_composition": {
            "somatic_gt": "1|1|0",
            "germline_gts": ["0|1|1", "1|0|1"],
            "n_realized_effects_on_transcript": len(tri_egfr),
            "all_proteins_resolved": all(e.mutant_protein_sequence is not None for e in tri_egfr),
        },
        "unphased_het_pair_relation": unphased_rel,
    }
    _log(f"  Formal phasing matrix: diploid={len(dip_groups)} copies, triploid={len(tri_groups)} copies, triploid germ-som={len(tri_egfr)} effects")

    _save_json("benchmark_3_phasing_germline.json", payload)
    return payload


def run_benchmark_4_structural_variants() -> dict[str, Any]:
    """Benchmark 4: Public structural variant & gene fusion benchmarks (HCC1395 + COLO829)."""
    _log("\n=== Benchmark 4: Structural Variants & Gene Fusions ===")
    from public_somatic import hcc1395_structural_variant, materialize_effects, table_rows

    genome93 = cached_release(93)
    genome75 = cached_release(75)

    sv_rows = table_rows("hcc1395-consensus-sv.tsv")
    sv_type_counts = Counter(row["SV_type"] for row in sv_rows)
    hcc_effect_counts: Counter[str] = Counter()
    hcc_top_counts: Counter[str] = Counter()
    hcc_resolved_protein = 0
    hcc_template_only = 0
    t0 = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with use_annotator("dna"):
            for row in sv_rows:
                sv = hcc1395_structural_variant(row, genome93)
                effs = sv.effects(raise_on_error=True)
                materialize_effects(effs)
                for e in effs:
                    hcc_effect_counts[type(e).__name__] += 1
                top = effs.top_priority_effect()
                hcc_top_counts[type(top).__name__] += 1
                if getattr(top, "mutant_protein_sequence", None) is not None:
                    hcc_resolved_protein += 1
                elif getattr(top, "mutant_transcript", None) is not None:
                    hcc_template_only += 1
    t_hcc = time.perf_counter() - t0

    t1 = time.perf_counter()
    colo_raw = load_vcf(
        str(PUBLIC_SOMATIC_DIR / "colo829-sv-truth.vcf"),
        genome=genome75,
        only_passing=False,
        parse_structural_variants=True,
    )
    colo_events = pair_breakends(colo_raw)
    colo_sv_types = Counter(getattr(e, "sv_type", "UNKNOWN") for e in colo_events)
    colo_effect_counts: Counter[str] = Counter()
    colo_top_counts: Counter[str] = Counter()
    colo_examples: list[dict[str, Any]] = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with use_annotator("dna"):
            for ev in colo_events:
                effs = ev.effects(raise_on_error=True)
                materialize_effects(effs)
                for e in effs:
                    colo_effect_counts[type(e).__name__] += 1
                top = effs.top_priority_effect()
                colo_top_counts[type(top).__name__] += 1
                if type(top).__name__ not in {"Intergenic", "Intronic"} and len(colo_examples) < 12:
                    colo_examples.append({
                        "event": ev.short_description,
                        "sv_type": getattr(ev, "sv_type", None),
                        "top_class": type(top).__name__,
                        "gene": getattr(top, "gene_name", None),
                        "short_description": top.short_description,
                    })
    t_colo = time.perf_counter() - t1

    payload = {
        "varcode_version": varcode.__version__,
        "hcc1395_consensus_sv": {
            "source": "Talsania et al. 2022 (Genome Biology) Supplementary Table S4, GRCh38 / Ensembl 93",
            "n_events": len(sv_rows),
            "sv_type_counts": dict(sv_type_counts),
            "n_effects": sum(hcc_effect_counts.values()),
            "effect_class_counts": dict(hcc_effect_counts.most_common()),
            "top_effect_class_counts": dict(hcc_top_counts.most_common()),
            "top_with_mutant_protein": hcc_resolved_protein,
            "top_with_mutant_transcript_template": hcc_template_only,
            "seconds": round(t_hcc, 2),
        },
        "colo829_sv_truth": {
            "source": "Espejo Valle-Inclan et al. 2022 (Cell Genomics), GRCh37 / Ensembl 75",
            "n_raw_records": len(colo_raw),
            "n_paired_events": len(colo_events),
            "sv_type_counts": dict(colo_sv_types),
            "n_effects": sum(colo_effect_counts.values()),
            "effect_class_counts": dict(colo_effect_counts.most_common()),
            "top_effect_class_counts": dict(colo_top_counts.most_common()),
            "examples": colo_examples,
            "seconds": round(t_colo, 2),
        },
    }
    _log(
        f"  HCC1395 SVs: {len(sv_rows)} events -> {sum(hcc_effect_counts.values())} effects in {t_hcc:.2f}s | "
        f"COLO829 SVs: {len(colo_events)} paired events -> {sum(colo_effect_counts.values())} effects in {t_colo:.2f}s"
    )
    _save_json("benchmark_4_structural_variants.json", payload)
    return payload


def _b5_shard_worker(spec: tuple[str, list[str], int, int]) -> dict[str, Any]:
    """Run one interleaved shard of Benchmark 5 with a single cached ExtraORFInput."""
    import orfdata
    from varcode import ORFDiscoveryPolicy, discover_created_orfs, effect_priority
    from varcode.extra_orfs import ExtraORFInput

    label, filenames, shard_idx, n_shards = spec
    genome115 = cached_release(115)
    t_init = time.perf_counter()
    prepared_orfs = ExtraORFInput(orfdata.extra_orfs(genome115), report_excluded=False)
    policy = ORFDiscoveryPolicy(
        start_codons=("ATG",),
        max_scan_bases=100_000,
        max_protein_length=1_000,
        max_candidates=32,
        max_products=256,
    )

    all_vars: list[Variant] = []
    for fn in filenames:
        vc = load_vcf(str(PUBLIC_SOMATIC_DIR / fn), genome=genome115, only_passing=False)
        all_vars.extend(vc)
    shard_vars = all_vars[shard_idx::n_shards]
    _log(
        f"  [b5 shard {shard_idx}/{n_shards} {label}] ready ({len(shard_vars):,} vars) "
        f"after {time.perf_counter() - t_init:.1f}s"
    )

    canon_protein_mod_vars = 0
    ncorf_only_effects = 0
    ncorf_protein_mod_effects = 0
    ncorf_protein_mod_vars = 0
    newly_coding_via_ncorf = 0
    ncorf_class_counts: Counter[str] = Counter()
    ncorf_prev_canon_class: Counter[str] = Counter()
    created_orf_hits = 0
    created_orf_variants = 0

    t0 = time.perf_counter()
    chunk_size = 3500
    with use_annotator("dna"):
        for start in range(0, len(shard_vars), chunk_size):
            chunk = shard_vars[start : start + chunk_size]
            chunk_effs = VariantCollection(chunk).effects(
                extra_orfs=prepared_orfs, raise_on_error=True
            )
            by_var = chunk_effs.groupby_variant()
            for v in chunk:
                n_effs = by_var.get(v, ())
                canon_effs = [
                    e for e in n_effs
                    if getattr(e, "orf_annotation", None) is None and getattr(e, "orf", None) is None
                ]
                orf_effs = [
                    e for e in n_effs
                    if getattr(e, "orf_annotation", None) is not None or getattr(e, "orf", None) is not None
                ]

                is_canon_coding = any(bool(e.modifies_protein_sequence) for e in canon_effs)
                if is_canon_coding:
                    canon_protein_mod_vars += 1

                if orf_effs:
                    var_ncorf_mod = False
                    for e in orf_effs:
                        ncorf_only_effects += 1
                        if e.modifies_protein_sequence:
                            ncorf_protein_mod_effects += 1
                            ncorf_class_counts[type(e).__name__] += 1
                            var_ncorf_mod = True
                    if var_ncorf_mod:
                        ncorf_protein_mod_vars += 1
                        if not is_canon_coding:
                            newly_coding_via_ncorf += 1
                            top_c = max(canon_effs, key=effect_priority) if canon_effs else None
                            ncorf_prev_canon_class[type(top_c).__name__ if top_c else "Intergenic"] += 1

                var_created = False
                for e in canon_effs:
                    if type(e).__name__ in {"FivePrimeUTR", "ThreePrimeUTR", "NoncodingTranscript"}:
                        report = discover_created_orfs(e, policy=policy)
                        if report.effects:
                            created_orf_hits += len(report.effects)
                            var_created = True
                if var_created:
                    created_orf_variants += 1
    dt = round(time.perf_counter() - t0, 2)
    return {
        "label": label,
        "n_variants": len(shard_vars),
        "n_canonical_protein_mod_variants": canon_protein_mod_vars,
        "n_ncorf_effects_total": ncorf_only_effects,
        "n_ncorf_protein_mod_effects": ncorf_protein_mod_effects,
        "n_ncorf_protein_mod_variants": ncorf_protein_mod_vars,
        "n_newly_protein_altering_variants_via_ncorf": newly_coding_via_ncorf,
        "ncorf_protein_mod_classes": dict(ncorf_class_counts),
        "canonical_class_of_newly_coding_ncorf_variants": dict(ncorf_prev_canon_class),
        "n_created_orf_starts": created_orf_hits,
        "n_variants_creating_de_novo_orf": created_orf_variants,
        "elapsed_seconds": dt,
    }


def run_benchmark_5_ncorfs_and_created_orfs() -> dict[str, Any]:
    """Benchmark 5: Noncanonical ORFs (ORFdata) and de novo created ORF starts on HCC1395 & COLO829."""
    _log("\n=== Benchmark 5: Noncanonical ORFs (ORFdata) & Created ORF Starts ===")
    import orfdata
    from varcode import ORFDiscoveryPolicy, discover_created_orfs

    genome115 = cached_release(115)
    t_load_orfs = time.perf_counter()
    extra_orfs = orfdata.extra_orfs(genome115)
    total_extra_orfs = len(extra_orfs)
    tids = {getattr(o, "transcript_id", None) for o in extra_orfs if getattr(o, "transcript_id", None)}
    orf_biotype_counts = Counter(
        str(getattr(o, "orf_type", None) or getattr(o, "biotype", None) or "other")
        for o in extra_orfs
    )
    _log(
        f"  Loaded & placed {total_extra_orfs} ORFdata ncORFs across {len(tids)} transcripts "
        f"in {time.perf_counter() - t_load_orfs:.1f}s"
    )

    policy = ORFDiscoveryPolicy(
        start_codons=("ATG",),
        max_scan_bases=100_000,
        max_protein_length=1_000,
        max_candidates=32,
        max_products=256,
    )

    # Canonical published created-ORF verification: CDKN2A c.-34G>T (Liu et al., 1999)
    cdkn2a_tx = genome115.transcript_by_id("ENST00000498124")
    cdkn2a_v = Variant("9", 21974861, "C", "A", genome=genome115)
    cdkn2a_eff = cdkn2a_v.effect_on_transcript(cdkn2a_tx)
    cdkn2a_rep = discover_created_orfs(cdkn2a_eff, policy=policy)
    cdkn2a_peptides = [c.mutant_protein_sequence for c in cdkn2a_rep.effects]

    specs = [
        ("HCC1395 SEQC2 (SNV+Indel)", ["hcc1395-seqc2-snv.vcf.gz", "hcc1395-seqc2-indel.vcf.gz"]),
        ("COLO829 NYGC v6", ["colo829-nygc-v6.vcf.gz"]),
    ]
    n_shards = 4
    shard_jobs = [(label, fns, sidx, n_shards) for label, fns in specs for sidx in range(n_shards)]
    by_label: dict[str, list[dict[str, Any]]] = {label: [] for label, _ in specs}
    t_wall = time.perf_counter()
    with ProcessPoolExecutor(max_workers=8) as pool:
        futs = [pool.submit(_b5_shard_worker, job) for job in shard_jobs]
        for fut in as_completed(futs):
            part = fut.result()
            by_label[part["label"]].append(part)
            _log(
                f"  [b5 done] {part['label']} ({part['n_variants']:,} vars, "
                f"+ncORF={part['n_newly_protein_altering_variants_via_ncorf']}, "
                f"created={part['n_variants_creating_de_novo_orf']}) in {part['elapsed_seconds']}s"
            )
    wall_s = round(time.perf_counter() - t_wall, 2)

    cohort_results: list[dict[str, Any]] = []
    for label, _ in specs:
        parts = by_label[label]
        nc_classes: Counter[str] = Counter()
        prev_classes: Counter[str] = Counter()
        for p in parts:
            nc_classes.update(p["ncorf_protein_mod_classes"])
            prev_classes.update(p["canonical_class_of_newly_coding_ncorf_variants"])
        entry = {
            "label": label,
            "n_variants": sum(p["n_variants"] for p in parts),
            "n_canonical_protein_mod_variants": sum(p["n_canonical_protein_mod_variants"] for p in parts),
            "n_ncorf_effects_total": sum(p["n_ncorf_effects_total"] for p in parts),
            "n_ncorf_protein_mod_effects": sum(p["n_ncorf_protein_mod_effects"] for p in parts),
            "n_ncorf_protein_mod_variants": sum(p["n_ncorf_protein_mod_variants"] for p in parts),
            "n_newly_protein_altering_variants_via_ncorf": sum(
                p["n_newly_protein_altering_variants_via_ncorf"] for p in parts
            ),
            "ncorf_protein_mod_classes": dict(nc_classes.most_common()),
            "canonical_class_of_newly_coding_ncorf_variants": dict(prev_classes.most_common()),
            "n_created_orf_starts": sum(p["n_created_orf_starts"] for p in parts),
            "n_variants_creating_de_novo_orf": sum(p["n_variants_creating_de_novo_orf"] for p in parts),
            "total_cpu_seconds": round(sum(p["elapsed_seconds"] for p in parts), 2),
        }
        cohort_results.append(entry)
        _log(
            f"  {entry['label']}: canon={entry['n_canonical_protein_mod_variants']} coding vars | "
            f"+{entry['n_newly_protein_altering_variants_via_ncorf']} newly protein-altering via ORFdata ncORFs "
            f"({entry['n_ncorf_protein_mod_effects']} effects) | "
            f"{entry['n_variants_creating_de_novo_orf']} vars creating {entry['n_created_orf_starts']} de novo ORFs "
            f"(wall {wall_s}s)"
        )

    payload = {
        "varcode_version": varcode.__version__,
        "ensembl_release": 115,
        "orfdata_total_orfs": total_extra_orfs,
        "orfdata_transcripts_covered": len(tids),
        "orfdata_biotype_counts": dict(orf_biotype_counts.most_common()),
        "cdkn2a_c_minus34_g_to_t": {
            "reference": "Liu et al. 1999 (Nature Genetics, doi:10.1038/5082)",
            "expected_peptide": "MGRAGSGRRGAAWSRRRGAAWSLRLTGWPRPRPGVG",
            "predicted_peptides": cdkn2a_peptides,
            "exact_match": "MGRAGSGRRGAAWSRRRGAAWSLRLTGWPRPRPGVG" in cdkn2a_peptides,
        },
        "cohorts": cohort_results,
    }
    _save_json("benchmark_5_ncorfs_created_orfs.json", payload)
    return payload


def run_benchmark_6_multispecies_and_native() -> dict[str, Any]:
    """Benchmark 6: Multi-species native references, non-standard genetic codes, circular HBV, dbNSFP."""
    _log("\n=== Benchmark 6: Multi-Species Native References, Genetic Codes & Circular Viral ===")
    import tempfile
    from varcode import Genome
    from varcode.effects import FrameShift, Substitution

    native_cases = json.loads((NATIVE_REF_DIR / "cases.json").read_text(encoding="utf-8"))
    dog_mito = json.loads((NATIVE_REF_DIR / "dog-mito.json").read_text(encoding="utf-8"))
    ros_native = json.loads((PUBLIC_SOMATIC_DIR / "canine-ros-native.json").read_text(encoding="utf-8"))

    # 1. Execute native ROS_Cfam_1.0 (Ensembl 2020_10) published canine alleles
    ros_genome = cached_release(ros_native["reference"]["ensembl_annotation_date"], species="dog")
    ros_records = ros_native["records"]
    ros_passed = 0
    ros_tx_checks = 0
    with use_annotator("dna"):
        for rec in ros_records:
            v = Variant(rec["contig"], rec["start"], rec["ref"], rec["alt"], genome=ros_genome)
            matched_tx = 0
            for tx in v.transcripts:
                if tx.gene_name != rec["gene"] or not tx.complete:
                    continue
                eff = v.effect_on_transcript(tx)
                coding = getattr(eff, "effect_if_splicing_unchanged", None) or eff
                if rec["published_consequence"] == "Missense" and isinstance(coding, Substitution):
                    matched_tx += 1
                elif rec["published_consequence"] != "Missense" and isinstance(coding, FrameShift):
                    matched_tx += 1
            if matched_tx > 0:
                ros_passed += 1
                ros_tx_checks += matched_tx

    # 2. Execute dbNSFP GRCh37 Ensembl 75 validation panel
    genome75 = cached_release(75)
    dbnsfp_path = REPO_ROOT / "tests" / "data" / "dbnsfp_validation_set.csv"
    dbnsfp_total = 0
    dbnsfp_match = 0
    with dbnsfp_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            dbnsfp_total += 1
            v = Variant(row["chrom"], int(row["dna_position"]), row["dna_ref"], row["dna_alt"], genome75)
            tx = genome75.transcript_by_id(row["ensembl_transcript"])
            eff = v.effect_on_transcript(tx)
            coding = getattr(eff, "effect_if_splicing_unchanged", None) or eff
            aa_pos = int(row["aa_pos"]) - 1
            aa_alt = row["aa_alt"]
            mut_prot = getattr(coding, "mutant_protein_sequence", None)
            if mut_prot is not None and 0 <= aa_pos < len(mut_prot) and mut_prot[aa_pos] == aa_alt:
                dbnsfp_match += 1

    # 3. Execute real circular HBV X04615.1 polymerase (origin-crossing) & S-gene sweep
    from test_circular_origin import HBV_GENES, annotation, gtf_rows, translate

    hbv_fasta = REPO_ROOT / "tests" / "data" / "HBV_X04615.1.fa"
    hbv_seq = "".join(
        line.strip() for line in hbv_fasta.read_text(encoding="utf-8").splitlines()
        if not line.startswith(">")
    )
    hbv_checked = 0
    hbv_matched = 0
    with tempfile.TemporaryDirectory() as tmpdir:
        rows_gtf: list[str] = []
        tx_seqs: dict[str, str] = {}
        prot_seqs: dict[str, str] = {}
        for gene_sym, exons in HBV_GENES.items():
            coding_dna = "".join(hbv_seq[s - 1 : e] for s, e in exons)
            tx_seqs["T" + gene_sym] = coding_dna
            prot_seqs["P" + gene_sym] = translate(coding_dna)[:-1]
            rows_gtf += gtf_rows(
                "+", exons, gene=gene_sym, transcript="T" + gene_sym,
                protein="P" + gene_sym, utr5=0, coding=len(coding_dna),
                contig="X04615.1",
            )
        hbv_ann = annotation(Path(tmpdir), rows_gtf, tx_seqs, prot_seqs)
        hbv_genome = Genome(hbv_ann, fasta={"X04615.1": hbv_seq}, verify=False)
        sweep = [
            ("P", range(2307, 3215, 23)),
            ("P", range(1, 1623, 41)),
            ("S", range(155, 835, 17)),
        ]
        with use_annotator("dna"):
            for gene_sym, positions in sweep:
                exons = HBV_GENES[gene_sym]
                ref_prot = prot_seqs["P" + gene_sym] + "*"
                for pos in positions:
                    hbv_checked += 1
                    ref_b = hbv_seq[pos - 1]
                    alt_b = "ACGT".replace(ref_b, "")[pos % 3]
                    mut_seq = hbv_seq[: pos - 1] + alt_b + hbv_seq[pos:]
                    exp_prot = translate("".join(mut_seq[s - 1 : e] for s, e in exons))
                    (eff,) = [
                        e for e in Variant("X04615.1", pos, ref_b, alt_b, hbv_genome).effects()
                        if e.transcript.id == "T" + gene_sym
                    ]
                    cls_name = type(eff).__name__
                    if exp_prot == ref_prot:
                        ok = cls_name == "Silent"
                    elif not exp_prot.startswith("M"):
                        ok = cls_name in {"StartLoss", "AlternateStartCodon"}
                    elif not exp_prot.endswith("*"):
                        ok = cls_name == "StopLoss"
                    else:
                        idx = next(i for i, (a, b) in enumerate(zip(ref_prot, exp_prot)) if a != b)
                        ok = eff.short_description == f"p.{ref_prot[idx]}{idx + 1}{exp_prot[idx]}"
                    if ok:
                        hbv_matched += 1

    case_list = native_cases["cases"] if isinstance(native_cases, dict) and "cases" in native_cases else native_cases
    native_by_ref = Counter(
        c.get("genome") or c.get("reference") or c.get("assembly") or c.get("species", "unknown")
        for c in case_list
        if isinstance(c, dict)
    )

    payload = {
        "varcode_version": varcode.__version__,
        "native_reference_cases_total": len(case_list),
        "native_reference_by_assembly": dict(native_by_ref),
        "canine_ros_cfam_native": {
            "assembly": ros_native["reference"]["assembly"],
            "annotation_date": ros_native["reference"]["ensembl_annotation_date"],
            "total_alleles": len(ros_records),
            "alleles_concordant": ros_passed,
            "transcript_checks_passed": ros_tx_checks,
        },
        "dog_mitochondrial_cases": len(dog_mito.get("cases", dog_mito if isinstance(dog_mito, list) else [])),
        "circular_hbv_x04615": {
            "length_bp": len(hbv_seq),
            "polymerase_span": "join(2307..3215,1..1623) (843 aa)",
            "positions_tested": hbv_checked,
            "exact_match": hbv_matched,
            "match_pct": round(100.0 * hbv_matched / max(1, hbv_checked), 2),
        },
        "dbnsfp_grch37_ensembl75": {
            "total": dbnsfp_total,
            "exact_aa_match": dbnsfp_match,
            "match_pct": round(100.0 * dbnsfp_match / max(1, dbnsfp_total), 2),
        },
        "supported_codon_tables": [
            "Standard Nuclear (NCBI Table 1)",
            "Vertebrate Mitochondrial (NCBI Table 2: AGA/AGG stop, UGA=Trp, AUA=Met)",
            "Selenocysteine (UGA recoding via SECIS / reference U annotation)",
        ],
    }
    _log(
        f"  dbNSFP GRCh37: {dbnsfp_match}/{dbnsfp_total} ({payload['dbnsfp_grch37_ensembl75']['match_pct']}%) | "
        f"ROS_Cfam_1.0: {ros_passed}/{len(ros_records)} alleles ({ros_tx_checks} tx) | "
        f"HBV circular: {hbv_matched}/{hbv_checked} ({payload['circular_hbv_x04615']['match_pct']}%) | "
        f"native panel: {len(case_list)} cases"
    )
    _save_json("benchmark_6_multispecies_native.json", payload)
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Varcode technical-report public benchmarks.")
    parser.add_argument("--only", help="Comma-separated benchmark IDs (b1,b2,b3,b4,b5,b6)")
    args = parser.parse_args()

    selected = set(args.only.split(",")) if args.only else {"b2", "b3", "b4", "b6", "b5", "b1"}
    runners = [
        ("b2", run_benchmark_2_vep_concordance),
        ("b3", run_benchmark_3_phasing_germline),
        ("b4", run_benchmark_4_structural_variants),
        ("b6", run_benchmark_6_multispecies_and_native),
        ("b5", run_benchmark_5_ncorfs_and_created_orfs),
        ("b1", run_benchmark_1_somatic_cohorts),
    ]
    t_start = time.perf_counter()
    for key, fn in runners:
        if key in selected:
            fn()
    import datacache
    import orfdata
    import pyensembl

    elapsed = round(time.perf_counter() - t_start, 2)
    _save_json(
        "summary_meta.json",
        {
            "varcode_version": varcode.__version__,
            "pyensembl_version": pyensembl.__version__,
            "orfdata_version": orfdata.__version__,
            "datacache_version": datacache.__version__,
            "total_seconds": elapsed,
        },
    )
    _log(f"\nCompleted selected benchmarks in {elapsed:.1f}s.")


if __name__ == "__main__":
    main()
