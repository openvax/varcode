"""Adversarial regression and edge-case tests for the unified ``dna`` core.

Covers C-terminal in-frame indels and repeat deletions, last-codon delins,
internal stop creation, zero-3'-UTR frameshifts, incomplete transcripts with
structural splice windows, cross-contig BND breakpoint filtering, SV weak vs
canonical splice priority, RNA evidence refinement/conflicts on fast-pathed
effects, created uORF discovery across JSON roundtrips, and minus-strand joint
cis/germline/local-phase composition.
"""

from __future__ import annotations

import pytest
from pyensembl import cached_release

from varcode import (
    DNAEffectAnnotator,
    EffectCollection,
    GermlineContext,
    MutantTranscript,
    StructuralVariant,
    Variant,
    VariantCollection,
    annotate_transcript_with_context,
    apply_rna_evidence_to_effects,
    discover_created_orfs,
    effect_priority,
    make_rna_outcome,
    to_proteome,
)
from varcode.dna_annotator import _try_dna_fast_path, finalize_dna_effect
from varcode.effects.effect_classes import (
    ComplexSubstitution,
    Deletion,
    FivePrimeUTR,
    FrameShift,
    Insertion,
    Intronic,
    Inversion,
    LargeDuplication,
    PrematureStop,
    StopLoss,
    StructuralVariantEffect,
    Substitution,
    TranslocationToIntergenic,
    TranslocationToUnannotatedContig,
    Unresolved,
)
from varcode.effects.structural import predict_structural_variant_effect
from varcode.nucleotides import reverse_complement
from varcode.transforms import pair_breakends


GENOME = cached_release(81)


def cdna_to_genomic(transcript, cdna_offset):
    """Map a 0-based cDNA offset to a 1-based genomic position."""
    offset = 0
    for exon in transcript.exons:
        exon_len = exon.end - exon.start + 1
        if offset <= cdna_offset < offset + exon_len:
            rel = cdna_offset - offset
            return (exon.end - rel) if transcript.strand == "-" else (exon.start + rel)
        offset += exon_len
    raise AssertionError(f"cDNA offset {cdna_offset} outside {transcript.id}")


def genomic_slice_for_cdna(transcript, cdna_start, length):
    """Return ``(genomic_start, genomic_ref)`` for a single-exon cDNA slice."""
    seq = str(transcript.sequence)
    cdna_sub = seq[cdna_start : cdna_start + length].upper()
    g0 = cdna_to_genomic(transcript, cdna_start)
    g1 = cdna_to_genomic(transcript, cdna_start + length - 1)
    assert abs(g1 - g0) == length - 1, f"slice crosses exon boundary in {transcript.id}"
    genomic_start = min(g0, g1)
    genomic_ref = reverse_complement(cdna_sub) if transcript.strand == "-" else cdna_sub
    return genomic_start, genomic_ref


def assert_fast_matches_full(annotator, variant, transcript, *, expect_fast=True):
    """Assert fast-path and full transcript-model paths produce identical effects."""
    fast = _try_dna_fast_path(variant, transcript)
    full = finalize_dna_effect(annotator._predict_full((variant,), transcript), variant, transcript)
    if expect_fast:
        assert fast is not None, f"expected fast path for {variant} on {transcript.id}"
        assert type(fast) is type(full)
        assert fast.short_description == full.short_description
        assert fast.mutant_protein_sequence == full.mutant_protein_sequence
        return fast
    actual = annotator.annotate_on_transcript(variant, transcript)
    assert type(actual) is type(full)
    assert actual.short_description == full.short_description
    assert actual.mutant_protein_sequence == full.mutant_protein_sequence
    return actual


def test_fast_path_cterminal_in_frame_indels_match_full_layout():
    """C-terminal in-frame insertions, deletions, repeat deletions, and delins
    that leave the stop codon intact must never be misclassified as StopLoss
    or PrematureStop on either fast path or full layout.
    """
    ann = DNAEffectAnnotator()

    # Canonical + and - strand genes: C-terminal insertion, last-codon deletion,
    # codon-spanning 3-bp deletion, last-codon 2->5 bp delins, and real StopLoss.
    for tx_id in (
        "ENST00000003084",  # CFTR (+)
        "ENST00000318493",  # MET (+)
        "ENST00000269305",  # TP53 (-)
        "ENST00000357654",  # BRCA1 (-)
        "ENST00000288602",  # BRAF (-)
    ):
        tx = GENOME.transcript_by_id(tx_id)
        cds_start = min(tx.start_codon_spliced_offsets)
        cds_len = len(tx.protein_sequence) * 3
        last_codon_off = cds_start + cds_len - 3

        # 1. Pure 3-bp non-stop insertion inside the last codon -> Insertion/ComplexSubstitution,
        #    never StopLoss. (Using GGC avoids creating an internal TGA/TAG stop codon inside
        #    last codons like MET's TCA, keeping the variant on the fast path.)
        ins_anchor = cdna_to_genomic(tx, last_codon_off + 1)
        ins_alt = reverse_complement("GGC") if tx.strand == "-" else "GGC"
        v_ins = Variant(tx.contig, ins_anchor, "", ins_alt, genome=GENOME)
        eff_ins = assert_fast_matches_full(ann, v_ins, tx, expect_fast=True)
        assert not isinstance(eff_ins, StopLoss)
        assert isinstance(eff_ins, (Insertion, ComplexSubstitution))

        # 2. Pure 3-bp deletion of the last codon (cds_edit_end == cds_len -> full layout) ->
        #    Deletion, never PrematureStop.
        g_del, ref_del = genomic_slice_for_cdna(tx, last_codon_off, 3)
        v_del = Variant(tx.contig, g_del, ref_del, "", genome=GENOME)
        eff_del = assert_fast_matches_full(ann, v_del, tx, expect_fast=False)
        assert isinstance(eff_del, Deletion)
        assert not isinstance(eff_del, PrematureStop)

        # 3. Codon-spanning 3-bp deletion across penultimate + last codon -> never PrematureStop.
        g_span, ref_span = genomic_slice_for_cdna(tx, last_codon_off - 2, 3)
        v_span = Variant(tx.contig, g_span, ref_span, "", genome=GENOME)
        eff_span = assert_fast_matches_full(ann, v_span, tx, expect_fast=True)
        assert not isinstance(eff_span, PrematureStop)
        assert isinstance(eff_span, (Deletion, ComplexSubstitution))

        # 4. In-frame lengthening delins inside last codon (stop codon untouched!) ->
        #    ComplexSubstitution, NEVER StopLoss (regression for classify.py + fast path).
        g_di, ref_di = genomic_slice_for_cdna(tx, last_codon_off, 2)
        cdna_alt5 = "ATGTT" if str(tx.sequence[last_codon_off : last_codon_off + 2]).upper() != "AT" else "GGTTT"
        alt_di = reverse_complement(cdna_alt5) if tx.strand == "-" else cdna_alt5
        v_di = Variant(tx.contig, g_di, ref_di, alt_di, genome=GENOME)
        eff_di = assert_fast_matches_full(ann, v_di, tx, expect_fast=True)
        assert isinstance(eff_di, ComplexSubstitution)
        assert not isinstance(eff_di, StopLoss)

        # 5. Actual stop-codon substitution (T->C on first base of stop) -> StopLoss.
        stop_off = cds_start + cds_len
        g_stop, ref_stop = genomic_slice_for_cdna(tx, stop_off, 1)
        alt_stop = "G" if tx.strand == "-" else "C"
        assert ref_stop != alt_stop
        v_stop = Variant(tx.contig, g_stop, ref_stop, alt_stop, genome=GENOME)
        eff_stop = assert_fast_matches_full(ann, v_stop, tx, expect_fast=False)
        assert isinstance(eff_stop, StopLoss)

    # C-terminal homopolymer repeat deletions: RAC1 (+, ...KCLLL*) and COX19 (-, ...SEAKK*).
    # Deleting the penultimate repeated codon shifts trimming to the very end of the
    # mutant protein, which previously caused false PrematureStop on the fast path.
    for tx_id in (
        "ENST00000348035",  # RAC1 (+) ends in ...KCLLL*
        "ENST00000344111",  # COX19 (-) ends in ...SEAKK*
    ):
        tx = GENOME.transcript_by_id(tx_id)
        assert tx.protein_sequence[-1] == tx.protein_sequence[-2]
        cds_start = min(tx.start_codon_spliced_offsets)
        cds_len = len(tx.protein_sequence) * 3
        penult_off = cds_start + cds_len - 6
        g_rep, ref_rep = genomic_slice_for_cdna(tx, penult_off, 3)
        v_rep = Variant(tx.contig, g_rep, ref_rep, "", genome=GENOME)
        eff_rep = assert_fast_matches_full(ann, v_rep, tx, expect_fast=True)
        assert isinstance(eff_rep, Deletion)
        assert not isinstance(eff_rep, PrematureStop)

    # ATG insertion immediately after M1 on + and - strands -> Insertion (p.1insM), not StartLoss.
    for tx_id in ("ENST00000003084", "ENST00000269305"):
        tx = GENOME.transcript_by_id(tx_id)
        cds_start = min(tx.start_codon_spliced_offsets)
        # Anchor at base 2 of ATG (0-based cds_start + 2) on + strand, or base 0 of codon 2 on - strand.
        anchor = (
            cdna_to_genomic(tx, cds_start + 2)
            if tx.strand == "+"
            else cdna_to_genomic(tx, cds_start + 3)
        )
        alt_atg = reverse_complement("ATG") if tx.strand == "-" else "ATG"
        v_m = Variant(tx.contig, anchor, "", alt_atg, genome=GENOME)
        eff_m = assert_fast_matches_full(ann, v_m, tx, expect_fast=False)
        assert isinstance(eff_m, Insertion)
        assert eff_m.short_description == "p.1insM"


def test_fast_path_internal_stop_and_short_utr_frameshifts_match_full_layout():
    """Internal in-frame stop creation, C-terminal readthrough frameshifts, and
    zero-3'-UTR frameshifts must agree identically between fast path and full layout.
    """
    ann = DNAEffectAnnotator()

    for tx_id in ("ENST00000003084", "ENST00000269305"):
        tx = GENOME.transcript_by_id(tx_id)
        cds_start = min(tx.start_codon_spliced_offsets)
        cds_len = len(tx.protein_sequence) * 3

        # 1. Codon-aligned 3-bp stop insertion inside an interior exon -> PrematureStop with aa_ref == "".
        mid_off = cds_start + 600
        # Ensure we land on a codon boundary well inside an exon.
        mid_off -= (mid_off - cds_start) % 3
        anchor = (
            cdna_to_genomic(tx, mid_off - 1)
            if tx.strand == "+"
            else cdna_to_genomic(tx, mid_off)
        )
        stop_alt = reverse_complement("TAA") if tx.strand == "-" else "TAA"
        v_ins_stop = Variant(tx.contig, anchor, "", stop_alt, genome=GENOME)
        eff_ins_stop = assert_fast_matches_full(ann, v_ins_stop, tx, expect_fast=False)
        assert isinstance(eff_ins_stop, PrematureStop)
        assert eff_ins_stop.aa_ref == ""

        # 2. Multi-base in-frame MNV introducing a stop codon -> PrematureStop matching full layout.
        g_mnv, ref_mnv = genomic_slice_for_cdna(tx, mid_off, 3)
        alt_mnv = reverse_complement("TAG") if tx.strand == "-" else "TAG"
        v_mnv_stop = Variant(tx.contig, g_mnv, ref_mnv, alt_mnv, genome=GENOME)
        eff_mnv = assert_fast_matches_full(ann, v_mnv_stop, tx, expect_fast=False)
        assert isinstance(eff_mnv, PrematureStop)

        # 3. C-terminal 1-bp deletion 2 codons before stop -> frameshift extending past stop.
        g_fs, ref_fs = genomic_slice_for_cdna(tx, cds_start + cds_len - 6, 1)
        v_fs = Variant(tx.contig, g_fs, ref_fs, "", genome=GENOME)
        eff_fs = assert_fast_matches_full(ann, v_fs, tx, expect_fast=True)
        assert isinstance(eff_fs, FrameShift)

    # 4. Zero-3'-UTR transcripts (IQCE +, MMD2 -): frameshift near C-terminus runs off
    #    end of transcript (stop_observed=False) and must agree identically with full layout.
    for tx_id in ("ENST00000438376", "ENST00000612910"):
        tx = GENOME.transcript_by_id(tx_id)
        cds_start = min(tx.start_codon_spliced_offsets)
        cds_len = len(tx.protein_sequence) * 3
        assert len(tx.sequence) == cds_start + cds_len + 3
        g_del1, ref_del1 = genomic_slice_for_cdna(tx, cds_start + cds_len - 9, 1)
        v_no_utr = Variant(tx.contig, g_del1, ref_del1, "", genome=GENOME)
        eff_no_utr = assert_fast_matches_full(ann, v_no_utr, tx, expect_fast=True)
        assert not isinstance(eff_no_utr, PrematureStop)


def test_structural_splice_candidates_skip_incomplete_coding_transcripts():
    """SV splice-window enumeration must neither crash on 5'-incomplete
    protein_coding transcripts lacking start_codon nor fabricate splice
    candidates on 3'-incomplete transcripts.
    """
    tx_5inc = GENOME.transcript_by_id("ENST00000011700")
    tx_3inc = GENOME.transcript_by_id("ENST00000426809")
    assert tx_5inc.is_protein_coding and not tx_5inc.complete
    assert tx_3inc.is_protein_coding and not tx_3inc.complete

    for tx in (tx_5inc, tx_3inc):
        ex0 = tx.exons[0]
        donor_pos = (ex0.start - 1) if tx.strand == "-" else (ex0.end + 1)
        sv = StructuralVariant(
            tx.contig,
            min(donor_pos, donor_pos + 40),
            "DEL",
            end=max(donor_pos, donor_pos + 40),
            genome=GENOME,
        )
        eff = predict_structural_variant_effect(sv, tx)
        splice_cands = [c for c in eff.candidates if c.source == "varcode_splice"]
        assert splice_cands == []


def test_cross_contig_bnd_filters_splice_breakpoints_by_transcript_contig():
    """Cross-contig BNDs must only scan breakpoints on the transcript's own contig:
    never attach phantom splice candidates from another chromosome, and DO detect
    a mate breakpoint on the transcript's contig hitting a canonical splice window.
    """
    cftr = GENOME.transcript_by_id("ENST00000003084")  # chr 7 (+)
    tp53 = GENOME.transcript_by_id("ENST00000269305")  # chr 17 (-)
    cftr_ex3_donor = cftr.exons[2].end + 1
    cftr_deep_intron = cftr.exons[0].end + 5000

    # 1. Primary breakpoint on chr 17 numerically matches CFTR exon 3 donor on chr 7,
    #    while the real chr 7 mate is 5 kb deep in intron 1 -> zero CFTR splice candidates.
    sv_phantom = StructuralVariant(
        "17",
        cftr_ex3_donor,
        "BND",
        mate_contig="7",
        mate_start=cftr_deep_intron,
        genome=GENOME,
    )
    eff_phantom = predict_structural_variant_effect(sv_phantom, cftr)
    assert [c for c in eff_phantom.candidates if c.source == "varcode_splice"] == []

    # 2. Reverse: primary on chr 17, mate on chr 7 actually lands at CFTR exon 3 donor ->
    #    must detect the real chr 7 exon 3 donor splice disruption.
    sv_real_mate = StructuralVariant(
        "17",
        tp53.exons[0].start + 100,
        "BND",
        mate_contig="7",
        mate_start=cftr_ex3_donor,
        genome=GENOME,
    )
    eff_real_mate = predict_structural_variant_effect(sv_real_mate, cftr)
    splice_cands = [c for c in eff_real_mate.candidates if c.source == "varcode_splice"]
    assert len(splice_cands) > 0
    assert all(
        c.evidence.get("exon_number") == 3
        and c.evidence.get("splice_side") == "donor"
        and c.evidence.get("strength") == "lost"
        for c in splice_cands
    )

    # 3. Single-ended BND without mate / explicit end must not fail on None coordinates.
    sv_single = StructuralVariant("7", cftr_ex3_donor, "BND", genome=GENOME)
    eff_single = predict_structural_variant_effect(sv_single, cftr)
    assert any(c.source == "varcode_splice" for c in eff_single.candidates)


def test_sv_weak_intronic_splice_candidate_does_not_inflate_priority():
    """Unconfirmed ``weak_intronic`` SV splice-window candidates remain attached
    and pass ``drop_silent_and_noncoding()``, but must not inflate
    ``effect_priority()`` above the primary consequence; canonical ``lost``
    dinucleotide disruptions still promote to FrameShift priority.
    """
    cftr = GENOME.transcript_by_id("ENST00000003084")  # + strand
    ex3 = cftr.exons[2]
    # Primary consequence is in-frame Deletion (priority 15); intronic endpoint at +4
    # adds a weak_intronic exon_skip FrameShift (priority 24).
    sv_weak = StructuralVariant("7", ex3.end - 2, "DEL", end=ex3.end + 4, genome=GENOME)
    eff_weak = predict_structural_variant_effect(sv_weak, cftr)
    assert eff_weak.priority_class is Deletion
    assert effect_priority(eff_weak) == 15
    assert any(
        c.source == "varcode_splice"
        and c.evidence.get("strength") == "weak_intronic"
        and isinstance(c.effect, FrameShift)
        for c in eff_weak.candidates
    )
    assert len(EffectCollection([eff_weak]).drop_silent_and_noncoding()) == 1

    # Canonical dinucleotide donor hit (+2, strength="lost") DOES promote to FrameShift (24).
    sv_lost = StructuralVariant("7", ex3.end - 2, "DEL", end=ex3.end + 2, genome=GENOME)
    eff_lost = predict_structural_variant_effect(sv_lost, cftr)
    assert eff_lost.priority_class is FrameShift
    assert effect_priority(eff_lost) == 24

    # Minus-strand TP53 exon 5 (len=184, 184 % 3 == 1 -> exon skip is FrameShift):
    # donor +5 weak_intronic must not inflate above Deletion (15), while donor +1
    # canonical lost promotes to FrameShift (24).
    tp53 = GENOME.transcript_by_id("ENST00000269305")  # - strand
    ex5 = tp53.exons[4]
    sv_tp53_weak = StructuralVariant("17", ex5.start - 5, "DEL", end=ex5.start + 2, genome=GENOME)
    eff_tp53_weak = predict_structural_variant_effect(sv_tp53_weak, tp53)
    sv_tp53_lost = StructuralVariant("17", ex5.start - 1, "DEL", end=ex5.start + 2, genome=GENOME)
    eff_tp53_lost = predict_structural_variant_effect(sv_tp53_lost, tp53)
    assert any(
        c.source == "varcode_splice" and c.evidence.get("strength") == "weak_intronic"
        for c in eff_tp53_weak.candidates
    )
    assert any(
        c.source == "varcode_splice" and c.evidence.get("strength") == "lost"
        for c in eff_tp53_lost.candidates
    )
    assert effect_priority(eff_tp53_weak) < effect_priority(eff_tp53_lost)
    assert effect_priority(eff_tp53_lost) == 24


def test_rna_evidence_on_fast_path_splice_promotion_and_conflicts():
    """RNA evidence refinement on fast-pathed SNVs is idempotent, promotes
    RNA-confirmed weak_exonic splice skipping, and records conflicting
    allele-linked observations without silent overwrite.
    """
    ann = DNAEffectAnnotator()
    cftr = GENOME.transcript_by_id("ENST00000003084")

    # 1. Idempotency on a fast-pathed coding SNV (full-length and partial RNA).
    ex11 = cftr.exons[10]
    ex11_cdna = sum(e.end - e.start + 1 for e in cftr.exons[:10])
    gpos = ex11.start + 21
    ref_b = str(cftr.sequence[ex11_cdna + 21]).upper()
    alt_b = "A" if ref_b != "A" else "G"
    v_snv = Variant(cftr.contig, gpos, ref_b, alt_b, genome=GENOME)
    assert _try_dna_fast_path(v_snv, cftr) is not None
    eff_snv = ann.annotate_on_transcript(v_snv, cftr)

    mut_cdna = str(cftr.sequence[: ex11_cdna + 21]) + alt_b + str(cftr.sequence[ex11_cdna + 22 :])
    frag = mut_cdna[ex11_cdna : ex11_cdna + 50]

    def make_resolver(cdna_seq, status, *, model_id="m1", source="test_rna"):
        class Resolver:
            def observed_outcomes(self, variant, transcript):
                mt = MutantTranscript.from_sequence(
                    cdna_seq, reference_transcript=transcript, annotator_name=source
                )
                obs_eff = ann.annotate_on_transcript(variant, transcript)
                obs_eff.mutant_transcript = mt
                return [
                    make_rna_outcome(
                        obs_eff,
                        source=source,
                        read_count=15,
                        transcript_model_id=model_id,
                        extra_evidence={"allele_linked": True, "sequence_status": status},
                    )
                ]

        return Resolver()

    ec_full = EffectCollection([eff_snv])
    apply_rna_evidence_to_effects(ec_full, make_resolver(mut_cdna, "full_length"))
    apply_rna_evidence_to_effects(ec_full, make_resolver(mut_cdna, "full_length"))
    assert len(ec_full[0].candidates) == 1
    support = ec_full[0].candidates[0].outcomes[0].mutant.evidence.get("rna_support", ())
    assert len(support) == 1

    ec_partial = EffectCollection([ann.annotate_on_transcript(v_snv, cftr)])
    apply_rna_evidence_to_effects(ec_partial, make_resolver(frag, "partial"))
    n_after_one = len(ec_partial[0].candidates)
    apply_rna_evidence_to_effects(ec_partial, make_resolver(frag, "partial"))
    assert len(ec_partial[0].candidates) == n_after_one

    # 2. TP53 weak_exonic splice variant: unconfirmed stays at Substitution priority (13),
    #    RNA confirmation of the exon-skip outcome promotes priority to FrameShift (24),
    #    and a second conflicting allele-linked RNA observation records refinement_conflicts.
    tp53 = GENOME.transcript_by_id("ENST00000269305")
    ex5 = tp53.exons[4]
    # Last exonic base of exon 5 (minus strand -> ex5.start) is a weak_exonic donor site.
    ex5_cdna = sum(e.end - e.start + 1 for e in tp53.exons[:4])
    last_ex5_off = ex5_cdna + (ex5.end - ex5.start)
    g_w, ref_w = genomic_slice_for_cdna(tp53, last_ex5_off, 1)
    # Pick an alt base that makes a missense Substitution on the primary path.
    v_weak = None
    eff_weak = None
    for alt_w in "ACGT":
        if alt_w == ref_w:
            continue
        cand_v = Variant(tp53.contig, g_w, ref_w, alt_w, genome=GENOME)
        cand_e = ann.annotate_on_transcript(cand_v, tp53)
        if isinstance(cand_e, Substitution) and any(
            isinstance(c.effect, FrameShift) for c in cand_e.candidates
        ):
            v_weak, eff_weak = cand_v, cand_e
            break
    assert v_weak is not None and eff_weak is not None
    assert effect_priority(eff_weak) == 13  # unconfirmed weak_exonic does not inflate

    skip_cand = next(c for c in eff_weak.candidates if isinstance(c.effect, FrameShift))
    normal_cand = next(c for c in eff_weak.candidates if isinstance(c.effect, Substitution))
    skip_cdna = skip_cand.outcomes[0].mutant.cdna_sequence
    normal_cdna = normal_cand.outcomes[0].mutant.cdna_sequence

    class SkipResolver:
        def observed_outcomes(self, variant, transcript):
            mt = MutantTranscript.from_sequence(
                skip_cdna, reference_transcript=transcript, annotator_name="isovar"
            )
            e = FrameShift(
                variant=variant,
                transcript=transcript,
                aa_mutation_start_offset=skip_cand.effect.aa_mutation_start_offset,
                shifted_sequence=skip_cand.effect.shifted_sequence,
            )
            e.mutant_transcript = mt
            return [
                make_rna_outcome(
                    e,
                    source="isovar",
                    read_count=25,
                    transcript_model_id="iso_skip",
                    extra_evidence={"allele_linked": True, "sequence_status": "full_length"},
                )
            ]

    ec_splice = EffectCollection([eff_weak])
    apply_rna_evidence_to_effects(ec_splice, SkipResolver())
    promoted = ec_splice[0]
    assert effect_priority(promoted) == 24

    # 3. Conflicting allele-linked RNA observations claiming BOTH cis and trans
    #    phase with an unphased germline partner must record refinement_conflicts.
    ex7_cdna = sum(e.end - e.start + 1 for e in tp53.exons[:6])
    g_som, ref_som = genomic_slice_for_cdna(tp53, ex7_cdna + 21, 1)
    v_som = Variant(tp53.contig, g_som, ref_som, "A" if ref_som != "A" else "G", genome=GENOME)
    g_germ, ref_germ = genomic_slice_for_cdna(tp53, ex7_cdna + 22, 1)
    v_germ = Variant(tp53.contig, g_germ, ref_germ, "C" if ref_germ != "C" else "T", genome=GENOME)
    phased_eff = annotate_transcript_with_context(
        (v_som,), tp53, GermlineContext.from_variants([v_germ])
    )
    phased_eff = finalize_dna_effect(phased_eff, v_som, tp53)
    cis_cand = next(
        c for c in phased_eff.candidates
        if any(st == "cis" for _, st in (c.phase or ()))
    )
    trans_cand = next(
        c for c in phased_eff.candidates
        if any(st == "trans" for _, st in (c.phase or ()))
    )
    cis_cdna = cis_cand.outcomes[0].mutant.cdna_sequence
    trans_cdna = trans_cand.outcomes[0].mutant.cdna_sequence

    class ConflictingPhaseResolver:
        def observed_outcomes(self, variant, transcript):
            outcomes = []
            for tag, seq, cand in (
                ("cis_mol", cis_cdna, cis_cand),
                ("trans_mol", trans_cdna, trans_cand),
            ):
                mt = MutantTranscript.from_sequence(
                    seq, reference_transcript=transcript, annotator_name="longread"
                )
                obs_eff = cand.effect
                obs_eff.mutant_transcript = mt
                outcomes.append(
                    make_rna_outcome(
                        obs_eff,
                        source="longread",
                        read_count=20,
                        transcript_model_id=tag,
                        extra_evidence={"allele_linked": True, "sequence_status": "full_length"},
                    )
                )
            return outcomes

    ec_conflict = EffectCollection([phased_eff])
    apply_rna_evidence_to_effects(ec_conflict, ConflictingPhaseResolver())
    conflicted = ec_conflict[0]
    conflicts = getattr(conflicted, "refinement_conflicts", ()) or ()
    assert any(c.get("kind") == "conflicting_allele_linked_phase" for c in conflicts)


def test_discover_created_orfs_on_fast_path_utr_survives_json_roundtrip():
    """Fast-pathed 5' UTR SNVs creating an upstream ATG on + and - strands
    yield created uORFs via ``discover_created_orfs`` both before and after
    ``EffectCollection`` JSON roundtrip.
    """
    ann = DNAEffectAnnotator()

    for tx_id in ("ENST00000003084", "ENST00000269305"):
        tx = GENOME.transcript_by_id(tx_id)
        cds_start = min(tx.start_codon_spliced_offsets)
        utr5 = str(tx.sequence[:cds_start]).upper()
        # Find an interior 5' UTR triplet differing from ATG by 1 base (e.g. AAG/ACG/AGG/TTG/CTG/GTG)
        # that produces a created ORF and stays on the fast path.
        chosen_variant = None
        chosen_effect = None
        for idx in range(5, cds_start - 10):
            triplet = utr5[idx : idx + 3]
            if triplet == "ATG":
                continue
            diffs = [i for i in range(3) if triplet[i] != "ATG"[i]]
            if len(diffs) != 1:
                continue
            d = diffs[0]
            mut_off = idx + d
            gpos = cdna_to_genomic(tx, mut_off)
            ref_b = reverse_complement(triplet[d]) if tx.strand == "-" else triplet[d]
            alt_b = reverse_complement("ATG"[d]) if tx.strand == "-" else "ATG"[d]
            v = Variant(tx.contig, gpos, ref_b, alt_b, genome=GENOME)
            fast_eff = _try_dna_fast_path(v, tx)
            if not isinstance(fast_eff, FivePrimeUTR):
                continue
            discovery = discover_created_orfs(fast_eff)
            if discovery.effects:
                chosen_variant = v
                chosen_effect = fast_eff
                break
        assert chosen_variant is not None and chosen_effect is not None
        before = discover_created_orfs(chosen_effect)
        assert before.complete
        assert len(before.effects) >= 1

        ec = EffectCollection([chosen_effect])
        restored = EffectCollection.from_json(ec.to_json())
        after = discover_created_orfs(restored[0])
        assert after.complete
        assert [
            (e.mutant_protein_sequence, e.discovered_orf.start, e.discovered_orf.end)
            for e in after.effects
        ] == [
            (e.mutant_protein_sequence, e.discovered_orf.start, e.discovered_orf.end)
            for e in before.effects
        ]


def test_minus_strand_joint_cis_splice_germline_and_local_phase_blocks():
    """Minus-strand TP53 cis somatic pair (donor +1 + coding SNV) composed with
    germline variants works cleanly through collapse_cis,
    top_priority_effect_per_variant, to_proteome, summary, HTML repr, JSON
    roundtrip, and certified_local phase blocking.
    """
    tp53 = GENOME.transcript_by_id("ENST00000269305")  # - strand
    cds_start = min(tp53.start_codon_spliced_offsets)

    # 1. Canonical donor +1 of exon 5 (minus strand: ex5.start - 1) + interior coding SNV in exon 5.
    ex5 = tp53.exons[4]
    v_donor = Variant(tp53.contig, ex5.start - 1, "C", "T", genome=GENOME)
    ex5_cdna = sum(e.end - e.start + 1 for e in tp53.exons[:4])
    coding_off = max(cds_start + 30, ex5_cdna + 30)
    g_cod, ref_cod = genomic_slice_for_cdna(tp53, coding_off, 1)
    v_cod = Variant(tp53.contig, g_cod, ref_cod, "A" if ref_cod != "A" else "G", genome=GENOME)

    # Pick one unphased germline SNV in exon 7 (well separated from exon 5).
    ex7_cdna = sum(e.end - e.start + 1 for e in tp53.exons[:6])
    g_germ, ref_germ = genomic_slice_for_cdna(tp53, ex7_cdna + 20, 1)
    v_germ = Variant(tp53.contig, g_germ, ref_germ, "C" if ref_germ != "C" else "T", genome=GENOME)

    class CisPairResolver:
        source = "test_cis_phase"

        def has_evidence(self, variant) -> bool:
            return variant in (v_donor, v_cod)

        def partners_in_cis(self, variant):
            if variant == v_donor:
                return (v_cod,)
            if variant == v_cod:
                return (v_donor,)
            return ()

        def in_cis(self, v1, v2, transcript=None):
            if {v1, v2} == {v_donor, v_cod}:
                return True
            return None

    phase = CisPairResolver()
    germline = GermlineContext.from_variants([v_germ])
    vc = VariantCollection([v_donor, v_cod])

    effects = vc.effects(
        phase_resolver=phase,
        germline=germline,
        collapse_cis=True,
    )
    tp53_effects = [e for e in effects if getattr(e.transcript, "id", None) == tp53.id]
    assert len(tp53_effects) == 1
    joint = tp53_effects[0]
    assert set(joint.variants) == {v_donor, v_cod}
    assert len(joint.candidates) >= 2

    top_map = effects.top_priority_effect_per_variant(include_haplotype_members=True)
    assert v_donor in top_map and v_cod in top_map

    # Summary / HTML / proteome / JSON roundtrip must all succeed without error.
    for style in ("compact", "oneline", "detailed"):
        assert isinstance(joint.summary().format(style=style), str)
    assert "<" in joint._repr_html_()
    proteome = to_proteome(EffectCollection([joint]))
    assert len(proteome) >= 1
    roundtripped = EffectCollection.from_json(EffectCollection([joint]).to_json())
    assert len(roundtripped) == 1
    assert len(roundtripped[0].candidates) == len(joint.candidates)

    # 2. Certified local phase blocking with 5 distant unphased germline variants.
    distant_germline = []
    for ex_idx in (3, 5, 6, 7, 8):
        ex_cdna = sum(e.end - e.start + 1 for e in tp53.exons[:ex_idx])
        off = ex_cdna + 15
        g_pos, g_ref = genomic_slice_for_cdna(tp53, off, 1)
        g_alt = "G" if g_ref != "G" else "A"
        distant_germline.append(Variant(tp53.contig, g_pos, g_ref, g_alt, genome=GENOME))

    local_eff = annotate_transcript_with_context(
        (v_cod,),
        tp53,
        GermlineContext.from_variants(distant_germline),
        local_aa_flank=50,
    )
    local_eff = finalize_dna_effect(local_eff, v_cod, tp53)
    assert local_eff.search_status == "certified_local"
    assert len(local_eff.open_phase_blocks) >= 3
    assert "phasing" in local_eff.uncertainty_axes

    restored_local = EffectCollection.from_json(EffectCollection([local_eff]).to_json())[0]
    assert restored_local.search_status == "certified_local"
    assert len(restored_local.open_phase_blocks) == len(local_eff.open_phase_blocks)
    assert "phasing" in restored_local.uncertainty_axes


def test_two_ended_bnd_annotates_mate_locus_genes_and_retains_fragments():
    """Paired BNDs (from ``pair_breakends``) and single-row symbolic BNDs must
    annotate mate-locus genes instead of dropping them when the primary breakend
    is intergenic, while unpaired VCF breakend half-records stay anchored to
    their own record locus.
    """
    tp53 = GENOME.transcript_by_id("ENST00000269305")  # chr 17 (-)
    tp53_intron = tp53.exons[4].start - 200
    # Intergenic locus on chr 10 far from any gene in Ensembl 81.
    ig_contig, ig_pos = "10", 7_000_000
    assert GENOME.gene_ids_at_locus(ig_contig, ig_pos, ig_pos) == []

    # 1. Paired BND from pair_breakends: primary is intergenic, mate is in TP53.
    rec_a = StructuralVariant(
        ig_contig,
        ig_pos,
        "BND",
        ref="T",
        alt=f"]17:{tp53_intron}]T",
        mate_contig="17",
        mate_start=tp53_intron,
        info={"ID": "bnd_a", "MATEID": "bnd_b"},
        genome=GENOME,
    )
    rec_b = StructuralVariant(
        "17",
        tp53_intron,
        "BND",
        ref="A",
        alt=f"A[{ig_contig}:{ig_pos}[",
        mate_contig=ig_contig,
        mate_start=ig_pos,
        info={"ID": "bnd_b", "MATEID": "bnd_a"},
        genome=GENOME,
    )
    # Unpaired VCF half-record stays anchored to its own record locus.
    assert rec_a.includes_mate_locus is False
    assert rec_a.gene_ids == []

    vc_pair = VariantCollection(
        [rec_a, rec_b],
        source_to_metadata_dict={
            "test.vcf": {rec_a: {"id": "bnd_a"}, rec_b: {"id": "bnd_b"}}
        },
    )
    paired = pair_breakends(vc_pair)
    assert len(paired) == 1
    event = paired[0]
    assert event.includes_mate_locus is True
    assert tp53.gene_id in event.gene_ids
    effs = event.effects(raise_on_error=True)
    tp53_effs = [e for e in effs if getattr(e, "transcript_id", None) == tp53.id]
    assert len(tp53_effs) == 1
    assert isinstance(tp53_effs[0], TranslocationToIntergenic)
    assert tp53_effs[0].mutant_transcript is not None

    # 2. Single-row symbolic translocation (e.g. BEDPE / consensus SV table) also covers mate.
    sym_tra = StructuralVariant(
        ig_contig,
        ig_pos,
        "BND",
        mate_contig="17",
        mate_start=tp53_intron,
        genome=GENOME,
    )
    assert sym_tra.includes_mate_locus is True
    assert tp53.gene_id in sym_tra.gene_ids
    sym_effs = sym_tra.effects(raise_on_error=True)
    assert any(
        isinstance(e, TranslocationToIntergenic) and e.transcript_id == tp53.id
        for e in sym_effs
    )

    # 3. Unannotated mate contig (e.g. viral insertion) safely annotates primary gene.
    viral_bnd = StructuralVariant(
        "17",
        tp53_intron,
        "BND",
        mate_contig="HPV16",
        mate_start=1200,
        genome=GENOME,
    )
    assert viral_bnd.includes_mate_locus is True
    assert tp53.gene_id in viral_bnd.gene_ids
    viral_effs = viral_bnd.effects(raise_on_error=True)
    assert any(
        isinstance(e, TranslocationToUnannotatedContig) and e.transcript_id == tp53.id
        for e in viral_effs
    )


def test_symbolic_ins_intronic_vs_exonic_without_alt_assembly():
    """Symbolic ``<INS>`` without ``alt_assembly`` returns ``Intronic`` when
    deep inside an intron and ``Unresolved(sequence_unavailable)`` when exonic.
    """
    cftr = GENOME.transcript_by_id("ENST00000003084")
    intron_pos = cftr.exons[0].end + 5000
    sv_intronic = StructuralVariant("7", intron_pos, "INS", end=intron_pos, genome=GENOME)
    eff_intronic = sv_intronic.effect_on_transcript(cftr)
    assert isinstance(eff_intronic, Intronic)

    exon_pos = cftr.exons[3].start + 20
    sv_exonic = StructuralVariant("7", exon_pos, "INS", end=exon_pos, genome=GENOME)
    eff_exonic = sv_exonic.effect_on_transcript(cftr)
    assert isinstance(eff_exonic, Unresolved)
    assert eff_exonic.mechanism == "sequence_unavailable"


def test_boundary_crossing_dup_and_inv_use_typed_sv_classes_for_complete_transcripts():
    """Exon-overlapping boundary-crossing ``DUP`` and ``INV`` return typed
    ``LargeDuplication`` (priority 25) and ``Inversion`` (priority 26) on
    complete transcripts while keeping incomplete transcripts from outranking
    complete coding consequences.
    """
    cftr = GENOME.transcript_by_id("ENST00000003084")
    sv_dup = StructuralVariant(
        "7", cftr.start - 500, "DUP", end=cftr.exons[0].end + 500, genome=GENOME
    )
    eff_dup = sv_dup.effect_on_transcript(cftr)
    assert isinstance(eff_dup, LargeDuplication)
    assert eff_dup.short_description == "sv-duplication"
    assert effect_priority(eff_dup) == 25
    assert isinstance(eff_dup.most_likely_effect, Unresolved)
    rt_dup = EffectCollection.from_json(EffectCollection([eff_dup]).to_json())[0]
    assert isinstance(rt_dup, LargeDuplication)

    sv_inv = StructuralVariant(
        "7", cftr.start - 500, "INV", end=cftr.exons[0].end + 500, genome=GENOME
    )
    eff_inv = sv_inv.effect_on_transcript(cftr)
    assert isinstance(eff_inv, Inversion)
    assert eff_inv.short_description == "sv-inversion"
    assert effect_priority(eff_inv) == 26
    assert isinstance(eff_inv.most_likely_effect, Unresolved)
    rt_inv = EffectCollection.from_json(EffectCollection([eff_inv]).to_json())[0]
    assert isinstance(rt_inv, Inversion)

    # Incomplete coding transcript under an exon-overlapping DUP stays generic
    # StructuralVariantEffect (priority 7) rather than outranking complete FrameShift (24).
    tx_inc = GENOME.transcript_by_id("ENST00000426809")
    assert tx_inc.is_protein_coding and not tx_inc.complete
    sv_inc = StructuralVariant(
        tx_inc.contig, tx_inc.start - 200, "DUP", end=tx_inc.exons[0].end + 200, genome=GENOME
    )
    eff_inc = sv_inc.effect_on_transcript(tx_inc)
    assert type(eff_inc) is StructuralVariantEffect
    assert effect_priority(eff_inc) == 7

