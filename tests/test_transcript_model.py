"""End-to-end tests for the experimental transcript model."""

import dataclasses
import pickle
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
import pytest
from pyensembl import cached_release

from varcode import (
    Completeness,
    EffectCollection,
    GermlineContext,
    StructuralVariant,
    TranscriptModelEffectAnnotator,
    Variant,
    annotate_transcript_with_context,
    effect_priority,
    get_default_annotator,
    get_annotator,
    predict_transcript_model_effect,
    use_annotator,
)
from varcode.germline_phasing import PhasePartition
from varcode.effects.effect_classes import (
    Deletion,
    GeneFusion,
    Insertion,
    Substitution,
    Unresolved,
)

from .test_splice_graph import (
    LongIntronTranscript,
    Transcript,
    deletion,
    long_provider,
    point,
    provider,
)


ensembl_grch38 = cached_release(81)
CFTR_TRANSCRIPT_ID = "ENST00000003084"


def test_transcript_model_annotator_is_registered_and_dna_is_default(request):
    annotator = get_annotator("transcript_model")

    assert annotator.name == "transcript_model"
    assert isinstance(annotator, TranscriptModelEffectAnnotator)
    configured = request.config.getoption("--annotator") or "dna"
    assert get_default_annotator() is get_annotator(configured)


def test_default_is_dna_in_fresh_process():
    subprocess.run([
        sys.executable, "-c",
        "import varcode.transcript_model; "
        "from varcode import get_default_annotator; "
        "assert get_default_annotator().name == 'dna'",
    ], check=True)


def test_transcript_model_selection_and_provenance():
    from varcode import EffectCollection

    transcript = ensembl_grch38.transcript_by_id(CFTR_TRANSCRIPT_ID)
    variant = Variant("7", 117531100, "T", "A", ensembl_grch38)
    prior_default = get_default_annotator()
    with use_annotator("transcript_model"):
        assert get_default_annotator().name == "transcript_model"
        effect = variant.effect_on_transcript(transcript)
        effects = variant.effects(raise_on_error=True)
    assert get_default_annotator() is prior_default
    assert type(effect) is Substitution
    assert effect.short_description == "p.L159M"
    assert effects.annotator == "transcript_model"
    assert EffectCollection.from_json(effects.to_json()).annotator == "transcript_model"
    assert variant.effects(annotator="transcript_model").annotator == "transcript_model"


def test_weak_exonic_variant_keeps_normal_coding_effect_first():
    transcript = Transcript()
    variant = point(9, "A", "G")

    result = predict_transcript_model_effect(
        (variant,), transcript, sequence_provider=provider())

    assert type(result) is Substitution
    assert result.aa_ref == "Q"
    assert result.aa_alt == "R"
    assert all(rank == 0 for rank in result.mechanism_rank)
    assert result.probability is None


def test_strong_donor_variant_returns_ordinary_deletion_as_top_effect():
    transcript = Transcript()
    variant = point(11, "G", "A")

    result = predict_transcript_model_effect(
        (variant,), transcript, sequence_provider=provider())

    assert type(result) is Deletion
    assert result.aa_ref == "Q"
    assert [
        type(candidate.effect).__name__ for candidate in result.candidates
    ] == ["Deletion", "FrameShift", "Unresolved", "Intronic"]
    unresolved = [
        candidate.effect for candidate in result.candidates
        if isinstance(candidate.effect, Unresolved)]
    assert [effect.mechanism for effect in unresolved] == ["cryptic"]


def test_same_mutant_with_different_phase_baselines_does_not_merge():
    transcript = Transcript()
    somatic = point(11, "G", "A")
    germline = point(9, "A", "G")

    result = predict_transcript_model_effect(
        (somatic,), transcript, germline_variants=(germline,),
        sequence_provider=provider())

    deletion_candidates = [
        candidate for candidate in result.candidates
        if type(candidate.effect) is Deletion]
    assert len(deletion_candidates) == 2
    assert {
        candidate.outcomes[0].baseline.protein_sequence
        for candidate in deletion_candidates
    } == {"MQA", "MRA"}
    assert {
        candidate.outcomes[0].mutant.protein_sequence
        for candidate in deletion_candidates
    } == {"MA"}


def test_sv_deletion_does_not_merge_away_patient_specific_baseline():
    transcript = Transcript()
    somatic = deletion(8, 10)
    germline = point(9, "A", "G")

    result = predict_transcript_model_effect(
        (somatic,), transcript, germline_variants=(germline,),
        sequence_provider=provider())

    assert type(result) is Deletion
    deletion_candidates = [
        candidate for candidate in result.candidates
        if type(candidate.effect) is Deletion]
    assert len(deletion_candidates) == 2
    assert {
        candidate.outcomes[0].baseline.protein_sequence
        for candidate in deletion_candidates
    } == {"MQA", "MRA"}


def test_multiple_somatic_variants_are_realized_on_one_product():
    transcript = Transcript()
    variants = (point(8, "C", "A"), point(9, "A", "G"))

    result = predict_transcript_model_effect(
        variants, transcript, sequence_provider=provider())

    assert type(result) is Substitution
    assert result.aa_ref == "Q"
    assert result.aa_alt == "R"
    assert result.variants == variants


def test_removed_germline_splice_site_preserves_all_baseline_choices():
    result = predict_transcript_model_effect(
        (deletion(20, 22),), LongIntronTranscript(),
        germline_variants=(point(23, "G", "A"),),
        phase_resolver=SimpleNamespace(in_cis=lambda *args: True),
        sequence_provider=long_provider())
    outcomes = [o for c in result.candidates for o in c.outcomes]
    baselines = {
        o.hypothesis.baseline_splice_plan.choices[0][1].mechanism: o.baseline
        for o in outcomes}
    assert set(baselines) == {"normal", "exon_skip", "intron_retention", "cryptic"}
    assert baselines["normal"].cdna_sequence == "ATGCAAGCTTAG"
    assert baselines["exon_skip"].cdna_sequence == "ATGGCTTAG"
    assert all(o.mutant.cdna_sequence == "ATGGCTTAG" for o in outcomes)
    assert all(c.probability is None for c in result.candidates)


def test_different_disrupted_motifs_do_not_force_same_baseline_mutant_mechanism():
    result = predict_transcript_model_effect(
        (point(24, "T", "C"),), LongIntronTranscript(),
        germline_variants=(point(23, "G", "A"),),
        phase_resolver=SimpleNamespace(in_cis=lambda *args: True),
        sequence_provider=long_provider())
    choices = {
        (o.hypothesis.baseline_splice_plan.choices[0][1].mechanism,
         o.hypothesis.splice_plan.choices[0][1].mechanism)
        for c in result.candidates for o in c.outcomes}
    assert len(choices) == 16
    assert ("normal", "exon_skip") in choices
    assert ("exon_skip", "normal") in choices


def test_unchanged_germline_splice_site_couples_active_choices():
    result = predict_transcript_model_effect(
        (point(121, "C", "T"),), LongIntronTranscript(),
        germline_variants=(point(23, "G", "A"),),
        phase_resolver=SimpleNamespace(in_cis=lambda *args: True),
        sequence_provider=long_provider())
    shared_mechanisms = set()
    for candidate in result.candidates:
        for outcome in candidate.outcomes:
            hypothesis = outcome.hypothesis
            baseline = dict(hypothesis.baseline_splice_plan.choices)
            mutant = dict(hypothesis.splice_plan.choices)
            for key in hypothesis.evidence["shared_splice_sites"]:
                if key in baseline and key in mutant:
                    assert baseline[key].mechanism == mutant[key].mechanism
                    shared_mechanisms.add(baseline[key].mechanism)
    assert shared_mechanisms == {"normal", "exon_skip", "intron_retention", "cryptic"}


def test_combined_phase_and_splice_hypotheses_obey_global_cap():
    transcript = Transcript()
    somatic = point(11, "G", "A")
    germline = point(9, "A", "G")

    result = predict_transcript_model_effect(
        (somatic,), transcript, germline_variants=(germline,),
        sequence_provider=provider(), max_hypotheses=7)

    assert type(result) is Unresolved
    assert result.mechanism == "hypothesis_limit"
    assert result.details["max_hypotheses"] == 7
    assert result.details["phase"] == PhasePartition(germline=(germline,))
    assert result.reference_effect == predict_transcript_model_effect(
        (somatic,), transcript, sequence_provider=provider(), max_hypotheses=7)


def test_phase_cap_gives_hypothesis_limit_ranked_like_reference():
    transcript = ensembl_grch38.transcript_by_id(CFTR_TRANSCRIPT_ID)
    somatic = Variant("7", 117531100, "T", "A", ensembl_grch38)
    germline = Variant("7", 117531101, "T", "C", ensembl_grch38)

    result = predict_transcript_model_effect(
        (somatic,), transcript, germline_variants=(germline,),
        max_phase_hypotheses=1)

    assert type(result) is Unresolved
    assert result.mechanism == "hypothesis_limit"
    assert result.details["max_hypotheses"] == 1
    assert result.reference_effect.short_description == "p.L159M"
    assert effect_priority(result) == effect_priority(result.reference_effect)


def test_transcript_model_uses_context_phase_cap():
    transcript = ensembl_grch38.transcript_by_id(CFTR_TRANSCRIPT_ID)
    somatic = Variant("7", 117531100, "T", "A", ensembl_grch38)
    ctx = dataclasses.replace(
        GermlineContext.from_variants(
            [Variant("7", 117531101, "T", "C", ensembl_grch38)],
            reference_name="GRCh38"),
        max_phase_hypotheses=1)

    result = TranscriptModelEffectAnnotator().annotate_with_context(
        somatic, transcript, ctx)

    assert type(result) is Unresolved
    assert result.mechanism == "hypothesis_limit"


def test_direct_phase_cap_defaults_to_max_hypotheses():
    transcript = ensembl_grch38.transcript_by_id(CFTR_TRANSCRIPT_ID)
    somatic = Variant("7", 117531100, "T", "A", ensembl_grch38)
    germline = Variant("7", 117531101, "T", "C", ensembl_grch38)

    capped = predict_transcript_model_effect(
        (somatic,), transcript, germline_variants=(germline,), max_hypotheses=1)
    enumerated = predict_transcript_model_effect(
        (somatic,), transcript, germline_variants=(germline,))

    assert type(capped) is Unresolved
    assert capped.mechanism == "hypothesis_limit"
    assert not isinstance(enumerated, Unresolved)


def test_splice_limit_without_germline_leaves_no_reference():
    transcript = Transcript()
    somatic = point(11, "G", "A")
    germline = point(9, "A", "G")

    result = predict_transcript_model_effect(
        (somatic,), transcript, germline_variants=(germline,),
        sequence_provider=provider(), max_hypotheses=1)

    assert type(result) is Unresolved
    assert result.mechanism == "hypothesis_limit"
    assert result.reference_effect is None


def test_numpy_cap_result_exports_to_json():
    transcript = ensembl_grch38.transcript_by_id(CFTR_TRANSCRIPT_ID)
    somatic = Variant("7", 117531100, "T", "A", ensembl_grch38)
    germline = Variant("7", 117531101, "T", "C", ensembl_grch38)

    result = predict_transcript_model_effect(
        (somatic,), transcript, germline_variants=(germline,),
        max_hypotheses=np.int64(1))

    assert type(result.details["max_hypotheses"]) is int
    restored = EffectCollection.from_json(EffectCollection([result]).to_json())
    assert restored[0] == result


@pytest.mark.parametrize("cap", ["max_hypotheses", "max_phase_hypotheses"])
def test_transcript_model_rejects_invalid_caps(cap):
    transcript = ensembl_grch38.transcript_by_id(CFTR_TRANSCRIPT_ID)
    somatic = Variant("7", 117531100, "T", "A", ensembl_grch38)
    with pytest.raises(ValueError, match=cap):
        predict_transcript_model_effect((somatic,), transcript, **{cap: 0})


def test_real_cftr_missense_matches_existing_varcode_result():
    transcript = ensembl_grch38.transcript_by_id(CFTR_TRANSCRIPT_ID)
    variant = Variant("7", 117531100, "T", "A", ensembl_grch38)

    result = predict_transcript_model_effect((variant,), transcript)

    assert type(result) is Substitution
    assert result.short_description == "p.L159M"
    assert len(result.candidates) == 1


def test_effects_dispatches_realized_annotator_with_germline_context():
    somatic = Variant("7", 117531100, "T", "A", ensembl_grch38)
    germline = Variant("7", 117531101, "T", "C", ensembl_grch38)
    context = GermlineContext.from_variants(
        [germline], reference_name="GRCh38")

    effects = somatic.effects(annotator="transcript_model", germline=context)
    result = next(
        effect for effect in effects
        if effect.transcript.id == CFTR_TRANSCRIPT_ID)

    assert type(result) is Substitution
    assert len(result.candidates) == 2
    assert {
        candidate.outcomes[0].baseline.protein_sequence[158]
        for candidate in result.candidates
    } == {"L", "S"}


def test_transcript_model_dispatch_preserves_sparse_germline_uncertainty_flag():
    somatic = Variant("7", 117531100, "T", "A", ensembl_grch38)
    distant = Variant("7", 117587799, "A", "C", ensembl_grch38)
    context = GermlineContext.from_variants(
        [distant], reference_name="GRCh38",
        completeness=Completeness.SPARSE)

    effects = somatic.effects(annotator="transcript_model", germline=context)
    result = next(
        effect for effect in effects
        if effect.transcript.id == CFTR_TRANSCRIPT_ID)

    assert result.germline_unknown is True


def test_real_cftr_donor_plus_one_enumerates_splice_mechanisms():
    transcript = ensembl_grch38.transcript_by_id(CFTR_TRANSCRIPT_ID)
    variant = Variant("7", 117531115, "G", "A", ensembl_grch38)

    result = predict_transcript_model_effect((variant,), transcript)

    assert type(result) is Deletion
    assert [
        candidate.effect.mechanism
        for candidate in result.candidates
        if isinstance(candidate.effect, Unresolved)
    ] == ["intron_retention", "cryptic"]
    assert result.probability is None


@pytest.mark.parametrize(
    "sv_type,expected_class",
    [("DEL", Deletion), ("DUP", Insertion)])
def test_real_cftr_whole_exon_sv_is_classified_from_realized_product(
        sv_type, expected_class):
    transcript = ensembl_grch38.transcript_by_id(CFTR_TRANSCRIPT_ID)
    exon = transcript.exons[4]
    variant = StructuralVariant(
        contig="7",
        start=exon.start - 300,
        end=exon.end + 300,
        sv_type=sv_type,
        genome=ensembl_grch38)

    result = predict_transcript_model_effect((variant,), transcript)

    assert type(result) is expected_class
    assert len(result.candidates) == 1


@pytest.mark.parametrize(
    "reverse,position,ref,alt",
    [(False, 23, "G", "A"), (True, 178, "C", "T")])
def test_cryptic_donor_is_realized_on_mutated_haplotype_both_strands(
        reverse, position, ref, alt):
    transcript = LongIntronTranscript(reverse=reverse)
    variant = point(position, ref, alt)

    result = predict_transcript_model_effect(
        (variant,), transcript, sequence_provider=long_provider(reverse))

    cryptic = next(
        candidate for candidate in result.candidates
        if candidate.ordinal_key == (2,))
    assert not isinstance(cryptic.effect, Unresolved)
    evidence = cryptic.outcomes[0].mutant.evidence
    resolved = evidence["resolved_splice_choices"]
    assert len(resolved) == 1
    assert resolved[0][1] == "cryptic"
    assert resolved[0][3] > 0


def test_transcript_model_annotator_routes_bnd_through_verified_fusion_builder(monkeypatch):
    import sys

    monkeypatch.setitem(sys.modules, "varcode.annotators.structural_variant", None)
    genome = cached_release(95)
    otx1 = genome.transcript_by_id("ENST00000282549")
    variant = StructuralVariant(
        contig="2",
        start=63_053_516,
        sv_type="BND",
        alt="N]2:25955847]",
        mate_contig="2",
        mate_start=25_955_847,
        mate_orientation="]]",
        genome=genome)

    result = predict_transcript_model_effect((variant,), otx1)

    assert isinstance(result, GeneFusion)
    assert result.partner_transcript.id == "ENST00000264712"
    assert result.mutant_protein_sequence == (
        "MMSYLKQPPYGMNGLGLAGPAMDLLHPSVGYPETS")


@pytest.mark.parametrize("reverse", [False, True])
def test_nucleotide_deletion_can_extend_beyond_transcript_flank(reverse):
    from varcode.nucleotides import reverse_complement
    from .test_splice_graph import FORWARD

    transcript = Transcript(reverse)
    chromosome = (reverse_complement(FORWARD) if reverse else FORWARD) + "A" * 200
    variant = point(18, chromosome[17:100], "")
    result = predict_transcript_model_effect(
        (variant,), transcript, sequence_provider=lambda contig, start, end: chromosome[start - 1:end])
    positions = sorted(p for exon in transcript.exons
                       for p in range(exon.start, exon.end + 1) if p < 18)
    expected = "".join(chromosome[p - 1] for p in positions)
    if reverse:
        expected = reverse_complement(expected)
    products = [outcome.mutant.cdna_sequence for candidate in result.candidates
                for outcome in candidate.outcomes]
    assert expected in products
    assert all(position is None or not 18 <= position <= 100
               for candidate in result.candidates for outcome in candidate.outcomes
               for position in outcome.mutant.evidence.get("genomic_positions", ()))


# --------------------------------------------------------------------
# Public annotate_transcript_with_context & #814 germline filtering
# --------------------------------------------------------------------


def _cftr_cdna_to_genomic(transcript, cdna_offset):
    """Map a 0-based cDNA offset on plus-strand CFTR to 1-based genomic pos."""
    remaining = cdna_offset
    for exon in transcript.exons:
        length = exon.end - exon.start + 1
        if remaining < length:
            return exon.start + remaining
        remaining -= length
    raise ValueError("cDNA offset out of range")


def _cftr_snv_at_cdna(transcript, cdna_offset, alt):
    pos = _cftr_cdna_to_genomic(transcript, cdna_offset)
    ref = str(transcript.sequence[cdna_offset]).upper()
    assert alt != ref
    return Variant(transcript.contig, pos, ref, alt, ensembl_grch38)


def _find_cftr_coding_snvs(transcript, *, synonymous, count, min_aa, max_aa):
    """Pick ``count`` real interior-exon CFTR SNVs in ``[min_aa, max_aa]``."""
    from varcode.effects.codon_tables import codon_table_for_transcript

    cds_start = min(transcript.start_codon_spliced_offsets)
    seq = str(transcript.sequence).upper()
    table = codon_table_for_transcript(transcript).forward_table
    splice_positions = set()
    for exon in transcript.exons:
        for p in range(exon.start - 6, exon.start + 6):
            splice_positions.add(p)
        for p in range(exon.end - 6, exon.end + 6):
            splice_positions.add(p)

    found = []
    for aa_idx in range(min_aa, max_aa):
        codon_offset = cds_start + aa_idx * 3
        codon = seq[codon_offset:codon_offset + 3]
        ref_aa = table.get(codon)
        if ref_aa is None or codon == "TGA":
            continue
        chosen = None
        for pos_in_codon in (2, 0, 1):
            cdna_off = codon_offset + pos_in_codon
            g_pos = _cftr_cdna_to_genomic(transcript, cdna_off)
            if g_pos in splice_positions:
                continue
            ref_base = codon[pos_in_codon]
            for alt in "ACGT":
                if alt == ref_base:
                    continue
                mut_codon = codon[:pos_in_codon] + alt + codon[pos_in_codon + 1:]
                mut_aa = table.get(mut_codon)
                if mut_aa is None or mut_codon == "TGA":
                    continue
                if (mut_aa == ref_aa) == synonymous:
                    chosen = Variant(transcript.contig, g_pos, ref_base, alt, ensembl_grch38)
                    break
            if chosen is not None:
                break
        if chosen is not None:
            found.append(chosen)
            if len(found) == count:
                return found
    raise AssertionError("Could not find enough CFTR SNVs")


def test_annotate_transcript_with_context_public_api_and_validation():
    transcript = ensembl_grch38.transcript_by_id(CFTR_TRANSCRIPT_ID)
    somatic = Variant("7", 117531100, "T", "A", ensembl_grch38)
    germline = Variant("7", 117531101, "T", "C", ensembl_grch38)
    ctx = GermlineContext.from_variants([germline], reference_name="GRCh38")

    # Accepts either a single Variant or an iterable of cis Variants.
    single = annotate_transcript_with_context(somatic, transcript, ctx)
    multi = annotate_transcript_with_context((somatic,), transcript, ctx)
    assert type(single) is Substitution
    assert len(single.candidates) == 2
    assert len(multi.candidates) == 2
    assert not hasattr(TranscriptModelEffectAnnotator, "_annotate_with_context")

    with pytest.raises(ValueError, match="at least one somatic variant"):
        annotate_transcript_with_context((), transcript, ctx)
    with pytest.raises(ValueError, match="local_aa_flank"):
        annotate_transcript_with_context(somatic, transcript, ctx, local_aa_flank=-1)
    with pytest.raises(ValueError, match="local_aa_flank"):
        annotate_transcript_with_context(somatic, transcript, ctx, local_aa_flank=True)


def test_deep_intronic_germline_snps_do_not_exhaust_phase_hypotheses():
    # Regression test for #814 (case 1): >3 deep-intronic het germline SNPs
    # must not collapse a coding somatic mutation to Unresolved(hypothesis_limit).
    transcript = ensembl_grch38.transcript_by_id(CFTR_TRANSCRIPT_ID)
    somatic = Variant("7", 117531100, "T", "A", ensembl_grch38)

    exons = sorted(transcript.exons, key=lambda e: e.start)
    intronic_germline = []
    for e1, e2 in zip(exons, exons[1:]):
        mid = (e1.end + e2.start) // 2
        if mid - e1.end > 100 and e2.start - mid > 100:
            intronic_germline.append(Variant("7", mid, "A", "G", ensembl_grch38))
        if len(intronic_germline) == 6:
            break
    assert len(intronic_germline) == 6

    ctx = GermlineContext.from_variants(intronic_germline, reference_name="GRCh38")
    result = annotate_transcript_with_context(somatic, transcript, ctx)
    assert type(result) is Substitution
    assert result.short_description == "p.L159M"
    assert result.mutant_protein_sequence is not None

    # Also verify through default Variant.effects(germline=ctx) dispatch.
    effects = somatic.effects(germline=ctx)
    cftr_eff = next(e for e in effects if e.transcript_id == CFTR_TRANSCRIPT_ID)
    assert type(cftr_eff) is Substitution
    assert cftr_eff.short_description == "p.L159M"


def test_utr_and_synonymous_germline_snps_do_not_exhaust_phase_hypotheses():
    # Regression test for #814 (cases 2 & 3): >3 3'-UTR, 5'-UTR, or synonymous
    # coding het germline SNPs must not collapse an in-frame somatic variant.
    transcript = ensembl_grch38.transcript_by_id(CFTR_TRANSCRIPT_ID)
    somatic = Variant("7", 117531100, "T", "A", ensembl_grch38)  # p.L159M

    stop_end = max(transcript.stop_codon_spliced_offsets)
    cds_start = min(transcript.start_codon_spliced_offsets)
    seq = str(transcript.sequence).upper()

    utr3 = [
        _cftr_snv_at_cdna(transcript, stop_end + 20 + i * 5, "A" if seq[stop_end + 20 + i * 5] != "A" else "G")
        for i in range(5)
    ]
    utr5 = [
        _cftr_snv_at_cdna(transcript, 10 + i * 5, "A" if seq[10 + i * 5] != "A" else "G")
        for i in range(5)
    ]
    syn = _find_cftr_coding_snvs(transcript, synonymous=True, count=5, min_aa=250, max_aa=600)

    for label, germline_list in (("3utr", utr3), ("5utr", utr5), ("synonymous", syn)):
        ctx = GermlineContext.from_variants(germline_list, reference_name="GRCh38")
        result = annotate_transcript_with_context(somatic, transcript, ctx)
        assert type(result) is Substitution, f"{label} collapsed to {result!r}"
        assert result.short_description == "p.L159M"
        assert result.mutant_protein_sequence is not None


def test_distant_coding_het_snps_fall_back_to_local_flank_with_provenance():
    # Regression test for #814 (case 4): >3 distant nonsynonymous het germline
    # SNPs in far-away exons fall back to local_aa_flank instead of losing the
    # somatic prediction, while local_aa_flank=None enforces full-transcript phasing.
    transcript = ensembl_grch38.transcript_by_id(CFTR_TRANSCRIPT_ID)
    somatic = Variant("7", 117531100, "T", "A", ensembl_grch38)  # aa 159
    distant_coding = _find_cftr_coding_snvs(
        transcript, synonymous=False, count=5, min_aa=500, max_aa=900)
    ctx = GermlineContext.from_variants(distant_coding, reference_name="GRCh38")

    # Default local_aa_flank=50 succeeds and records distant blocks via open_phase_blocks.
    result = annotate_transcript_with_context(somatic, transcript, ctx)
    assert type(result) is Substitution
    assert result.short_description == "p.L159M"
    assert result.mutant_protein_sequence is not None
    assert result.search_status == "certified_local"
    assert result.phase_summary.n_open_distant_blocks == len(distant_coding)
    open_variants = tuple(
        v for block in result.open_phase_blocks for side in block for v in side)
    assert open_variants == tuple(distant_coding)
    restored = EffectCollection.from_json(EffectCollection([result]).to_json())[0]
    assert restored.phase_summary.n_open_distant_blocks == len(distant_coding)
    assert restored.search_status == "certified_local"

    # Strict full-transcript mode (local_aa_flank=None) still hits hypothesis_limit.
    strict = annotate_transcript_with_context(
        somatic, transcript, ctx, local_aa_flank=None)
    assert type(strict) is Unresolved
    assert strict.mechanism == "hypothesis_limit"


def test_local_coding_het_snps_still_respect_hypothesis_limit():
    # When >3 unphased coding het germline SNPs sit INSIDE local_aa_flank,
    # phasing genuinely affects the local peptide, so hypothesis_limit is honest.
    transcript = ensembl_grch38.transcript_by_id(CFTR_TRANSCRIPT_ID)
    somatic = Variant("7", 117531100, "T", "A", ensembl_grch38)  # aa 159
    local_coding = _find_cftr_coding_snvs(
        transcript, synonymous=False, count=4, min_aa=135, max_aa=185)
    ctx = GermlineContext.from_variants(local_coding, reference_name="GRCh38")

    result = annotate_transcript_with_context(somatic, transcript, ctx)
    assert type(result) is Unresolved
    assert result.mechanism == "hypothesis_limit"


def test_same_codon_synonymous_germline_snp_is_not_pruned():
    # Safety check: a synonymous germline SNP in the SAME codon as a somatic
    # variant CAN alter the cis amino acid (e.g. TTA->TTG Leu->Leu + T->A -> ATG Met vs ATA Ile).
    transcript = ensembl_grch38.transcript_by_id(CFTR_TRANSCRIPT_ID)
    cds_start = min(transcript.start_codon_spliced_offsets)
    seq = str(transcript.sequence).upper()
    # Find a TTA codon strictly inside an exon on CFTR.
    tta_offset = None
    for aa_idx in range(100, 1000):
        off = cds_start + aa_idx * 3
        if seq[off:off + 3] == "TTA":
            tta_offset = off
            break
    assert tta_offset is not None

    somatic = _cftr_snv_at_cdna(transcript, tta_offset, "A")          # TTA -> ATA (L->I)
    germ_syn = _cftr_snv_at_cdna(transcript, tta_offset + 2, "G")     # TTA -> TTG (L->L, syn)
    ctx = GermlineContext.from_variants([germ_syn], reference_name="GRCh38")

    result = annotate_transcript_with_context(somatic, transcript, ctx)
    assert len(result.candidates) == 2
    alt_aas = {c.effect.aa_alt for c in result.candidates}
    assert alt_aas == {"I", "M"}


def test_germline_downstream_of_somatic_frameshift_is_not_pruned():
    # Safety check: a reference-synonymous germline SNP downstream of a somatic
    # frameshift is read in a new frame and must NOT be pruned.
    transcript = ensembl_grch38.transcript_by_id(CFTR_TRANSCRIPT_ID)
    cds_start = min(transcript.start_codon_spliced_offsets)
    # 1 bp deletion at aa 159 (frameshift) + 1 synonymous germline SNP at aa 165.
    fs_pos = _cftr_cdna_to_genomic(transcript, cds_start + 158 * 3)
    fs_ref = str(transcript.sequence[cds_start + 158 * 3]).upper()
    somatic_fs = Variant("7", fs_pos, fs_ref, "", ensembl_grch38)
    downstream_syn = _find_cftr_coding_snvs(
        transcript, synonymous=True, count=1, min_aa=161, max_aa=175)[0]
    ctx = GermlineContext.from_variants([downstream_syn], reference_name="GRCh38")

    result = annotate_transcript_with_context(somatic_fs, transcript, ctx)
    # Both cis and trans phase hypotheses must be preserved.
    phases = {
        outcome.hypothesis.phase
        for cand in result.candidates
        for outcome in cand.outcomes
    }
    assert len(phases) == 2


def test_deep_intronic_somatic_still_detects_germline_allele_overlap():
    from varcode import GermlineAlleleOverlap

    transcript = ensembl_grch38.transcript_by_id(CFTR_TRANSCRIPT_ID)
    exons = sorted(transcript.exons, key=lambda e: e.start)
    mid = (exons[0].end + exons[1].start) // 2
    intronic = Variant("7", mid, "A", "G", ensembl_grch38)
    ctx = GermlineContext.from_variants([intronic], reference_name="GRCh38")

    result = annotate_transcript_with_context(intronic, transcript, ctx)
    assert isinstance(result, GermlineAlleleOverlap)


def test_retained_intron_keeps_intronic_germline_when_splice_site_disrupted():
    # Safety check: when somatic disrupts a donor/acceptor, germline variants
    # inside THAT disrupted intron must still be collected for intron retention,
    # whereas deep-intronic germline SNPs in OTHER unperturbed introns are excluded.
    @dataclasses.dataclass(frozen=True)
    class _PointStub:
        contig: str
        start: int
        end: int
        ref: str
        alt: str
        trimmed_base1_start: int
        trimmed_base1_end: int
        trimmed_ref: str
        trimmed_alt: str
        is_structural: bool = False
        reference_name: str = "GRCh38"

    transcript = LongIntronTranscript()
    somatic_donor = point(23, "G", "A")
    # Intron 2 (disrupted): between exon 2 [20, 22] and exon 3 [120, 122]; base 60 is 'A'.
    disrupted_intron_germ = _PointStub("x", 60, 60, "A", "G", 60, 60, "A", "G")
    # Intron 1 (undisrupted): between exon 1 [1, 3] and exon 2 [20, 22]; base 12 is 'A'.
    other_intron_germ = _PointStub("x", 12, 12, "A", "G", 12, 12, "A", "G")
    ctx = GermlineContext.from_variants(
        [other_intron_germ, disrupted_intron_germ],
        reference_name="GRCh38",
    )

    result = annotate_transcript_with_context(
        somatic_donor, transcript, ctx, sequence_provider=long_provider())
    phased_variants = {
        v
        for cand in result.candidates
        for outcome in cand.outcomes
        for v, _ in outcome.hypothesis.phase
    }
    assert disrupted_intron_germ in phased_variants
    assert other_intron_germ not in phased_variants
