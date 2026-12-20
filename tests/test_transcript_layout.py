"""Tests for exon projection and realized transcript classification."""

from types import SimpleNamespace

import pytest

from varcode.effects.effect_classes import Deletion, Insertion, Silent
from varcode.genomic_layout import GenomicLayout, LayoutSegment
from varcode.nucleotides import reverse_complement
from varcode.product_coordinates import PositionCache, first_shifted_codon
from varcode.transcript_layout import (
    ProductCache,
    _assemble_product,
    build_exon_runs,
    classify_products,
    realize_exon_path,
)


FORWARD = "ATGGGCAAGGGCTGGTAG"


class Exon:
    def __init__(self, start, end):
        self.start = start
        self.end = end


class Transcript:
    contig = "x"
    start = 1
    end = 18
    is_protein_coding = True
    complete = True
    protein_sequence = "MQA"
    stop_codon_spliced_offsets = (9, 10, 11)
    id = "synthetic"

    def __init__(self, reverse=False):
        self.gene = SimpleNamespace(id="synthetic-gene", name="SYN")
        self.on_backward_strand = reverse
        intervals = ((1, 3), (6, 8), (11, 13), (16, 18))
        if reverse:
            intervals = tuple(reversed(intervals))
            self.start_codon_positions = (16, 17, 18)
        else:
            self.start_codon_positions = (1, 2, 3)
        self.start_codon_spliced_offsets = (0, 1, 2)
        self.exons = tuple(Exon(*interval) for interval in intervals)

    def spliced_offset(self, position):
        offset = 0
        exons = sorted(
            self.exons, key=lambda exon: exon.start,
            reverse=self.on_backward_strand)
        for exon in exons:
            if exon.start <= position <= exon.end:
                if self.on_backward_strand:
                    return offset + exon.end - position
                return offset + position - exon.start
            offset += exon.end - exon.start + 1
        raise ValueError(position)


def provider(reverse=False):
    chromosome = reverse_complement(FORWARD) if reverse else FORWARD

    def get_sequence(contig, start, end):
        assert contig == "x"
        return chromosome[start - 1:end]

    return get_sequence


def structural(kind, start, end):
    return SimpleNamespace(
        contig="x", start=start, end=end,
        affected_start=start, affected_end=end,
        sv_type=kind, alt_assembly=None, is_structural=True)


@pytest.mark.parametrize("reverse", [False, True])
def test_reference_layout_reproduces_transcript_on_both_strands(reverse):
    transcript = Transcript(reverse)
    layout = GenomicLayout.from_transcript(
        transcript, flank=0, sequence_provider=provider(reverse))

    product = realize_exon_path(transcript, layout)

    assert product.cdna_sequence == "ATGCAAGCTTAG"
    assert product.protein_sequence == "MQA"
    assert product.junction_signature == ()
    assert product.start_codon_present is True


@pytest.mark.parametrize("reverse", [False, True])
def test_whole_exon_deletion_is_classified_from_realized_protein(reverse):
    transcript = Transcript(reverse)
    layout = GenomicLayout.from_transcript(
        transcript, flank=0, sequence_provider=provider(reverse))
    baseline = realize_exon_path(transcript, layout)
    # Forward exon 2 is 6..8; the corresponding transcript-order exon 2 on
    # the reverse fixture is 11..13.
    span = (11, 13) if reverse else (6, 8)
    variant = structural("DEL", *span)
    mutant_layout = layout.apply_structural_variant(variant)

    mutant = realize_exon_path(transcript, mutant_layout)
    consequence = classify_products(variant, transcript, baseline, mutant)

    assert mutant.cdna_sequence == "ATGGCTTAG"
    assert mutant.protein_sequence == "MA"
    assert type(consequence) is Deletion
    assert consequence.aa_ref == "Q"
    assert len(mutant.junction_signature) == 1


@pytest.mark.parametrize("reverse", [False, True])
def test_whole_exon_duplication_is_an_inserted_amino_acid(reverse):
    transcript = Transcript(reverse)
    layout = GenomicLayout.from_transcript(
        transcript, flank=0, sequence_provider=provider(reverse))
    baseline = realize_exon_path(transcript, layout)
    span = (11, 13) if reverse else (6, 8)
    variant = structural("DUP", *span)

    mutant = realize_exon_path(
        transcript, layout.apply_structural_variant(variant))
    consequence = classify_products(variant, transcript, baseline, mutant)

    assert mutant.cdna_sequence == "ATGCAACAAGCTTAG"
    assert mutant.protein_sequence == "MQQA"
    assert type(consequence) is Insertion
    assert consequence.aa_alt == "Q"


@pytest.mark.parametrize("reverse", [False, True])
def test_inverted_exon_is_not_treated_as_sense_exon(reverse):
    transcript = Transcript(reverse)
    layout = GenomicLayout.from_transcript(
        transcript, flank=0, sequence_provider=provider(reverse))
    span = (11, 13) if reverse else (6, 8)

    runs = build_exon_runs(
        transcript, layout.apply_structural_variant(
            structural("INV", *span)))

    assert [run.exon_number for run in runs] == [1, 3, 4]


def test_exonic_variant_removed_by_splicing_is_silent_not_intronic():
    transcript = Transcript()
    layout = GenomicLayout.from_transcript(
        transcript, flank=0, sequence_provider=provider())
    baseline = realize_exon_path(transcript, layout)
    # Model exon 2 skipping while classifying a coding SNV inside exon 2.
    mutant = realize_exon_path(
        transcript, layout, kept_run_keys=((1, 1), (3, 1), (4, 1)))
    variant = SimpleNamespace(
        contig="x", trimmed_base1_start=7, trimmed_base1_end=7,
        is_structural=False)
    # Compare the somatic variant against a baseline taking the same splice
    # path: its allele is excluded, so protein is unchanged on this molecule.
    consequence = classify_products(variant, transcript, mutant, mutant)

    assert type(consequence) is Silent
    assert consequence.excluded_from_mrna is True


@pytest.mark.parametrize("reverse", [False, True])
def test_synonymous_position_uses_assembled_patient_coding_coordinates(reverse):
    from .test_splice_graph import point

    transcript = Transcript(reverse)
    layout = GenomicLayout.from_transcript(
        transcript, flank=0, sequence_provider=provider(reverse))
    layout = layout.apply_structural_variant(
        structural("DUP", *((11, 13) if reverse else (6, 8))))
    baseline = realize_exon_path(transcript, layout)
    somatic = point(6, "A", "G") if reverse else point(13, "T", "C")
    mutant = realize_exon_path(transcript, layout.apply_point_variant(somatic))
    effect = classify_products(somatic, transcript, baseline, mutant)
    assert isinstance(effect, Silent)
    assert effect.short_description == "p.A4="
    assert effect.original_protein_sequence == effect.mutant_protein_sequence == "MQQA"
    assert effect.baseline_transcript.cdna_sequence == "ATGCAACAAGCTTAG"
    assert effect.mutant_transcript.cdna_sequence == "ATGCAACAAGCCTAG"


@pytest.mark.parametrize("changed_unknown", [False, True])
def test_reference_ambiguity_does_not_hide_or_invent_protein_changes(changed_unknown):
    from varcode.effect_hypotheses import RealizedTranscriptProduct
    from varcode.effects import Substitution, Unresolved

    transcript = Transcript()
    def product(cdna, protein):
        return RealizedTranscriptProduct(
            transcript, cdna, protein, start_codon_present=True,
            evidence={"start_codon_offset": 0, "genomic_positions": tuple(range(1, 13))})
    baseline = product("ATGCNNGCTTAA", "MXA")
    mutant = (product("ATGTNNGCTTAA", "MXA") if changed_unknown else
              product("ATGCNNGGTTAA", "MXG"))
    variant = SimpleNamespace(contig="x", start=4 if changed_unknown else 8, end=8)
    effect = classify_products(variant, transcript, baseline, mutant)
    assert isinstance(effect, Unresolved if changed_unknown else Substitution)
    assert effect.baseline_transcript.cdna_sequence == baseline.cdna_sequence
    assert effect.mutant_transcript.cdna_sequence == mutant.cdna_sequence
    assert effect.modifies_protein_sequence is (None if changed_unknown else True)


@pytest.mark.parametrize("strand", ["+", "-"])
def test_product_origins_wrap_in_molecule_order_with_multiple_laps(strand):
    transcript = Transcript()
    transcript.start_codon_positions = (1, 2, 3)
    segment = LayoutSegment("x", 8, 31, strand, sequence="C" * 24)
    layout = GenomicLayout((segment,), circular_contigs={"x": 10})
    product = _assemble_product(transcript, layout, ((0, 24),), (), {})
    expected = tuple((p - 1) % 10 + 1 for p in range(8, 32))
    if strand == "-":
        expected = expected[::-1]
    assert product.evidence["genomic_positions"] == expected
    assert product.evidence["start_codon_offset"] == expected.index(1)


def test_identical_origins_do_not_share_start_eligibility_or_inserted_offsets():
    cache = PositionCache()
    transcript = Transcript()

    def assemble(kind, gap):
        layout = GenomicLayout((
            LayoutSegment("x", 1, 3, sequence="ATG", origin_kind=kind),
            LayoutSegment(None, None, None, sequence="GGT", origin_kind=gap),
        ))
        return _assemble_product(transcript, layout, ((0, 6),), (), {}, cache)

    normal = assemble("reference", "inserted")
    inverted = assemble("inverted", "unknown")
    assert normal.evidence["genomic_positions"] == (1, 2, 3, None, None, None)
    assert normal.evidence["genomic_positions"] is inverted.evidence["genomic_positions"]
    assert normal.evidence["start_codon_offset"] == 0
    assert inverted.evidence["start_codon_offset"] is None
    assert normal.evidence["inserted_base_offsets"] == (3, 4, 5)
    assert inverted.evidence["inserted_base_offsets"] == ()


def test_frame_shift_accounts_for_unmapped_bases_and_last_copy_of_repeated_origins():
    assert first_shifted_codon((1, 2, 3, 4, 5), (1, 2, 3, None, 4, 5), 0, 0) == 1
    assert first_shifted_codon((1, 2, 3, 4, 5), (1, 2, 3, None, 4, 5), 3, 4) is None
    assert first_shifted_codon((8, 9, 8, 9), (8, 9), 0, 0) == 0


def test_repeated_splice_products_share_strings_but_not_evidence():
    transcript = Transcript()
    layout = GenomicLayout.from_transcript(transcript, flank=0, sequence_provider=provider())
    cache = ProductCache(transcript, layout.sequence_provider)
    intervals = ((0, 3), (5, 8), (10, 13), (15, 18))
    first, second = [
        _assemble_product(transcript, layout, intervals, (), {"plan": i}, cache)
        for i in (1, 2)]
    assert first.cdna_sequence == "ATGCAAGCTTAG"
    assert first.protein_sequence == "MQA"
    assert first.cdna_sequence is second.cdna_sequence
    assert first.protein_sequence is second.protein_sequence
    assert first.evidence["plan"] == 1 and second.evidence["plan"] == 2
    assert cache.translate.cache_info().hits == 1
    changed = layout.replace(5, 8, (LayoutSegment("x", 6, 8, sequence="AAA"),))
    third = _assemble_product(transcript, changed, intervals, (), {}, cache)
    assert third.protein_sequence == "MKA"
    assert third.evidence["genomic_positions"] is first.evidence["genomic_positions"]
    with pytest.raises(ValueError, match="provider"):
        other = GenomicLayout(layout.segments, provider())
        _assemble_product(transcript, other, intervals, (), {}, cache)
