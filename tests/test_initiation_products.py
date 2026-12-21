"""Proposed initiation sites on DNA-predicted products, GRCh38 Ensembl 81."""

from dataclasses import replace

import pytest
from pyensembl import cached_release

from varcode import (
    Variant, compare_transcript_products, iter_transcript_outcomes, parse_symbolic_alt,
    product_coordinate_map,
)
from varcode.effects import StartLoss

from .test_created_orfs import host, product


def test_mlh1_start_loss_retains_both_proposed_downstream_products():
    # https://pmc.ncbi.nlm.nih.gov/articles/PMC4041856/ (c.1A>G)
    genome = cached_release(81)
    tx = genome.transcript_by_id("ENST00000231790")
    effect = Variant("3", 36993548, "A", "G", genome=genome).effect_on_transcript(tx)
    (outcome, path), = iter_transcript_outcomes(effect)
    assert isinstance(effect, StartLoss)
    assert outcome is path[-1].outcomes[0]
    ref, alt = outcome.baseline, outcome.mutant
    assert ref.cdna_sequence[216:219] == "ATG"
    assert alt.cdna_sequence[216:219] == "GTG" and not alt.start_codon_present
    offsets = product_coordinate_map(ref, alt)
    assert offsets[216:219] == ((216,), (217,), (218,))
    with pytest.raises(ValueError, match="initiation codon"):
        alt.translate_from(216)
    residual = alt.translate_from(216, start_codon="GTG")
    assert residual.protein_sequence == ref.protein_sequence
    short, long = (alt.translate_from(216 + c - 1) for c in (89, 103))
    assert short.protein_sequence == "MLSKR"
    assert long.protein_sequence == tx.protein_sequence[34:]
    assert len(long.protein_sequence) == 722
    assert short.cdna_sequence is long.cdna_sequence is alt.cdna_sequence
    assert short.evidence["stop_codon_offset"] == 319
    assert long.evidence["stop_codon_offset"] == 2484
    assert long.evidence["conditional_translation"]
    assert alt.evidence["start_codon_offset"] == 216
    diff, = compare_transcript_products([long], normals=[ref]).paths
    assert not diff.novel_residues and not diff.shifted_residues


def test_brca2_skip_is_one_hypothesis_and_moves_both_candidate_sites():
    # c.67+3A>G. The c.323 and c.370 starts survive the loss of exon 2.
    genome = cached_release(81)
    tx = genome.transcript_by_id("ENST00000380152")
    effect = Variant("13", 32316530, "A", "G", genome=genome).effect_on_transcript(tx)
    pairs = [o for o, _ in iter_transcript_outcomes(effect)]
    assert any(o.mutant.cdna_sequence == tx.sequence for o in pairs)
    missing = next(o for o in pairs if o.mutant.cdna_sequence is None)
    with pytest.raises(ValueError, match="cDNA"):
        product_coordinate_map(missing.baseline, missing.mutant)
    skip, = [o for o in pairs if isinstance(o.effect, StartLoss)]
    assert skip.hypothesis.splice_plan is not None
    assert skip.mutant.evidence["start_codon_offset"] is None
    offsets = product_coordinate_map(skip.baseline, skip.mutant)
    assert (233,) not in offsets
    assert offsets[449] == (233 + 322,)
    assert offsets[496] == (233 + 369,)
    assert len(skip.mutant.translate_from(449).protein_sequence) == 12
    long = skip.mutant.translate_from(496)
    assert long.protein_sequence == tx.protein_sequence[123:]
    assert len(long.protein_sequence) == 3295


def test_brca1_frameshift_changes_the_first_stop_and_retains_downstream_starts():
    # c.68_69delAG. Met128 and Met297 are distinct hypotheses.
    # https://pmc.ncbi.nlm.nih.gov/articles/PMC4966309/
    genome = cached_release(81)
    tx = genome.transcript_by_id("ENST00000357654")
    effect = Variant("17", 43124028, "CT", "", genome=genome).effect_on_transcript(tx)
    (outcome, _), = iter_transcript_outcomes(effect)
    ref, alt = outcome.baseline, outcome.mutant
    offsets = product_coordinate_map(ref, alt)
    assert alt.evidence["start_codon_offset"] == ref.evidence["start_codon_offset"] == 119
    assert offsets[119:122] == ((119,), (120,), (121,))
    short = alt.translate_from(119)
    assert short.protein_sequence == effect.mutant_protein_sequence
    assert len(short.protein_sequence) == 38
    assert short.evidence["stop_codon_offset"] == 233
    assert ref.translate_from(119).evidence["stop_codon_offset"] == 119 + 3 * len(tx.protein_sequence)
    for methionine, start in [(128, 498), (297, 1005)]:
        assert offsets[start] == (start + 2,)
        assert alt.translate_from(start).protein_sequence == tx.protein_sequence[methionine - 1:]
        assert alt.base_origins[start] == ref.base_origins[start + 2]
        assert alt.base_origins[start][2] == "-"


@pytest.mark.parametrize("position,ref,alt,changed", [
    (36993545, "A", "T", False),  # -3 in the initiation context
    (36993551, "T", "G", True),   # +4 also changes the next codon
])
def test_fast_path_preserves_leader_and_coding_changes(position, ref, alt, changed):
    genome = cached_release(81)
    tx = genome.transcript_by_id("ENST00000231790")
    v = Variant("3", position, ref, alt, genome=genome)
    effect = v.effect_on_transcript(tx)
    (outcome, path), = iter_transcript_outcomes(effect)
    assert path[-1].effect is effect
    assert outcome.baseline.cdna_sequence == tx.sequence
    assert outcome.mutant.cdna_sequence[216 + position - 36993548] == alt
    assert (outcome.mutant.protein_sequence != outcome.baseline.protein_sequence) == changed
    assert outcome.mutant.evidence["start_codon_offset"] == 216


def test_tmprss2_erg_start_in_partner_leaves_the_join_untranslated():
    # https://pmc.ncbi.nlm.nih.gov/articles/PMC3589450/ uses exon 4 for
    # the 218-base ERG exon numbered 2 in this Ensembl transcript.
    genome = cached_release(81)
    five = genome.transcript_by_id("ENST00000332149")
    three = genome.transcript_by_id("ENST00000288319")
    v = parse_symbolic_alt("21", 41507581, "N", "]21:38446121]N", genome=genome)
    alternatives = list(iter_transcript_outcomes(v.effect_on_transcript(five)))
    assert len(alternatives) > 1
    fusion, = [o for o, _ in alternatives if o and o.effect.partner_transcript.id == three.id]
    assert fusion.baseline.cdna_sequence == five.sequence
    p = fusion.mutant
    assert p.base_origins[78:80] == (("21", 41508081, "-"), ("21", 38445621, "-"))
    start = 79 + 78
    translated = p.translate_from(start)
    assert translated.protein_sequence.startswith("MTASSSSD")
    assert translated.base_origins[start] == ("21", 38445543, "-")
    assert translated.evidence["stop_codon_offset"] == 1498
    assert not p.protein_sequence


def test_origin_lookup_distinguishes_repeated_inserted_and_unknown_bases():
    tx = host("ATGAAATAA")
    ref = product(tx, tx.sequence)
    origins = ref.base_origins
    twice = product(tx, tx.sequence * 2, origins * 2)
    assert product_coordinate_map(twice, ref)[1] == (1, 10)
    inserted = product(tx, "ACTGAAATAA", (origins[0], None, *origins[1:]), inserted_base_offsets=(1,))
    assert product_coordinate_map(ref, inserted)[:3] == ((0,), (), (1,))
    assert product_coordinate_map(inserted, inserted)[1] == (1,)
    unknown = product(tx, inserted.cdna_sequence, inserted.base_origins)
    assert product_coordinate_map(ref, unknown)[1] is None
    clipped = replace(ref, evidence={**ref.evidence, "partial_sequence": True})
    assert product_coordinate_map(clipped, inserted)[1] is None
    assert product_coordinate_map(clipped, inserted)[2] == (1,)


def test_join_and_inserted_start_keep_three_individual_origins():
    tx = host("ACCCTGAAATAA")
    ref = product(tx, tx.sequence)
    origins = ref.base_origins
    joined = product(tx, "ATGAAATAA", (origins[0], *origins[4:]))
    inserted = product(tx, "ATGAAATAA", (origins[0], None, *origins[5:]), inserted_base_offsets=(1,))
    assert joined.translate_from(0).protein_sequence == inserted.translate_from(0).protein_sequence == "MK"
    assert product_coordinate_map(ref, joined)[:3] == ((0,), (4,), (5,))
    assert product_coordinate_map(ref, inserted)[:3] == ((0,), (), (5,))


def test_explicit_start_requires_a_complete_sense_triplet_and_preserves_code():
    seq = "ATGTGATAA"
    for table, expected in ((1, "M"), (2, "MW")):
        p = product(host(seq, table=table), seq)
        result = p.translate_from(0)
        assert result.protein_sequence == expected
        assert result.evidence["translation_table"] == table
        assert result.evidence["stop_codon_offset"] == 3 * len(expected)
        with pytest.raises(ValueError, match="stop"):
            p.translate_from(6, start_codon="TAA")
        with pytest.raises(ValueError, match="triplet"):
            p.translate_from(-1)
    partial = product(host("ATGAAA"), "ATGAAA", partial_sequence=True).translate_from(0)
    assert partial.evidence["partial_sequence"]
    assert partial.evidence["stop_codon_offset"] is None
    assert partial.evidence["protein_completeness"] == "partial_end"
    with pytest.raises(ValueError, match="Ambiguous"):
        product(host("ATGNNN"), "ATGNNN").translate_from(0)


def test_mapping_requires_consistent_annotations_and_origin_counts():
    reference = product(host("ATGTAA"), "ATGTAA")
    other = product(host("ATGTAA"), "ATGTAA")
    other.transcript.genome.metadata["annotation_version"] = "2"
    with pytest.raises(ValueError, match="reference and annotation"):
        product_coordinate_map(reference, other)
    with pytest.raises(ValueError, match="one origin"):
        product_coordinate_map(reference, replace(reference, evidence={"base_origins": ()}))
