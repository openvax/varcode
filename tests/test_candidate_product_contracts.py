"""Cross-annotator consumer contracts for comparisons and portable provenance."""

import json

import pytest
from pyensembl import cached_release

from varcode import (
    EffectCandidate,
    MutantTranscript,
    ProteinCompleteness,
    Variant,
    candidate_provenance,
    effect_from_json,
    effect_serialization_classes,
    predict_transcript_model_effect,
)
from varcode.effects import Deletion, Intergenic, Substitution
from varcode.product_coordinates import (
    PositionCache, compact_product_fields, restore_product_fields,
)


@pytest.fixture(scope="module")
def cftr():
    genome = cached_release(81)
    return genome.transcript_by_id("ENST00000003084")


@pytest.mark.parametrize(
    "label",
    [
        None,
        "producer-specific",
        "partial_start",
        "partial_end",
        "partial_both",
        "unknown",
        "start_to_stop",
    ],
)
def test_declared_completeness_survives_an_effect_archive(cftr, label):
    evidence = {} if label is None else {"protein_completeness": label}
    model = MutantTranscript.from_sequence(
        "ATG", reference_transcript=cftr, mutant_protein_sequence="M", evidence=evidence
    )
    expected = (
        ProteinCompleteness.UNKNOWN
        if label in (None, "producer-specific")
        else ProteinCompleteness(label)
    )
    variant = Variant("7", 117531100, "T", "A", genome=cftr.genome)
    effect = Substitution(variant, cftr, 1, "A", "C")
    effect.mutant_transcript = model
    assert model.protein_completeness is expected
    assert (
        effect_from_json(effect.to_json()).mutant_transcript.protein_completeness
        is expected
    )


def test_paired_candidate_exports_and_archive_round_trip(cftr):
    variant = Variant("7", 117531115, "G", "A", genome=cftr.genome)
    effect = variant.effect_on_transcript(cftr)
    candidate = next(c for c in effect.candidates if isinstance(c.effect, Deletion))
    assert candidate.has_enumerated_outcomes
    assert (
        candidate.effect.mutant_transcript.protein_completeness
        is ProteinCompleteness.START_TO_STOP
    )
    compact = candidate_provenance(candidate)
    explicit = candidate_provenance(candidate, include_genomic_positions=True)
    assert len(compact["outcomes"]) == len(candidate.outcomes)
    assert "genomic_positions" not in json.dumps(compact)
    for index, out in enumerate(compact["outcomes"]):
        assert out["hypothesis"] == explicit["outcomes"][index]["hypothesis"]
        for role in ("baseline", "mutant"):
            expanded = restore_product_fields(out[role])
            expected = explicit["outcomes"][index][role]
            assert expanded["cdna_sequence"] == expected["cdna_sequence"]
            assert (
                list(expanded["evidence"]["genomic_positions"])
                == expected["evidence"]["genomic_positions"]
            )
    archive = effect.to_json()
    assert '"genomic_position_runs"' in archive
    assert '"genomic_positions"' not in archive
    restored = effect_from_json(archive)
    restored_candidate = next(
        c for c in restored.candidates if isinstance(c.effect, Deletion)
    )
    assert candidate_provenance(restored_candidate) == compact


@pytest.mark.parametrize("vector", [tuple, list])
def test_coordinate_runs_preserve_edited_products(vector):
    coords = vector([31, 30, 29, None, None, 8, 8, 8, 812, 813])
    state = dict(
        cdna_sequence="A" * len(coords), evidence={"genomic_positions": coords}
    )
    compact = compact_product_fields(state)
    assert compact["genomic_position_runs"]["runs"] == [
        (31, -1, 3),
        (None, 0, 2),
        (8, 0, 3),
        (812, 1, 2),
    ]
    restored = restore_product_fields(compact)
    assert restored == state
    assert type(restored["evidence"]["genomic_positions"]) is vector
    assert restore_product_fields(state) == state  # Older archives store the vector.
    compact["genomic_position_runs"]["runs"] = [(1, 1, len(coords) + 1)]
    with pytest.raises(ValueError, match="genomic position"):
        restore_product_fields(compact)


def test_basic_candidate_and_declared_graph_registry(cftr):
    variant = Variant("7", 117531100, "T", "A", genome=cftr.genome)
    bare = EffectCandidate(Intergenic(variant))
    record = candidate_provenance(bare)
    assert not bare.has_enumerated_outcomes
    assert record["outcomes"][0]["hypothesis"] is None
    assert record["outcomes"][0]["mutant"]["protein_sequence"] is None
    classes = effect_serialization_classes(effect_graph_only=True)
    assert classes["varcode.effects.coding_effects", "Deletion"] is Deletion
    assert ("varcode.variant", "Variant") not in classes
    assert effect_serialization_classes()["varcode.variant", "Variant"] is Variant
    with pytest.raises(TypeError, match="Unsupported candidate"):
        candidate_provenance(variant)


def test_restore_product_fields_rejects_malformed_evidence():
    with pytest.raises(ValueError, match="genomic position"):
        restore_product_fields({
            "cdna_sequence": "AAA",
            "evidence": "not-a-dict",
            "genomic_position_runs": {"container": "tuple", "runs": [(1, 1, 3)]},
        })


def test_splice_outcome_builders_populate_protein_completeness(cftr):
    variant = Variant("7", 117531115, "G", "A", genome=cftr.genome)
    effect = variant.effect_on_transcript(cftr)
    skip = next(c for c in effect.candidates if c.effect.mutant_transcript is not None)
    assert skip.effect.mutant_transcript.protein_completeness is ProteinCompleteness.START_TO_STOP


def test_partial_fragment_interval_and_noncoding_fusion_interval(cftr):
    from types import SimpleNamespace
    from varcode import ReferenceSegment, StructuralVariant
    from varcode.effects import GeneFusion, StructuralVariantEffect

    # Partial RNA fragment with mapped change must not blame unsequenced ends.
    cut = min(cftr.start_codon_spliced_offsets) + 30
    fragment_cdna = cftr.sequence[cut : cut + 30]
    mutated = "AAA" + fragment_cdna[3:]
    segments = (ReferenceSegment(cftr, cut, cut + 30),)
    model = MutantTranscript(
        reference_transcript=cftr,
        reference_segments=segments,
        cdna_sequence=mutated,
        mutant_protein_sequence="K" + cftr.protein_sequence[11:20],
        annotator_name="rna_assembler",
        evidence={
            "protein_completeness": "partial_both",
            "cds_start": 0,
            "cds_end": 30,
        },
    )
    sv = StructuralVariant(cftr.contig, cftr.start, "BND", genome=cftr.genome)
    partial_eff = StructuralVariantEffect(sv, cftr, mutant_transcript=model)
    assert partial_eff.altered_protein_interval is None

    # Coding 5' partner fused to non-coding 3' partner produces novel tail residues.
    noncoding = SimpleNamespace(
        id="ENST_NONCODING",
        gene_id="ENSG_NONCODING",
        contig=cftr.contig,
        is_protein_coding=False,
        start_codon_spliced_offsets=(),
        protein_sequence=None,
        sequence="GCCGCCTAA",
    )
    five_cut = min(cftr.start_codon_spliced_offsets) + 30
    fusion_cdna = cftr.sequence[:five_cut] + noncoding.sequence
    fusion_protein = cftr.protein_sequence[:10] + "AA"
    fusion_model = MutantTranscript(
        reference_transcript=cftr,
        reference_segments=(
            ReferenceSegment(cftr, 0, five_cut),
            ReferenceSegment(noncoding, 0, len(noncoding.sequence)),
        ),
        cdna_sequence=fusion_cdna,
        mutant_protein_sequence=fusion_protein,
        evidence={"protein_completeness": "start_to_stop"},
    )
    fusion = GeneFusion(
        sv, cftr, noncoding, mutant_transcript=fusion_model,
        five_prime_transcript=cftr, three_prime_transcript=noncoding,
    )
    assert fusion.altered_protein_interval == (10, 12)


def test_ordinary_and_deletion_intervals_use_candidate_coordinates(cftr):
    variant = Variant("7", 117531100, "T", "A", genome=cftr.genome)
    sub = variant.effect_on_transcript(cftr)
    assert sub.local_modifies_protein_sequence
    assert sub.altered_protein_interval == (158, 159)
    deletion = Deletion(variant, cftr, 100, cftr.protein_sequence[100:102])
    assert deletion.altered_protein_interval == (100, 100)
    assert Intergenic(variant).altered_protein_interval is None


@pytest.mark.parametrize("ref,alt", [("T", "A"), ("", "GA")])
def test_cftr_phase_products_share_only_immutable_coordinates(cftr, ref, alt):
    somatic = Variant("7", 117531100, ref, alt, genome=cftr.genome)
    germline = [Variant("7", pos, "A", "C", genome=cftr.genome)
                for pos in (117531097, 117531103)]
    effect = predict_transcript_model_effect(
        [somatic], cftr, germline_variants=germline)
    restored = effect_from_json(effect.to_json())
    expected = tuple(pos for exon in cftr.exons for pos in range(exon.start, exon.end + 1))
    mutated = expected if ref else expected[:607] + (None, None) + expected[607:]

    def products(result):
        outcomes = [o for c in result.candidates for o in c.outcomes]
        assert len(outcomes) == 4
        assert len({o.baseline.cdna_sequence for o in outcomes}) == 4
        pairs = [(o.baseline, o.mutant) for o in outcomes]
        for baseline, mutant in pairs:
            assert baseline.evidence["genomic_positions"] == expected
            assert mutant.evidence["genomic_positions"] == mutated
            assert mutant.evidence["inserted_base_offsets"] == (() if ref else (607, 608))
            assert baseline.cdna_sequence != mutant.cdna_sequence
        vectors = [p.evidence["genomic_positions"] for pair in pairs for p in pair]
        assert len({id(v) for v in vectors}) == (1 if ref else 2)
        return pairs

    original, decoded = products(effect), products(restored)
    assert original == decoded
    assert (original[0][0].evidence["genomic_positions"]
            is not decoded[0][0].evidence["genomic_positions"])


def test_archive_cache_keeps_mutable_lists_independent_and_checks_each_length():
    cache = PositionCache()
    state = compact_product_fields(dict(
        cdna_sequence="ACG", evidence={"genomic_positions": [4, 3, 2]}))
    first = restore_product_fields(state, position_cache=cache)
    first["evidence"]["genomic_positions"][0] = 99
    second = restore_product_fields(state, position_cache=cache)
    assert second["evidence"]["genomic_positions"] == [4, 3, 2]
    state["genomic_position_runs"]["container"] = "tuple"
    immutable = restore_product_fields(state, position_cache=cache)
    assert immutable["evidence"]["genomic_positions"] == (4, 3, 2)
    with pytest.raises(ValueError, match="genomic position"):
        restore_product_fields({**state, "cdna_sequence": "AC"}, position_cache=cache)
