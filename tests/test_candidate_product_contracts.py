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
)
from varcode.effects import Deletion, Intergenic, Substitution
from varcode.product_coordinates import compact_product_fields, restore_product_fields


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


@pytest.mark.parametrize("annotator", ["dna", "transcript_model"])
def test_paired_candidate_exports_and_archive_round_trip(cftr, annotator):
    variant = Variant("7", 117531115, "G", "A", genome=cftr.genome)
    effect = variant.effect_on_transcript(cftr, annotator=annotator)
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
    assert classes["varcode.effects.effect_classes", "Deletion"] is Deletion
    assert ("varcode.variant", "Variant") not in classes
    assert effect_serialization_classes()["varcode.variant", "Variant"] is Variant
    with pytest.raises(TypeError, match="Unsupported candidate"):
        candidate_provenance(variant)


def test_ordinary_and_deletion_intervals_use_candidate_coordinates(cftr):
    variant = Variant("7", 117531100, "T", "A", genome=cftr.genome)
    sub = variant.effect_on_transcript(cftr)
    assert sub.local_modifies_protein_sequence
    assert sub.altered_protein_interval == (158, 159)
    deletion = Deletion(variant, cftr, 100, cftr.protein_sequence[100:102])
    assert deletion.altered_protein_interval == (100, 100)
    assert Intergenic(variant).altered_protein_interval is None
