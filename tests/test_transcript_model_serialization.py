"""Effect archives preserve realized biology, uncertainty and shared links."""

import pytest
from pyensembl import cached_release

from varcode import EffectCandidate, EffectCollection, Variant, predict_transcript_model_effect
from varcode.effect_hypotheses import ClassifiedOutcome
from varcode.effects import Substitution
from varcode.nucleotides import reverse_complement
from varcode.sv_allele_parser import parse_symbolic_alt
from varcode.effects.structural_serialization import EffectReference


def assert_realized_annotation_equal(before, after):
    assert len(after.candidates) == len(before.candidates)
    if hasattr(before, "realized_candidates"):
        assert after.candidates == after.realized_candidates
    assert after.candidates[0].effect is after
    assert after.most_likely_candidate is after.candidates[0]
    assert any(after.highest_priority_candidate is c for c in after.candidates)
    assert after.hypotheses == before.hypotheses
    assert after.mechanism_rank == before.mechanism_rank
    assert after.probability == before.probability
    assert after.splice_signal == before.splice_signal
    for original, restored in zip(before.candidates, after.candidates):
        assert isinstance(restored, EffectCandidate)
        assert restored.effect.short_description == original.effect.short_description
        assert restored.hypotheses == original.hypotheses
        assert restored.probability == original.probability
        assert restored.phase_mass == original.phase_mass
        assert len(restored.outcomes) == len(original.outcomes)
        for left, right in zip(original.outcomes, restored.outcomes):
            assert isinstance(right, ClassifiedOutcome)
            assert right.baseline == left.baseline
            assert right.mutant == left.mutant
            assert right.change_aa_offset == left.change_aa_offset
            assert right.change_cdna_offset == left.change_cdna_offset
    assert before.to_dict() == after.to_dict()


@pytest.fixture
def uncertain_effect():
    genome = cached_release(81)
    transcript = genome.transcript_by_id("ENST00000003084")
    somatic = Variant("7", 117531115, "G", "A", genome)
    germline = Variant("7", 117531100, "T", "A", genome)
    return predict_transcript_model_effect((somatic,), transcript, germline_variants=(germline,))


def test_phase_and_splice_alternatives_keep_products_and_unknown_probabilities(uncertain_effect):
    effect = uncertain_effect
    assert len(effect.candidates) == 8
    assert {state for c in effect.candidates for h in c.hypotheses for _, state in h.phase} == {"cis", "trans"}
    assert effect.probability is None
    assert any(o.mutant.protein_sequence for c in effect.candidates for o in c.outcomes)
    restored = EffectCollection.from_json(EffectCollection([effect]).to_json())[0]
    assert_realized_annotation_equal(effect, restored)
    assert_realized_annotation_equal(effect, type(effect).from_dict(effect.to_dict()))


def test_single_variant_and_legacy_effect_json_remain_readable():
    variant = Variant("7", 117531100, "T", "A", genome=81)
    transcript = variant.genome.transcript_by_id("ENST00000003084")
    bare = Substitution(variant, transcript, 158, "L", "M")
    assert "effect_graph_schema" not in bare.to_dict()
    assert Substitution.from_json(bare.to_json()).short_description == "p.L159M"
    effect = predict_transcript_model_effect((variant,), transcript)
    restored = Substitution.from_json(effect.to_json())
    assert_realized_annotation_equal(effect, restored)
    assert restored.candidates[0].outcomes[0].effect is restored


def test_graph_schema_and_references_are_validated(uncertain_effect):
    state = uncertain_effect.to_dict()
    cls = type(uncertain_effect)
    with pytest.raises(ValueError, match="Unsupported.*schema"):
        cls.from_dict({**state, "effect_graph_schema": 99})
    nodes = list(state["nodes"])
    root_cls, fields, attached = nodes[0]
    nodes[0] = (root_cls, fields, {**attached, "most_likely_candidate": EffectReference(-1)})
    with pytest.raises(ValueError, match="Invalid.*reference"):
        cls.from_dict({**state, "nodes": nodes})


def test_cftr_inversion_with_donor_loss_and_inherited_substitution():
    genome = cached_release(81)
    tx = genome.transcript_by_id("ENST00000003084")
    inv = parse_symbolic_alt("7", 117531096, "N", "<INV>", {"END": 117531104}, genome=genome)
    donor = Variant("7", 117531115, "G", "A", genome)
    inherited = Variant("7", 117531100, "T", "A", genome)
    effect = predict_transcript_model_effect((inv, donor), tx, germline_variants=(inherited,))
    start = tx.spliced_offset(117531097)
    paths = set()
    for candidate in effect.candidates:
        for outcome in candidate.outcomes:
            phase, = outcome.hypothesis.phase
            assert phase[0] == inherited
            assert outcome.hypothesis.evidence["somatic_variants"] == (inv, donor)
            sequence = outcome.mutant.cdna_sequence
            baseline = outcome.baseline.cdna_sequence
            assert baseline[start + 3] == ("A" if phase[1] == "cis" else "T")
            if sequence is None:
                assert outcome.mutant.evidence["sequence_status"] == "unavailable"
                path = "unresolved"
            elif len(sequence) == len(baseline):
                path = "retained"
                expected = baseline[:start] + reverse_complement(baseline[start:start+8]) + baseline[start+8:]
                assert sequence == expected
                assert outcome.mutant.evidence["genomic_positions"][start:start+8] == tuple(
                    range(117531104, 117531096, -1))
                assert outcome.mutant.evidence["protein_completeness"] == "start_to_stop"
            else:
                path = "skipped"
                assert 117531100 not in outcome.mutant.evidence["genomic_positions"]
                assert len(baseline) - len(sequence) == 216
                assert outcome.mutant.junction_signature
            paths.add((phase[1], path))
    assert paths == {(state, path) for state in ("cis", "trans")
                     for path in ("unresolved", "retained", "skipped")}
    restored = EffectCollection.from_json(EffectCollection([effect]).to_json())[0]
    assert_realized_annotation_equal(effect, restored)


def test_negative_strand_inversion_and_conflicting_edit_order():
    genome = cached_release(81)
    tx = genome.transcript_by_id("ENST00000357654")  # BRCA1
    assert tx.on_backward_strand
    left, right = max(tx.exon_intervals, key=lambda pair: pair[1] - pair[0])
    pos = (left + right) // 2
    offset = tx.spliced_offset(pos + 7)
    inv = parse_symbolic_alt("17", pos - 1, "N", "<INV>", {"END": pos + 7}, genome=genome)
    reference = str(tx.sequence)
    expected = reference[:offset] + reverse_complement(reference[offset:offset+8]) + reference[offset+8:]
    effect = predict_transcript_model_effect((inv,), tx)
    product = effect.candidates[0].outcomes[0].mutant
    assert product.cdna_sequence == expected
    assert product.evidence["genomic_positions"][offset:offset+8] == tuple(range(pos, pos + 8))
    insertion = Variant("17", pos + 2, "", "C", genome)
    collision = predict_transcript_model_effect((inv, insertion), tx)
    assert collision.mechanism == "structural_haplotype"
    assert collision.variants == (inv, insertion)
    phased = predict_transcript_model_effect((inv,), tx, germline_variants=(insertion,))
    paths = {o.hypothesis.phase[0][1]: o for c in phased.candidates for o in c.outcomes}
    assert paths["trans"].mutant.cdna_sequence == expected
    assert paths["cis"].effect.mechanism == "germline_composition"
