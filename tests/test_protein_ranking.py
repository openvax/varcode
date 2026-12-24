import pytest
from pyensembl import cached_release

from varcode import EffectCandidate, EffectCollection, Variant, effect_from_json, effect_to_json, protein_change_priority
from varcode.effects import Failure, PrematureStop, Silent, Unresolved


def test_protein_policy_ranks_established_changes_before_reference_only_stops():
    tx = cached_release(81).transcript_by_id("ENST00000003084")
    variant = Variant("7", 117531100, "T", "A", genome=81)
    changed = variant.effect_on_transcript(tx)
    unknown = Unresolved(variant, tx, "partial_assembly", reference_effect=PrematureStop(variant, tx, 158, "L"))
    assert changed.short_description == "p.L159M"
    effects = EffectCollection([changed, unknown])
    assert effects.top_priority_effect() is unknown
    assert effects.top_priority_effect(policy="protein") is changed
    assert effects.top_priority_effect_per_variant(policy="protein")[variant] is changed
    with pytest.raises(ValueError, match="policy"):
        effects.top_priority_effect(policy="support")

    silent = Silent(variant, tx, 158, "L")
    mixed = variant.effect_on_transcript(tx)
    mixed.add_candidates([EffectCandidate(silent, source="rna", evidence={"reads": 500})])
    restored = effect_from_json(effect_to_json(mixed))
    assert restored.candidates[-1].evidence == {"reads": 500}
    assert [protein_change_priority(e) for e in (
        changed, restored, unknown, silent, Failure(variant, tx, "bad reference")
    )] == [3, 2, 1, 0, -1]


def test_partial_structural_comparison_is_not_upgraded_by_a_changed_sibling():
    from varcode import MutantTranscript, StructuralVariant
    from varcode.effects import StructuralVariantEffect

    tx = cached_release(81).transcript_by_id("ENST00000003084")
    variant = StructuralVariant("7", tx.start, "BND", genome=81)
    partial = MutantTranscript.from_sequence(tx.sequence[:100], reference_transcript=tx,
                                            evidence={"partial_sequence": True})
    effect = StructuralVariantEffect(variant, tx, mutant_transcript=partial)
    assert protein_change_priority(effect) == 1
    effect.add_primary_effects([PrematureStop(variant, tx, 158, "L")])
    assert effect.modifies_protein_sequence is True
    assert effect.local_modifies_protein_sequence is None
    assert protein_change_priority(effect) == 2
    assert protein_change_priority(effect_from_json(effect_to_json(effect))) == 2
