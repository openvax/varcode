# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Tests for the pluggable EffectAnnotator interface and registry."""

import pytest
from pyensembl import cached_release

import varcode
from varcode import (
    DNAEffectAnnotator,
    EffectAnnotator,
    Variant,
    get_annotator,
    get_default_annotator,
    register_annotator,
    registered_annotators,
    set_default_annotator,
)


ensembl_grch38 = cached_release(81)


# ====================================================================
# Registry
# ====================================================================


def test_dna_annotator_is_registered():
    assert registered_annotators() == ("dna",)
    assert get_annotator("dna").__class__ is DNAEffectAnnotator


def test_default_annotator_matches_active_configuration(request):
    configured = request.config.getoption("--annotator") or "dna"
    default = get_default_annotator()
    assert default is get_annotator(configured)


def test_register_and_retrieve_custom_annotator():
    class CustomAnnotator:
        name = "test_custom"
        supports = frozenset({"snv"})
        def annotate_on_transcript(self, variant, transcript):
            return None
    register_annotator(CustomAnnotator())
    try:
        assert get_annotator("test_custom").__class__ is CustomAnnotator
    finally:
        # Clean up so we don't leak state into other tests.
        from varcode.annotators.registry import _REGISTRY
        _REGISTRY.pop("test_custom", None)


def test_register_rejects_nameless_annotators():
    class Unnamed:
        supports = frozenset()
        def annotate_on_transcript(self, variant, transcript):
            return None
    with pytest.raises(ValueError):
        register_annotator(Unnamed())


def test_set_default_annotator_swaps_registry_default():
    prior_default = get_default_annotator().name
    class Swap:
        name = "test_swap_default"
        supports = frozenset({"snv"})
        def annotate_on_transcript(self, variant, transcript):
            return None
    register_annotator(Swap())
    try:
        set_default_annotator("test_swap_default")
        assert get_default_annotator().__class__ is Swap
    finally:
        set_default_annotator(prior_default)
        from varcode.annotators.registry import _REGISTRY
        _REGISTRY.pop("test_swap_default", None)


def test_set_default_annotator_rejects_unknown_name():
    with pytest.raises(KeyError):
        set_default_annotator("nonexistent_annotator")


# ====================================================================
# DNAEffectAnnotator end-to-end
# ====================================================================


def test_dna_annotator_matches_effect_on_transcript():
    variant = Variant("7", 117531115, "G", "A", ensembl_grch38)
    transcript = ensembl_grch38.transcript_by_id("ENST00000003084")
    direct = variant.effect_on_transcript(transcript, annotator="dna")
    annotated = DNAEffectAnnotator().annotate_on_transcript(variant, transcript)
    assert type(annotated) is type(direct)
    assert direct.short_description == annotated.short_description
    assert direct.candidates


# ====================================================================
# Package-level exports
# ====================================================================


def test_annotator_types_exported_at_package_level():
    assert varcode.EffectAnnotator is EffectAnnotator
    assert varcode.DNAEffectAnnotator is DNAEffectAnnotator
    # Registry functions too
    assert varcode.get_annotator is get_annotator
    assert varcode.get_default_annotator is get_default_annotator
    assert varcode.register_annotator is register_annotator
    assert varcode.set_default_annotator is set_default_annotator


# ====================================================================
# annotator= kwarg on Variant.effects() and VariantCollection.effects()
# ====================================================================


def test_variant_effects_default_uses_dna():
    variant = Variant("7", 117531115, "G", "A", ensembl_grch38)
    default_effects = variant.effects()
    explicit_dna = variant.effects(annotator="dna")
    assert [type(e).__name__ for e in default_effects] == \
           [type(e).__name__ for e in explicit_dna]


def test_variant_effects_accepts_annotator_name_string():
    variant = Variant("7", 117531115, "G", "A", ensembl_grch38)
    effects = variant.effects(annotator="dna")
    assert len(effects) > 0


def test_variant_effects_accepts_annotator_instance():
    variant = Variant("7", 117531115, "G", "A", ensembl_grch38)
    effects = variant.effects(annotator=DNAEffectAnnotator())
    assert len(effects) > 0


def test_variant_effects_rejects_unknown_annotator_name():
    variant = Variant("7", 117531115, "G", "A", ensembl_grch38)
    with pytest.raises(KeyError) as exc_info:
        variant.effects(annotator="nonexistent_annotator")
    # Error message lists known annotators so the caller can fix the typo.
    assert "dna" in str(exc_info.value)


def test_variant_collection_effects_accepts_annotator():
    from varcode import VariantCollection
    vc = VariantCollection([
        Variant("7", 117531115, "G", "A", ensembl_grch38),
        Variant("7", 117531114, "G", "T", ensembl_grch38),
    ])
    default_effects = vc.effects()
    with_annotator = vc.effects(annotator="dna")
    assert len(default_effects) == len(with_annotator)


def test_variant_collection_effects_preserves_annotator_provenance():
    from varcode import VariantCollection

    vc = VariantCollection([
        Variant("7", 117531115, "G", "A", ensembl_grch38),
    ])

    effects = vc.effects(annotator="dna")
    assert effects.annotator == "dna"
    assert effects.annotator_version is not None
    assert effects.annotated_at is not None


# ====================================================================
# use_annotator context manager
# ====================================================================


def test_use_annotator_swaps_default_within_scope():
    from varcode import use_annotator
    class Scoped:
        name = "test_scoped"
        supports = frozenset({"snv"})
        def annotate_on_transcript(self, variant, transcript):
            return None
    scoped_instance = Scoped()
    prior_default = get_default_annotator()
    with use_annotator(scoped_instance):
        assert get_default_annotator() is scoped_instance
    # On exit, default is restored to whatever it was before.
    assert get_default_annotator() is prior_default
    # And the scoped-instance registration is cleaned up.
    from varcode import registered_annotators
    assert "test_scoped" not in registered_annotators()


def test_use_annotator_with_registered_name_preserves_registration():
    from varcode import registered_annotators, register_annotator, use_annotator
    class Persisted:
        name = "test_persisted"
        supports = frozenset({"snv"})
        def annotate_on_transcript(self, variant, transcript):
            return None
    persisted = Persisted()
    register_annotator(persisted)
    prior_default = get_default_annotator()
    try:
        with use_annotator("test_persisted"):
            assert get_default_annotator() is persisted
        assert get_default_annotator() is prior_default
        # Registration persists after the context exit since it
        # wasn't created by the context manager.
        assert "test_persisted" in registered_annotators()
    finally:
        from varcode.annotators.registry import _REGISTRY
        _REGISTRY.pop("test_persisted", None)


def test_use_annotator_affects_variant_effects_default():
    from varcode import use_annotator
    variant = Variant("7", 117531115, "G", "A", ensembl_grch38)

    # Capture dna output inside the context via a wrapping annotator
    # that records the calls.
    calls = []
    class Recording:
        name = "test_recording"
        supports = frozenset({"snv", "indel", "mnv"})
        def annotate_on_transcript(self, variant, transcript):
            calls.append((variant, transcript))
            return DNAEffectAnnotator().annotate_on_transcript(
                variant, transcript)
    with use_annotator(Recording()):
        variant.effects()  # no annotator= kwarg → uses scoped default
    assert len(calls) > 0, (
        "Variant.effects() inside use_annotator(...) should have "
        "dispatched to the scoped annotator")


def test_use_annotator_rejects_instance_without_name():
    from varcode import use_annotator
    class Unnamed:
        supports = frozenset()
        def annotate_on_transcript(self, variant, transcript):
            return None
    with pytest.raises(ValueError):
        with use_annotator(Unnamed()):
            pass


def test_resolve_annotator_passes_through_instance():
    from varcode import resolve_annotator
    instance = DNAEffectAnnotator()
    assert resolve_annotator(instance) is instance


def test_resolve_annotator_resolves_none_to_default():
    from varcode import resolve_annotator
    resolved = resolve_annotator(None)
    assert resolved is get_default_annotator()


@pytest.mark.parametrize(
    ("variant", "expected_aa_ref", "expected_aa_alt", "expected_start", "expected_end"),
    [
        (Variant("chr1", 99772782, "A", "ATGA", "mm10"), "", "", 6, 6),
        (Variant("chr1", 99772782, "A", "ACCCTGA", "mm10"), "", "P", 6, 7),
    ],
)
def test_premature_stop_insertions_preserve_aa_offsets(
        variant,
        expected_aa_ref,
        expected_aa_alt,
        expected_start,
        expected_end):
    effect = variant.effects().top_priority_effect()

    assert type(effect).__name__ == "PrematureStop"
    assert effect.aa_ref == expected_aa_ref
    assert effect.aa_alt == expected_aa_alt
    assert (
        effect.aa_mutation_start_offset,
        effect.aa_mutation_end_offset,
    ) == (expected_start, expected_end)
