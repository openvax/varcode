"""Finite reviewed class registry and safe typed JSON codec for effect graphs (#674)."""

from __future__ import annotations

import builtins
from collections.abc import Mapping
import json
from types import SimpleNamespace

import pytest
from pyensembl import cached_release

from varcode import (
    EffectCandidate,
    EffectCollection,
    EffectReference,
    GermlineContext,
    StructuralVariant,
    Variant,
    VariantCollection,
    effect_collection_from_json,
    effect_collection_from_serializable_repr,
    effect_collection_to_json,
    effect_from_json,
    effect_from_serializable_repr,
    effect_serialization_classes,
    effect_to_json,
    predict_transcript_model_effect,
    register_annotator,
    registered_annotators,
    use_annotator,
)
from varcode.effects import (
    CrypticExonCandidate,
    GeneFusion,
    MutationEffect,
    StartLoss,
    StructuralVariantEffect,
    Substitution,
    TranslocationToIntergenic,
)
from varcode.effects.effect_classes import HaplotypeEffect
from varcode.mutant_transcript import AssembledAllele
from varcode.orf import ORFTranscriptView
from varcode.orf_serialization import (
    ReferenceGenomeSnapshot,
    ReferenceTranscriptSnapshot,
    TranscriptFeatureSnapshot,
)

from .test_extra_orfs import synthetic as synthetic_orf_transcript


def test_effect_serialization_classes_is_finite_readonly_allowlist():
    registry = effect_serialization_classes()
    assert isinstance(registry, Mapping)
    with pytest.raises(TypeError):
        registry[("evil.mod", "Evil")] = object  # type: ignore[index]

    assert len(registry) > 40
    for key, cls in registry.items():
        assert isinstance(key, tuple) and len(key) == 2
        assert isinstance(key[0], str) and isinstance(key[1], str)
        assert isinstance(cls, type)
        assert key[0] not in ("os", "subprocess", "sys", "importlib", "shutil")

    # Public classes
    assert registry[("varcode.effects.structural_serialization", "EffectReference")] is EffectReference
    assert registry[("varcode.mutant_transcript", "AssembledAllele")] is AssembledAllele
    assert registry[("varcode.orf", "ORFTranscriptView")] is ORFTranscriptView
    assert registry[("varcode.orf_serialization", "ReferenceGenomeSnapshot")] is ReferenceGenomeSnapshot
    assert registry[("varcode.orf_serialization", "TranscriptFeatureSnapshot")] is TranscriptFeatureSnapshot
    assert registry[("varcode.orf_serialization", "ReferenceTranscriptSnapshot")] is ReferenceTranscriptSnapshot
    assert registry[("varcode.effects.effect_collection", "EffectCollection")] is EffectCollection
    assert registry[("varcode.effects.coding_effects", "Substitution")] is Substitution
    assert registry[("varcode.effects.structural_effects", "GeneFusion")] is GeneFusion
    assert registry[("varcode.effects.structural_effects", "HaplotypeEffect")] is HaplotypeEffect
    from varcode.germline_phasing import PhasePartition
    assert registry[("varcode.germline_phasing", "PhasePartition")] is PhasePartition


def test_ordinary_and_splice_effect_round_trip():
    genome = cached_release(81)
    transcript = genome.transcript_by_id("ENST00000003084")

    dna_sub = Variant("7", 117531100, "T", "A", genome).effect_on_transcript(transcript)
    tm_sub = predict_transcript_model_effect(
        (Variant("7", 117531100, "T", "A", genome),), transcript
    )
    splice_effect = Variant("7", 117531115, "G", "A", genome).effect_on_transcript(
        transcript
    )
    assert any("exon_skip" in c.mechanisms for c in splice_effect.candidates)

    for original in (dna_sub, tm_sub, splice_effect):
        encoded = effect_to_json(original)
        restored_json = effect_from_json(encoded)
        restored_bytes = effect_from_json(encoded.encode("utf-8"))
        restored_repr = effect_from_serializable_repr(json.loads(encoded))
        for restored in (restored_json, restored_bytes, restored_repr):
            assert type(restored) is type(original)
            assert restored.short_description == original.short_description
            assert restored.to_dict() == original.to_dict()

    restored_tm = effect_from_json(effect_to_json(tm_sub))
    assert restored_tm.candidates[0].effect is restored_tm
    assert restored_tm.most_likely_candidate is restored_tm.candidates[0]

    restored_splice = effect_from_json(effect_to_json(splice_effect))
    assert len(restored_splice.candidates) == len(splice_effect.candidates)

    collection = EffectCollection(
        [dna_sub, tm_sub, splice_effect],
        annotator="dna",
        annotator_version="15.0.0",
        annotated_at="2026-11-19T00:00:00Z",
    )
    coll_json = effect_collection_to_json(collection)
    for restored_coll in (
        effect_collection_from_json(coll_json),
        effect_collection_from_json(coll_json.encode("utf-8")),
        effect_collection_from_serializable_repr(json.loads(coll_json)),
    ):
        assert len(restored_coll) == 3
        assert restored_coll.annotator == "dna"
        assert restored_coll.annotator_version == "15.0.0"
        assert [e.short_description for e in restored_coll] == [
            e.short_description for e in collection
        ]


def test_phased_and_germline_effect_graphs_round_trip():
    genome = cached_release(81)
    transcript = genome.transcript_by_id("ENST00000003084")

    # 1. Unphased germline + somatic splice/coding candidate graph
    somatic = Variant("7", 117531115, "G", "A", genome)
    germline = Variant("7", 117531100, "T", "A", genome)
    uncertain = predict_transcript_model_effect(
        (somatic,), transcript, germline_variants=(germline,)
    )
    restored_uncertain = effect_from_json(effect_to_json(uncertain))
    assert len(restored_uncertain.candidates) == len(uncertain.candidates) == 8
    assert restored_uncertain.candidates[0].effect is restored_uncertain
    assert restored_uncertain.to_dict() == uncertain.to_dict()

    # 2. Unknown germline phase attaches phase candidates directly
    start_pos = sorted(transcript.start_codon_positions)
    g_start = Variant("7", start_pos[0], "A", "C", genome)
    s_start = Variant("7", start_pos[1], "T", "C", genome)
    phase_set = s_start.effect_on_transcript(
        transcript,
        germline=GermlineContext.from_variants([g_start]),
    )
    assert isinstance(phase_set, StartLoss)
    restored_phase_set = effect_from_json(effect_to_json(phase_set))
    assert isinstance(restored_phase_set, StartLoss)
    assert len(restored_phase_set.candidates) == len(phase_set.candidates)
    assert all(isinstance(c.effect, StartLoss) for c in restored_phase_set.candidates)

    # 3. Cis phased joint haplotype effect with Variant-keyed metadata and explicit HaplotypeEffect
    v1 = Variant("7", 117531100, "T", "A", genome)
    v2 = Variant("7", 117531101, "T", "G", genome)
    cis_resolver = SimpleNamespace(in_cis=lambda *args, **kwargs: True)
    phased_effects = VariantCollection([v1, v2]).effects(phase_resolver=cis_resolver)
    joint_effects = [e for e in phased_effects if len(getattr(e, "variants", ())) == 2]
    assert joint_effects
    restored_phased = effect_collection_from_json(effect_collection_to_json(phased_effects))
    restored_joint = [e for e in restored_phased if len(getattr(e, "variants", ())) == 2]
    assert len(restored_joint) == len(joint_effects)
    assert restored_joint[0].short_description == joint_effects[0].short_description
    assert tuple(restored_joint[0].variants) == tuple(joint_effects[0].variants)
    assert restored_joint[0].mutant_protein_sequence == joint_effects[0].mutant_protein_sequence

    hap = HaplotypeEffect(
        variants=(v1, v2),
        transcript=transcript,
        mutant_transcript=joint_effects[0].mutant_transcript,
        phase_source="test",
    )
    restored_hap = effect_from_json(effect_to_json(hap))
    assert isinstance(restored_hap, HaplotypeEffect)
    assert tuple(restored_hap.variants) == (v1, v2)
    assert restored_hap.short_description == hap.short_description


def test_structural_and_extra_orf_effect_graphs_round_trip():
    genome = cached_release(81)
    transcript = genome.transcript_by_id("ENST00000003084")
    partner = genome.transcript_by_id("ENST00000357654")

    # Assembled DEL carrying AssembledAllele segment
    exon = transcript.exons[4]
    sv_del = StructuralVariant(
        "7",
        exon.start + 10,
        "DEL",
        end=exon.end - 10,
        genome=genome,
        alt_assembly="ATGAAATAG",
    )
    del_effect = sv_del.effect_on_transcript(transcript)
    restored_del = effect_from_json(effect_to_json(del_effect))
    assert restored_del.mutant_transcript == del_effect.mutant_transcript
    assert isinstance(
        restored_del.mutant_transcript.reference_segments[0].source,
        AssembledAllele,
    )

    # GeneFusion with self-linked candidate cycle + cryptic + splice candidates
    sv_bnd = StructuralVariant(
        "7",
        exon.end,
        "BND",
        genome=genome,
        mate_contig="17",
        mate_start=partner.exons[4].start,
    )
    from varcode.effects.structural_candidates import cryptic_exon_candidate

    fusion = GeneFusion(sv_bnd, transcript, partner)
    intergenic = TranslocationToIntergenic(sv_bnd, transcript)
    fusion.add_primary_effects((intergenic,))
    fusion.add_candidates((
        cryptic_exon_candidate(
            CrypticExonCandidate(sv_bnd, "7", 123, 145, donor_score=0.8, acceptor_score=0.9),
            base_evidence={"sv_type": "BND"},
        ),
        EffectCandidate(intergenic, "varcode_splice", {"reads": 2}),
        EffectCandidate(fusion, "RNA", {"witnesses": ["r1"]}),
    ))
    restored_fusion = effect_from_json(effect_to_json(fusion))
    assert isinstance(restored_fusion, GeneFusion)
    assert restored_fusion.candidates[0].effect is restored_fusion
    assert restored_fusion.candidates[-1].effect is restored_fusion
    assert restored_fusion.candidates[1].effect is restored_fusion.candidates[-2].effect

    # Extra-ORF effect graph (orf_effect_schema)
    orf_tx = synthetic_orf_transcript()
    orf_ref = orf_tx.record().bind(orf_tx)
    orf_var = orf_tx.variant(6, "A", "G")
    orf_effects = orf_var.effects(extra_orfs=[orf_ref])
    assert len(orf_effects.orf_annotations) == 1
    restored_orf_coll = effect_collection_from_json(effect_collection_to_json(orf_effects))
    assert len(restored_orf_coll.orf_annotations) == 1
    assert (
        restored_orf_coll.orf_annotations[0].to_dict()
        == orf_effects.orf_annotations[0].to_dict()
    )


def test_rejects_unreviewed_classes_functions_and_prevents_arbitrary_imports(
    monkeypatch, tmp_path
):
    # Warm the finite registry before spying on __import__.
    effect_serialization_classes()

    genome = cached_release(81)
    transcript = genome.transcript_by_id("ENST00000003084")
    effect = Variant("7", 117531100, "T", "A", genome).effect_on_transcript(transcript)
    valid_repr = json.loads(effect_to_json(effect))

    imported_modules: list[str] = []
    real_import = builtins.__import__

    def spy_import(name, globals=None, locals=None, fromlist=(), level=0):
        imported_modules.append(name)
        if name.startswith("untrusted_never_imported"):
            raise AssertionError(f"Decoder attempted dynamic import of {name!r}")
        return real_import(name, globals, locals, fromlist, level)

    monkeypatch.setattr(builtins, "__import__", spy_import)

    # 1. Unknown external module/class in __class__
    bad_class = {
        "__class__": {"__module__": "untrusted_never_imported.pkg", "__name__": "Exploit"},
        "payload": "boom",
    }
    with pytest.raises(ValueError, match="Unsupported class or function metadata"):
        effect_from_json(json.dumps(bad_class))
    with pytest.raises(ValueError, match="Unsupported class or function metadata"):
        effect_from_serializable_repr(bad_class)
    with pytest.raises(ValueError, match="Unsupported class or function metadata"):
        effect_collection_from_json(json.dumps(bad_class))

    # 2. Stdlib command execution classes / functions
    for mod_name, obj_name in [
        ("subprocess", "Popen"),
        ("os", "system"),
        ("builtins", "eval"),
    ]:
        payload = {"__class__": {"__module__": mod_name, "__name__": obj_name}}
        with pytest.raises(ValueError, match="Unsupported class or function metadata"):
            effect_from_json(json.dumps(payload))
        with pytest.raises(ValueError, match="Unsupported class or function metadata"):
            MutationEffect.from_json(json.dumps(payload))
        with pytest.raises(ValueError, match="Unsupported class or function metadata"):
            EffectCollection.from_json(json.dumps(payload))

    # 3. __function__ metadata and callable-in-__class__ rejected explicitly
    fn_payload = {"__function__": "system", "__module__": "os"}
    with pytest.raises(ValueError, match="Function metadata is not permitted"):
        effect_from_json(json.dumps(fn_payload))
    with pytest.raises(ValueError, match="Function metadata is not permitted"):
        effect_from_serializable_repr(fn_payload)
    callable_as_class = {
        "__class__": {
            "__module__": "varcode.effects.effect_collection",
            "__name__": "default_effect_sort_key",
        }
    }
    with pytest.raises(ValueError, match="Expected __class__ to be a reviewed class"):
        effect_from_json(json.dumps(callable_as_class))

    # 4. Standalone class metadata inside graph nodes[0][0]
    tampered_node = json.loads(json.dumps(valid_repr))
    tampered_node["nodes"]["__value__"][0]["__value__"][0] = {
        "__module__": "untrusted_never_imported.node",
        "__name__": "EvilEffect",
    }
    with pytest.raises(ValueError, match="Unsupported class or function metadata"):
        effect_from_json(json.dumps(tampered_node))

    # 5. Unreviewed class hidden inside __serialized_keys__
    tampered_keys = {
        "__serialized_keys__": [
            json.dumps(
                {
                    "__class__": {
                        "__module__": "untrusted_never_imported.keys",
                        "__name__": "KeyGadget",
                    }
                }
            )
        ],
        "__serialized_key_0__": "value",
    }
    with pytest.raises(ValueError, match="Unsupported class or function metadata"):
        effect_from_json(json.dumps(tampered_keys))

    assert not any(m.startswith("untrusted_never_imported") for m in imported_modules)

    # 6. EffectCollection.from_csv with tampered effect_json column also rejects
    start_loss = Variant(
        "7", min(transcript.start_codon_positions), "A", "G", genome
    ).effect_on_transcript(transcript)
    csv_path = tmp_path / "effects.csv"
    EffectCollection([start_loss]).to_csv(str(csv_path))
    csv_text = csv_path.read_text(encoding="utf-8")
    assert "effect_json" in csv_text
    csv_text = csv_text.replace(
        f'""__module__"": ""{type(start_loss).__module__}""',
        '""__module__"": ""untrusted_never_imported.csv""',
    )
    assert "untrusted_never_imported.csv" in csv_text
    csv_path.write_text(csv_text, encoding="utf-8")
    with pytest.raises(ValueError, match="Unsupported class or function metadata"):
        EffectCollection.from_csv(str(csv_path))


def test_root_type_validation_and_invalid_inputs():
    genome = cached_release(81)
    transcript = genome.transcript_by_id("ENST00000003084")
    effect = Variant("7", 117531100, "T", "A", genome).effect_on_transcript(transcript)
    collection = EffectCollection([effect])

    with pytest.raises(ValueError, match="Expected archive root to decode to MutationEffect"):
        effect_from_json(effect_collection_to_json(collection))
    with pytest.raises(ValueError, match="Expected archive root to decode to MutationEffect"):
        effect_from_serializable_repr(json.loads(effect_collection_to_json(collection)))

    with pytest.raises(ValueError, match="Expected archive root to decode to EffectCollection"):
        effect_collection_from_json(effect_to_json(effect))
    with pytest.raises(ValueError, match="Expected archive root to decode to EffectCollection"):
        effect_collection_from_serializable_repr(json.loads(effect_to_json(effect)))

    with pytest.raises(ValueError, match="Expected archive root to decode to GeneFusion"):
        GeneFusion.from_json(effect_to_json(effect))

    with pytest.raises(TypeError, match="Expected a MutationEffect"):
        effect_to_json(collection)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="Expected an EffectCollection"):
        effect_collection_to_json(effect)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="Expected JSON str or bytes"):
        effect_from_json(123)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="Expected JSON str or bytes"):
        effect_collection_from_json(123)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="Cannot convert"):
        effect_from_serializable_repr((1, 2, 3))


def test_registered_annotators_public_api():
    assert registered_annotators() == ("dna",)

    class CustomAnnotator:
        name = "custom_test_annotator"

        def annotate_on_transcript(self, variant, transcript):
            return NotImplemented

    with use_annotator(CustomAnnotator()):
        assert "custom_test_annotator" in registered_annotators()
    assert "custom_test_annotator" not in registered_annotators()

    persisted = register_annotator(CustomAnnotator())
    try:
        assert persisted.name in registered_annotators()
    finally:
        from varcode.annotators.registry import _REGISTRY

        _REGISTRY.pop("custom_test_annotator", None)
    assert "custom_test_annotator" not in registered_annotators()


def test_hypothesis_limit_unresolved_round_trips():
    import varcode
    from varcode.effects import Unresolved, effect_classes
    from varcode.germline_phasing import PhasePartition

    assert "HypothesisLimit" not in varcode.__all__
    assert "HypothesisLimit" not in varcode.effects.__all__
    assert "HypothesisLimit" not in effect_classes.__all__
    assert not hasattr(varcode, "HypothesisLimit")

    genome = cached_release(81)
    transcript = genome.transcript_by_id("ENST00000003084")
    somatic = Variant("7", 117531100, "T", "A", genome)
    germline = Variant("7", 117531101, "T", "C", genome)
    phase = PhasePartition(germline=(germline,))
    ref_effect = somatic.effect_on_transcript(transcript)

    current = Unresolved(
        somatic,
        transcript,
        mechanism="hypothesis_limit",
        reason="More than 1 alternative outcomes (1 unphased germline variants)",
        reference_effect=ref_effect,
        details={"max_hypotheses": 1, "phase": phase},
    )
    round_tripped = effect_from_json(effect_to_json(current))
    assert type(round_tripped) is Unresolved
    assert round_tripped == current
    assert round_tripped.details == {"max_hypotheses": 1, "phase": phase}


def test_pre_14_legacy_archive_aliases_are_rejected():
    """Varcode 14+ serialization allowlist exposes canonical class keys only (no pre-14 aliases)."""
    full_reg = effect_serialization_classes()
    graph_reg = effect_serialization_classes(effect_graph_only=True)

    for legacy_key in (
        ("varcode.germline", "PhasePartition"),
        ("varcode.germline", "PhaseHypothesis"),
        ("varcode.effects.effect_classes", "Substitution"),
        ("varcode.effects.effect_classes", "TranslocationToUnannotatedContig"),
        ("varcode.effects.effect_classes", "HypothesisLimit"),
        ("varcode.effects.base", "HypothesisLimit"),
        ("varcode.effect_hypotheses", "RealizedEffectCandidate"),
        ("varcode.effects.structural_serialization", "_EffectReference"),
        ("varcode.mutant_transcript", "_AssembledAllele"),
        ("varcode.effects.structural", "_AssembledAllele"),
        ("varcode.orf", "_ORFTranscript"),
        ("varcode.uorf", "UORFAnnotation"),
        ("varcode.orf_serialization", "_ReferenceGenome"),
        ("varcode.orf_serialization", "_Feature"),
        ("varcode.orf_serialization", "_ReferenceTranscript"),
    ):
        assert legacy_key not in full_reg
        assert legacy_key not in graph_reg

    genome = cached_release(81)
    transcript = genome.transcript_by_id("ENST00000003084")
    somatic = Variant("7", 117531100, "T", "A", genome)
    ref_effect = somatic.effect_on_transcript(transcript)
    legacy_payload = json.loads(effect_to_json(ref_effect))
    legacy_payload["nodes"]["__value__"][0]["__value__"][0] = {
        "__module__": "varcode.effects.effect_classes",
        "__name__": "Substitution",
    }
    with pytest.raises(ValueError, match="Unsupported class or function metadata"):
        effect_from_json(json.dumps(legacy_payload))


def test_serializable_2_escaped_dicts_and_strenum_roundtrip():
    """serializable 2.0 escaped plain dicts and StrEnum members round-trip safely through the allowlist."""
    from collections import OrderedDict
    from varcode import ProteinCompleteness

    genome = cached_release(81)
    transcript = genome.transcript_by_id("ENST00000003084")
    effect = Variant("7", 117531100, "T", "A", genome).effect_on_transcript(transcript)
    effect.candidate_evidence = {
        "completeness": ProteinCompleteness.START_TO_STOP,
        "meta_like": {"__name__": "int", "__module__": "builtins"},
        "class_like": {"__class__": "plain_label"},
        "ordered_meta": OrderedDict([("__name__", "system"), ("__module__", "os")]),
        "serialized_keys_like": {
            "__serialized_keys__": ["1"],
            "__serialized_keys__element_0": "a",
        },
    }

    encoded = effect_to_json(effect)
    restored = effect_from_json(encoded)
    restored_from_repr = effect_from_serializable_repr(json.loads(encoded))
    for decoded in (restored, restored_from_repr):
        assert decoded.candidate_evidence["completeness"] is ProteinCompleteness.START_TO_STOP
        assert decoded.candidate_evidence["meta_like"] == {
            "__name__": "int",
            "__module__": "builtins",
        }
        assert decoded.candidate_evidence["class_like"] == {"__class__": "plain_label"}
        assert decoded.candidate_evidence["ordered_meta"] == {
            "__name__": "system",
            "__module__": "os",
        }
        assert decoded.candidate_evidence["serialized_keys_like"] == {
            "__serialized_keys__": ["1"],
            "__serialized_keys__element_0": "a",
        }

    # Direct OrderedDict escaped wrapper preserves OrderedDict type in safe decoder.
    from serializable import to_serializable_repr
    from varcode.effects.structural_serialization import (
        _registry_bundle,
        _safe_from_serializable_repr_any,
    )

    od_payload = OrderedDict([("__name__", "system"), ("__module__", "os")])
    decoded_od = _safe_from_serializable_repr_any(
        to_serializable_repr(od_payload), *_registry_bundle()
    )
    assert decoded_od == od_payload
    assert type(decoded_od) is OrderedDict

    # Malformed escaped dict wrapper (duplicate keys) must fail loudly.
    bad_dict_wrapper = {
        "__class__": {"__module__": "builtins", "__name__": "dict"},
        "__value__": [["a", 1], ["a", 2]],
    }
    with pytest.raises(ValueError, match="same key"):
        effect_from_serializable_repr(bad_dict_wrapper)
