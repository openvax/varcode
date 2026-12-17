"""One structural implementation, without a second registered annotator."""

import importlib
import sys

import pytest
from pyensembl import cached_release

import varcode
from varcode import DNAEffectAnnotator, StructuralVariant, get_annotator
from varcode.effects import (
    StructuralVariantEffect,
    TranslocationToIntergenic,
)
from varcode.effects.structural import predict_structural_variant_effect


@pytest.fixture
def transcript():
    return cached_release(81).transcript_by_id("ENST00000003084")


def structural_variant(kind, assembly=None):
    kwargs = {}
    if kind == "BND":
        kwargs = dict(
            alt="N]22:15500000]", mate_contig="22", mate_start=15_500_000,
            mate_orientation="]]")
    return StructuralVariant(
        "7", 117_531_100, sv_type=kind, end=117_531_200,
        genome=cached_release(81), alt_assembly=assembly, **kwargs)


@pytest.mark.parametrize("kind, expected", [
    ("DEL", StructuralVariantEffect),
    ("DUP", StructuralVariantEffect),
    ("INV", StructuralVariantEffect),
    ("CNV", StructuralVariantEffect),
    ("INS", StructuralVariantEffect),
    ("BND", TranslocationToIntergenic),
])
@pytest.mark.parametrize("assembly", [None, "ATG" + "GCT" * 20 + "TAA"])
def test_structural_helpers_cover_all_sv_types(kind, expected, assembly, transcript, monkeypatch):
    monkeypatch.setitem(sys.modules, "varcode.annotators.structural_variant", None)
    variant = structural_variant(kind, assembly)
    direct = predict_structural_variant_effect(variant, transcript)
    assert isinstance(direct, expected)
    mt = direct.mutant_transcript
    if mt is None:
        assert kind in ("INS", "CNV") and assembly is None
        assert direct.modifies_protein_sequence is None
        return
    assert mt.annotator_name == "structural_variant"
    if assembly:
        if kind == "INS":
            assert len(mt.cdna_sequence) == len(transcript.sequence) + len(assembly)
            assert assembly in mt.cdna_sequence
            assert mt.mutant_protein_sequence is not None
        else:
            assert mt.cdna_sequence == assembly


@pytest.mark.parametrize(
    "name",
    [
        "StructuralVariantAnnotator",
        "UnsupportedVariantError",
        "FastEffectAnnotator",
        "ProteinDiffEffectAnnotator",
        "TranscriptModelEffectAnnotator",
    ],
)
def test_retired_public_apis_are_removed(name):
    from varcode import annotators
    from varcode.annotators import registry

    for module in (varcode, annotators, registry):
        assert not hasattr(module, name)
        assert name not in getattr(module, "__all__", ())


@pytest.mark.parametrize(
    "module_name",
    [
        "varcode.annotators.structural_variant",
        "varcode.annotators.fast",
        "varcode.annotators.protein_diff",
        "varcode.splice_outcomes",
        "varcode.splice_events",
        "varcode.prediction_refinement",
    ],
)
def test_retired_modules_are_removed(module_name):
    with pytest.raises(ModuleNotFoundError):
        importlib.import_module(module_name)


@pytest.mark.parametrize("resolve", [get_annotator, varcode.resolve_annotator])
@pytest.mark.parametrize("retired", ["structural_variant", "fast", "protein_diff", "transcript_model"])
def test_retired_registry_names_are_not_aliases(resolve, retired):
    with pytest.raises(KeyError, match=retired):
        resolve(retired)
    assert isinstance(get_annotator("dna"), DNAEffectAnnotator)
