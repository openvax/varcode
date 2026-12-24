"""Keep the reader-facing examples executable, using their actual Markdown."""

from pathlib import Path
import ast
import re
import shutil

import pytest
from pyensembl import cached_release

import varcode
from varcode import EffectCandidate, StructuralVariant, Variant
from varcode.effects import Deletion


ROOT = Path(__file__).resolve().parents[1]


def _blocks(path, heading=None):
    text = (ROOT / path).read_text()
    if heading is not None:
        text = text.split(heading + "\n", 1)[1]
    return re.findall(r"```python\n(.*?)```", text, re.S)


def _run(blocks, namespace=None):
    namespace = {} if namespace is None else namespace
    for block in blocks:
        exec(compile(block, "documentation example", "exec"), namespace)
    return namespace


@pytest.fixture
def input_directory(tmp_path, monkeypatch):
    for fixture in (ROOT / "tests/data/documentation").glob("*.vcf"):
        shutil.copy(fixture, tmp_path / fixture.name)
    shutil.copy(tmp_path / "variants.vcf", tmp_path / "tumor.vcf")
    monkeypatch.chdir(tmp_path)
    return tmp_path


@pytest.mark.parametrize("path,count", [
    ("README.md", 2),
    ("docs/getting_started.md", 6),
    ("docs/index.md", 2),
    ("docs/effect_annotation.md", 4),
    ("docs/structural_variants.md", 1),
    ("docs/transforms.md", 1),
    ("docs/germline.md", 1),
    ("docs/phasing.md", 1),
])
def test_documentation_first_steps(path, count, input_directory):
    namespace = _run(_blocks(path)[:count])
    if path == "docs/transforms.md":
        assert len(namespace["paired"]) == len(namespace["normalized"]) == 1
    else:
        assert len(namespace["effects"]) > 0
    if path in ("README.md", "docs/getting_started.md", "docs/index.md"):
        assert namespace["protein"][158] == "M"
    if path == "docs/getting_started.md":
        assert (input_directory / "effects.csv").is_file()
        assert namespace["offset"] == 158
    if path == "docs/effect_annotation.md":
        assert len(namespace["cftr_effects"]) > 0
        assert [e.short_description for e in namespace["most_severe"].values()] == ["p.L159M"]
        assert all(e in namespace["effects"] for e in namespace["substitution_or_worse"])
    if path == "docs/structural_variants.md":
        assert namespace["variants"][0].is_structural
    if path == "docs/phasing.md":
        variants = namespace["phased_variants"]
        assert namespace["phaser"].in_cis(*variants) is True
        assert any(len(getattr(effect, "variants", ())) > 1
                   for effect in namespace["effects"])


def test_documentation_exon_contexts():
    _run(_blocks("docs/structural_variants.md", "## Locate a variant on a transcript")[:2])


def test_documentation_competing_starts():
    results = _run(_blocks("docs/created_orfs.md", "## Compare competing starts")[:1])
    assert (results["lead"], results["in_frame"]) == (449, 496)
    assert len(results["unavailable"]) == 2


def test_documentation_proposed_start():
    _run(_blocks("docs/created_orfs.md", "## Translate a proposed start")[:1])


def test_documentation_compare_transcript_products():
    _run(_blocks("docs/structural_variants.md", "## Compare transcript products")[:1])


def test_documentation_compare_dna():
    _run(_blocks("docs/structural_variants.md", "## Compare the DNA")[:2])


def test_documentation_internal_inversion():
    _run(_blocks("docs/structural_variants.md", "## Internal inversions and splice alternatives")[:1])


def test_documentation_sv_filtering(input_directory):
    path = "docs/structural_variants.md"
    namespace = _run(_blocks(path, "## Basic usage")[:1])
    _run(_blocks(path, "## Filtering by protein change")[:1], namespace)
    assert len(namespace["retained"]) > 0
    assert len(namespace["resolved_changes"]) > 0
    assert all(effect.modifies_protein_sequence is True
               for effect in namespace["resolved_changes"])


def test_documentation_germline_scenarios():
    namespace = _run(_blocks(
        "docs/phasing.md", "## Two variants in one codon")[:4])
    assert namespace["eff_cis"].short_description == "p.S159T"
    assert namespace["eff_trans"].short_description == "p.L159M"
    assert {c.effect.short_description for c in namespace["eff"].candidates} == {
        "p.S159T", "p.L159M"}

    namespace["effects"] = varcode.VariantCollection(
        [namespace["germline"]]).effects(germline=namespace["ctx"])
    _run(_blocks("docs/germline.md", "## Loss of heterozygosity (LOH)")[:1], namespace)
    assert any(getattr(effect, "is_germline_overlap", False) for effect in namespace["effects"])
    assert not any(getattr(effect, "is_loh", False) for effect in namespace["effects"])

    validation = _blocks("docs/germline.md", "## Cross-VCF build mismatch")[:1]
    namespace["somatic_variants"] = varcode.VariantCollection([namespace["somatic"]])
    namespace["germline_ctx"] = namespace["ctx"]
    _run(validation, namespace)
    namespace["germline_ctx"] = varcode.GermlineContext.from_variants(
        [namespace["germline"]], reference_name="GRCh37")
    with pytest.raises(varcode.GenomeBuildMismatchError):
        _run(validation, namespace)


def test_documentation_germline_with_vcf_phase(input_directory):
    namespace = _run(_blocks("docs/germline.md")[:1])
    _run(_blocks("docs/phasing.md", "## Phased VCF")[:1], namespace)
    namespace["rna"] = varcode.NullRNAEvidenceResolver()
    _run(_blocks("docs/phasing.md", "## Combining evidence")[:1], namespace)
    cftr = [effect for effect in namespace["effects"]
            if effect.transcript_id == "ENST00000003084"]
    assert len(cftr) == 1
    assert cftr[0].short_description == "p.S159T"


def test_documentation_fusion_protein_candidates(capsys):
    genome = cached_release(95)
    transcript = genome.transcript_by_id("ENST00000538197")
    variant = StructuralVariant(
        "4", 15012987, "BND", alt="N[4:2664478[",
        mate_contig="4", mate_start=2664478, genome=genome)
    namespace = {"effect": variant.effect_on_transcript(transcript)}
    _run(_blocks("docs/structural_variants.md", "## Fusion protein candidates")[:1], namespace)
    output = capsys.readouterr().out
    assert "ENST00000324666" in output
    assert "ENST00000637812" in output


def test_documentation_effect_families_keep_all_classes():
    from varcode.effects import effect_classes

    domain_files = (
        "varcode/effects/base.py",
        "varcode/effects/coding_effects.py",
        "varcode/effects/structural_effects.py",
    )
    classes: set[str] = set()
    for rel in domain_files:
        source = ast.parse((ROOT / rel).read_text())
        classes.update(node.name for node in source.body if isinstance(node, ast.ClassDef))
    assert set(effect_classes.__all__) == classes
    guide = (ROOT / "docs/effect_types.md").read_text()
    documented = re.findall(r"^::: varcode.effects.effect_classes\.(\w+)$", guide, re.M)
    assert set(documented) == classes
    assert len(documented) == len(classes)


@pytest.mark.parametrize("path,anchor,destination", [
    ("structural_variants.md", "alleles-coordinates-and-exports", "sv_reference.md"),
    ("germline.md", "concrete-example-same-codon-three-scenarios", "phasing.md"),
    ("germline.md", "known-deletion-haplotypes-in-rna-alignments", "phasing.md"),
    ("api.md", "varcode.Variant.effects", "api_variants.md"),
    ("api.md", "varcode.MutantTranscript", "api_rna.md"),
    ("api.md", "varcode.VCFPhaseResolver", "api_phasing.md"),
])
def test_documentation_topic_links_preserve_old_fragments(path, anchor, destination):
    guide = (ROOT / "docs" / path).read_text()
    row = next(line for line in guide.splitlines() if f'id="{anchor}"' in line)
    assert f"]({destination}" in row
    assert (ROOT / "docs" / destination).is_file()


def test_documentation_api_objects_have_one_heading():
    topics = list((ROOT / "docs").glob("api_*.md"))
    assert topics
    for topic in topics:
        text = topic.read_text()
        assert "::: varcode." in text
        assert not re.search(r"^### `varcode\.", text, re.M)


def test_documentation_orf_initiation_keeps_unresolved_alternatives():
    namespace = _run(_blocks("docs/uorf_annotations.md", "### Compare initiation across outcomes")[:1])
    outcomes = namespace["annotation"].outcomes
    assert namespace["deltas"] == [-34, None, None]
    assert [outcome.initiation_efficiency_delta for outcome in outcomes] == namespace["deltas"]
    assert all(isinstance(outcome.effect, varcode.Unresolved) for outcome in outcomes[1:])


def test_documentation_splice_accessors():
    namespace = _run(_blocks("docs/splice_variants.md"))
    assert isinstance(namespace["effect"], Deletion)
    assert namespace["normal_effects"]
    assert namespace["effect"].most_likely_candidate.effect is namespace["effect"]


def test_documentation_moved_sections_keep_incoming_links():
    guide = (ROOT / "docs/effect_annotation.md").read_text()
    destinations = {
        "splice-disrupting-variants": "splice_variants.md",
        "how-it-composes": "transcript_models.md",
        "annotator-selection": "experimental_annotators.md",
        "writing-an-annotator": "annotator_contract.md",
        "provenance": "csv.md#annotation-provenance",
    }
    for anchor, destination in destinations.items():
        # Old fragment URLs land beside a link to the relocated content.
        row = next(line for line in guide.splitlines() if f'id="{anchor}"' in line)
        assert f"]({destination})" in row
        assert (ROOT / "docs" / destination.split("#")[0]).is_file()


def test_documentation_custom_annotator_adapter():
    namespace = _run(_blocks("docs/annotator_contract.md")[:1])
    adapter = namespace["MyAnnotator"]
    variant = Variant("7", 117531100, "T", "A", genome=81)
    transcript = variant.genome.transcript_by_id("ENST00000003084")
    effect = variant.effect_on_transcript(transcript)
    supported = adapter(lambda variant, transcript: effect)
    unsupported = adapter(lambda variant, transcript: None)
    assert supported.annotate_on_transcript(variant, transcript) is effect
    assert unsupported.annotate_on_transcript(variant, transcript) is NotImplemented


@pytest.mark.parametrize("kind", ["point", "BND", "CNV"])
def test_documentation_experimental_result_access(kind):
    genome = cached_release(81)
    transcript = genome.transcript_by_id("ENST00000003084")
    if kind == "point":
        variant = Variant("7", 117531100, "T", "A", genome)
    elif kind == "BND":
        variant = StructuralVariant(
            "7", transcript.start + 50, "BND", alt="N]22:15500000]",
            mate_contig="22", mate_start=15500000, genome=genome)
    else:
        variant = StructuralVariant(
            "7", transcript.start + 50, "CNV", end=transcript.start + 100,
            genome=genome)
    namespace = dict(varcode=varcode, variant=variant, transcript=transcript,
                     germline_ctx=None, phaser=None, rna_evidence=None)
    advanced_blocks = _blocks("docs/experimental_annotators.md")
    assert "predict_transcript_model_effect" in advanced_blocks[0]
    assert "rna_resolver=" in advanced_blocks[1]
    assert "EffectCandidate" in advanced_blocks[2]
    _run(advanced_blocks[:3], namespace)
    _run(_blocks("docs/transcript_models.md"), namespace)
    candidates = getattr(namespace["effect"], "candidates", ())
    if kind == "point":
        assert candidates and all(isinstance(c, EffectCandidate) for c in candidates)
        assert namespace["protein"][158] == "M"
    elif kind == "BND":
        assert candidates and all(isinstance(c, EffectCandidate) for c in candidates)
    else:
        assert namespace["effect"].modifies_protein_sequence is None


def test_documented_effect_replay(input_directory):
    namespace = _run(_blocks("docs/effect_annotation.md", "## Save all input effects"))
    original, restored = namespace["original"], namespace["effects"]
    assert original.annotation_settings == restored.annotation_settings
    assert {e.orf.orf_id for e in restored if e.orf} == {"c17norep133", "c17riboseqorf123"}
