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

"""Regression tests for openvax/varcode#802, #803, #804, and #805."""

from types import SimpleNamespace

import pytest
from pyensembl import cached_release

from varcode import (
    EffectCandidate,
    ExonRef,
    GermlineContext,
    MutantTranscript,
    Variant,
    summarize_effect,
)
from varcode.effects import Deletion, Substitution
from varcode.summary import (
    builder as summary_builder,
    context as summary_context,
    html as summary_html,
    models as summary_models,
    text as summary_text,
)

ensembl_grch38 = cached_release(81)


@pytest.fixture(scope="module")
def cftr_transcript():
    return ensembl_grch38.transcript_by_id("ENST00000003084")


# ---------------------------------------------------------------------------
# #802: No source string-sniffing; no false rna_junction_observed; haplotype="ref" != mutant
# ---------------------------------------------------------------------------


def test_802_source_substring_does_not_fabricate_rna_or_junction(cftr_transcript):
    variant = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38)
    base = variant.effect_on_transcript(cftr_transcript)

    # Non-RNA source whose name happens to contain "transcript" or "isovar"
    cand = EffectCandidate(
        effect=base,
        source="custom_transcript_model_v2",
        evidence={},
        mechanisms=("normal",),
    )
    eff = Substitution(
        variant, cftr_transcript,
        base.aa_mutation_start_offset, base.aa_ref, base.aa_alt,
    )
    eff.candidates = (cand,)

    s = eff.summary()
    assert s.evidence.tier == "dna_deterministic"
    assert s.evidence.rna_junction_observed is False
    assert s.evidence.rna_allele_linked is False


def test_802_exonic_rna_without_junction_does_not_set_rna_junction_observed(cftr_transcript):
    variant = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38)
    base = variant.effect_on_transcript(cftr_transcript)

    cand = EffectCandidate(
        effect=base,
        source="isovar",
        evidence={"rna_support": ({"source": "isovar", "sample_id": "S1", "read_count": 10},)},
        mechanisms=("normal",),
    )
    eff = Substitution(
        variant, cftr_transcript,
        base.aa_mutation_start_offset, base.aa_ref, base.aa_alt,
    )
    eff.candidates = (cand,)

    s = eff.summary()
    assert s.evidence.tier == "rna_junction_unphased"
    assert s.evidence.rna_junction_observed is False
    assert s.evidence.short_tag == "RNA"


@pytest.mark.parametrize("bad_hap", ["ref", "wt", "wildtype", "reference", "normal", "unknown", "", "HP1", "A"])
def test_802_non_mutant_haplotype_never_treated_as_allele_linked(cftr_transcript, bad_hap):
    variant = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38)
    base = variant.effect_on_transcript(cftr_transcript)

    cand = EffectCandidate(
        effect=base,
        source="isovar",
        evidence={
            "rna_support": (
                {"source": "isovar", "sample_id": "S1", "haplotype": bad_hap},
            )
        },
        mechanisms=("normal",),
    )
    eff = Substitution(
        variant, cftr_transcript,
        base.aa_mutation_start_offset, base.aa_ref, base.aa_alt,
    )
    eff.candidates = (cand,)

    s = eff.summary()
    assert s.evidence.rna_allele_linked is False
    assert s.evidence.tier == "rna_junction_unphased"
    assert summary_builder.is_mutant_allele_linked_record({"haplotype": bad_hap}) is False
    assert summary_builder.is_mutant_allele_linked_record(
        {"haplotype": "A", "allele_linked": False}
    ) is False
    assert summary_builder.is_mutant_allele_linked_record(
        {"haplotype": "A", "allele": "ref"}
    ) is False


def test_generic_rna_support_does_not_confirm_a_dna_predicted_junction(cftr_transcript):
    variant = Variant("7", 117_531_115, "G", "A", genome=ensembl_grch38)
    base = variant.effect_on_transcript(cftr_transcript)
    skip = base.candidates[0].effect
    assert skip.mutant_transcript.novel_junctions
    base.candidates = (EffectCandidate(
        effect=skip,
        source="varcode.dna",
        evidence={"rna_support": {"read_count": 12}, "allele_linked": True},
    ),)
    evidence = base.summary().evidence
    assert evidence.ranking_basis == "rna_support"
    assert not evidence.rna_junction_observed
    assert not evidence.rna_allele_linked


@pytest.mark.parametrize(("record", "expected"), [
    ({"allele_linked": True, "haplotype": "ref"}, False),
    ({"allele_linked": False, "haplotype": "mutant"}, False),
    ({"haplotype": "HP1", "allele": "alt"}, True),
    ({"haplotype": "HP1", "allele_linked": True}, True),
])
def test_explicit_rna_allele_assignment(record, expected):
    assert summary_builder.is_mutant_allele_linked_record(record) is expected


# ---------------------------------------------------------------------------
# #803: Non-exhaustive invariants & baseline/evidence preservation in equivalence="protein"
# ---------------------------------------------------------------------------


def test_803_non_exhaustive_search_never_emits_universal_invariant(cftr_transcript):
    somatic = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38)
    germline = Variant("7", 117_531_101, "T", "C", genome=ensembl_grch38)
    ctx = GermlineContext.from_variants([germline], reference_name="GRCh38")
    base = somatic.effect_on_transcript(cftr_transcript, germline=ctx)

    # Exhaustive search -> universal invariant
    s_exh = base.summary()
    assert s_exh.invariant is not None
    assert s_exh.invariant.scope == "exhaustive"
    assert "across all compatible states" in s_exh.invariant.description

    # best_so_far and certified_top_k -> NO universal invariant
    for status in ("best_so_far", "certified_top_k", "capped"):
        clone = object.__new__(type(base))
        clone.__dict__.update(base.__dict__)
        setattr(clone, "search_status", status)
        assert clone.summary().invariant is None

    # certified_local -> explicitly qualified local_interacting scope (never universal!)
    local_clone = object.__new__(type(base))
    local_clone.__dict__.update(base.__dict__)
    setattr(local_clone, "search_status", "certified_local")
    s_loc = local_clone.summary()
    assert s_loc.invariant is not None
    assert s_loc.invariant.scope == "local_interacting"
    assert "locally interacting" in s_loc.invariant.description
    assert "across all compatible states" not in s_loc.invariant.description


def test_803_equivalence_protein_preserves_baseline_and_evidence_tier(cftr_transcript):
    variant = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38)
    base = variant.effect_on_transcript(cftr_transcript)
    mut_seq = base.mutant_protein_sequence
    ref_seq = cftr_transcript.protein_sequence
    assert mut_seq is not None and ref_seq is not None

    # Two effects with identical mutant_protein_sequence but DIFFERENT patient baselines
    e1 = Substitution(variant, cftr_transcript, base.aa_mutation_start_offset, "L", "M")
    e1.original_protein_sequence = ref_seq
    e1.mutant_protein_sequence = mut_seq

    e2 = Substitution(variant, cftr_transcript, base.aa_mutation_start_offset, "S", "M")
    e2.original_protein_sequence = "A" + ref_seq[1:]
    e2.mutant_protein_sequence = mut_seq

    wrapper = Substitution(variant, cftr_transcript, base.aa_mutation_start_offset, "L", "M")
    wrapper.candidates = (
        EffectCandidate(effect=e1, source="varcode.dna", mechanisms=("normal",)),
        EffectCandidate(effect=e2, source="varcode.dna", mechanisms=("normal",)),
    )
    assert summarize_effect(wrapper, equivalence="protein").total_outcomes == 2

    # Same baseline & mutant protein, but DIFFERENT evidence tiers (rna_allele_linked vs dna_heuristic)
    e3 = Substitution(variant, cftr_transcript, base.aa_mutation_start_offset, "L", "M")
    e3.original_protein_sequence = ref_seq
    e3.mutant_protein_sequence = mut_seq
    wrapper2 = Substitution(variant, cftr_transcript, base.aa_mutation_start_offset, "L", "M")
    wrapper2.candidates = (
        EffectCandidate(
            effect=e1,
            source="isovar",
            evidence={"rna_support": ({"source": "isovar", "allele_linked": True},)},
            mechanisms=("normal",),
        ),
        EffectCandidate(effect=e3, source="varcode.dna", mechanisms=("normal",)),
    )
    assert summarize_effect(wrapper2, equivalence="protein").total_outcomes == 2


# ---------------------------------------------------------------------------
# #804: Preserve contig spelling (no blind 'chr' prefix) & truthful genome labels
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("contig", ["KI270728.1", "HPV16", "MT", "7", "chr7"])
def test_804_contig_spelling_is_preserved_verbatim(contig):
    ex = ExonRef(contig=contig, start=100, end=200, strand="+", exon_id="EX1", ordinal=1)
    assert ex.interval_label.startswith("%s:100–200" % contig)
    fake_exon = SimpleNamespace(contig=contig, start=100, end=200, strand="+")
    assert summary_context.format_exon_interval(fake_exon) == (
        "%s:100–200 (+), 1-based inclusive" % contig
    )


def test_804_genome_label_reads_annotation_name_without_hardcoding_ensembl():
    gencode_genome = SimpleNamespace(
        reference_name="GRCh38",
        annotation_name="GENCODE",
        annotation_version="45",
        release=45,
    )
    refseq_genome = SimpleNamespace(
        reference_name="GRCh38",
        annotation_name="RefSeq",
        annotation_version="110",
    )
    custom_genome = SimpleNamespace(reference_name="HPV16_custom", release=1)

    for genome, expected in [
        (gencode_genome, "GRCh38 · GENCODE 45"),
        (refseq_genome, "GRCh38 · RefSeq 110"),
        (custom_genome, "HPV16_custom · release 1"),
    ]:
        fake_eff = SimpleNamespace(
            variant=SimpleNamespace(genome=genome),
            reference_transcript=None,
        )
        lbl = summary_context.genome_label(fake_eff)  # type: ignore[arg-type]
        assert lbl == expected
        assert "Ensembl" not in (lbl or "")


# ---------------------------------------------------------------------------
# #805: Modular varcode.summary package & decoupled MutationEffect inheritance
# ---------------------------------------------------------------------------


def test_805_summary_modules_are_decomposed_and_decoupled_from_base():
    import inspect
    from varcode import effect_summary
    from varcode.effects import base

    # MutationEffect does not inherit from varcode.effect_summary or HTML renderers
    for cls in base.MutationEffect.__mro__:
        assert cls.__module__ != "varcode.effect_summary"
        assert not cls.__module__.startswith("varcode.summary")

    # Facade and split submodules are small and focused
    assert len(inspect.getsource(effect_summary).splitlines()) < 100
    for mod in (summary_models, summary_text, summary_html):
        assert len(inspect.getsource(mod).splitlines()) < 450
    for mod in (summary_builder, summary_context):
        assert len(inspect.getsource(mod).splitlines()) < 750
