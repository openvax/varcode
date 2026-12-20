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

import json
import pytest

from varcode import (
    EffectCandidate,
    EffectCollection,
    EffectSummary,
    GermlineContext,
    MutantTranscript,
    StructuralVariant,
    Unresolved,
    Variant,
    summarize_effect,
)
from varcode.effects import Deletion, Intergenic, Silent, Substitution

from pyensembl import cached_release

ensembl_grch38 = cached_release(81)


@pytest.fixture(scope="module")
def cftr_transcript():
    return ensembl_grch38.transcript_by_id("ENST00000003084")


def test_plain_missense_summary_is_resolved_and_minimal(cftr_transcript):
    variant = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38)
    effect = variant.effect_on_transcript(cftr_transcript)

    # Backwards-compatible surface untouched
    assert effect.short_description == "p.L159M"
    assert "Substitution(" in str(effect)

    assert effect.uncertainty_axes == ()
    s = effect.summary()
    assert isinstance(s, EffectSummary)
    assert s.status == "resolved"
    assert s.search_status == "exhaustive"
    assert s.gene_name == "CFTR"
    assert s.transcript_id == "ENST00000003084"
    assert s.feature_context.label == "Exon 4"
    assert s.feature_context.so_consequence == "missense_variant"
    assert s.evidence.tier == "dna_deterministic"
    assert s.invariant is None
    assert len(s.outcomes) == 1
    assert s.outcomes[0].protein.length == 1480
    assert s.outcomes[0].protein.sequence_source == "dna_predicted"
    assert "[L→M]" in (s.outcomes[0].protein.junction_flank or "")

    assert s.format("compact") == "p.L159M"
    assert effect.format_summary("compact") == "p.L159M"
    assert "p.L159M" in s.format("oneline")
    assert "[DNA]" in s.format("oneline")
    detailed = s.format("detailed")
    assert "[RESOLVED]" in detailed
    assert "Exon 4" in detailed
    assert "varcode-effect-summary" in effect._repr_html_()
    d = json.loads(json.dumps(s.to_dict()))
    assert d["status"] == "resolved"
    assert "compact" not in d
    assert "oneline" not in d


def test_exonic_donor_minus_1_surfaces_splice_risk_on_silent(cftr_transcript):
    variant = Variant("7", 117_531_114, "G", "A", genome=ensembl_grch38)
    effect = variant.effect_on_transcript(cftr_transcript)

    # Simple short_description stays backwards-compatible
    assert isinstance(effect, Silent)
    assert effect.short_description == "p.K163="

    # Generalized summary immediately flags splicing uncertainty
    assert effect.uncertainty_axes == ("splicing",)
    s = effect.summary()
    assert s.status == "uncertain"
    assert s.feature_context.kind == "splice_site"
    assert s.feature_context.so_consequence == "synonymous_variant&splice_region_variant"
    assert "ENSE00000718611" in s.feature_context.label
    assert "exon 4" in s.feature_context.label
    assert "117530899–117531114" in s.feature_context.label
    assert "1-based inclusive" in s.feature_context.label

    assert s.reference is not None
    assert s.reference.conditional_on == "preserved_splicing"
    assert s.reference.in_sample_shortlist is True
    assert s.reference.short_description == "p.K163="

    assert s.outcomes[0].label == "p.K163="
    assert s.outcomes[0].mechanism_label == "preserved splicing"
    assert s.outcomes[1].label == "p.E92_K163del"
    assert s.outcomes[1].protein.length == 1408
    assert s.outcomes[1].protein.length_delta == -72
    assert "ENSE00000718611" in s.outcomes[1].mechanism_label
    assert s.evidence.tier == "dna_heuristic"

    compact = s.format("compact")
    assert "p.K163=" in compact
    assert "splice?" in compact
    assert "skip ex4" in compact
    assert "-72aa" in compact

    oneline = s.format("oneline")
    assert "if spliced" in oneline
    assert "skip ex4" in oneline


def test_intronic_donor_plus_3_explains_splice_risk(cftr_transcript):
    variant = Variant("7", 117_531_117, "A", "C", genome=ensembl_grch38)
    effect = variant.effect_on_transcript(cftr_transcript)

    assert effect.short_description == "intronic"
    assert effect.uncertainty_axes == ("splicing",)

    s = effect.summary()
    assert s.status == "uncertain"
    assert s.feature_context.so_consequence == "intron_variant&splice_region_variant"
    compact = s.format("compact")
    assert compact.startswith("intronic")
    assert "splice?" in compact
    assert "skip ex4" in compact


def test_canonical_donor_plus_1_keeps_reference_visible_and_explains_unavailable(cftr_transcript):
    variant = Variant("7", 117_531_115, "G", "A", genome=ensembl_grch38)
    effect = variant.effect_on_transcript(cftr_transcript)

    assert isinstance(effect, Deletion)
    s = effect.summary(max_outcomes=3)
    assert s.status == "uncertain"
    assert s.uncertainty_axes == ("splicing",)
    assert s.feature_context.so_consequence == "splice_donor_variant"
    assert "Donor +1 after ENSE00000718611" in s.feature_context.label

    # Preserved splicing is #4 (outside top-3 shortlist) yet stays anchored in Reference!
    assert s.total_outcomes == 4
    assert s.omitted_outcomes == 1
    assert s.reference is not None
    assert s.reference.effect_type == "Intronic"
    assert s.reference.conditional_on == "preserved_splicing"
    assert s.reference.in_sample_shortlist is False
    assert "not in top shortlist" in s.reference.format_line()

    # #1 uses range notation (no 72-letter AA wall), #2/#3 explain why protein is unavailable
    assert s.outcomes[0].label == "p.E92_K163del"
    assert s.outcomes[0].protein.length == 1408
    assert s.outcomes[0].protein.length_delta == -72
    assert s.outcomes[0].novel_junctions == (("7", 117509143, 117534275, "+"),)
    assert s.outcomes[1].protein.length is None
    assert s.outcomes[1].protein.unavailable_reason == "needs intron sequence"
    assert s.outcomes[2].protein.length is None
    assert s.outcomes[2].protein.unavailable_reason == "needs genomic sequence"

    compact = s.format("compact")
    assert "donor+1" in compact
    assert "skip ex4 (-72aa)" in compact
    assert "EVTKAVQPL" not in compact  # never dumps raw 72-aa sequence

    html_out = effect._repr_html_()
    assert "ENSE00000718611" in html_out
    assert "p.E92_K163del" in html_out
    assert "needs intron sequence" in html_out


def test_unphased_same_codon_germline_shows_tie_and_invariant(cftr_transcript):
    somatic = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38)
    germline = Variant("7", 117_531_101, "T", "C", genome=ensembl_grch38)
    ctx = GermlineContext.from_variants([germline], reference_name="GRCh38")
    effect = somatic.effect_on_transcript(cftr_transcript, germline=ctx)

    assert effect.uncertainty_axes == ("phasing",)
    s = effect.summary()
    assert s.status == "uncertain"
    assert len(s.outcomes) == 2
    assert s.outcomes[0].rank == 1 and s.outcomes[0].tied is True
    assert s.outcomes[1].rank == 1 and s.outcomes[1].tied is True
    assert s.outcomes[0].rank_label == "#1="
    assert s.outcomes[1].rank_label == "#1="
    assert {o.label for o in s.outcomes} == {"p.L159M", "p.S159T"}

    assert s.invariant is not None
    assert s.invariant.kind == "same_position_missense"
    assert "159" in s.invariant.description

    compact = s.format("compact")
    assert "p.L159M | p.S159T" in compact
    assert "phase?" in compact
    assert "DNA unphased" in s.format("oneline")


def test_known_phase_resolves_to_dna_phased(cftr_transcript):
    class ForceCis:
        source = "demo"

        def in_cis(self, v1, v2, transcript=None):
            return True

    somatic = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38)
    germline = Variant("7", 117_531_101, "T", "C", genome=ensembl_grch38)
    ctx = GermlineContext.from_variants([germline], reference_name="GRCh38")
    effect = somatic.effect_on_transcript(
        cftr_transcript, germline=ctx, phase_resolver=ForceCis()
    )

    assert effect.uncertainty_axes == ()
    s = effect.summary()
    assert s.status == "resolved"
    assert s.evidence.tier == "dna_phased"
    assert s.format("compact") == "p.S159T"


def test_rna_unphased_vs_allele_linked_and_coexpression(cftr_transcript):
    variant = Variant("7", 117_531_115, "G", "A", genome=ensembl_grch38)
    base = variant.effect_on_transcript(cftr_transcript)
    skip_eff = base.candidates[0].effect
    norm_eff = base.candidates[-1].effect

    # Unphased sample RNA junction (not allele-linked)
    unphased_cand = EffectCandidate(
        effect=skip_eff,
        source="isovar",
        evidence={"rna_support": ({
            "source": "isovar", "sample_id": "S1", "read_count": 12,
            "observed_junctions": skip_eff.mutant_transcript.novel_junctions,
        },)},
        mechanisms=("exon_skip",),
        uncertainty=("splicing",),
    )
    eff_unphased = Deletion(
        variant, cftr_transcript,
        skip_eff.aa_mutation_start_offset, skip_eff.aa_ref,
    )
    eff_unphased.mutant_transcript = skip_eff.mutant_transcript
    eff_unphased.candidates = (unphased_cand, base.candidates[-1])

    s_unphased = eff_unphased.summary()
    assert s_unphased.evidence.tier == "rna_junction_unphased"
    assert s_unphased.evidence.rna_junction_observed is True
    assert s_unphased.evidence.rna_allele_linked is False
    assert s_unphased.outcomes[0].protein.sequence_source == "rna_translated"
    assert "RNA junction" in s_unphased.format("compact")

    # Allele-linked RNA + co-expressed normal isoform
    linked_cand = EffectCandidate(
        effect=skip_eff,
        source="isovar",
        evidence={
            "rna_support": (
                {"source": "isovar", "sample_id": "S1", "allele_linked": True, "haplotype": "A"},
            )
        },
        mechanisms=("exon_skip",),
        uncertainty=("splicing",),
    )
    coex_normal = EffectCandidate(
        effect=norm_eff,
        source="isovar",
        evidence={"rna_support": ({"source": "isovar", "sample_id": "S1"},)},
        mechanisms=("normal",),
        uncertainty=("splicing",),
    )
    eff_linked = Deletion(
        variant, cftr_transcript,
        skip_eff.aa_mutation_start_offset, skip_eff.aa_ref,
    )
    eff_linked.mutant_transcript = skip_eff.mutant_transcript
    eff_linked.candidates = (linked_cand, coex_normal)

    s_linked = eff_linked.summary()
    assert s_linked.evidence.tier == "rna_allele_linked"
    assert s_linked.evidence.rna_allele_linked is True
    assert s_linked.coexpressed_outcomes is True
    assert s_linked.evidence.sample_ids == ("S1",)
    assert "RNA-cis" in s_linked.format("compact")
    assert "co-expressed" in s_linked.format("oneline")


def test_equivalence_deduplication_and_validation(cftr_transcript):
    variant = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38)
    effect = variant.effect_on_transcript(cftr_transcript)

    # Duplicate protein across two synthetic candidates collapses under equivalence="protein"
    c1 = EffectCandidate(effect=effect, source="varcode.dna", mechanisms=("normal",), phase=((variant, "trans"),))
    c2 = EffectCandidate(effect=effect, source="varcode.dna", mechanisms=("normal",), phase=((variant, "cis"),))
    clone = Substitution(
        variant, cftr_transcript,
        effect.aa_mutation_start_offset, effect.aa_ref, effect.aa_alt,
    )
    clone.mutant_transcript = MutantTranscript.from_sequence(
        cftr_transcript.sequence,
        reference_transcript=cftr_transcript,
        mutant_protein_sequence=effect.mutant_protein_sequence,
    )
    clone.candidates = (c1, c2)

    assert summarize_effect(clone, equivalence="effect").total_outcomes == 2
    assert summarize_effect(clone, equivalence="protein").total_outcomes == 1

    with pytest.raises(ValueError, match="max_outcomes"):
        effect.summary(max_outcomes=0)
    with pytest.raises(ValueError, match="equivalence"):
        effect.summary(equivalence="invalid")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="style"):
        effect.format_summary("invalid")  # type: ignore[arg-type]


def test_reverse_strand_splice_site_context():
    # TP53 is on reverse strand (chr17, -) in GRCh38 Ensembl 81
    tp53_tx = ensembl_grch38.transcript_by_id("ENST00000269305")
    assert tp53_tx.on_backward_strand
    ex2 = tp53_tx.exons[1]
    # On '-' strand, donor is at ex.start - 1 (+1 intronic downstream of exon 2)
    donor_pos = ex2.start - 1
    variant = Variant(tp53_tx.contig, donor_pos, "C", "T", genome=ensembl_grch38)
    effect = variant.effect_on_transcript(tp53_tx)

    s = effect.summary()
    assert "splicing" in s.uncertainty_axes
    assert s.feature_context.kind == "splice_site"
    assert s.feature_context.details["side"] == "donor"
    assert s.feature_context.details["offset_bp"] == 1
    assert s.feature_context.details["exon_strand"] == "-"
    assert "Donor +1" in s.feature_context.label


def test_complex_variant_uses_plain_language_and_preserves_source_type(cftr_transcript):
    pos = cftr_transcript.exons[4].start + 15
    call = StructuralVariant("7", pos, "CPX", end=pos + 6, genome=ensembl_grch38)
    effect = call.effect_on_transcript(cftr_transcript)
    assert call.short_description == f"Complex variant at 7:{pos}-{pos + 6}"
    assert str(call) == f"{call.short_description} (GRCh38)"
    assert call.sv_type == "CPX"
    assert effect.mechanism == "complex_structural_variant"
    assert effect.summary().feature_context.details["sv_type"] == "CPX"
    assert effect.summary().feature_context.label == "Complex variant"
    archived = "The CPX record leaves allele structure unresolved"
    earlier = Unresolved(call, cftr_transcript, effect.mechanism, reason=archived)
    for candidate in (effect, earlier):
        summary = candidate.summary()
        for text in (summary.format("compact"), summary.format("oneline"),
                     summary.format("detailed"), candidate._repr_html_()):
            assert "CPX" not in text
            assert "Allele structure unknown" in text
    assert earlier.reason == archived


def test_special_effects_sv_intergenic_and_unresolved(cftr_transcript):
    # Canonical splice donor with multiple candidates
    v_splice = Variant("7", 117_531_114, "G", "A", genome=ensembl_grch38)
    splice_eff = v_splice.effect_on_transcript(cftr_transcript)
    s_splice = splice_eff.summary()
    assert "splicing" in s_splice.uncertainty_axes
    assert s_splice.status == "uncertain"

    # Structural variant
    sv = StructuralVariant(
        contig="7",
        start=cftr_transcript.start + 100,
        end=cftr_transcript.start + 5_000,
        sv_type="DEL",
        genome=ensembl_grch38,
    )
    sv_eff = sv.effect_on_transcript(cftr_transcript)
    s_sv = sv_eff.summary()
    assert s_sv.feature_context.short_label
    assert s_sv.format("compact")
    assert "varcode-effect-summary" in sv_eff._repr_html_()

    # Intergenic
    inter = Intergenic(Variant("7", 1, "A", "G", genome=ensembl_grch38))
    s_inter = inter.summary()
    assert s_inter.status == "resolved"
    assert s_inter.format("compact") == "intergenic"

    # Unresolved with HTML-unsafe reason is safely escaped
    ref_eff = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38).effect_on_transcript(
        cftr_transcript
    )
    unres = Unresolved(
        ref_eff.variant,
        cftr_transcript,
        mechanism="hypothesis_limit",
        reason="<script>alert(1)</script>",
        reference_effect=ref_eff,
    )
    s_unres = unres.summary()
    assert s_unres.status == "unresolved"
    assert s_unres.search_status == "capped"
    assert "capped" in s_unres.uncertainty_axes
    assert s_unres.reference is not None
    assert s_unres.reference.short_description == "p.L159M"
    html_out = unres._repr_html_()
    assert "<script>" not in html_out
    assert "&lt;script&gt;" in html_out


def test_effect_collection_summary_uncertainty_filter_and_dataframe(cftr_transcript):
    v_missense = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38)
    v_exonic_splice = Variant("7", 117_531_114, "G", "A", genome=ensembl_grch38)
    v_donor = Variant("7", 117_531_115, "G", "A", genome=ensembl_grch38)
    germline = Variant("7", 117_531_101, "T", "C", genome=ensembl_grch38)
    ctx = GermlineContext.from_variants([germline], reference_name="GRCh38")

    e_plain = v_missense.effect_on_transcript(cftr_transcript)
    e_phased = v_missense.effect_on_transcript(cftr_transcript, germline=ctx)
    e_ex_splice = v_exonic_splice.effect_on_transcript(cftr_transcript)
    e_donor = v_donor.effect_on_transcript(cftr_transcript)

    ec = EffectCollection([e_plain, e_phased, e_ex_splice, e_donor])

    # Uncertainty filters
    assert len(ec.with_uncertainty()) == 3
    assert len(ec.with_uncertainty("splicing")) == 2
    assert len(ec.with_uncertainty("phasing")) == 1
    assert len(ec.with_uncertainty("structural")) == 0

    # Summary & HTML views
    table = ec.summary()
    assert "EffectCollection (4 effects" in table
    assert "p.K163= [splice?: skip ex4 (-72aa)]" in table
    assert "p.L159M | p.S159T [phase?]" in table
    assert "varcode-effect-collection" in ec._repr_html_()

    # Empty collection renders cleanly
    empty = EffectCollection([])
    assert empty.summary() == "EffectCollection (0 effects)"
    assert "Empty EffectCollection" in empty._repr_html_()

    # Default to_dataframe() preserves existing schema; include_summary=True opts in
    df_default = ec.to_dataframe()
    assert "effect_compact" not in df_default.columns
    assert "uncertainty" not in df_default.columns

    df_summary = ec.to_dataframe(include_summary=True)
    for col in (
        "effect_compact",
        "uncertainty",
        "feature_context",
        "n_alternatives",
        "evidence_tier",
        "so_consequence",
    ):
        assert col in df_summary.columns
    assert list(df_default.columns) == list(df_summary.columns[: len(df_default.columns)])
    assert any("splice?" in val for val in df_summary["effect_compact"])
    assert any(val == "synonymous_variant&splice_region_variant" for val in df_summary["so_consequence"])
