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

"""Regression and integration tests for v14.2.0 phasing & RNA refinement consolidation."""

from __future__ import annotations

from dataclasses import replace
from types import SimpleNamespace

import pytest
from pyensembl import cached_release

from varcode import (
    EffectCandidate,
    EffectCollection,
    GermlineContext,
    MutantTranscript,
    RNAEvidence,
    Variant,
    VariantCollection,
    annotate_transcript_with_context,
    apply_rna_evidence_to_effects,
    effect_from_json,
    make_rna_outcome,
)
from varcode.effects import Deletion, Failure, Intergenic, PrematureStop, Silent, Substitution, Unresolved
from varcode.effects.codon_tables import STANDARD

ensembl_grch38 = cached_release(81)


@pytest.fixture(scope="module")
def cftr():
    return ensembl_grch38.transcript_by_id("ENST00000003084")


def _distant_coding_snvs(transcript, somatic_pos, count=5, min_aa_distance=80):
    """Build ``count`` distant nonsynonymous interior coding SNVs outside splice windows."""
    cds_start = min(transcript.start_codon_spliced_offsets)
    cds_end = max(transcript.stop_codon_spliced_offsets)
    seq = str(transcript.sequence)
    somatic_codon = (transcript.spliced_offset(somatic_pos) - cds_start) // 3
    variants = []
    seen_codons = {somatic_codon}

    for exon in transcript.exons:
        if exon.end - exon.start < 24:
            continue
        for gpos in range(exon.start + 10, exon.end - 10, 9):
            try:
                soff = transcript.spliced_offset(gpos)
            except (KeyError, ValueError):
                continue
            cds_off = soff - cds_start
            if cds_off < 12 or cds_off >= (cds_end - cds_start - 12):
                continue
            codon_idx = cds_off // 3
            if codon_idx in seen_codons or abs(codon_idx - somatic_codon) < min_aa_distance:
                continue
            ref_b = seq[soff].upper()
            if ref_b not in "ACGT":
                continue
            codon_base = cds_start + codon_idx * 3
            codon_str = seq[codon_base : codon_base + 3].upper()
            ref_aa = STANDARD.forward_table.get(codon_str)
            if ref_aa is None:
                continue
            alt_b = None
            for cand in "ACGT":
                if cand == ref_b:
                    continue
                trial = list(codon_str)
                trial[cds_off % 3] = cand
                mut_aa = STANDARD.forward_table.get("".join(trial))
                if mut_aa is not None and mut_aa != ref_aa:
                    alt_b = cand
                    break
            if alt_b is None:
                continue
            variants.append(Variant(transcript.contig, gpos, ref_b, alt_b, genome=ensembl_grch38))
            seen_codons.add(codon_idx)
            if len(variants) == count:
                return tuple(variants)
    raise AssertionError("Could not build distant coding SNVs")


class _MapPhaseResolver:
    def __init__(self, answers, phase_source="rna_long_read", observed=None):
        self._answers = dict(answers)
        self.phase_source = phase_source
        self._observed = dict(observed or {})

    def in_cis(self, v1, v2, transcript=None):
        if (v1, v2) in self._answers:
            return self._answers[(v1, v2)]
        if (v2, v1) in self._answers:
            return self._answers[(v2, v1)]
        return None

    def mutant_transcript(self, variant, transcript):
        return self._observed.get((variant, transcript.id))


# ---------------------------------------------------------------------------
# 1. DNA-local certified_local -> RNA long-range phasing upgrade
# ---------------------------------------------------------------------------


def test_refine_resolves_open_phase_blocks_progressively_to_exhaustive(cftr):
    """DNA-local certified_local effect upgrades seamlessly as RNA resolves open blocks."""
    somatic = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38)
    distant = _distant_coding_snvs(cftr, somatic.start, count=5)
    ctx = replace(
        GermlineContext.from_variants(distant, reference_name="GRCh38"),
        max_phase_hypotheses=16,
    )

    # 2^5 = 32 > 16 with 0 local germline variants -> certified_local with 5 open blocks.
    dna_effect = somatic.effect_on_transcript(cftr, germline=ctx)
    assert isinstance(dna_effect, Substitution)
    assert getattr(dna_effect, "search_status", None) == "certified_local"
    assert dna_effect.phase_summary.n_open_distant_blocks == 5
    base_protein = dna_effect.mutant_protein_sequence
    assert base_protein is not None

    # Step 1: Long-range RNA resolves distant[0] as cis and distant[1] as trans;
    # distant[2..4] remain unphased.
    rna_phase_1 = _MapPhaseResolver(
        {(somatic, distant[0]): True, (somatic, distant[1]): False},
        phase_source="isovar_rna",
    )
    step1 = dna_effect.refine(phase_resolver=rna_phase_1)

    # Original effect is not mutated.
    assert dna_effect.phase_summary.n_open_distant_blocks == 5
    assert step1.search_status == "certified_local"
    assert step1.phase_summary.n_open_distant_blocks == 3
    assert distant[0] in step1.phase_summary.cis_variants
    assert distant[1] in step1.phase_summary.trans_variants
    # The newly cis distant coding SNP is actually applied to the patient baseline & mutant protein!
    assert step1.mutant_protein_sequence != base_protein
    assert step1.original_protein_sequence != str(cftr.protein_sequence)

    # Step 2: A second resolver phases the remaining 3 blocks (returning None for distant[0..1]).
    # Prior cis/trans states from step 1 must be preserved, and search_status upgrades to exhaustive.
    rna_phase_2 = _MapPhaseResolver(
        {
            (somatic, distant[2]): False,
            (somatic, distant[3]): True,
            (somatic, distant[4]): False,
        },
        phase_source="exacto_long_read",
    )
    step2 = step1.refine(phase_resolver=rna_phase_2)
    assert step2.search_status == "exhaustive"
    assert step2.phase_summary.n_open_distant_blocks == 0
    assert getattr(step2, "open_phase_blocks", ()) == ()
    assert set(step2.phase_summary.cis_variants) == {distant[0], distant[3]}
    assert set(step2.phase_summary.trans_variants) == {distant[1], distant[2], distant[4]}

    # Survives JSON round-trip cleanly.
    restored = effect_from_json(step2.to_json())
    assert restored.summary().search_status == "exhaustive"
    assert restored.phase_summary.n_open_distant_blocks == 0
    assert len(restored.phase_summary.cis_variants) == 2
    assert len(restored.phase_summary.trans_variants) == 3


def test_refine_with_wgs_germline_context_filters_deep_intronic_snps(cftr):
    """effect.refine(germline=GermlineContext) routes through annotate_transcript_with_context."""
    somatic = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38)
    same_codon = Variant("7", 117_531_101, "T", "C", genome=ensembl_grch38)

    # Add 20 deep-intronic SNPs in intron 1 (far from splice sites) that would blow max_phase_hypotheses=16
    # if refine_effect called raw germline.variants_in_window(contig, start, end).
    intron_start = cftr.exons[0].end + 500
    deep_intronic = [
        Variant("7", intron_start + i * 20, "A", "G", genome=ensembl_grch38)
        for i in range(20)
    ]
    ctx = replace(
        GermlineContext.from_variants([same_codon, *deep_intronic], reference_name="GRCh38"),
        max_phase_hypotheses=16,
    )

    base = somatic.effect_on_transcript(cftr)
    refined = base.refine(germline=ctx, max_work=16)
    assert isinstance(refined, Substitution)
    assert {c.effect.short_description for c in refined.candidates} == {"p.L159M", "p.S159T"}


# ---------------------------------------------------------------------------
# 2. Unified RNA refinement across effect.refine and apply_rna_evidence_to_effects
# ---------------------------------------------------------------------------


def test_junction_fragment_matches_splice_outcome_via_apply_rna_evidence(cftr):
    """Short-read RNA junction evidence reconciles splice outcomes through apply_rna_evidence_to_effects."""
    variant = Variant("7", 117_531_114, "G", "A", genome=ensembl_grch38)
    base = variant.effect_on_transcript(cftr)
    assert isinstance(base, Silent)

    skip_event = base.splice_events.exon_skips()[0]
    skip_junction = skip_event.predicted_junctions[0].as_tuple

    # A short RNA read spanning the novel skip junction (sequence_status="junction_fragment")
    # must match the predicted exon-skip candidate via both apply_rna_evidence_to_effects and refine().
    partial_junction_obs = EffectCandidate(
        effect=Unresolved(variant, cftr, mechanism="rna_junction"),
        source="isovar",
        evidence={
            "sequence_status": "junction_fragment",
            "sample_id": "TUMOR-1",
            "molecule_id": "read-42",
            "observed_junctions": (skip_junction,),
            "read_count": 9,
        },
        mechanisms=("exon_skip",),
    )

    via_collection = apply_rna_evidence_to_effects(
        EffectCollection([base]), RNAEvidence([partial_junction_obs])
    )[0]
    via_refine = base.refine(rna_resolver=[partial_junction_obs])

    for refined in (via_collection, via_refine):
        assert isinstance(refined, Deletion)
        assert refined.format_short_description(deletion_notation="range") == "p.E92_K163del"
        assert refined.summary().outcomes[0].label == "p.E92_K163del"
        assert refined.candidates[0].evidence["rna_support"][0]["read_count"] == 9
        assert refined.candidates[0].outcomes[0].mutant.evidence["rna_support"][0]["read_count"] == 9
        assert refined.summary().evidence.rna_junction_observed is True


def test_partial_without_junction_and_reference_completion_stay_unresolved_in_refine(cftr):
    """effect.refine(rna_resolver=...) never falsely matches partial fragments or reference completions."""
    variant = Variant("7", 117_531_115, "G", "A", genome=ensembl_grch38)
    base = variant.effect_on_transcript(cftr)
    assert isinstance(base, Deletion)

    normal = next(c.effect for c in base.candidates if c.effect.short_description == "intronic")
    ref_completed = make_rna_outcome(
        normal,
        source="varcode_reference_completion",
        extra_evidence={"reference_completion": {"assumed_spans": (0, 20)}},
    )
    refined_comp = base.refine(rna_resolver=[ref_completed])
    assert isinstance(refined_comp, Deletion)
    assert isinstance(refined_comp.candidates[-1].effect, Unresolved)
    assert not any(c.evidence.get("rna_support") for c in refined_comp.candidates)

    partial_model = MutantTranscript.from_sequence(
        "ATGGCTTAA",
        reference_transcript=cftr,
        mutant_protein_sequence="MA",
        annotator_name="isovar",
        evidence={"sequence_status": "partial_start"},
    )
    partial_eff = Unresolved(variant, cftr, "observed_rna")
    partial_eff.mutant_transcript = partial_model
    refined_partial = base.refine(rna_resolver=[make_rna_outcome(partial_eff, source="isovar")])
    assert isinstance(refined_partial, Deletion)
    assert isinstance(refined_partial.candidates[-1].effect, Unresolved)
    assert refined_partial.candidates[-1].effect.original_protein_sequence is None


def test_refine_on_joint_haplotype_queries_rna_on_nonprimary_members(cftr):
    """joint.refine(rna_resolver=...) queries observed_outcomes across all cis members."""
    v1 = Variant("7", 117_530_914, "G", "T", genome=ensembl_grch38)
    v2 = Variant("7", 117_530_915, "T", "A", genome=ensembl_grch38)
    effects = VariantCollection([v1, v2]).effects(
        phase_resolver=SimpleNamespace(in_cis=lambda *args, **kwargs: True),
        transcript_filter=lambda t: t.id == cftr.id,
        collapse_cis=True,
    )
    joint, = effects
    assert isinstance(joint, PrematureStop)
    assert joint.variants == (v1, v2)

    # Attach RNA observation only to the SECOND (non-primary) member v2.
    obs_eff = Unresolved(v2, cftr, "observed_rna")
    obs_eff.mutant_transcript = joint.mutant_transcript
    rna_obs = make_rna_outcome(obs_eff, source="isovar", read_count=17)

    class SecondMemberOnlyRNA:
        def observed_outcomes(self, variant, transcript):
            return (rna_obs,) if variant == v2 and transcript.id == cftr.id else ()

    refined = joint.refine(rna_resolver=SecondMemberOnlyRNA())
    assert refined.variants == (v1, v2)
    assert refined.candidates[0].evidence["rna_support"][0]["read_count"] == 17
    assert refined.candidates[0].evidence["rna_support"][0]["variant"] == v2


# ---------------------------------------------------------------------------
# 3. Cis somatic-somatic grouping & collapse_cis_haplotypes()
# ---------------------------------------------------------------------------


def _coding_snv_at(transcript, gpos):
    soff = transcript.spliced_offset(gpos)
    ref = str(transcript.sequence[soff]).upper()
    alt = "A" if ref != "A" else "G"
    return Variant(transcript.contig, gpos, ref, alt, genome=ensembl_grch38)


def test_collapse_cis_haplotypes_omits_single_snv_ghosts_and_keeps_singletons(cftr):
    """collapse_cis=True / collapse_cis_haplotypes() removes cis-member ghosts across same- & cross-codon pairs."""
    # Same-codon cis pair (GTA -> TAA premature stop)
    mnv_1 = Variant("7", 117_530_914, "G", "T", genome=ensembl_grch38)
    mnv_2 = Variant("7", 117_530_915, "T", "A", genome=ensembl_grch38)
    # Cross-codon cis pair (30 bp apart, e.g. C8orf76-style haplotype)
    cross_1 = _coding_snv_at(cftr, 117_531_060)
    cross_2 = _coding_snv_at(cftr, 117_531_090)
    # Independent unphased singleton on the same transcript
    singleton = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38)
    # Intergenic variant (no transcript)
    intergenic = Variant("7", 1_000, "A", "G", genome=ensembl_grch38)

    cis_pairs = {(mnv_1, mnv_2): True, (cross_1, cross_2): True}
    resolver = _MapPhaseResolver(cis_pairs, phase_source="isovar_rna")

    vc = VariantCollection([mnv_1, mnv_2, cross_1, cross_2, singleton, intergenic])

    # Default (collapse_cis=False) keeps both individual and joint effects for back-compat.
    additive = vc.effects(
        phase_resolver=resolver,
        transcript_filter=lambda t: t.id == cftr.id,
    )
    cftr_additive = [e for e in additive if e.transcript_id == cftr.id]
    assert len(cftr_additive) == 7  # 5 individual + 2 joint cis groups

    # collapse_cis=True drops the 4 absorbed single-SNV ghosts, keeping 2 joint + 1 singleton + intergenic.
    collapsed = vc.effects(
        phase_resolver=resolver,
        transcript_filter=lambda t: t.id == cftr.id,
        collapse_cis=True,
    )
    assert collapsed.annotator == additive.annotator == "dna"
    assert collapsed.annotator_version == additive.annotator_version
    assert collapsed == additive.collapse_cis_haplotypes()
    # Idempotent
    assert collapsed.collapse_cis_haplotypes() == collapsed

    cftr_collapsed = [e for e in collapsed if e.transcript_id == cftr.id]
    assert len(cftr_collapsed) == 3
    joint_groups = [e for e in cftr_collapsed if len(getattr(e, "variants", ())) > 1]
    single_kept = [e for e in cftr_collapsed if len(getattr(e, "variants", ())) <= 1]
    assert len(joint_groups) == 2
    assert {e.variants for e in joint_groups} == {(mnv_1, mnv_2), (cross_1, cross_2)}
    assert [e.variant for e in single_kept] == [singleton]
    assert any(isinstance(e, Intergenic) and e.variant == intergenic for e in collapsed)

    # Verify the same-codon cis pair resolved to PrematureStop (not two ghost missense calls).
    mnv_joint = next(e for e in joint_groups if e.variants == (mnv_1, mnv_2))
    assert isinstance(mnv_joint, PrematureStop)
    assert mnv_joint.phase_source == "isovar_rna"

    # Also verify cross-codon cis pair combined with cis germline context works end-to-end.
    germline_near = _coding_snv_at(cftr, 117_531_061)
    gctx = GermlineContext.from_variants([germline_near], reference_name="GRCh38")
    joint_with_germline = VariantCollection([cross_1, cross_2]).effects(
        germline=gctx,
        phase_resolver=_MapPhaseResolver(
            {(cross_1, cross_2): True, (cross_1, germline_near): True},
            phase_source="isovar_rna",
        ),
        transcript_filter=lambda t: t.id == cftr.id,
        collapse_cis=True,
    )
    assert len(joint_with_germline) == 1
    assert joint_with_germline[0].variants == (cross_1, cross_2)
    assert germline_near in joint_with_germline[0].phase_summary.cis_variants


# ---------------------------------------------------------------------------
# 4. Member-aware per-variant lookup after collapse_cis=True (#832)
# ---------------------------------------------------------------------------


def test_member_aware_variant_lookup_after_collapse_cis(cftr):
    """effects_for_variant, groupby_variant, and top_priority_effect_per_variant index all cis members (#832)."""
    from collections import OrderedDict

    mnv_1 = Variant("7", 117_530_914, "G", "T", genome=ensembl_grch38)
    mnv_2 = Variant("7", 117_530_915, "T", "A", genome=ensembl_grch38)
    cross_1 = _coding_snv_at(cftr, 117_531_060)
    cross_2 = _coding_snv_at(cftr, 117_531_090)
    singleton = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38)
    intergenic = Variant("7", 1_000, "A", "G", genome=ensembl_grch38)
    absent = Variant("7", 117_531_105, "C", "T", genome=ensembl_grch38)

    resolver = _MapPhaseResolver(
        {(mnv_1, mnv_2): True, (cross_1, cross_2): True},
        phase_source="isovar_rna",
    )
    vc = VariantCollection([mnv_1, mnv_2, cross_1, cross_2, singleton, intergenic])
    collapsed = vc.effects(
        phase_resolver=resolver,
        transcript_filter=lambda t: t.id == cftr.id,
        collapse_cis=True,
    )

    mnv_joint = next(e for e in collapsed if getattr(e, "variants", ()) == (mnv_1, mnv_2))
    cross_joint = next(e for e in collapsed if getattr(e, "variants", ()) == (cross_1, cross_2))
    single_effect = next(e for e in collapsed if e.variant == singleton)
    intergenic_effect = next(e for e in collapsed if e.variant == intergenic)

    # Default groupby_variant() / top_priority_effect_per_variant() retain back-compat (key only on effect.variant).
    default_grouped = collapsed.groupby_variant()
    assert set(default_grouped) == {mnv_1, cross_1, singleton, intergenic}
    assert mnv_2 not in default_grouped
    assert cross_2 not in default_grouped

    default_top = collapsed.top_priority_effect_per_variant()
    assert isinstance(default_top, OrderedDict)
    assert set(default_top) == {mnv_1, cross_1, singleton, intergenic}

    # Member-aware groupby_variant(include_haplotype_members=True) indexes every cis member.
    member_grouped = collapsed.groupby_variant(include_haplotype_members=True)
    assert set(member_grouped) == {mnv_1, mnv_2, cross_1, cross_2, singleton, intergenic}
    assert list(member_grouped[mnv_1]) == [mnv_joint]
    assert list(member_grouped[mnv_2]) == [mnv_joint]
    assert list(member_grouped[cross_1]) == [cross_joint]
    assert list(member_grouped[cross_2]) == [cross_joint]
    assert list(member_grouped[singleton]) == [single_effect]
    assert list(member_grouped[intergenic]) == [intergenic_effect]
    for bucket in member_grouped.values():
        assert bucket.annotator == collapsed.annotator
        assert bucket.annotator_version == collapsed.annotator_version
        assert bucket.annotated_at == collapsed.annotated_at

    # Member-aware top_priority_effect_per_variant(include_haplotype_members=True)
    member_top = collapsed.top_priority_effect_per_variant(include_haplotype_members=True)
    assert isinstance(member_top, OrderedDict)
    assert set(member_top) == {mnv_1, mnv_2, cross_1, cross_2, singleton, intergenic}
    assert member_top[mnv_1] is mnv_joint
    assert member_top[mnv_2] is mnv_joint
    assert member_top[cross_1] is cross_joint
    assert member_top[cross_2] is cross_joint
    assert member_top[singleton] is single_effect
    assert member_top[intergenic] is intergenic_effect

    # effects_for_variant() defaults to include_haplotype_members=True
    for_mnv2 = collapsed.effects_for_variant(mnv_2)
    assert isinstance(for_mnv2, EffectCollection)
    assert list(for_mnv2) == [mnv_joint]
    assert for_mnv2.annotator == collapsed.annotator
    assert for_mnv2.annotator_version == collapsed.annotator_version
    assert for_mnv2.annotated_at == collapsed.annotated_at

    # Distinct equivalent Variant instance matches via normalized _variant_key
    mnv_2_copy = Variant("7", 117_530_915, "T", "A", genome=ensembl_grch38)
    assert mnv_2_copy is not mnv_2
    assert list(collapsed.effects_for_variant(mnv_2_copy)) == [mnv_joint]

    # include_haplotype_members=False restricts to effect.variant only
    assert list(collapsed.effects_for_variant(mnv_1, include_haplotype_members=False)) == [mnv_joint]
    assert list(collapsed.effects_for_variant(mnv_2, include_haplotype_members=False)) == []

    # Absent variant returns empty collection preserving provenance
    empty_match = collapsed.effects_for_variant(absent)
    assert len(empty_match) == 0
    assert empty_match.annotator == collapsed.annotator
    assert empty_match.annotator_version == collapsed.annotator_version


def test_member_aware_lookup_edge_cases_and_subclass_preservation(cftr):
    """Deduplication, canonical keys, empty collections, and subclass preservation (#832)."""
    from varcode import StructuralVariant

    class CustomEffectCollection(EffectCollection):
        pass

    v1 = Variant("7", 117_530_914, "G", "T", genome=ensembl_grch38)
    v2 = Variant("7", 117_530_915, "T", "A", genome=ensembl_grch38)
    v2_dup = Variant("7", 117_530_915, "T", "A", genome=ensembl_grch38)

    # Synthetic joint effect with duplicate entries in effect.variants
    eff_a = Intergenic(v1)
    eff_a.variants = (v1, v2, v2_dup)
    # Second effect keyed on distinct equivalent Variant instance v2_dup
    eff_b = Intergenic(v2_dup)
    sv = StructuralVariant("7", 117_530_900, "DEL", end=117_530_920, genome=ensembl_grch38)
    eff_sv = Intergenic(sv)

    coll = CustomEffectCollection(
        [eff_a, eff_b, eff_sv],
        annotator="dna",
        annotator_version="14.5.0",
    )

    # Deduplicated per effect and canonicalized across equivalent Variant keys
    grouped = coll.groupby_variant(include_haplotype_members=True)
    assert len(grouped) == 3
    assert isinstance(grouped[v1], CustomEffectCollection)
    assert list(grouped[v1]) == [eff_a]
    assert list(grouped[v2]) == [eff_a, eff_b]
    assert list(grouped[sv]) == [eff_sv]

    # effects_for_variant preserves subclass and matches StructuralVariant
    sub_v2 = coll.effects_for_variant(v2)
    assert isinstance(sub_v2, CustomEffectCollection)
    assert list(sub_v2) == [eff_a, eff_b]
    sub_sv = coll.effects_for_variant(sv)
    assert isinstance(sub_sv, CustomEffectCollection)
    assert list(sub_sv) == [eff_sv]

    # Empty collection returns empty dict / empty collection
    empty = CustomEffectCollection([], annotator="dna")
    assert empty.groupby_variant(include_haplotype_members=True) == {}
    assert empty.top_priority_effect_per_variant(include_haplotype_members=True) == {}
    assert len(empty.effects_for_variant(v1)) == 0
    assert isinstance(empty.effects_for_variant(v1), CustomEffectCollection)


# ---------------------------------------------------------------------------
# 5. Redundant MNV + constituent SNVs in cis with collapse_cis=True (#836)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("annotator", ["transcript_model", "dna", "fast", "protein_diff"])
def test_redundant_mnv_and_constituent_snvs_collapse_cis_forward_strand(cftr, annotator):
    """Redundant MNV + constituent SNVs in cis realize the coding effect instead of Failure (#836)."""
    v1 = Variant("7", 117_530_914, "G", "T", genome=ensembl_grch38)
    vm = Variant("7", 117_530_914, "GT", "TA", genome=ensembl_grch38)
    v2 = Variant("7", 117_530_915, "T", "A", genome=ensembl_grch38)
    resolver = _MapPhaseResolver(
        {(v1, vm): True, (vm, v2): True, (v1, v2): True},
        phase_source="isovar_rna",
    )

    solo_mnv = VariantCollection([vm]).effects(
        annotator=annotator,
        transcript_filter=lambda t: t.id == cftr.id,
        raise_on_error=True,
    )
    expected = solo_mnv.top_priority_effect()

    for ordered in ([v1, vm, v2], [vm, v1, v2], [v2, vm, v1]):
        collapsed = VariantCollection(ordered).effects(
            annotator=annotator,
            phase_resolver=resolver,
            transcript_filter=lambda t: t.id == cftr.id,
            collapse_cis=True,
            raise_on_error=False,
        )
        assert len(collapsed) == 1
        joint = collapsed.top_priority_effect()
        assert not isinstance(joint, (Failure, Unresolved))
        assert joint.mutant_protein_sequence == expected.mutant_protein_sequence
        assert len(joint.variants) == 3
        assert set(joint.variants) == {v1, vm, v2}
        for member in ordered:
            assert list(collapsed.effects_for_variant(member)) == [joint]
        per_var = collapsed.top_priority_effect_per_variant(include_haplotype_members=True)
        assert set(per_var) == {v1, vm, v2}
        assert all(eff is joint for eff in per_var.values())


@pytest.mark.parametrize("annotator", ["transcript_model", "dna", "fast", "protein_diff"])
def test_redundant_mnv_and_constituent_snvs_collapse_cis_reverse_strand(annotator):
    """Reverse-strand redundant MNV + constituent SNVs realize the coding effect (#836)."""
    brca1 = ensembl_grch38.transcript_by_id("ENST00000357654")
    assert brca1.on_backward_strand
    # Pick two consecutive coding bases inside BRCA1 (reverse strand).
    g_start = 43_082_563
    offset_hi = brca1.spliced_offset(g_start)
    offset_lo = brca1.spliced_offset(g_start + 1)
    assert offset_hi == offset_lo + 1
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    ref1 = comp[brca1.sequence[offset_hi]]
    ref2 = comp[brca1.sequence[offset_lo]]
    alt1 = "A" if ref1 != "A" else "G"
    alt2 = "A" if ref2 != "A" else "G"

    v1 = Variant("17", g_start, ref1, alt1, genome=ensembl_grch38)
    vm = Variant("17", g_start, ref1 + ref2, alt1 + alt2, genome=ensembl_grch38)
    v2 = Variant("17", g_start + 1, ref2, alt2, genome=ensembl_grch38)
    resolver = _MapPhaseResolver(
        {(v1, vm): True, (vm, v2): True, (v1, v2): True},
        phase_source="isovar_rna",
    )

    expected = VariantCollection([vm]).effects(
        annotator=annotator,
        transcript_filter=lambda t: t.id == brca1.id,
        raise_on_error=True,
    ).top_priority_effect()

    collapsed = VariantCollection([v1, vm, v2]).effects(
        annotator=annotator,
        phase_resolver=resolver,
        transcript_filter=lambda t: t.id == brca1.id,
        collapse_cis=True,
        raise_on_error=False,
    )
    assert len(collapsed) == 1
    joint = collapsed.top_priority_effect()
    assert not isinstance(joint, (Failure, Unresolved))
    assert joint.mutant_protein_sequence == expected.mutant_protein_sequence
    assert joint.variants == (v1, vm, v2)


def test_redundant_mnv_conflicts_still_fail_closed_and_preserve_germline_composition(cftr):
    """Conflicting overlapping cis edits still fail closed; germline conflicts stay Unresolved (#836, #830)."""
    v1 = Variant("7", 117_530_914, "G", "T", genome=ensembl_grch38)
    vm = Variant("7", 117_530_914, "GT", "TA", genome=ensembl_grch38)
    v2_ok = Variant("7", 117_530_915, "T", "A", genome=ensembl_grch38)
    v2_conflict = Variant("7", 117_530_915, "T", "C", genome=ensembl_grch38)

    conflict_resolver = _MapPhaseResolver(
        {(v1, vm): True, (vm, v2_conflict): True, (v1, v2_conflict): True},
        phase_source="isovar_rna",
    )
    with pytest.raises(ValueError, match="does not match realized layout"):
        VariantCollection([v1, vm, v2_conflict]).effects(
            annotator="transcript_model",
            phase_resolver=conflict_resolver,
            transcript_filter=lambda t: t.id == cftr.id,
            collapse_cis=True,
            raise_on_error=True,
        )
    failed = VariantCollection([v1, vm, v2_conflict]).effects(
        annotator="transcript_model",
        phase_resolver=conflict_resolver,
        transcript_filter=lambda t: t.id == cftr.id,
        collapse_cis=True,
        raise_on_error=False,
    )
    assert len(failed) == 1
    assert isinstance(failed.top_priority_effect(), Failure)

    # Consistent somatic MNV+SNVs colliding with a different cis germline allele -> germline_composition.
    germline_conflict = Variant("7", 117_530_914, "G", "C", genome=ensembl_grch38)
    gctx = GermlineContext.from_variants([germline_conflict])
    ok_resolver = _MapPhaseResolver(
        {
            (v1, vm): True,
            (vm, v2_ok): True,
            (v1, v2_ok): True,
            (v1, germline_conflict): True,
            (vm, germline_conflict): True,
            (v2_ok, germline_conflict): True,
        },
        phase_source="isovar_rna",
    )
    g_effects = VariantCollection([v1, vm, v2_ok]).effects(
        annotator="transcript_model",
        germline=gctx,
        phase_resolver=ok_resolver,
        transcript_filter=lambda t: t.id == cftr.id,
        collapse_cis=True,
        raise_on_error=False,
    )
    assert len(g_effects) == 1
    top = g_effects.top_priority_effect()
    assert isinstance(top, Unresolved)
    assert top.mechanism == "germline_composition"
