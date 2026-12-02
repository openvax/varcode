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

import pytest
from pyensembl import cached_release

from varcode import (
    EffectCandidate,
    GermlineContext,
    MutantTranscript,
    NullRNAEvidenceResolver,
    OutcomeQueryResult,
    PhaseSummary,
    Unresolved,
    Variant,
    effect_from_json,
)
from varcode.effects import Silent, Substitution
from varcode.effects.codon_tables import STANDARD

ensembl_grch38 = cached_release(81)


@pytest.fixture(scope="module")
def cftr_transcript():
    return ensembl_grch38.transcript_by_id("ENST00000003084")


def _build_50_irrelevant_coding_snvs(transcript, somatic_pos):
    """Generate 50 interior single-base coding SNVs in distinct downstream exons/codons
    strictly outside splice windows and not introducing stop codons."""
    cds_start = min(transcript.start_codon_spliced_offsets)
    cds_end = max(transcript.stop_codon_spliced_offsets)
    seq = str(transcript.sequence)
    somatic_codon = (transcript.spliced_offset(somatic_pos) - cds_start) // 3
    variants = []
    seen_codons = {somatic_codon}

    for exon in transcript.exons:
        if exon.end - exon.start < 20:
            continue
        # Stay well inside exon interior (away from splice windows)
        for gpos in range(exon.start + 10, exon.end - 10, 6):
            try:
                soff = transcript.spliced_offset(gpos)
            except (KeyError, ValueError):
                continue
            cds_off = soff - cds_start
            if cds_off < 9 or cds_off >= (cds_end - cds_start - 9):
                continue
            codon_idx = cds_off // 3
            if codon_idx in seen_codons:
                continue
            ref_b = seq[soff].upper()
            if ref_b not in "ACGT":
                continue
            # Pick a nonsynonymous, non-stop-creating alt base so every
            # distant block alters the full-length protein.
            codon_base = cds_start + codon_idx * 3
            codon_str = seq[codon_base : codon_base + 3].upper()
            ref_aa = STANDARD.forward_table.get(codon_str)
            if ref_aa is None:
                continue
            codon_chars = list(codon_str)
            alt_b = None
            for cand in "ACGT":
                if cand == ref_b:
                    continue
                trial = list(codon_chars)
                trial[cds_off % 3] = cand
                mut_codon = "".join(trial)
                mut_aa = STANDARD.forward_table.get(mut_codon)
                if mut_aa is not None and mut_aa != ref_aa:
                    alt_b = cand
                    break
            if alt_b is None:
                continue
            variants.append(Variant(transcript.contig, gpos, ref_b, alt_b, genome=ensembl_grch38))
            seen_codons.add(codon_idx)
            if len(variants) == 50:
                return variants
    raise AssertionError("Could not build 50 non-interacting coding SNVs")


def test_50_irrelevant_blocks_do_not_block_local_query_and_survive_refinement_roundtrip(
    cftr_transcript,
):
    """#794 Acceptance Example #2:
    Same-codon CFTR p.L159M (trans) vs p.S159T (cis) with 50 independent distant blocks.
    """
    somatic = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38)
    same_codon_germline = Variant("7", 117_531_101, "T", "C", genome=ensembl_grch38)
    distant_50 = _build_50_irrelevant_coding_snvs(cftr_transcript, somatic.start)
    assert len(distant_50) == 50

    ctx = GermlineContext.from_variants(
        [same_codon_germline, *distant_50], reference_name="GRCh38"
    )
    effect = somatic.effect_on_transcript(cftr_transcript, germline=ctx)

    # Full-transcript annotation preserves backwards-compatible hypothesis_limit Unresolved
    assert isinstance(effect, Unresolved)
    assert effect.mechanism == "hypothesis_limit"

    # Phase summary identifies the 1 local partner + 50 distant open blocks
    ps = effect.phase_summary
    assert isinstance(ps, PhaseSummary)
    assert len(ps.unphased_local_variants) == 1
    assert ps.unphased_local_variants[0] == same_codon_germline
    assert ps.n_open_distant_blocks == 50
    assert "(;)" in (ps.hgvs_phase_notation or "")

    # Bounded local query resolves WITHOUT enumerating 2**51 combinations!
    qr = effect.query_outcomes(max_outcomes=3, max_work=16)
    assert isinstance(qr, OutcomeQueryResult)
    assert qr.search_status == "certified_local"
    assert qr.work_explored == 2
    assert qr.n_open_phase_blocks == 50
    assert qr.reference is not None
    assert qr.reference.short_description == "p.L159M"
    assert qr.invariant is not None
    assert qr.invariant.kind == "same_position_missense"
    assert "159" in qr.invariant.description
    assert {o.label for o in qr.outcomes} == {"p.L159M", "p.S159T"}
    assert all(o.tied and o.rank == 1 for o in qr.outcomes)

    # Refine with allele-linked RNA supporting p.S159T in cis
    cis_cand = next(
        c for c in qr.residual_effect.candidates if c.effect.short_description == "p.S159T"
    )
    rna_obs = EffectCandidate(
        effect=cis_cand.effect,
        source="isovar",
        evidence={
            "sample_id": "TUMOR-1",
            "allele_linked": True,
            "haplotype": "A",
            "molecule_id": "umi-1001",
            "read_count": 14,
        },
        mechanisms=("normal",),
    )

    class AlleleLinkedRNAResolver:
        def observed_outcomes(self, variant, transcript):
            return (rna_obs,)

    refined = effect.refine(rna_resolver=AlleleLinkedRNAResolver())
    # Original capped effect is not mutated
    assert isinstance(effect, Unresolved)

    assert isinstance(refined, Substitution)
    assert refined.short_description == "p.S159T"
    ref_summary = refined.summary()
    assert ref_summary.evidence.tier == "rna_allele_linked"
    assert ref_summary.outcomes[0].protein.sequence_source == "rna_translated"
    assert refined.phase_summary.n_open_distant_blocks == 50

    # Save to JSON and reload: allele-linked refinement AND 50 open distant blocks persist!
    payload = refined.to_json()
    restored = effect_from_json(payload)
    assert isinstance(restored, Substitution)
    assert restored.short_description == "p.S159T"
    assert restored.summary().evidence.tier == "rna_allele_linked"
    assert restored.phase_summary.n_open_distant_blocks == 50
    assert restored.summary().search_status == "certified_local"


def test_unlinked_then_allele_linked_rna_coexpression_dedup_and_missing_coverage(
    cftr_transcript,
):
    """#794 Acceptance Example #3:
    Observe unlinked skip junction -> add allele-linked haplotype evidence -> preserve
    co-expressed isoforms -> deduplicate shared molecules -> missing coverage stays unknown.
    """
    variant = Variant("7", 117_531_114, "G", "A", genome=ensembl_grch38)
    base = variant.effect_on_transcript(cftr_transcript)
    assert isinstance(base, Silent)  # preserved splicing ranked #1 on DNA alone

    skip_cand = base.splice_events.exon_skips()[0].protein_candidates[0]
    skip_junction = base.splice_events.exon_skips()[0].predicted_junctions[0].as_tuple
    normal_cand = base.splice_events.preserved_splicing()[0].protein_candidates[0]

    # Step 1: Unlinked skip junction observation in sample RNA (NOT allele-linked)
    unlinked_obs = EffectCandidate(
        effect=Unresolved(variant, cftr_transcript, mechanism="rna_junction"),
        source="isovar",
        evidence={
            "sample_id": "S1",
            "molecule_id": "mol-skip-1",
            "novel_junctions": (skip_junction,),
            "read_count": 8,
        },
        mechanisms=("exon_skip",),
    )
    after_unlinked = base.refine(rna_resolver=[unlinked_obs])
    s1 = after_unlinked.summary()
    assert s1.evidence.tier == "rna_junction_unphased"
    assert s1.evidence.rna_junction_observed is True
    assert s1.evidence.rna_allele_linked is False
    assert s1.outcomes[0].protein.sequence_source == "rna_translated"
    assert s1.outcomes[0].label == "p.E92_K163del"

    # Deduplication: re-supplying same (sample_id, molecule_id) does NOT double-count!
    after_dup = after_unlinked.refine(rna_resolver=[unlinked_obs])
    top_support = after_dup.candidates[0].evidence["rna_support"]
    assert len(top_support) == 1

    # Step 2: Add allele-linked skip evidence + co-expressed normal splicing isoform
    linked_skip_obs = EffectCandidate(
        effect=skip_cand.effect,
        source="isovar",
        evidence={
            "sample_id": "S1",
            "molecule_id": "mol-skip-2",
            "allele_linked": True,
            "haplotype": "A",
            "novel_junctions": (skip_junction,),
            "read_count": 12,
        },
        mechanisms=("exon_skip",),
    )
    coex_normal_obs = EffectCandidate(
        effect=normal_cand.effect,
        source="isovar",
        evidence={
            "sample_id": "S1",
            "molecule_id": "mol-norm-1",
            "read_count": 20,
        },
        mechanisms=("normal",),
    )
    after_linked = after_unlinked.refine(rna_resolver=[linked_skip_obs, coex_normal_obs])
    s2 = after_linked.summary()
    assert s2.evidence.tier == "rna_allele_linked"
    assert s2.evidence.rna_allele_linked is True
    assert s2.coexpressed_outcomes is True
    assert s2.outcomes[0].label == "p.E92_K163del"
    assert any(o.label == "p.K163=" for o in s2.outcomes)
    assert s2.outcomes[0].protein.sequence_source == "rna_translated"

    # Step 3: Missing coverage (NullRNAEvidenceResolver or 0 reads) does NOT create certainty
    unchanged_null = base.refine(rna_resolver=NullRNAEvidenceResolver())
    assert unchanged_null is base
    zero_read_obs = EffectCandidate(
        effect=Unresolved(variant, cftr_transcript, mechanism="rna_missing"),
        source="isovar",
        evidence={"sample_id": "S1", "read_count": 0},
    )
    unchanged_zero = base.refine(rna_resolver=[zero_read_obs])
    assert unchanged_zero is base
    assert unchanged_zero.summary().status == "uncertain"


def test_conflicting_allele_linked_rna_preserves_conflicts_and_truncated_search_is_best_so_far(
    cftr_transcript,
):
    somatic = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38)
    germline = Variant("7", 117_531_101, "T", "C", genome=ensembl_grch38)
    ctx = GermlineContext.from_variants([germline], reference_name="GRCh38")
    effect = somatic.effect_on_transcript(cftr_transcript, germline=ctx)

    trans_cand = next(c for c in effect.candidates if c.effect.short_description == "p.L159M")
    cis_cand = next(c for c in effect.candidates if c.effect.short_description == "p.S159T")

    obs_cis = EffectCandidate(
        effect=cis_cand.effect,
        source="caller_a",
        evidence={"sample_id": "S1", "allele_linked": True, "molecule_id": "m1"},
        mechanisms=("normal",),
    )
    obs_trans = EffectCandidate(
        effect=trans_cand.effect,
        source="caller_b",
        evidence={"sample_id": "S1", "allele_linked": True, "molecule_id": "m2"},
        mechanisms=("normal",),
    )
    conflicted = effect.refine(rna_resolver=[obs_cis, obs_trans])
    conflicts = getattr(conflicted, "refinement_conflicts", ())
    assert len(conflicts) == 1
    assert conflicts[0]["kind"] == "conflicting_allele_linked_phase"
    assert conflicts[0]["states"] == ("cis", "trans")

    # Truncated search: 2 interacting same-codon/splice germline variants -> 4 hypotheses,
    # query with max_work=2 returns best_so_far (NOT exhaustive or certified_local!)
    from varcode.transcript_model import predict_transcript_model_effect

    splice_germline = Variant("7", 117_531_114, "G", "A", genome=ensembl_grch38)
    capped = predict_transcript_model_effect(
        (somatic,),
        cftr_transcript,
        germline_variants=(germline, splice_germline),
        max_phase_hypotheses=1,
    )
    assert isinstance(capped, Unresolved)
    assert capped.mechanism == "hypothesis_limit"

    truncated = capped.query_outcomes(max_outcomes=3, max_work=2)
    assert truncated.search_status == "best_so_far"
    assert truncated.work_explored == 2
    assert truncated.residual_effect.probability is None
    assert truncated.summary.search_status == "best_so_far"


@pytest.mark.parametrize("observed", [False, True])
def test_refine_preserves_junction_provenance_in_archives(cftr_transcript, observed):
    from varcode import make_rna_outcome

    variant = Variant("7", 117_531_115, "G", "A", genome=ensembl_grch38)
    base = variant.effect_on_transcript(cftr_transcript)
    skip = base.splice_events.exon_skips()[0].protein_candidates[0]
    predicted = skip.effect.mutant_transcript.novel_junctions
    assert predicted
    observation = make_rna_outcome(
        skip.effect, source="reads", read_count=12,
        extra_evidence={"observed_junctions": predicted} if observed else {},
    )
    refined = base.refine(rna_resolver=[observation])
    for effect in (refined, effect_from_json(refined.to_json())):
        outcome = effect.summary().outcomes[0]
        assert outcome.novel_junctions == predicted
        assert outcome.evidence.short_tag == ("RNA junction" if observed else "RNA")
        assert outcome.evidence.rna_junction_observed is observed
