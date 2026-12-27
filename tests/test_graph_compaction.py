"""Lossless pooling and sequence-delta compaction tests for effect graphs (#1004)."""

import json

import pytest
from pyensembl import Transcript, cached_release
from serializable.helpers import to_json

from varcode import (
    EffectCandidate,
    MutantTranscript,
    Variant,
    effect_from_json,
    effect_to_json,
    predict_transcript_model_effect,
)
from varcode.effect_hypotheses import (
    ClassifiedOutcome,
    EffectHypothesis,
    RealizedTranscriptProduct,
)
from varcode.effects import Substitution
from varcode.effects.graph_compaction import (
    apply_sequence_edits,
    diff_sequence,
    expand_effect_graph,
)


def test_diff_and_apply_sequence_edits_snvs_indels_and_skips():
    base = ("ACGT" * 2500) + ("TGCA" * 2500)  # 20 kb transcript
    # Multi-SNV same-length target
    mut_list = list(base)
    for pos, ch in ((17, "T"), (4099, "G"), (12345, "C"), (19991, "A")):
        mut_list[pos] = "A" if mut_list[pos] != "A" else "G"
    mut_snvs = "".join(mut_list)
    snv_edits = diff_sequence(base, mut_snvs)
    assert len(snv_edits) == 4
    assert apply_sequence_edits(base, snv_edits) == mut_snvs

    # Combined SNV + insertion + exon deletion
    mut_complex = (
        base[:100]
        + ("A" if base[100] != "A" else "C")
        + base[101:5000]
        + "GGGGTTTT"
        + base[5000:12000]
        + base[12300:]
    )
    complex_edits = diff_sequence(base, mut_complex)
    assert apply_sequence_edits(base, complex_edits) == mut_complex
    assert len(json.dumps(complex_edits)) < 200

    # Large structural shift beyond anchor window still round-trips losslessly
    mut_big_del = base[:1000] + base[15000:]
    big_edits = diff_sequence(base, mut_big_del)
    assert apply_sequence_edits(base, big_edits) == mut_big_del


def test_apply_sequence_edits_rejects_malformed_bounds():
    with pytest.raises(ValueError, match="bounds"):
        apply_sequence_edits("ACGT", [[-1, 1, "A"]])
    with pytest.raises(ValueError, match="bounds"):
        apply_sequence_edits("ACGT", [[3, 5, "A"]])
    with pytest.raises(ValueError, match="bounds"):
        apply_sequence_edits("ACGT", [[2, 1, "T"], [1, 1, "G"]])
    with pytest.raises(ValueError, match="Invalid sequence delta edit"):
        apply_sequence_edits("ACGT", [[1, 1]])


def test_multi_hypothesis_long_transcript_graph_compacts_dramatically_and_losslessly():
    genome = cached_release(81)
    transcript = genome.transcript_by_id("ENST00000003084")
    variant = Variant("7", 117531100, "T", "A", genome=genome)
    effect = Substitution(variant, transcript, 158, "L", "M")

    # Simulate a TTN/NEB-scale multi-hypothesis graph: 64 MutantTranscript +
    # 64 RealizedTranscriptProduct nodes over a 60 kb cDNA, 20k aa protein,
    # 200-exon genomic_positions vector, and 200-entry exon_runs/junction_offsets.
    base_cdna = ("ATG" + "GCT" * 19998 + "TAA")
    base_prot = "M" + ("A" * 19998)
    n_exons = 200
    exon_len = len(base_cdna) // n_exons
    genomic_positions = tuple(
        10_000_000 + e * 5000 + i
        for e in range(n_exons)
        for i in range(exon_len)
    )
    exon_runs = tuple((e + 1, 1) for e in range(n_exons))
    junction_offsets = tuple(e * exon_len for e in range(1, n_exons))

    outcomes = []
    for h_idx in range(32):
        # Introduce deterministic phase-dependent SNVs on baseline and somatic SNV on mutant.
        base_chars = list(base_cdna)
        for bit in range(5):
            if h_idx & (1 << bit):
                pos = 300 + bit * 9000
                base_chars[pos] = "T" if base_chars[pos] != "T" else "C"
        b_cdna = "".join(base_chars)
        m_chars = list(b_cdna)
        m_chars[30000] = "C" if m_chars[30000] != "C" else "G"
        m_cdna = "".join(m_chars)

        prot_chars = list(base_prot)
        prot_chars[10000] = "V"
        if h_idx & 1:
            prot_chars[100] = "T"
        m_prot = "".join(prot_chars)

        ev = {
            "genomic_positions": genomic_positions,
            "exon_runs": exon_runs,
            "junction_offsets": junction_offsets,
        }
        b_rtp = RealizedTranscriptProduct(
            transcript=transcript,
            cdna_sequence=b_cdna,
            protein_sequence=base_prot,
            evidence=dict(ev),
        )
        m_rtp = RealizedTranscriptProduct(
            transcript=transcript,
            cdna_sequence=m_cdna,
            protein_sequence=m_prot,
            evidence=dict(ev),
        )
        b_mt = MutantTranscript(
            reference_transcript=transcript,
            cdna_sequence=b_cdna,
            mutant_protein_sequence=base_prot,
            evidence=dict(ev),
        )
        m_mt = MutantTranscript(
            reference_transcript=transcript,
            cdna_sequence=m_cdna,
            mutant_protein_sequence=m_prot,
            evidence=dict(ev),
        )
        sub_eff = Substitution(variant, transcript, 158, "L", "M")
        sub_eff.baseline_transcript = b_mt
        sub_eff.mutant_transcript = m_mt
        sub_eff._original_protein_sequence = base_prot
        outcomes.append(
            ClassifiedOutcome(
                hypothesis=EffectHypothesis(enumeration_index=h_idx),
                effect=sub_eff,
                baseline=b_rtp,
                mutant=m_rtp,
            )
        )

    effect.baseline_transcript = outcomes[0].effect.baseline_transcript
    effect.mutant_transcript = outcomes[0].effect.mutant_transcript
    effect._original_protein_sequence = base_prot
    effect.candidates = (EffectCandidate(effect=effect, outcomes=tuple(outcomes)),)

    archive = effect_to_json(effect)
    # Compare against the same graph without value pooling, even allowing
    # the baseline to benefit from sharing the reference transcript.
    state = effect.to_dict()
    nodes = expand_effect_graph(state["nodes"], state["shared_values"])
    unpooled = to_json({"effect_graph_schema": 1, "nodes": tuple(nodes)})
    assert len(archive) * 50 < len(unpooled)

    restored = effect_from_json(archive)
    assert restored._original_protein_sequence == base_prot
    assert restored.transcript is restored.mutant_transcript.reference_transcript
    assert restored.transcript is restored.candidates[0].outcomes[-1].baseline.transcript
    assert len(restored.candidates[0].outcomes) == 32
    for orig, rec in zip(outcomes, restored.candidates[0].outcomes):
        assert rec.baseline.cdna_sequence == orig.baseline.cdna_sequence
        assert rec.mutant.cdna_sequence == orig.mutant.cdna_sequence
        assert rec.baseline.protein_sequence == orig.baseline.protein_sequence
        assert rec.mutant.protein_sequence == orig.mutant.protein_sequence
        assert rec.mutant.evidence["genomic_positions"] == orig.mutant.evidence["genomic_positions"]
        assert rec.mutant.evidence["exon_runs"] == orig.mutant.evidence["exon_runs"]
        assert rec.mutant.evidence["junction_offsets"] == orig.mutant.evidence["junction_offsets"]
        assert rec.effect.mutant_transcript.cdna_sequence == orig.effect.mutant_transcript.cdna_sequence
        assert (
            rec.effect.mutant_transcript.mutant_protein_sequence
            == orig.effect.mutant_transcript.mutant_protein_sequence
        )
        assert (
            rec.effect.mutant_transcript.evidence["genomic_positions"]
            == orig.effect.mutant_transcript.evidence["genomic_positions"]
        )


def test_real_cftr_multi_hypothesis_round_trip_and_invalid_pool_rejection():
    genome = cached_release(81)
    transcript = genome.transcript_by_id("ENST00000003084")
    somatic = Variant("7", 117531115, "G", "A", genome)
    germline = Variant("7", 117531100, "T", "A", genome)
    effect = predict_transcript_model_effect((somatic,), transcript, germline_variants=(germline,))

    state = effect.to_dict()
    assert "shared_values" in state
    restored = effect_from_json(effect_to_json(effect))
    assert restored.to_dict() == state

    # An explicitly present but unusable pool must be rejected.
    with pytest.raises(ValueError, match="shared_values"):
        type(effect).from_dict({**state, "shared_values": "bad"})
    with pytest.raises(ValueError, match="shared_values"):
        type(effect).from_dict({**state, "shared_values": []})


def test_inline_transcript_and_distinct_equal_ids():
    from varcode.effects.structural_serialization import structural_effect_to_dict

    genome = cached_release(81)
    tx = genome.transcript_by_id("ENST00000003084")
    variant = Variant("7", 117531100, "T", "A", genome)
    effect = Substitution(variant, tx, 158, "L", "M")

    # Schema 1 before pooling stored transcripts inline.
    legacy = {"effect_graph_schema": 1, "nodes": ((Substitution, effect.to_dict(), {}),)}
    assert Substitution.from_dict(legacy).transcript.to_dict() == tx.to_dict()

    alternate = Transcript(**{**tx.to_dict(), "transcript_name": "alternate"})
    effect.mutant_transcript = MutantTranscript(reference_transcript=alternate)
    state = structural_effect_to_dict(effect, schema="effect_graph_schema")
    restored = Substitution.from_dict(state)
    assert restored.transcript.name == tx.name
    assert restored.mutant_transcript.reference_transcript.name == "alternate"
