"""Tests for multi-gene, back-splice, and germline-composed RNA path integration (#259)."""

from pyensembl import cached_release

from varcode import (
    GermlineContext,
    MutantTranscript,
    RNAEvidence,
    ReferenceSegment,
    StructuralVariant,
    Variant,
    effect_from_json,
    effect_to_json,
    import_circexplorer,
    make_fusion_outcome,
    make_rna_outcome,
)
from varcode.dna_annotator import back_junctions_for_signature
from varcode.effects import GeneFusion, TranslocationToIntergenic, Unresolved


CFTR_CIRC = (
    "chr7\t117530898\t117534365\tcircular_RNA/3\t0\t+\t117530898\t117530898\t0,0,0\t"
    "2\t216,90\t0,3377\t3\tcircRNA\tCFTR\tENST00000003084\t4,5\tNone|None"
)


def test_rna_evidence_resolves_three_gene_fusion_on_all_partner_transcripts():
    genome = cached_release(81)
    cftr = genome.transcript_by_id("ENST00000003084")
    braf = genome.transcript_by_id("ENST00000288602")
    tp53 = genome.transcript_by_id("ENST00000269305")
    kras = genome.transcript_by_id("ENST00000256078")

    sv = StructuralVariant("7", 117531099, "BND", alt="G[7:140753336[", genome=81)
    segments = (
        ReferenceSegment(cftr, 0, 90, label="5p"),
        ReferenceSegment(braf, 100, 190, label="mid"),
        ReferenceSegment(tp53, 200, 290, label="3p"),
    )
    seq = str(cftr.sequence[:90]) + str(braf.sequence[100:190]) + str(tp53.sequence[200:290])
    cand = make_fusion_outcome(
        sv,
        cftr,
        sequence=seq,
        transcript_model_id="FUS_3GENE",
        partner_transcript=tp53,
        source="isovar",
        read_count=14,
        reference_segments=segments,
    )
    evidence = RNAEvidence([cand])

    assert evidence.observed_outcomes(sv, cftr) == (cand,)
    assert evidence.observed_outcomes(sv, braf) == (cand,)
    assert evidence.observed_outcomes(sv, tp53) == (cand,)
    assert evidence.observed_outcomes(sv, kras) == ()


def test_germline_composed_dna_effect_preserves_rna_fusion_and_translocation_observations():
    genome = cached_release(81)
    cftr = genome.transcript_by_id("ENST00000003084")
    tp53 = genome.transcript_by_id("ENST00000269305")
    braf = genome.transcript_by_id("ENST00000288602")

    sv = StructuralVariant("7", 117531099, "DEL", end=117531105, genome=81)
    germline = Variant("7", 117531113, "A", "C", genome=81)
    ctx = GermlineContext.from_variants([germline])

    seq_a = "ATGGCTGCT" + str(cftr.sequence[150:210]) + str(tp53.sequence[120:180]) + "TAA"
    seq_b = str(cftr.sequence[:120]) + str(braf.sequence[120:240])
    fusion_a = make_fusion_outcome(
        sv,
        cftr,
        sequence=seq_a,
        transcript_model_id="FUS_A",
        partner_transcript=tp53,
        cds_start=0,
        source="isovar",
        read_count=9,
    )
    fusion_b = make_fusion_outcome(
        sv,
        cftr,
        sequence=seq_b,
        transcript_model_id="FUS_B",
        partner_transcript=braf,
        source="isovar",
        read_count=4,
    )
    intergenic = make_fusion_outcome(
        sv,
        cftr,
        sequence=str(cftr.sequence[:120]) + "ACGTTGCATGCA",
        transcript_model_id="TX_IG",
        partner_transcript=None,
        source="exacto",
        read_count=3,
    )

    effect, = sv.effects(
        germline=ctx,
        rna_resolver=RNAEvidence([fusion_a, fusion_b, intergenic]),
        transcript_filter=lambda t: t.id == cftr.id,
    )
    # DNA-predicted consequence remains first; observed RNA fusions remain separate below it.
    assert not isinstance(effect, GeneFusion)
    fusion_cands = [c for c in effect.candidates if isinstance(c.effect, GeneFusion)]
    ig_cands = [c for c in effect.candidates if isinstance(c.effect, TranslocationToIntergenic)]
    assert len(fusion_cands) == 2
    assert len(ig_cands) == 1
    assert {c.effect.partner_transcript.id for c in fusion_cands} == {tp53.id, braf.id}
    assert all(c.source == "isovar" for c in fusion_cands)
    assert ig_cands[0].source == "exacto"
    translated_cand = next(c for c in fusion_cands if c.effect.partner_transcript.id == tp53.id)
    assert translated_cand.effect.mutant_protein_sequence == fusion_a.effect.mutant_protein_sequence
    assert translated_cand.evidence["rna_observation"]["read_count"] == 9

    restored = effect_from_json(effect_to_json(effect))
    restored_fusions = [c for c in restored.candidates if isinstance(c.effect, GeneFusion)]
    assert len(restored_fusions) == 2
    assert {c.effect.partner_transcript.id for c in restored_fusions} == {tp53.id, braf.id}
    assert all(c.source == "isovar" for c in restored_fusions)


def test_circexplorer_backsplice_preserved_via_rna_evidence_without_promoting_support():
    model = import_circexplorer(CFTR_CIRC, genome=81)[0]
    tx = model.reference_transcript
    somatic = Variant("7", 117531100, "T", "A", genome=81)

    backsplice_eff = Unresolved(somatic, tx, "backsplice")
    backsplice_eff.mutant_transcript = model
    cand = make_rna_outcome(
        backsplice_eff,
        source=model.annotator_name,
        extra_evidence=model.evidence,
    )
    effect, = somatic.effects(
        rna_resolver=RNAEvidence([cand]),
        transcript_filter=lambda t: t.id == tx.id,
    )
    assert effect.short_description == "p.L159M"
    assert not any(
        o.mutant.evidence.get("rna_support")
        for c in effect.candidates
        for o in c.outcomes
    )
    bs_cands = [
        c for c in effect.candidates
        if isinstance(c.effect, Unresolved) and c.effect.mechanism == "backsplice"
    ]
    assert len(bs_cands) == 1
    bs = bs_cands[0]
    assert bs.source == "CIRCexplorer2"
    assert bs.mechanisms == ("backsplice",)
    assert bs.probability is None
    assert bs.evidence["rna_observation"]["read_count"] == 3
    assert bs.effect.mutant_transcript.evidence["backsplice"] == ("7", 117534365, 117530899, "+")

    restored = effect_from_json(effect_to_json(effect))
    restored_bs = next(
        c for c in restored.candidates
        if isinstance(c.effect, Unresolved) and c.effect.mechanism == "backsplice"
    )
    assert restored_bs.source == "CIRCexplorer2"
    assert restored_bs.effect.mutant_transcript.evidence["backsplice"] == (
        "7", 117534365, 117530899, "+"
    )


def test_back_junction_observation_reconciles_tandem_duplication_without_forward_cross_match():
    genome = cached_release(81)
    cftr = genome.transcript_by_id("ENST00000003084")
    # Exons 4 and 5 of CFTR on chr7 (+ strand): tandem duplication spans both exons.
    exon4, exon5 = cftr.exons[3], cftr.exons[4]
    dup = StructuralVariant(
        "7",
        exon4.start - 50,
        "DUP",
        end=exon5.end + 50,
        alt="<DUP:TANDEM>",
        genome=81,
    )
    baseline = dup.effect_on_transcript(cftr)
    back_js = tuple(
        j
        for c in baseline.candidates
        for o in c.outcomes
        for j in back_junctions_for_signature(o.mutant.junction_signature, cftr)
    )
    assert back_js, "expected DNA tandem duplication to emit a back_junction"
    target_back_j = back_js[0]

    # 1. Observed back-junction reconciles with DNA back-junction and attaches rna_support.
    obs_back = Unresolved(dup, cftr, "observed_rna")
    obs_back.mutant_transcript = MutantTranscript(
        reference_transcript=cftr,
        reference_segments=(),
        annotator_name="isovar",
        evidence={"sequence_status": "junction_fragment", "back_junctions": (target_back_j,)},
    )
    cand_back = make_rna_outcome(obs_back, source="isovar", read_count=6)
    refined, = dup.effects(
        rna_resolver=RNAEvidence([cand_back]),
        transcript_filter=lambda t: t.id == cftr.id,
    )
    supported = [
        o for c in refined.candidates for o in c.outcomes if o.mutant.evidence.get("rna_support")
    ]
    assert supported
    assert supported[0].mutant.evidence["rna_support"][0]["read_count"] == 6

    # 2. Forward novel_junctions must NOT cross-match a back-junction.
    obs_fwd = Unresolved(dup, cftr, "observed_rna")
    obs_fwd.mutant_transcript = MutantTranscript(
        reference_transcript=cftr,
        reference_segments=(),
        annotator_name="isovar",
        evidence={"sequence_status": "junction_fragment", "novel_junctions": (target_back_j,)},
    )
    cand_fwd = make_rna_outcome(obs_fwd, source="isovar", read_count=6)
    unmatched, = dup.effects(
        rna_resolver=RNAEvidence([cand_fwd]),
        transcript_filter=lambda t: t.id == cftr.id,
    )
    assert not any(
        o.mutant.evidence.get("rna_support")
        for c in unmatched.candidates
        for o in c.outcomes
    )

    # 3. Reference-completed back-junction hypothesis does NOT promote to full rna_support.
    obs_completed = Unresolved(dup, cftr, "backsplice")
    obs_completed.mutant_transcript = MutantTranscript(
        reference_transcript=cftr,
        reference_segments=(),
        annotator_name="CIRCexplorer2",
        evidence={
            "reference_completion": True,
            "back_junctions": (target_back_j,),
        },
    )
    cand_completed = make_rna_outcome(obs_completed, source="CIRCexplorer2", read_count=6)
    completed_eff, = dup.effects(
        rna_resolver=RNAEvidence([cand_completed]),
        transcript_filter=lambda t: t.id == cftr.id,
    )
    assert not any(
        o.mutant.evidence.get("rna_support")
        for c in completed_eff.candidates
        for o in c.outcomes
    )
