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

"""Regression tests for non-speculative effect priority and canonical/support-aware
transcript selection (#882)."""

from types import SimpleNamespace

from pyensembl import cached_release
import pytest

from varcode import (
    EffectCandidate,
    EffectCollection,
    Variant,
    classification_priority,
    effect_priority,
    top_priority_effect,
)
from varcode.effect_hypotheses import (
    ClassifiedOutcome,
    EffectHypothesis,
    SpliceOption,
    SplicePlan,
    SpliceSiteKey,
)
from varcode.effects import (
    Deletion,
    FrameShift,
    Intronic,
    Substitution,
)
from varcode.effects.effect_ordering import (
    is_speculative_splice_candidate,
    multi_gene_effect_sort_key,
    tie_breaking_sort_key_for_single_gene_effects,
    transcript_support_level_priority,
)
from varcode.transcript_model import predict_transcript_model_effect


def _synthetic_transcript(
        tid,
        name,
        *,
        gene_id="ENSG00000160710",
        cds_len=3000,
        seq_len=5000,
        exons=10,
        support_level=None,
        ccds_id=None,
        tags=(),
        is_mane_select=False,
        is_mane_plus_clinical=False,
        is_ensembl_canonical=False,
        biotype="protein_coding",
        complete=True,
):
    gene = SimpleNamespace(id=gene_id, name="GENE1", biotype=biotype)
    return SimpleNamespace(
        id=tid,
        transcript_id=tid,
        name=name,
        transcript_name=name,
        gene_id=gene_id,
        gene=gene,
        biotype=biotype,
        complete=complete,
        coding_sequence="A" * cds_len if complete else "",
        sequence="A" * seq_len,
        exons=[None] * exons,
        support_level=support_level,
        ccds_id=ccds_id,
        tags=tags,
        is_mane_select=is_mane_select,
        is_mane_plus_clinical=is_mane_plus_clinical,
        is_ensembl_canonical=is_ensembl_canonical,
    )


def _synthetic_substitution(transcript, desc="p.E806V"):
    eff = SimpleNamespace(
        __class__=Substitution,
        priority_class=Substitution,
        transcript=transcript,
        gene=transcript.gene,
        gene_id=transcript.gene_id,
        short_description=desc,
    )
    return eff


def _splice_candidate(effect, *, mechanism, strength, rna_support=()):
    key = SpliceSiteKey(side="donor", exon_number=7, occurrence=1)
    option = SpliceOption(
        mechanism=mechanism,
        ordinal_rank=0 if mechanism == "normal" else 1,
        evidence={"strength": strength},
    )
    plan = SplicePlan(choices=((key, option),), kept_runs=((7, 1),))
    hyp = EffectHypothesis(phase=(), splice_plan=plan)
    mutant = SimpleNamespace(evidence={"rna_support": rna_support} if rna_support else {})
    outcome = ClassifiedOutcome(
        hypothesis=hyp,
        effect=effect,
        baseline=SimpleNamespace(evidence={}),
        mutant=mutant,
    )
    return EffectCandidate(
        effect=effect,
        source="varcode.dna",
        mechanisms=(mechanism,),
        uncertainty=("splicing",),
        outcomes=(outcome,),
        evidence={"rna_support": rna_support} if rna_support else {},
    )


def test_weak_exonic_alternative_does_not_outrank_canonical_missense():
    """Mirror HCC1395 ADAR chr1:154590263 T>A offline: a weak_exonic speculative
    FrameShift candidate on a low-support alternative isoform must not inflate
    effect_priority() above a canonical Substitution."""
    canonical_tx = _synthetic_transcript(
        "ENST00000368474",
        "ADAR-202",
        cds_len=3681,
        seq_len=6610,
        exons=15,
        support_level=1,
        ccds_id="CCDS1071",
        is_mane_select=True,
        is_ensembl_canonical=True,
    )
    alt_tx = _synthetic_transcript(
        "ENST00000526905",
        "ADAR-207",
        cds_len=2718,
        seq_len=7344,
        exons=17,
        support_level=3,
    )

    canonical_eff = _synthetic_substitution(canonical_tx, "p.E806V")
    alt_eff = _synthetic_substitution(alt_tx, "p.E511V")
    speculative_fs = SimpleNamespace(
        __class__=FrameShift,
        priority_class=FrameShift,
        transcript=alt_tx,
        gene=alt_tx.gene,
        gene_id=alt_tx.gene_id,
    )
    alt_eff.candidates = (
        _splice_candidate(alt_eff, mechanism="normal", strength="weak_exonic"),
        _splice_candidate(speculative_fs, mechanism="exon_skip", strength="weak_exonic"),
    )

    assert is_speculative_splice_candidate(alt_eff.candidates[0]) is False
    assert is_speculative_splice_candidate(alt_eff.candidates[1]) is True
    assert effect_priority(alt_eff) == classification_priority(alt_eff)
    assert effect_priority(alt_eff) == effect_priority(canonical_eff)
    assert top_priority_effect([alt_eff, canonical_eff]) is canonical_eff


def test_canonical_splice_loss_and_rna_supported_candidates_keep_severity():
    """Canonical dinucleotide loss ('lost'), high-confidence predicted splice
    disruption ('predicted_loss_high'), and RNA-supported alternatives still
    contribute to effect_priority(), while low-confidence 'predicted_loss' does not."""
    tx = _synthetic_transcript("ENST00000000001", "GENE1-201", support_level=1)
    primary = _synthetic_substitution(tx, "p.E10V")
    alt_fs = SimpleNamespace(
        __class__=FrameShift,
        priority_class=FrameShift,
        transcript=tx,
        gene=tx.gene,
        gene_id=tx.gene_id,
    )

    # Low-confidence predicted_loss does not inflate priority
    low_pred = _splice_candidate(alt_fs, mechanism="exon_skip", strength="predicted_loss")
    assert is_speculative_splice_candidate(low_pred) is True
    primary.candidates = (
        _splice_candidate(primary, mechanism="normal", strength="predicted_loss"),
        low_pred,
    )
    assert effect_priority(primary) == classification_priority(primary)

    # High-confidence predicted_loss_high DOES promote priority
    high_pred = _splice_candidate(alt_fs, mechanism="exon_skip", strength="predicted_loss_high")
    assert is_speculative_splice_candidate(high_pred) is False
    primary.candidates = (
        _splice_candidate(primary, mechanism="normal", strength="predicted_loss_high"),
        high_pred,
    )
    assert effect_priority(primary) == classification_priority(alt_fs)

    # Canonical dinucleotide loss ('lost') DOES promote priority
    lost = _splice_candidate(alt_fs, mechanism="exon_skip", strength="lost")
    assert is_speculative_splice_candidate(lost) is False
    primary.candidates = (
        _splice_candidate(primary, mechanism="normal", strength="lost"),
        lost,
    )
    assert effect_priority(primary) == classification_priority(alt_fs)

    # RNA-supported weak_exonic exon_skip DOES promote priority
    rna_confirmed = _splice_candidate(
        alt_fs,
        mechanism="exon_skip",
        strength="weak_exonic",
        rna_support=("read_1",),
    )
    assert is_speculative_splice_candidate(rna_confirmed) is False
    primary.candidates = (
        _splice_candidate(primary, mechanism="normal", strength="weak_exonic"),
        rna_confirmed,
    )
    assert effect_priority(primary) == classification_priority(alt_fs)


def test_real_cftr_weak_donor_does_not_beat_missense_while_strong_donor_does():
    """On CFTR (Ensembl 81), weak donor +3 (Intronic) stays below missense
    Substitution while remaining preserved by drop_silent_and_noncoding();
    canonical donor +1 ('lost') still outranks Substitution."""
    genome = cached_release(81)
    cftr = genome.transcript_by_id("ENST00000003084")
    weak_donor = Variant("7", 117531117, "A", "C", genome).effect_on_transcript(cftr)
    strong_donor = Variant("7", 117531115, "G", "A", genome).effect_on_transcript(cftr)
    missense = Variant("7", 117531100, "T", "A", genome).effect_on_transcript(cftr)

    assert isinstance(weak_donor, Intronic)
    assert isinstance(strong_donor, Deletion)
    assert isinstance(missense, Substitution)

    # Weak donor +3 keeps its coding alternative in candidates and drop_silent_and_noncoding()
    assert any(isinstance(c.effect, Deletion) for c in weak_donor.candidates)
    assert list(EffectCollection([weak_donor]).drop_silent_and_noncoding()) == [weak_donor]
    assert effect_priority(weak_donor) == classification_priority(weak_donor)
    assert effect_priority(missense) > effect_priority(weak_donor)
    assert EffectCollection([weak_donor, missense]).top_priority_effect() is missense

    # Canonical donor +1 ('lost') still outranks missense
    assert effect_priority(strong_donor) > effect_priority(missense)
    assert EffectCollection([missense, strong_donor]).top_priority_effect() is strong_donor


def test_canonical_and_support_tie_breaking_hierarchy():
    """Verify full VEP-style canonical/support/length ordering:
    MANE_Select > MANE_Plus_Clinical > Ensembl_canonical > CCDS > TSL (1..5 > None)
    > CDS length > transcript length > exons > ends with '01' > lowest number."""
    ordered = [
        _synthetic_transcript("T01", "G-209", cds_len=1000, seq_len=1500, exons=5, tags=("MANE_Select",)),
        _synthetic_transcript("T02", "G-208", cds_len=1200, seq_len=1600, exons=6, tags=("MANE_Plus_Clinical",)),
        _synthetic_transcript("T03", "G-207", cds_len=1400, seq_len=1700, exons=7, tags=("Ensembl_canonical",)),
        _synthetic_transcript("T04", "G-206", cds_len=1600, seq_len=1800, exons=8, ccds_id="CCDS123"),
        _synthetic_transcript("T05", "G-205", cds_len=1800, seq_len=1900, exons=9, support_level=1),
        _synthetic_transcript("T06", "G-204", cds_len=2000, seq_len=2100, exons=10, support_level="2 (assigned to previous version 5)"),
        _synthetic_transcript("T07", "G-203", cds_len=2200, seq_len=2300, exons=11, support_level=3),
        _synthetic_transcript("T08", "G-202", cds_len=2400, seq_len=2500, exons=12, support_level=5),
        _synthetic_transcript("T09", "G-215", cds_len=3711, seq_len=6425, exons=15, support_level=None),
        _synthetic_transcript("T10", "G-207", cds_len=2718, seq_len=7344, exons=17, support_level=None),
        _synthetic_transcript("T11", "G-211", cds_len=2718, seq_len=6500, exons=17, support_level=None),
        _synthetic_transcript("T12", "G-201", cds_len=2718, seq_len=6500, exons=15, support_level=None),
        _synthetic_transcript("T13", "G-202", cds_len=2718, seq_len=6500, exons=15, support_level=None),
        _synthetic_transcript("T14", "G-203", cds_len=2718, seq_len=6500, exons=15, support_level=None),
    ]
    effects = [_synthetic_substitution(t) for t in ordered]

    # Every adjacent pair must strictly follow the hierarchy
    for higher, lower in zip(effects, effects[1:]):
        assert tie_breaking_sort_key_for_single_gene_effects(higher) > (
            tie_breaking_sort_key_for_single_gene_effects(lower)
        ), f"Expected {higher.transcript.id} > {lower.transcript.id}"
        assert multi_gene_effect_sort_key(higher) > multi_gene_effect_sort_key(lower)
        assert top_priority_effect([lower, higher]) is higher


def test_cds_length_beats_utr_length_and_exon_count():
    """Regression for the disjoint max_cds U max_seq union bug: an isoform with
    a shorter CDS must not win solely via a longer UTR and more exons."""
    longer_cds = _synthetic_transcript(
        "ENST00000649724", "ADAR-219", cds_len=3711, seq_len=6425, exons=15, support_level=None
    )
    longer_utr_more_exons = _synthetic_transcript(
        "ENST00000526905", "ADAR-207", cds_len=2718, seq_len=7344, exons=17, support_level=None
    )
    e_cds = _synthetic_substitution(longer_cds)
    e_utr = _synthetic_substitution(longer_utr_more_exons)
    assert top_priority_effect([e_utr, e_cds]) is e_cds


def test_tsl_priority_parsing_edge_cases():
    assert transcript_support_level_priority(_synthetic_substitution(_synthetic_transcript("T", "G-201", support_level=1))) == 5
    assert transcript_support_level_priority(_synthetic_substitution(_synthetic_transcript("T", "G-201", support_level=5))) == 1
    assert transcript_support_level_priority(_synthetic_substitution(_synthetic_transcript("T", "G-201", support_level="1 (assigned to previous version 8)"))) == 5
    assert transcript_support_level_priority(_synthetic_substitution(_synthetic_transcript("T", "G-201", support_level="NA"))) == 0
    assert transcript_support_level_priority(_synthetic_substitution(_synthetic_transcript("T", "G-201", support_level=None))) == 0
    assert transcript_support_level_priority(_synthetic_substitution(_synthetic_transcript("T", "G-201", support_level=True))) == 0


@pytest.mark.parametrize("annotator", ["dna", "fast"])
@pytest.mark.parametrize(
    "contig,pos,ref,alt,expected_peptide,expected_gene",
    [
        ("9", 21971154, "CCG", "C", "AELLLLHGGAQL", "CDKN2A"),
        ("2", 197402055, "G", "A", "AEAATLYGI", "SF3B1"),
        ("16", 18520978, "G", "A", "FIDSEPALV", "NOMO2"),
        ("7", 100819817, "G", "A", "LLESGGREDLTY", "EPHB4"),
        ("1", 154590263, "T", "A", "AERMGFTVVT", "ADAR"),
        ("15", 50643417, "T", "G", "ELHPRITQL", "TRPM7"),
        ("1", 120160393, "C", "T", "EVLQRGETL", "SEC22B"),
        ("15", 49282071, "G", "T", "SEEGTAKLIEF", "GALK2"),
        ("6", 33211511, "C", "A", "FRPHHLLV", "RING1"),
    ],
)
def test_biognosys_validated_colo829_and_hcc1395_peptides_top1(
        annotator, contig, pos, ref, alt, expected_peptide, expected_gene
):
    """Sanity check DNA top1 selection across Biognosys MS-validated COLO829
    and HCC1395 coding mutations under both 'dna' and 'fast' annotators."""
    genome = cached_release(95)
    variant = Variant(contig, pos, ref, alt, genome=genome)
    top = variant.effects(annotator=annotator).top_priority_effect()
    assert top.gene_name == expected_gene
    assert top.transcript.support_level == 1
    assert expected_peptide in (top.mutant_protein_sequence or "")


def test_weak_exonic_transcript_model_effect_priority_matches_primary():
    """End-to-end transcript_model check: a weak_exonic variant keeps its primary
    Substitution priority rather than inflating to speculative exon_skip/FrameShift."""
    from .test_transcript_model import Transcript, point, provider

    transcript = Transcript()
    variant = point(9, "A", "G")
    result = predict_transcript_model_effect(
        (variant,), transcript, sequence_provider=provider()
    )
    assert type(result) is Substitution
    assert len(result.candidates) > 1
    assert effect_priority(result) == classification_priority(result)
