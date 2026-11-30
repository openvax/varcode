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
from pyensembl import cached_release

from varcode import (
    EffectCandidate,
    ExonRef,
    GermlineContext,
    MutantTranscript,
    SpliceEvent,
    SpliceEventCollection,
    Unresolved,
    Variant,
    discover_splice_events,
)
from varcode.effects import Deletion

ensembl_grch38 = cached_release(81)


@pytest.fixture(scope="module")
def cftr_transcript():
    return ensembl_grch38.transcript_by_id("ENST00000003084")


def test_cftr_donor_plus_1_discovers_exon_without_prior_number(cftr_transcript):
    variant = Variant("7", 117_531_115, "G", "A", genome=ensembl_grch38)
    effect = variant.effect_on_transcript(cftr_transcript)

    se = effect.splice_events
    assert isinstance(se, SpliceEventCollection)
    assert bool(se) is True
    assert se.transcript_id == "ENST00000003084"
    assert se.annotation_source.lower() == "ensembl"
    assert se.annotation_release == 81
    assert se.assembly == "GRCh38"

    # Affected donor site discovered directly from variant + transcript
    assert len(se.affected_sites) == 1
    site = se.affected_sites[0]
    assert site.side == "donor"
    assert site.offset_bp == 1
    assert site.region == "canonical_donor"
    assert site.exon.exon_id == "ENSE00000718611"
    assert site.exon.ordinal == 4
    assert site.exon.contig == "7"
    assert site.exon.start == 117_530_899
    assert site.exon.end == 117_531_114
    assert site.exon.strand == "+"
    assert site.exon.coordinate_system == "1-based inclusive"
    assert "+1 after ENSE00000718611" in site.relationship_to_variant

    # Exon skip discovered with NO exon argument
    skips = se.exon_skips()
    assert len(skips) == 1
    skip = skips[0]
    assert isinstance(skip, SpliceEvent)
    assert skip.kind == "exon_skip"
    assert skip.exons == (site.exon,)
    assert skip.within_mechanism_rank == 1
    assert skip.within_mechanism_tied is False
    assert skip.overall_rank == 1
    assert skip.overall_tied is False
    assert len(skip.original_junctions) == 2
    assert len(skip.predicted_junctions) == 1
    assert skip.predicted_junctions[0].as_tuple == ("7", 117_509_143, 117_534_275, "+")

    # Retrieve the 1,408-aa predicted skip product (72-aa deletion from 1,480-aa reference)
    assert len(skip.protein_candidates) == 1
    prot = skip.protein_candidates[0].effect.mutant_protein_sequence
    assert prot is not None
    assert len(prot) == 1408
    assert len(cftr_transcript.protein_sequence) == 1480

    # Secondary filtering by returned ExonRef, exon_id, genomic locus, and ordinal
    assert se.exon_skips(exon=skip.exons[0]) == skips
    assert se.exon_skips(exon="ENSE00000718611") == skips
    assert se.exon_skips(exon=("7", 117_530_899, 117_531_114)) == skips
    assert se.exon_skips(exon=("chr7", 117_530_899, 117_531_114, "+")) == skips
    assert se.exon_skips(exon=4) == skips
    assert se.exon_skips(exon="ENSE00000000000") == ()
    assert se.exon_skips(exon=99) == ()

    # Other splice mechanisms also accessible
    assert len(se.preserved_splicing()) == 1
    assert se.preserved_splicing()[0].overall_rank > skip.overall_rank
    assert len(se.intron_retentions()) == 1
    assert len(se.cryptic_sites()) == 1

    # Display & JSON serialization
    assert "ENSE00000718611" in str(se)
    assert "varcode-splice-events" in se._repr_html_()
    assert json.loads(json.dumps(se.to_dict()))["transcript_id"] == "ENST00000003084"


def test_dual_ranking_distinguishes_adjacent_cftr_variants(cftr_transcript):
    """Both adjacent variants discover ENSE00000718611 as #1 skip candidate,
    but preserved splicing ranks #1 for last-exonic-base while skipping ranks #1 for donor +1."""
    exonic_snv = Variant("7", 117_531_114, "G", "A", genome=ensembl_grch38)
    donor_snv = Variant("7", 117_531_115, "G", "A", genome=ensembl_grch38)

    se_exonic = exonic_snv.effect_on_transcript(cftr_transcript).splice_events
    se_donor = donor_snv.effect_on_transcript(cftr_transcript).splice_events

    skip_exonic = se_exonic.exon_skips()[0]
    skip_donor = se_donor.exon_skips()[0]

    assert skip_exonic.exons[0].exon_id == "ENSE00000718611"
    assert skip_donor.exons[0].exon_id == "ENSE00000718611"

    # Conditional on skipping, both rank exon 4 #1
    assert skip_exonic.within_mechanism_rank == 1
    assert skip_donor.within_mechanism_rank == 1

    # Overall vs preserved splicing / retention / cryptic:
    assert se_exonic.preserved_splicing()[0].overall_rank == 1
    assert skip_exonic.overall_rank == 2
    assert skip_donor.overall_rank == 1
    assert se_donor.preserved_splicing()[0].overall_rank > 1

    # Exonic donor -1 relationship string is clear
    assert "-1 inside ENSE00000718611 (last exonic base)" in se_exonic.affected_sites[0].relationship_to_variant


def test_alternative_transcripts_preserve_transcript_context():
    variant = Variant("7", 117_531_115, "G", "A", genome=ensembl_grch38)
    effects = variant.effects()
    splice_by_tx = {
        e.transcript_id: e.splice_events
        for e in effects
        if e.splice_events
    }
    assert "ENST00000003084" in splice_by_tx
    # Verify every transcript's splice_events keeps its own transcript_id & local ordinal
    for tx_id, se in splice_by_tx.items():
        assert se.transcript_id == tx_id
        for ev in se:
            assert ev.transcript_id == tx_id
            for ex in ev.exons:
                assert ex.transcript_id == tx_id


def test_reverse_strand_splice_events_use_ascending_coordinates():
    tp53_tx = ensembl_grch38.transcript_by_id("ENST00000269305")
    assert tp53_tx.on_backward_strand
    ex2 = tp53_tx.exons[1]
    variant = Variant(tp53_tx.contig, ex2.start - 1, "C", "T", genome=ensembl_grch38)
    effect = variant.effect_on_transcript(tp53_tx)

    se = effect.splice_events
    assert len(se.affected_sites) == 1
    site = se.affected_sites[0]
    assert site.side == "donor"
    assert site.offset_bp == 1
    assert site.exon.strand == "-"
    assert site.exon.start <= site.exon.end
    assert site.exon.ordinal == 2

    skips = se.exon_skips()
    assert len(skips) == 1
    skip = skips[0]
    assert skip.exons[0].exon_id == ex2.exon_id
    for j in skip.original_junctions + skip.predicted_junctions:
        assert j.start <= j.end
        assert j.strand == "-"


def test_phased_multiple_proteins_do_not_inflate_single_exon_skip(cftr_transcript):
    """Two germline phase states producing two distinct proteins for the same exon-4 skip
    collapse into ONE SpliceEvent with 2 protein_candidates."""
    donor = Variant("7", 117_531_115, "G", "A", genome=ensembl_grch38)
    # Germline SNV in a later exon (still unphased with donor) so skip produces 2 protein sequences
    stop_pos = min(cftr_transcript.stop_codon_positions) - 3
    offset = cftr_transcript.spliced_offset(stop_pos)
    ref_base = cftr_transcript.sequence[offset]
    alt_base = "A" if ref_base != "A" else "C"
    germline = Variant("7", stop_pos, ref_base, alt_base, genome=ensembl_grch38)
    ctx = GermlineContext.from_variants([germline], reference_name="GRCh38")

    effect = donor.effect_on_transcript(cftr_transcript, germline=ctx)
    skips = effect.splice_events.exon_skips()
    assert len(skips) == 1
    skip = skips[0]
    assert skip.exons[0].exon_id == "ENSE00000718611"
    assert len(skip.protein_candidates) == 2
    assert len({c.effect.mutant_protein_sequence for c in skip.protein_candidates}) == 2
    # Event weight / rank is not inflated by having 2 protein isoforms
    assert skip.within_mechanism_rank == 1
    assert skip.overall_rank == 1


def test_novel_rna_junction_without_exon_id_and_tied_skips(cftr_transcript):
    variant = Variant("7", 117_531_115, "G", "A", genome=ensembl_grch38)
    # Construct two tied skip events + one novel unannotated RNA junction (no invented exon_id!)
    ex4 = cftr_transcript.exons[3]
    ex5 = cftr_transcript.exons[4]

    e_skip_4 = Deletion(variant, cftr_transcript, 91, cftr_transcript.protein_sequence[91:163])
    e_skip_4.mutant_transcript = MutantTranscript(
        reference_transcript=cftr_transcript,
        reference_segments=(),
        evidence={"novel_junctions": (("7", ex4.start - 10, ex4.end + 10, "+"),)},
    )
    e_skip_5 = Deletion(variant, cftr_transcript, 163, cftr_transcript.protein_sequence[163:190])
    e_skip_5.mutant_transcript = MutantTranscript(
        reference_transcript=cftr_transcript,
        reference_segments=(),
        evidence={"novel_junctions": (("7", ex5.start - 10, ex5.end + 10, "+"),)},
    )
    e_novel = Unresolved(
        variant,
        cftr_transcript,
        mechanism="rna_transcript_comparison",
        reason="Observed novel junction",
    )
    e_novel.mutant_transcript = MutantTranscript(
        reference_transcript=cftr_transcript,
        reference_segments=(),
        evidence={
            "novel_junctions": (("7", 117_531_500, 117_533_900, "+"),),
            "novel_exon_interval": ("7", 117_532_000, 117_532_150, "+"),
        },
    )

    c_skip_4 = EffectCandidate(
        effect=e_skip_4,
        source="varcode.dna",
        evidence={"rank": 0},
        mechanisms=("exon_skip",),
        uncertainty=("splicing",),
    )
    c_skip_5 = EffectCandidate(
        effect=e_skip_5,
        source="varcode.dna",
        evidence={"rank": 0},
        mechanisms=("exon_skip",),
        uncertainty=("splicing",),
    )
    c_novel = EffectCandidate(
        effect=e_novel,
        source="isovar",
        evidence={"rna_observation": {"source": "isovar", "read_count": 7}},
        mechanisms=("normal",),
        uncertainty=("splicing",),
    )

    wrapper = Deletion(variant, cftr_transcript, 91, cftr_transcript.protein_sequence[91:163])
    wrapper.candidates = (c_skip_4, c_skip_5, c_novel)

    se = discover_splice_events(wrapper)

    # Novel RNA junction ranks ahead of DNA-only candidates and never invents an exon_id!
    novels = se.novel_junctions()
    assert len(novels) == 1
    novel = novels[0]
    assert novel.kind == "novel_junction"
    assert novel.is_novel is True
    assert novel.exons[0].exon_id is None
    assert novel.exons[0].is_novel is True
    assert novel.exons[0].start == 117_532_000
    assert novel.exons[0].end == 117_532_150
    assert novel.predicted_junctions[0].as_tuple == ("7", 117_531_500, 117_533_900, "+")
    assert novel.overall_rank == 1

    # Both exon skips are tied within exon_skip and overall
    skips = se.exon_skips()
    assert len(skips) == 2
    assert skips[0].within_mechanism_rank == 1 and skips[0].within_mechanism_tied is True
    assert skips[1].within_mechanism_rank == 1 and skips[1].within_mechanism_tied is True
    assert skips[0].overall_rank == skips[1].overall_rank
    assert skips[0].overall_tied is True and skips[1].overall_tied is True
    assert {s.exons[0].exon_id for s in skips} == {ex4.exon_id, ex5.exon_id}


def test_non_splice_variant_and_legacy_fast_annotator(cftr_transcript):
    # Plain interior missense has empty splice_events
    plain = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38).effect_on_transcript(
        cftr_transcript
    )
    assert not plain.splice_events
    assert plain.splice_events.exon_skips() == ()
    assert plain.splice_events.format("compact") == "no splice events"

    # Legacy fast annotator SpliceOutcomeSet also supports exon discovery!
    fast_eff = Variant("7", 117_531_115, "G", "A", genome=ensembl_grch38).effect_on_transcript(
        cftr_transcript, annotator="fast"
    )
    skips = fast_eff.splice_events.exon_skips()
    assert len(skips) == 1
    assert skips[0].exons[0].exon_id == "ENSE00000718611"
    assert skips[0].exons[0].ordinal == 4
