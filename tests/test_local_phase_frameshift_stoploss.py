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

"""Local phase partitioning for somatic frameshifts and stop-loss variants."""

import pytest
from pyensembl import Genome as AnnotationGenome

from varcode import Genome, Unresolved, Variant
from varcode.effects.codon_tables import STANDARD
from varcode.germline_phasing import PhasePartition
from varcode.nucleotides import reverse_complement
from varcode.prediction_refinement import partition_local_phase_blocks
from varcode.transcript_model import predict_transcript_model_effect


UTR5 = "ACGTAC"
# 16 coding codons (offsets 0..47) + TAA stop (48..50) + 18 bp 3' UTR (51..68).
# Deleting CDS offset 19 (C in codon 6 GCT) shifts CDS offset 33 into the 3rd
# base of shifted codon 10 (TGC), where C>A creates a TGA stop in the shifted
# frame while remaining a sense CAG>AAG (Q>K) substitution in the reference frame.
CODING = (
    "ATG"
    + "GCT" * 6
    + "GCG" * 3
    + "CTG"
    + "CAG"
    + "GCG" * 4
    + "TAA"
)
# In-frame 3' UTR has CAG at offsets 54..56 (where C>T creates an in-frame TAG
# stop for a stop-loss variant) and TGA at offsets 60..62; in the -1 shifted
# frame, offsets 64..66 form a TGA stop.
UTR3 = "GCGCAGGCGTGAATGAGCG"
CDNA = UTR5 + CODING + UTR3
CONTIG_LEN = 200
TX_START = 51
TX_END = TX_START + len(CDNA) - 1


def _translate(seq):
    protein = []
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i : i + 3]
        if codon in STANDARD.stop_codons:
            break
        protein.append(STANDARD.forward_table[codon])
    return "".join(protein)


def _cdna_to_genomic(cdna_offset, strand):
    if strand == "+":
        return TX_START + cdna_offset
    return TX_END - cdna_offset


def _make_variant(genome, strand, cdna_offset, ref_tx, alt_tx):
    gpos = _cdna_to_genomic(cdna_offset, strand)
    if strand == "-":
        ref_g = reverse_complement(ref_tx) if ref_tx else ""
        alt_g = reverse_complement(alt_tx) if alt_tx else ""
    else:
        ref_g, alt_g = ref_tx, alt_tx
    return Variant("1", gpos, ref_g, alt_g, genome=genome)


@pytest.fixture(scope="module", params=["+", "-"])
def synthetic_tx(request, tmp_path_factory):
    strand = request.param
    directory = tmp_path_factory.mktemp("local_phase_%s" % ("plus" if strand == "+" else "minus"))

    exon_seq = CDNA if strand == "+" else reverse_complement(CDNA)
    contig_seq = "A" * (TX_START - 1) + exon_seq + "A" * (CONTIG_LEN - TX_END)
    cds_start_g = _cdna_to_genomic(len(UTR5), strand)
    cds_last_sense_g = _cdna_to_genomic(len(UTR5) + len(CODING) - 4, strand)
    stop_start_g = _cdna_to_genomic(len(UTR5) + len(CODING) - 3, strand)
    stop_end_g = _cdna_to_genomic(len(UTR5) + len(CODING) - 1, strand)
    start_end_g = _cdna_to_genomic(len(UTR5) + 2, strand)

    attrs = (
        'gene_id "G1"; gene_name "G1"; gene_biotype "protein_coding"; '
        'transcript_id "T1"; transcript_name "G1-201"; '
        'transcript_biotype "protein_coding";'
    )

    def row(feature, a, b, frame=".", extra=""):
        lo, hi = min(a, b), max(a, b)
        return "\t".join(("1", "test", feature, str(lo), str(hi), ".", strand, str(frame), attrs + extra))

    rows = [
        row("gene", TX_START, TX_END),
        row("transcript", TX_START, TX_END),
        row("exon", TX_START, TX_END, extra=' exon_number "1"; exon_id "T1.E1";'),
        row("CDS", cds_start_g, cds_last_sense_g, frame=0, extra=' protein_id "P1";'),
        row("start_codon", cds_start_g, start_end_g, frame=0),
        row("stop_codon", stop_start_g, stop_end_g, frame=0),
    ]
    (directory / "annotation.gtf").write_text("\n".join(rows) + "\n")
    (directory / "transcripts.fa").write_text(">T1\n%s\n" % CDNA)
    (directory / "proteins.fa").write_text(">P1\n%s\n" % _translate(CODING))

    ann = AnnotationGenome(
        reference_name="synth",
        annotation_name=directory.name,
        gtf_path_or_url=str(directory / "annotation.gtf"),
        transcript_fasta_paths_or_urls=[str(directory / "transcripts.fa")],
        protein_fasta_paths_or_urls=[str(directory / "proteins.fa")],
        cache_directory_path=str(directory),
    )
    ann.index()
    genome = Genome(ann, fasta={"1": contig_seq}, verify=False)
    tx = genome.transcript_by_id("T1")
    return strand, genome, tx


def test_frameshift_keeps_downstream_and_utr3_germline_snvs_local(synthetic_tx):
    strand, genome, tx = synthetic_tx
    cds_start = len(UTR5)

    # Somatic 1bp deletion at CDS offset 19 (codon 6: GCT -> GT)
    somatic_fs = _make_variant(genome, strand, cds_start + 19, "C", "")
    # 3 unrelated upstream germline SNVs (codons 1, 2, 3: GCT -> CCT)
    upstream = tuple(
        _make_variant(genome, strand, cds_start + 3 * codon, "G", "C")
        for codon in (1, 2, 3)
    )
    # Downstream germline SNV at CDS offset 33 (CAG -> AAG in ref, TGC -> TGA stop in shifted frame)
    downstream_stop = _make_variant(genome, strand, cds_start + 33, "C", "A")
    # 3' UTR germline SNV at CDS offset 54 (CAG -> TAG)
    utr3_snv = _make_variant(genome, strand, cds_start + 54, "C", "T")

    split = partition_local_phase_blocks(
        (somatic_fs,), tx, PhasePartition(germline=(*upstream, downstream_stop, utr3_snv))
    )
    interacting = set(split.interacting_phase.germline)
    assert downstream_stop in interacting
    assert utr3_snv in interacting
    assert not any(v in interacting for v in upstream)
    assert split.n_open_blocks == len(upstream)

    # End-to-end bounded local query must preserve both trans (long) and cis (truncated) frameshifts
    capped = predict_transcript_model_effect(
        (somatic_fs,),
        tx,
        germline_variants=(*upstream, downstream_stop),
        max_phase_hypotheses=2,
    )
    assert isinstance(capped, Unresolved)
    assert capped.mechanism == "hypothesis_limit"

    qr = capped.query_outcomes(max_outcomes=5, max_work=16)
    assert qr.search_status == "certified_local"
    assert qr.n_open_phase_blocks == len(upstream)
    proteins = {o.effect.mutant_protein_sequence for o in qr.outcomes}
    assert len(proteins) == 2
    assert min(len(p) for p in proteins) == 10
    assert max(len(p) for p in proteins) > 10


def test_stoploss_keeps_utr3_germline_snvs_local(synthetic_tx):
    strand, genome, tx = synthetic_tx
    cds_start = len(UTR5)

    # Somatic stop-loss SNV at CDS offset 48 (TAA -> CAA)
    somatic_sl = _make_variant(genome, strand, cds_start + 48, "T", "C")
    upstream = tuple(
        _make_variant(genome, strand, cds_start + 3 * codon, "G", "C")
        for codon in (1, 2, 3)
    )
    # 3' UTR germline SNV at CDS offset 54 (CAG -> TAG, truncates stop-loss extension)
    utr3_stop = _make_variant(genome, strand, cds_start + 54, "C", "T")

    split = partition_local_phase_blocks(
        (somatic_sl,), tx, PhasePartition(germline=(*upstream, utr3_stop))
    )
    assert set(split.interacting_phase.germline) == {utr3_stop}
    assert split.n_open_blocks == len(upstream)

    capped = predict_transcript_model_effect(
        (somatic_sl,),
        tx,
        germline_variants=(*upstream, utr3_stop),
        max_phase_hypotheses=2,
    )
    assert isinstance(capped, Unresolved)
    assert capped.mechanism == "hypothesis_limit"

    qr = capped.query_outcomes(max_outcomes=5, max_work=16)
    assert qr.search_status == "certified_local"
    assert qr.n_open_phase_blocks == len(upstream)
    proteins = {o.effect.mutant_protein_sequence for o in qr.outcomes}
    assert len(proteins) == 2
    assert {len(p) for p in proteins} == {18, 20}


def test_inframe_missense_still_leaves_downstream_and_utr3_open(synthetic_tx):
    strand, genome, tx = synthetic_tx
    cds_start = len(UTR5)

    somatic_snv = _make_variant(genome, strand, cds_start + 18, "G", "C")
    downstream_snv = _make_variant(genome, strand, cds_start + 33, "C", "A")
    utr3_snv = _make_variant(genome, strand, cds_start + 54, "C", "T")

    split = partition_local_phase_blocks(
        (somatic_snv,), tx, PhasePartition(germline=(downstream_snv, utr3_snv))
    )
    assert split.interacting_blocks == ()
    assert split.n_open_blocks == 2
