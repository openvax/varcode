"""Transcript-relative DNA loci on GRCh38, Ensembl 81."""

import pytest

from varcode import ExonContext, InvalidContigError, StructuralVariant, Variant, parse_symbolic_alt

VPS13B = "ENST00000357162"  # +
TP53 = "ENST00000269305"    # -


def context_for(variant, transcript_id=VPS13B):
    context, = [c for c in variant.exon_contexts() if c.transcript.id == transcript_id]
    return context


def test_intronic_cpx_between_vps13b_exons():
    # HCC1395 call 7619, projected using only the reported bounds.
    v = StructuralVariant("8", 99034445, "CPX", 99034464, genome=81)
    c = context_for(v)
    assert isinstance(c, ExonContext)
    assert c.locus_kind == "reported_span" and not v.junctions
    assert c.is_intronic and not c.is_exonic
    assert c.intronic_intervals == ((99034445, 99034464),)
    assert c.flanking_exons == tuple(c.transcript.exons[1:3])
    assert c.distance_to_nearest_exon == 3959


def test_complex_span_crosses_four_exons_and_four_introns():
    # SURVIVOR call 5614. The opposite strand has a different exon chain.
    v = parse_symbolic_alt("6", 71295289, "N", "<INVDUP>",
                           {"SVTYPE": "INV", "END": 71305259}, genome=81)
    c = context_for(v, "ENST00000370435")
    assert c.is_mixed and c.is_intronic and c.is_exonic
    assert c.locus_kind == "reported_span"
    assert c.overlapping_exons == tuple(c.transcript.exons[3:7])
    assert c.flanking_exons == (c.transcript.exons[2],)
    assert c.downstream_exon is None
    assert c.exonic_intervals == (
        (71296317, 71296395), (71296495, 71296561),
        (71296672, 71296817), (71301386, 71305259))
    assert c.intronic_intervals == (
        (71295289, 71296316), (71296396, 71296494),
        (71296562, 71296671), (71296818, 71301385))
    other = context_for(v, "ENST00000412751")
    assert other.is_intronic and not other.is_exonic
    assert other.flanking_exons == tuple(other.transcript.exons[1:3])


def test_snv_and_normalized_deletion_at_exon_edge():
    c = context_for(Variant("8", 99038423, "G", "A", genome=81))
    exons = c.transcript.exons
    assert c.overlapping_exons == (exons[2],)
    assert c.flanking_exons == (exons[1], exons[3])
    assert c.exonic_intervals == ((99038423, 99038423),)
    assert not c.is_intronic and c.distance_to_nearest_exon == 0

    d = context_for(Variant("8", 99038420, "AAGGA", "A", genome=81))
    assert (d.start, d.end) == (99038421, 99038424)
    assert d.intronic_intervals == ((99038421, 99038422),)
    assert d.exonic_intervals == ((99038423, 99038424),)
    assert d.is_mixed and d.flanking_exons == c.flanking_exons
    symbolic = parse_symbolic_alt("8", 99038420, "A", "<DEL>", {"END": 99038424}, genome=81)
    assert context_for(symbolic) == d


@pytest.mark.parametrize("kind", ["DEL", "DUP", "INV", "CNV"])
def test_symbolic_span_excludes_exonic_vcf_padding(kind):
    v = parse_symbolic_alt("8", 99013935, "N", f"<{kind}>", {"END": 99013942}, genome=81)
    c = context_for(v)
    assert (c.start, c.end) == (99013936, 99013942)
    assert c.is_intronic and not c.is_exonic
    assert c.distance_to_nearest_exon == 1
    assert c.flanking_exons == tuple(c.transcript.exons[1:3])


def test_reverse_strand_partial_exons_and_intervening_exon():
    c = context_for(StructuralVariant("17", 7676271, "DEL", 7676523, genome=81), TP53)
    exons = c.transcript.exons
    assert c.overlapping_exons == tuple(exons[1:4])
    assert c.flanking_exons == (exons[0], exons[4])
    assert c.exonic_intervals == ((7676521, 7676523), (7676382, 7676403), (7676271, 7676272))
    assert c.intronic_intervals == ((7676404, 7676520), (7676273, 7676381))


def test_intronic_endpoints_still_capture_internal_exon():
    c = context_for(StructuralVariant("17", 7676381, "INV", 7676404, genome=81), TP53)
    assert c.is_mixed
    assert c.exonic_intervals == ((7676382, 7676403),)
    assert c.intronic_intervals == ((7676404, 7676404), (7676381, 7676381))
    assert c.flanking_exons == (c.transcript.exons[1], c.transcript.exons[3])


def test_whole_transcript_clips_external_bases():
    c = context_for(StructuralVariant("17", 7668400, "DEL", 7687540, genome=81), TP53)
    assert c.flanking_exons == ()
    assert c.overlapping_exons == tuple(c.transcript.exons)
    assert c.exonic_intervals == tuple(c.transcript.exon_intervals)
    bases = sum(b - a + 1 for a, b in c.exonic_intervals + c.intronic_intervals)
    assert bases == 7687538 - 7668402 + 1


@pytest.mark.parametrize("contig,anchor,tx", [
    ("8", 99013935, VPS13B), ("8", 99038422, VPS13B),
    ("17", 7676520, TP53), ("17", 7676403, TP53)])
def test_insertion_right_at_either_splice_boundary(contig, anchor, tx):
    for v in (Variant(contig, anchor, "A", "AT", genome=81),
              Variant(contig, anchor + 1, "A", "TA", genome=81),
              StructuralVariant(contig, anchor, "INS", genome=81)):
        c = context_for(v, tx)
        assert c.locus_kind == "insertion" and c.start == c.end == anchor
        assert c.is_splice_boundary and c.distance_to_nearest_exon == 0
        assert not c.is_intronic and not c.is_exonic
        assert c.intronic_intervals == c.exonic_intervals == ()
        assert c.flanking_exons == tuple(c.transcript.exons[1:3])


def test_insertion_inside_exon_or_intron():
    c = context_for(Variant("8", 99013934, "", "CC", genome=81))
    assert c.is_exonic and not c.is_intronic
    assert c.overlapping_exons == (c.transcript.exons[1],)
    assert c.intronic_intervals == c.exonic_intervals == ()
    c = context_for(Variant("8", 99013936, "", "CC", genome=81))
    assert c.is_intronic and not c.is_exonic
    assert c.distance_to_nearest_exon == 1
    assert c.intronic_intervals == c.exonic_intervals == ()


def test_breakends_own_separate_loci_even_on_one_transcript():
    v = StructuralVariant("8", 99013935, "BND", mate_contig="8", mate_start=99038423, genome=81)
    contexts = [c for c in v.exon_contexts() if c.transcript.id == VPS13B]
    assert [(c.locus_kind, c.start, c.end) for c in contexts] == [
        ("breakend", 99013935, 99013935), ("breakend", 99038423, 99038423)]
    assert all(not c.is_intronic for c in contexts)
    half = parse_symbolic_alt("8", 99013935, "A", "A[8:99038423[", genome=81)
    assert context_for(half).start == 99013935


def test_translocation_uses_each_contigs_own_transcripts():
    v = parse_symbolic_alt("8", 99013935, "N", "<TRA>",
                           {"CHR2": "17", "END": 7676404}, genome=81)
    assert context_for(v).is_exonic
    c = context_for(v, TP53)
    assert c.is_intronic and c.start == c.end == 7676404
    assert c.distance_to_nearest_exon == 1


def test_equivalent_repeat_insertions_keep_their_supplied_placement():
    # A COLO829BL caller pair. One cut lies just outside this transcript.
    inside = Variant("1", 113764615, "AT", "ATT", genome=81)
    outside = Variant("1", 113764615, "A", "AT", genome=81)
    tx = "ENST00000476412"
    assert context_for(inside, tx).is_exonic
    assert tx not in {c.transcript.id for c in outside.exon_contexts()}


def test_empty_and_missing_loci():
    assert Variant("8", 99013935, "A", "A", genome=81).exon_contexts() == ()
    assert Variant("8", 1, "A", "G", genome=81).exon_contexts() == ()
    v = Variant("17", 7687538, "", "T", genome=81)
    assert TP53 not in {c.transcript.id for c in v.exon_contexts()}
    with pytest.raises(InvalidContigError):
        Variant("missing_contig", 1, "T", "C", genome=81).exon_contexts()
