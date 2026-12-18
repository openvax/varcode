"""Regression tests for SV CT/STRANDS breakend decoding and sequence-resolved INS (#879)."""

import warnings

import pytest
from pyensembl import cached_release

from varcode import StructuralVariant, load_vcf, predict_transcript_model_effect
from varcode.effects.structural import predict_structural_variant_effect
from varcode.effects import (
    ComplexSubstitution,
    FivePrimeUTR,
    FrameShift,
    GeneFusion,
    Insertion,
    Intronic,
    PrematureStop,
    StartLoss,
    StructuralVariantEffect,
    ThreePrimeUTR,
    TranslocationToIntergenic,
    Unresolved,
)
from varcode.nucleotides import reverse_complement
from varcode.structural_variant import Breakend
from varcode.sv_allele_parser import (
    decode_breakend_info_sides,
    decode_connection_type,
    decode_strands,
    parse_symbolic_alt,
)


def _write_vcf(path, records, header_lines=()):
    lines = [
        "##fileformat=VCFv4.2",
        "##reference=GRCh38",
        *header_lines,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        *records,
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return str(path)


@pytest.mark.parametrize(
    "token,expected",
    [
        ("3to5", ("left", "right")),
        ("5to3", ("right", "left")),
        ("3to3", ("left", "left")),
        ("5to5", ("right", "right")),
        ("3TO5", ("left", "right")),
        ("NtoN", None),
        (".", None),
        ("", None),
        ("unknown", None),
        (None, None),
    ],
)
def test_decode_connection_type(token, expected):
    assert decode_connection_type(token) == expected


@pytest.mark.parametrize(
    "value,expected",
    [
        ("+-", ("left", "right")),
        ("-+", ("right", "left")),
        ("++", ("left", "left")),
        ("--", ("right", "right")),
        ("+-:5", ("left", "right")),
        ("-+:12", ("right", "left")),
        ("++:7", ("left", "left")),
        ("--:1", ("right", "right")),
        (["+-:5"], ("left", "right")),
        ("++:3,++:4", ("left", "left")),
        (["++:3", "++:4"], ("left", "left")),
        ("++:3,--:4", None),
        (["++:3", "--:4"], None),
        ("+-:bad", None),
        ("+++", None),
        (".", None),
        ("", None),
        (None, None),
        (42, None),
    ],
)
def test_decode_strands(value, expected):
    assert decode_strands(value) == expected


def test_decode_breakend_info_sides_and_conflicts():
    assert decode_breakend_info_sides({"connection_type": "3to5"}) == ("left", "right")
    assert decode_breakend_info_sides({"CT": "5to3"}) == ("right", "left")
    assert decode_breakend_info_sides({"strands": "+-:5"}) == ("left", "right")
    assert decode_breakend_info_sides({"STRANDS": ["++:2"]}) == ("left", "left")
    assert decode_breakend_info_sides(
        {"connection_type": "3to5", "strands": "+-:9"}
    ) == ("left", "right")
    assert decode_breakend_info_sides(
        {"connection_type": "NtoN", "strands": "--"}
    ) == ("right", "right")
    assert decode_breakend_info_sides({"connection_type": "NtoN"}) is None
    assert decode_breakend_info_sides(None) is None

    with pytest.raises(ValueError, match="Conflicting breakend orientations"):
        decode_breakend_info_sides({"connection_type": "3to5", "strands": "-+"})


@pytest.mark.parametrize(
    "ct,expected",
    [
        ("3to5", ("left", "right")),
        ("5to3", ("right", "left")),
        ("3to3", ("left", "left")),
        ("5to5", ("right", "right")),
    ],
)
def test_symbolic_tra_decodes_ct_onto_junction_breakends(ct, expected):
    sv = parse_symbolic_alt(
        contig="chr3",
        start=75643343,
        ref="A",
        alt="<TRA>",
        info={"SVTYPE": "TRA", "CHR2": "chr8", "END": 98590122, "CT": ct},
        genome="GRCh38",
        convert_ucsc_contig_names=True,
    )
    assert sv is not None
    assert sv.info["connection_type"] == ct
    assert sv.junctions == (
        (
            Breakend("3", 75643343, expected[0]),
            Breakend("8", 98590122, expected[1]),
        ),
    )


@pytest.mark.parametrize(
    "strands,expected_info,expected_sides",
    [
        ("+-", "+-", ("left", "right")),
        ("-+", "-+", ("right", "left")),
        ("++", "++", ("left", "left")),
        ("--", "--", ("right", "right")),
        ("+-:5", "+-:5", ("left", "right")),
        (["+-:5"], "+-:5", ("left", "right")),
        (["++:3", "++:8"], "++:3,++:8", ("left", "left")),
    ],
)
def test_symbolic_tra_preserves_and_decodes_strands(
        strands, expected_info, expected_sides):
    sv = parse_symbolic_alt(
        contig="chr3",
        start=75643343,
        ref="A",
        alt="<TRA>",
        info={"SVTYPE": "TRA", "CHR2": "chr8", "POS2": 98590122, "STRANDS": strands},
        genome="GRCh38",
        convert_ucsc_contig_names=True,
    )
    assert sv is not None
    assert sv.info["strands"] == expected_info
    assert sv.junctions == (
        (
            Breakend("3", 75643343, expected_sides[0]),
            Breakend("8", 98590122, expected_sides[1]),
        ),
    )


def test_parse_symbolic_alt_rejects_malformed_strands_and_ignores_singular_strand():
    for bad in ("", [], [123], 5, True):
        with pytest.raises(ValueError, match="INFO/STRANDS"):
            parse_symbolic_alt(
                contig="3",
                start=100,
                ref="A",
                alt="<TRA>",
                info={"SVTYPE": "TRA", "CHR2": "8", "POS2": 200, "STRANDS": bad},
                genome="GRCh38",
            )

    # Sniffles2 INFO/STRAND (singular) encodes supporting-read strand bias, not
    # breakend orientation, and must not populate breakend keeps.
    sv = parse_symbolic_alt(
        contig="3",
        start=100,
        ref="A",
        alt="<TRA>",
        info={"SVTYPE": "TRA", "CHR2": "8", "POS2": 200, "STRAND": "+-"},
        genome="GRCh38",
    )
    assert sv is not None
    assert "strands" not in sv.info
    assert sv.junctions == ((Breakend("3", 100, None), Breakend("8", 200, None)),)


def test_load_vcf_decodes_ct_and_strands_with_declared_and_undeclared_headers(tmp_path):
    vcf_path = _write_vcf(
        tmp_path / "sv_orientations.vcf",
        [
            "chr3\t1000\tdelly_tra\tA\t<TRA>\t99\tPASS\tSVTYPE=TRA;CHR2=chr8;END=2000;CT=5to3",
            "chr3\t1100\tsniffles_tra\tA\t<TRA>\t99\tPASS\tSVTYPE=TRA;CHR2=chr8;POS2=2100;STRANDS=+-",
            "chr3\t1200\tlumpy_tra\tA\t<TRA>\t99\tPASS\tSVTYPE=TRA;CHR2=chr8;POS2=2200;STRANDS=++:6",
            "chr3\t1300\tinv_balanced\tA\t<INV>\t99\tPASS\tSVTYPE=INV;END=2300;STRANDS=++:3,--:4",
            "chr3\t1400\tinv_single\tA\t<INV>\t99\tPASS\tSVTYPE=INV;END=2400;CT=3to3",
        ],
        header_lines=[
            '##INFO=<ID=STRANDS,Number=.,Type=String,Description="BEDPE strands">',
        ],
    )
    vc = load_vcf(vcf_path, genome="GRCh38", parse_structural_variants=True)
    by_id = {vc.metadata[v]["id"]: v for v in vc}

    assert by_id["delly_tra"].junctions == (
        (Breakend("3", 1000, "right"), Breakend("8", 2000, "left")),
    )
    assert by_id["sniffles_tra"].info["strands"] == "+-"
    assert by_id["sniffles_tra"].junctions == (
        (Breakend("3", 1100, "left"), Breakend("8", 2100, "right")),
    )
    assert by_id["lumpy_tra"].info["strands"] == "++:6"
    assert by_id["lumpy_tra"].junctions == (
        (Breakend("3", 1200, "left"), Breakend("8", 2200, "left")),
    )
    assert len(by_id["inv_balanced"].junctions) == 2
    assert by_id["inv_single"].junctions == (
        (Breakend("3", 1400, "left"), Breakend("3", 2400, "left")),
    )


def test_mate_orientation_contradicting_info_raises_value_error():
    sv = StructuralVariant(
        contig="3",
        start=100,
        sv_type="BND",
        alt="<TRA>",
        mate_contig="8",
        mate_start=200,
        mate_orientation="]]",
        info={"connection_type": "3to5"},
        genome="GRCh38",
    )
    with pytest.raises(ValueError, match="contradicts breakend INFO orientation"):
        _ = sv.junctions


def test_oriented_symbolic_tra_drives_fusion_direction_and_suppresses_warning():
    g = cached_release(81)
    # BCR (chr22, +) and ABL1 (chr9, +) both on the forward strand.
    bcr = g.transcript_by_id("ENST00000305877")
    abl1 = g.transcript_by_id("ENST00000318560")
    bcr_pos = (bcr.exons[1].end + bcr.exons[2].start) // 2
    abl1_pos = (abl1.exons[0].end + abl1.exons[1].start) // 2

    # 3to5 / +- keeps left of BCR (5' end) and right of ABL1 (3' end) -> BCR-ABL1.
    for info in ({"connection_type": "3to5"}, {"strands": "+-:8"}):
        sv = StructuralVariant(
            bcr.contig, bcr_pos, "BND", alt="<TRA>",
            mate_contig=abl1.contig, mate_start=abl1_pos,
            info=info, genome=g,
        )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            effect = sv.effect_on_transcript(bcr)
        assert not any("can't read the breakend orientation" in str(w.message) for w in caught)
        assert isinstance(effect, GeneFusion)
        assert effect.five_prime_transcript.gene_name == "BCR"
        assert effect.three_prime_transcript.gene_name == "ABL1"

    # 5to3 / -+ keeps right of BCR (3' end) and left of ABL1 (5' end) -> ABL1-BCR.
    for info in ({"connection_type": "5to3"}, {"strands": "-+"}):
        sv = StructuralVariant(
            bcr.contig, bcr_pos, "BND", alt="<TRA>",
            mate_contig=abl1.contig, mate_start=abl1_pos,
            info=info, genome=g,
        )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            effect = sv.effect_on_transcript(bcr)
        assert not any("can't read the breakend orientation" in str(w.message) for w in caught)
        assert isinstance(effect, GeneFusion)
        assert effect.five_prime_transcript.gene_name == "ABL1"
        assert effect.three_prime_transcript.gene_name == "BCR"

    # 3to3 / ++ joins two 5' ends (incompatible sense-to-sense fusion) -> translocation
    # with retained 5' BCR fragment and no unknown-orientation warning.
    sv_3to3 = StructuralVariant(
        bcr.contig, bcr_pos, "BND", alt="<TRA>",
        mate_contig=abl1.contig, mate_start=abl1_pos,
        info={"connection_type": "3to3"}, genome=g,
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        effect_3to3 = sv_3to3.effect_on_transcript(bcr)
    assert not any("can't read the breakend orientation" in str(w.message) for w in caught)
    assert isinstance(effect_3to3, TranslocationToIntergenic)
    assert effect_3to3.mutant_transcript is not None
    assert effect_3to3.mutant_transcript.reference_segments[0].label == "translocation_5p"

    # DNA annotator mate_search_region respects decoded mate_keeps strand.
    dna_3to5 = StructuralVariant(
        bcr.contig, bcr_pos, "BND", alt="<TRA>",
        mate_contig=abl1.contig, mate_start=abl1_pos,
        info={"connection_type": "3to5"}, genome=g,
    ).effect_on_transcript(bcr)
    dna_3to3 = sv_3to3.effect_on_transcript(bcr)
    assert dna_3to5.mutant_transcript.evidence["mate_search_region"][3] == "+"
    assert dna_3to3.mutant_transcript.evidence["mate_search_region"][3] == "-"

    # Unoriented <TRA> (CT=NtoN) still warns.
    sv_unknown = StructuralVariant(
        bcr.contig, bcr_pos, "BND", alt="<TRA>",
        mate_contig=abl1.contig, mate_start=abl1_pos,
        info={"connection_type": "NtoN"}, genome=g,
    )
    with pytest.warns(UserWarning, match="can't read the breakend orientation"):
        sv_unknown.effect_on_transcript(bcr)


@pytest.mark.parametrize(
    "tx_id,ins_seq,expected_cls",
    [
        ("ENST00000397752", "GCA", ComplexSubstitution),  # MET (+), codon-splitting 3 bp
        ("ENST00000397752", "A", FrameShift),             # MET (+), 1 bp frameshift
        ("ENST00000288602", "GCA", Insertion),            # BRAF (-), codon-aligned 3 bp
        ("ENST00000288602", "A", FrameShift),             # BRAF (-), 1 bp frameshift
    ],
)
def test_sequence_resolved_ins_matches_structural_helper_and_dna(
        tx_id, ins_seq, expected_cls):
    g = cached_release(81)
    tx = g.transcript_by_id(tx_id)
    pos = tx.exons[4].start + 15
    sv = StructuralVariant(
        tx.contig, pos, "INS", alt="<INS>", alt_assembly=ins_seq, genome=g,
    )

    e_sv = predict_structural_variant_effect(sv, tx)
    e_tm = predict_transcript_model_effect((sv,), tx)
    e_dna = sv.effect_on_transcript(tx)

    assert isinstance(e_sv, StructuralVariantEffect)
    primary = e_sv.most_likely_effect
    assert isinstance(primary, expected_cls)
    assert isinstance(e_tm, expected_cls)
    assert isinstance(e_dna, expected_cls)
    assert primary.short_description == e_tm.short_description == e_dna.short_description
    assert primary.mutant_protein_sequence == e_tm.mutant_protein_sequence == e_dna.mutant_protein_sequence
    assert e_sv.mutant_protein_sequence == e_tm.mutant_protein_sequence
    assert e_sv.modifies_coding_sequence is True
    assert e_sv.modifies_protein_sequence is True
    assert e_sv.mutant_transcript is not None
    assert e_sv.mutant_transcript.cdna_sequence == e_tm.mutant_transcript.cdna_sequence


@pytest.mark.parametrize("tx_id", ["ENST00000397752", "ENST00000288602"])
def test_sequence_resolved_ins_premature_stop_on_both_strands(tx_id):
    g = cached_release(81)
    tx = g.transcript_by_id(tx_id)
    cds_start = min(tx.start_codon_spliced_offsets)
    exon = tx.exons[4]
    # Pick a genomic anchor whose cDNA insertion cut lands on a codon boundary.
    anchor = None
    for candidate in range(exon.start + 5, exon.end - 5):
        offset = tx.spliced_offset(candidate)
        cut = offset if tx.on_backward_strand else offset + 1
        if (cut - cds_start) % 3 == 0:
            anchor = candidate
            break
    assert anchor is not None
    # Genomic + strand sequence whose transcript-oriented sequence is TAA (stop).
    ins_seq = "TAA" if tx.strand == "+" else reverse_complement("TAA")
    sv = StructuralVariant(
        tx.contig, anchor, "INS", alt="<INS>", alt_assembly=ins_seq, genome=g,
    )
    e_sv = predict_structural_variant_effect(sv, tx)
    e_dna = sv.effect_on_transcript(tx)
    primary = e_sv.most_likely_effect
    assert isinstance(primary, PrematureStop)
    assert isinstance(e_dna, PrematureStop)
    assert primary.short_description == e_dna.short_description
    assert primary.mutant_protein_sequence == e_dna.mutant_protein_sequence


@pytest.mark.parametrize("tx_id", ["ENST00000397752", "ENST00000288602"])
def test_sequence_resolved_ins_utr_intronic_start_ambiguous_and_missing(tx_id):
    g = cached_release(81)
    tx = g.transcript_by_id(tx_id)

    # 5' UTR insertion
    first_exon = tx.exons[0]
    utr5_pos = first_exon.start + 5 if tx.strand == "+" else first_exon.end - 5
    e_utr5 = predict_structural_variant_effect(
        StructuralVariant(tx.contig, utr5_pos, "INS", alt="<INS>", alt_assembly="GCA", genome=g),
        tx,
    )
    assert isinstance(e_utr5.most_likely_effect, FivePrimeUTR)
    assert e_utr5.modifies_coding_sequence is False
    assert e_utr5.modifies_protein_sequence is False
    assert e_utr5.mutant_transcript.mutant_protein_sequence == tx.protein_sequence

    # 3' UTR insertion
    last_exon = tx.exons[-1]
    utr3_pos = last_exon.end - 5 if tx.strand == "+" else last_exon.start + 5
    e_utr3 = predict_structural_variant_effect(
        StructuralVariant(tx.contig, utr3_pos, "INS", alt="<INS>", alt_assembly="GCA", genome=g),
        tx,
    )
    assert isinstance(e_utr3.most_likely_effect, ThreePrimeUTR)
    assert e_utr3.modifies_coding_sequence is False
    assert e_utr3.modifies_protein_sequence is False
    assert e_utr3.mutant_transcript.mutant_protein_sequence == tx.protein_sequence

    # Start-codon-splitting insertions (MET + and BRAF -)
    sc_positions = sorted(tx.start_codon_positions)
    # Anchor at the lowest start-codon base: on + strand splits A|TG; on - strand splits CA|T (A|TG in tx).
    sc_anchor = sc_positions[0] if tx.strand == "+" else sc_positions[1]
    e_start_loss = predict_structural_variant_effect(
        StructuralVariant(tx.contig, sc_anchor, "INS", alt="<INS>", alt_assembly="CCC", genome=g),
        tx,
    )
    assert isinstance(e_start_loss.most_likely_effect, StartLoss)

    # Deep intronic insertion
    e0, e1 = sorted((tx.exons[3], tx.exons[4]), key=lambda e: e.start)
    intron_pos = (e0.end + e1.start) // 2
    e_intron = predict_structural_variant_effect(
        StructuralVariant(tx.contig, intron_pos, "INS", alt="<INS>", alt_assembly="GCA", genome=g),
        tx,
    )
    assert isinstance(e_intron, Intronic)

    # Ambiguous coding insertion stays Unresolved while preserving spliced cDNA
    mid_pos = tx.exons[4].start + 15
    e_ambig = predict_structural_variant_effect(
        StructuralVariant(tx.contig, mid_pos, "INS", alt="<INS>", alt_assembly="NNN", genome=g),
        tx,
    )
    assert isinstance(e_ambig.most_likely_effect, Unresolved)
    assert e_ambig.mutant_transcript is not None
    assert e_ambig.mutant_transcript.cdna_sequence is not None
    assert e_ambig.mutant_transcript.mutant_protein_sequence is None

    # Unresolved INS without alt_assembly stays Unresolved with no mutant transcript
    e_none = predict_structural_variant_effect(
        StructuralVariant(tx.contig, mid_pos, "INS", alt="<INS>", alt_assembly=None, genome=g),
        tx,
    )
    assert isinstance(e_none.most_likely_effect, Unresolved)
    assert e_none.mutant_transcript is None


def test_load_vcf_insseq_and_svinsseq_classify_in_structural_helper_and_dna(tmp_path):
    g = cached_release(81)
    met = g.transcript_by_id("ENST00000397752")
    braf = g.transcript_by_id("ENST00000288602")
    met_pos = met.exons[4].start + 15
    braf_pos = braf.exons[4].start + 15

    vcf_path = _write_vcf(
        tmp_path / "ins_sv.vcf",
        [
            f"chr7\t{met_pos}\tins_manta\tA\t<INS>\t99\tPASS\tSVTYPE=INS;END={met_pos};INSSEQ=GCA",
            f"chr7\t{met_pos}\tins_severus\tN\tGCA\t99\tPASS\tSVTYPE=INS;SVLEN=3",
            f"chr7\t{met_pos}\tins_pbsv\tN\tNGCA\t99\tPASS\tSVTYPE=INS;SVLEN=3",
            f"chr7\t{braf_pos}\tins_sniffles\tA\t<INS>\t99\tPASS\tSVTYPE=INS;END={braf_pos};SVINSSEQ=A",
        ],
    )
    vc = load_vcf(vcf_path, genome=g, parse_structural_variants=True)
    by_id = {vc.metadata[v]["id"]: v for v in vc}

    manta_sv = predict_structural_variant_effect(by_id["ins_manta"], met)
    manta_dna = by_id["ins_manta"].effect_on_transcript(met)
    assert isinstance(manta_sv.most_likely_effect, ComplexSubstitution)
    assert manta_sv.short_description == manta_dna.short_description
    for key in ("ins_severus", "ins_pbsv"):
        resolved = by_id[key].effect_on_transcript(met)
        assert resolved.mutant_protein_sequence == manta_dna.mutant_protein_sequence
        assert resolved.short_description == manta_dna.short_description

    sniffles_sv = predict_structural_variant_effect(by_id["ins_sniffles"], braf)
    sniffles_dna = by_id["ins_sniffles"].effect_on_transcript(braf)
    assert isinstance(sniffles_sv.most_likely_effect, FrameShift)
    assert sniffles_sv.short_description == sniffles_dna.short_description


def test_non_ins_alt_assembly_still_remains_unresolved():
    g = cached_release(81)
    cftr = g.transcript_by_id("ENST00000003084")
    sv = StructuralVariant(
        cftr.contig, cftr.exons[4].start - 10, "DEL",
        end=cftr.exons[4].end + 10, alt_assembly="ATGGCTTAA", genome=g,
    )
    effect = sv.effect_on_transcript(cftr)
    assert isinstance(effect.most_likely_effect, Unresolved)
    assert effect.mutant_transcript.cdna_sequence == "ATGGCTTAA"
    assert effect.mutant_transcript.evidence["source"] == "alt_assembly"
