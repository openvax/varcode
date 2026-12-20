"""Legacy Sniffles and SURVIVOR representations from SEQC2 (#892)."""

from pathlib import Path

import pytest
from pyensembl import cached_release

from varcode import (
    StructuralVariant, VariantCollection, compare_variant_sequences, load_vcf, parse_symbolic_alt,
)
from varcode.effects import Unresolved
from varcode.effects.structural import predict_structural_variant_effect
from varcode.genomic_layout import GenomicLayout, LayoutSegment, UnsupportedLayoutEdit


SEQC2 = Path(__file__).parent / "data" / "seqc2-sniffles.vcf"


@pytest.mark.parametrize("include_info", [True, False])
def test_sniffles_calls_keep_source_alleles_and_coordinates(include_info):
    calls = load_vcf(SEQC2, include_info=include_info, parse_structural_variants=True,
                     chunk_size=2, sort_key=None)
    assert len(calls) == 11
    by_id = {calls.metadata[v]["id"]: v for v in calls}
    assert all(isinstance(v, StructuralVariant) for v in calls)
    for key, pos, end in [("7", 714339, 714392), ("1331", 68062, 68114)]:
        v = by_id[key]
        assert v.sv_type == "DEL"
        assert v.original_alt == "N" and len(v.original_ref) > 1
        assert (v.start, v.end, v.affected_start, v.affected_end) == (pos, end, pos + 1, end)
        assert v.length == end - pos
    assert by_id["7"].original_ref == "CCCTAATCATTATGTGTAATTACAATTACATAGAAGAATATGAGACATTTC"
    for key, v in by_id.items():
        if key not in ("7", "1331"):
            assert v.sv_type == "CPX"
            assert v.mate_contig is None and v.junctions == ()
            assert v.alt_assembly is None and v.length is None
    assert by_id["965"].original_alt == "<DEL/INV>"
    assert "ALT=<DEL/INV>" in str(by_id["965"])
    assert "CPX" not in str(by_id["965"])
    assert by_id["965"].info["svtype"] == "DEL"
    assert by_id["965"].info["symbolic_subtype"] == "DEL/INV"
    assert by_id["965"].breakpoints == (("1", 192002873), ("1", 192003191))
    assert by_id["16138"].original_alt == "<INVDUP>"
    assert by_id["16138"].info["svtype"] == "INV"
    assert by_id["4478"].start == by_id["4478"].end == 555194
    assert by_id["1558"].info["svtype"] == "DUP/INS"
    assert by_id["8624"].info["svtype"] == "DUP"
    assert by_id["8624"].original_alt.startswith("TCACAGCA")
    restored = VariantCollection.from_json(calls.to_json())
    assert list(restored) == list(calls)
    assert [v.info for v in restored] == [v.info for v in calls]


def test_sniffles_small_variant_mode_warns_and_skips():
    with pytest.warns(UserWarning, match="Skipped 11 .*resolved"):
        assert not load_vcf(SEQC2)


def test_placeholder_deletion_requires_caller_and_valid_interval(tmp_path):
    info = {"SVTYPE": "DEL", "END": 107, "SVLEN": -6}
    for fields in (info, dict(info, SVMETHOD="other"), dict(info, SVMETHOD="Sniffles2")):
        assert parse_symbolic_alt("1", 101, "ACGTTG", "N", info=fields) is None
    assert parse_symbolic_alt("1", 101, "ACGTTG", "N", info=dict(info, SVMETHOD="other"),
                              vcf_sources=("Sniffles",)) is None
    legacy = dict(info, SVMETHOD="Snifflesv1.0.11")
    assert parse_symbolic_alt("1", 101, "A", "N", info=legacy) is None
    assert parse_symbolic_alt("1", 101, "ACGTTG", "N", info={"END": 107}) is None
    for end in (None, 101, 99):
        with pytest.raises(ValueError, match="END"):
            parse_symbolic_alt("1", 101, "ACGTTG", "N", info=dict(legacy, END=end))
    vcf = tmp_path / "calls.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##source=Sniffles\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t101\t.\tACGTTG\tN\t.\tPASS\tSVTYPE=DEL;END=107\n")
    v, = load_vcf(vcf, genome=81, parse_structural_variants=True)
    assert v.sv_type == "DEL" and v.length == 6


def test_sniffles_compound_allele_requires_local_breakpoints():
    with pytest.raises(ValueError, match="CHR2"):
        parse_symbolic_alt("1", 101, "N", "<DEL/INV>", {"CHR2": "2", "END": 120})
    with pytest.raises(ValueError, match="END"):
        parse_symbolic_alt("1", 101, "N", "<INVDUP>", {"END": 90})
    assert parse_symbolic_alt("1", 101, "N", "<DEL/OTHER>") is None


def test_compound_allele_does_not_imply_deletion_or_fusion():
    genome = cached_release(81)
    tx = genome.transcript_by_id("ENST00000397752")
    pos = tx.exons[4].start + 15
    v = parse_symbolic_alt(tx.contig, pos, "N", "<DEL/INV>",
                           info={"SVTYPE": "DEL", "END": pos + 6}, genome=genome)
    comparison = compare_variant_sequences(v, [])
    assert comparison.status == "unresolved"
    assert comparison.reason == "Allele structure unknown"
    for effect in (predict_structural_variant_effect(v, tx), v.effect_on_transcript(tx)):
        assert isinstance(effect, Unresolved)
        assert effect.mechanism == "complex_structural_variant"
        assert effect.reason == comparison.reason
        assert effect.mutant_protein_sequence is None
    layout = GenomicLayout((LayoutSegment(tx.contig, pos, pos + 6, sequence="AGACTCA"),))
    with pytest.raises(UnsupportedLayoutEdit, match="Allele structure unknown"):
        layout.apply_structural_variant(v)
