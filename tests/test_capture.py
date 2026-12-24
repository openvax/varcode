"""Picard interval-list filtering in one-based reference coordinates."""

import pytest

from varcode import CaptureIntervals, StructuralVariant, Variant, VariantCollection
from varcode.cli import make_variants_parser, variant_collection_from_args


@pytest.fixture
def targets(tmp_path):
    path = tmp_path / "panel.interval_list"
    path.write_text(
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\tAS:GRCh38\n"
        "@SQ\tSN:chr2\tLN:242193529\n"
        "chr1\t102\t103\t-\tB\nchr1\t100\t101\t+\tA\nchr2\t150\t150\t+\tC\n")
    return path


def test_capture_uses_union_of_targets_and_retains_metadata(targets):
    snv = Variant("1", 100, "A", "C", genome=81)
    deletion = Variant("1", 99, "ACT", "", genome=81)
    full = Variant("1", 100, "ACTG", "", genome=81)
    outside = Variant("1", 104, "T", "G", genome=81)
    calls = VariantCollection([snv, deletion, full, outside], sources={"test"},
                              source_to_metadata_dict={"test": {snv: {"depth": 17}}})
    assert set(calls.filter_by_interval_list(targets)) == {snv, deletion, full}
    selected = calls.filter_by_interval_list(targets, mode="contained")
    assert set(selected) == {snv, full}
    assert selected.source_to_metadata_dict["test"][snv] == {"depth": 17}


def test_capture_flanks_affected_span_and_both_breakends(targets):
    panel = CaptureIntervals.from_interval_list(targets, "GRCh38")
    for call in [
        Variant("1", 99, "", "A", genome=81),
        StructuralVariant("1", 103, "INS", genome=81),
        StructuralVariant("1", 99, "DEL", end=104, genome=81),
        StructuralVariant("1", 99, "BND", alt="N[2:150[", mate_contig="2", mate_start=150, genome=81),
    ]:
        assert panel.matches(call)
        assert not panel.matches(call, "contained")
    assert panel.matches(Variant("1", 100, "", "T", genome=81), "contained")
    assert panel.matches(StructuralVariant("1", 100, "BND", alt="N[2:150[",
                                          mate_contig="2", mate_start=150, genome=81), "contained")


def test_capture_cli_and_incompatible_dictionaries(targets):
    args = make_variants_parser().parse_args([
        "--genome", "GRCh38:81", "--interval-list", str(targets),
        "--variant", "1", "100", "A", "C", "--variant", "1", "104", "T", "G"])
    assert [v.start for v in variant_collection_from_args(args)] == [100]
    with pytest.raises(ValueError, match="assembly"):
        CaptureIntervals.from_interval_list(targets, "GRCh37")
    panel = CaptureIntervals.from_interval_list(targets, "GRCh38")
    with pytest.raises(ValueError, match="contig"):
        panel.matches(Variant("3", 101, "A", "G", genome=81))
    for bad in ("chr1\t0\t10\t+\tA", "chr2\t1\t242193530\t+\tA", "chr1\t5\t2\t+\tA",
                "1\t99\t100", "@SQ\tSN:chr1\tLN:10"):
        targets.write_text("@SQ\tSN:chr1\tLN:10\n" + bad + "\n")
        with pytest.raises(ValueError):
            CaptureIntervals.from_interval_list(targets, "GRCh38")


def test_dictionary_lengths_checked_against_local_fasta_and_pinned_reference(tmp_path):
    from varcode import Genome

    panel = tmp_path / "bad.interval_list"
    panel.write_text("@SQ\tSN:chr1\tLN:9\nchr1\t1\t8\t+\tA\n")
    genome = Genome(81, fasta={"1": "ACGTACGT"}, verify=False)
    with pytest.raises(ValueError, match="FASTA"):
        VariantCollection([Variant("1", 1, "A", "T", genome=genome)]).filter_by_interval_list(panel)
    with pytest.raises(ValueError, match="length"):
        CaptureIntervals.from_interval_list(panel, "T2T-CHM13v2.0")


def test_open_breakend_requires_a_mate_for_containment(targets):
    panel = CaptureIntervals.from_interval_list(targets, "GRCh38")
    single = StructuralVariant("1", 100, "BND", alt="N.", genome=81)
    assert panel.matches(single)
    assert not panel.matches(single, "contained")
