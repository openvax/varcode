"""Long-read VCF ingestion and matched-normal regressions."""

import gzip
from pathlib import Path

import pysam
import pytest

from varcode import (
    Completeness, GenomeBuildMismatchError, GermlineContext, StructuralVariant,
    SampleNotFoundError, Variant, VariantCollection, VCFPhaseResolver, load_vcf, parse_symbolic_alt,
)
from varcode.cli import germline_context_from_args, make_variants_parser, variant_collection_from_args
from varcode.effects import Failure


@pytest.fixture
def severus(tmp_path):
    # Shortened insertion from the issue. Both ALTs are complete inserted
    # sequences, including the leading G in the first one.
    path = tmp_path / "severus.vcf"
    path.write_text(
        '##fileformat=VCFv4.2\n'
        '##reference=GRCh38\n'
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
        'chr1\t34802227\tseverus_INS10405\tN\tGGTTTGGTTGGTTT\t60\tPASS\t'
        'IMPRECISE;SVTYPE=INS;SVLEN=14;CIPOS=-2,5\n'
        'chrUn_KI270730v1\t120\tins2\tN\tNA\t60\tPASS\tSVTYPE=INS;SVLEN=2\n'
        'chr1\t10\tordinary\tA\tAGG\t60\tPASS\tSVTYPE=INS\n')
    return path


@pytest.mark.parametrize("include_info", [True, False])
def test_severus_sequence_is_the_assembly_and_original_alt(severus, include_info):
    variants = load_vcf(severus, parse_structural_variants=True, include_info=include_info,
                        sort_key=None, chunk_size=1)
    ins, scaffold, small = variants
    assert isinstance(ins, StructuralVariant) and ins.sv_type == "INS"
    assert ins.start == ins.end == 34802227
    assert ins.original_alt == ins.alt_assembly == "GGTTTGGTTGGTTT"
    assert ins.ci_start == (-2, 5)
    assert scaffold.alt_assembly == "NA"
    assert (variants.metadata[ins]["info"] is not None) == include_info
    assert variants.metadata[ins]["vcf_alt_alleles"] == (ins.original_alt,)
    assert not isinstance(small, StructuralVariant) and small.alt == "GG"
    assert VariantCollection.from_json(variants.to_json())[0] == ins
    with pytest.warns(UserWarning, match="Skipped 2 .*resolved"):
        assert list(load_vcf(severus, include_info=include_info)) == [small]


def test_ambiguous_ref_still_requires_an_insertion_label(severus):
    severus.write_text(severus.read_text().replace("SVTYPE=INS", "SVTYPE=DEL"))
    with pytest.raises(ValueError, match="Invalid character"):
        load_vcf(severus, parse_structural_variants=True)


@pytest.mark.parametrize("include_info", [True, False])
def test_pbsv_shared_padding_excluded_only_from_assembly(tmp_path, include_info):
    # SEQC2 HCC1395BL normal.PB.pbsv, original alleles and position.
    alt = "NTTTCCAAGCTGCTCAGTCAAAAGAAAGCTTCAACTTTGTGAGAT"
    path = tmp_path / "pbsv.vcf"
    path.write_text(
        '##fileformat=VCFv4.2\n##source=pbsv 2.0.1\n'
        '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="Length difference">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
        f'chr20\t28875884\tpbsv.INS.39705\tN\t{alt}\t.\tPASS\t'
        'SVTYPE=INS;END=28875884;SVLEN=44;ID=I38469139\n')
    calls = load_vcf(path, genome=81, parse_structural_variants=True, include_info=include_info)
    ins, = calls
    assert ins.start == ins.end == 28875884
    assert ins.alt_assembly == alt[1:] and len(ins.alt_assembly) == 44
    assert ins.original_ref == "N" and ins.original_alt == alt
    assert calls.metadata[ins]["vcf_alt_alleles"] == (alt,)
    if include_info:
        assert calls.metadata[ins]["info"]["SVLEN"] == [44]
    else:
        assert calls.metadata[ins]["info"] is None
    assert VariantCollection.from_json(calls.to_json())[0] == ins


@pytest.mark.parametrize("info,expected", [
    ({"SVLEN": 3, "END": 101}, "GAT"),
    ({"SVLEN": 4}, "NGAT"),
    ({"SVLEN": 2}, "NGAT"),
    ({"SVLEN": "."}, "NGAT"),
    ({}, "NGAT"),
    ({"SVLEN": 3, "IMPRECISE": True}, "NGAT"),
    ({"SVLEN": 3, "SVMETHOD": "Snifflesv1.0.11"}, "NGAT"),
])
def test_resolved_insertion_requires_evidence_for_trimming(info, expected):
    ins = parse_symbolic_alt("1", 101, "N", "NGAT", info={"SVTYPE": "INS", **info})
    assert ins.alt_assembly == expected
    assert ins.original_alt == "NGAT"


def test_per_alt_padding_and_severus_source(tmp_path):
    path = tmp_path / "insertions.vcf"
    body = (
        '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="Length difference">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
        'chr1\t101\t.\tN\tNNAT,NGAT\t.\tPASS\tSVTYPE=INS;SVLEN=3,4\n')
    for source, first in [("", "NAT"), ("##source=Severus_v1.7\n##source=bcftools\n", "NNAT")]:
        path.write_text("##fileformat=VCFv4.2\n" + source + body)
        calls = load_vcf(path, genome=81, parse_structural_variants=True, sort_key=None)
        assert [v.alt_assembly for v in calls] == [first, "NGAT"]
        assert calls.metadata[calls[0]]["info"]["SVLEN"] == [3, 4]


def test_unplaced_scaffold_diagnostic_and_cli_opt_out(severus):
    variants = load_vcf(severus, genome=81, parse_structural_variants=True)
    with pytest.warns(UserWarning, match=r"KI270730\.1.*retained"):
        effects = variants.effects()
    assert [e.variant.contig for e in effects if isinstance(e, Failure)] == ["KI270730.1"]
    args = make_variants_parser().parse_args([
        "--vcf", str(severus), "--genome", "GRCh38:81", "--skip-unannotated-contigs"])
    with pytest.warns(UserWarning, match=r"KI270730\.1.*skipped"):
        kept = variant_collection_from_args(args)
    assert {kept.metadata[v]["id"] for v in kept} == {"ordinary", "severus_INS10405"}


@pytest.fixture
def normal(tmp_path):
    path = tmp_path / "normal.vcf"
    path.write_text(
        '##fileformat=VCFv4.2\n'
        '##reference=GRCh38\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\n'
        'chr1\t80\tlong\tA' + 'C' * 50 + '\tA\t60\tPASS\t.\tGT:PS\t1|0:80\n'
        'chr1\t95\tleft\tT\tA\t60\tPASS\t.\tGT:PS\t1|1:80\n'
        'chr1\t99\trepeat\tAT\tA,AC\t60\tPASS\t.\tGT:PS\t1|2:80\n'
        'chr1\t102\tfiltered\tT\tG\t60\tLowQual\t.\tGT:PS\t0|1:80\n'
        'chr1\t105\tright\tC\tG\t60\tPASS\t.\tGT:PS\t1|0:80\n'
        'chr1\t106\toutside\tT\tG\t60\tPASS\t.\tGT:PS\t0|1:80\n'
        'chr1\t120\tdup1\tG\tT\t60\tPASS\t.\tGT:PS\t1|0:80\n'
        'chr1\t120\tdup2\tG\tT\t60\tPASS\t.\tGT:PS\t0|1:80\n'
        'chr2\t100\tmate\tC\tT\t60\tPASS\t.\tGT:PS\t0|1:90\n'
        'chr2\t50000\tdistant\tG\tA\t60\tPASS\t.\tGT:PS\t1|1:90\n')
    return path


@pytest.mark.parametrize("storage", ["plain", "gzip", "tbi", "csi"])
def test_scoped_load_matches_inclusive_windows_and_preserves_genotypes(normal, storage):
    if storage == "gzip":
        zipped = normal.with_suffix(".vcf.gz")
        zipped.write_bytes(gzip.compress(normal.read_bytes()))
        normal = zipped
    elif storage != "plain":
        normal = pysam.tabix_index(str(normal), preset="vcf", csi=storage == "csi")
    somatic = [
        Variant("1", 100, "T", "", genome=81),
        Variant("1", 98, "A", "G", genome=81),
        StructuralVariant("1", 120, "BND", mate_contig="2", mate_start=100, genome=81),
    ]
    with pytest.warns(UserWarning, match="Dropping 1 exact"):
        ctx = GermlineContext.from_germline_vcf(
            normal, genome=81, somatic_variants=iter(somatic), window_bp=5, overlap_policy="drop",
            distinct=False, sort_key=None, chunk_size=2)
    vc = ctx.variants
    assert ctx.completeness is Completeness.SPARSE
    assert [vc.metadata[v]["id"] for v in vc] == [
        "long", "left", "repeat", "right", "dup1", "dup2", "mate"]
    assert (vc[2].start, vc[2].ref, vc[2].alt) == (100, "T", "C")
    assert vc.metadata[vc[2]]["alt_allele_index"] == 1
    assert vc.genotype(vc[2], "NORMAL").phase_set == 80
    assert vc.genotype(vc[4], "NORMAL").raw_gt == "1|0"
    assert vc.genotype(vc[5], "NORMAL").raw_gt == "0|1"
    assert vc.genotype(somatic[0], "NORMAL") is None
    assert VCFPhaseResolver(vc, "NORMAL").in_cis(vc[2], vc[3]) is False
    assert ctx.homozygous(vc) == (vc[1],)


def test_scoped_loading_precedes_record_parsing_and_rejects_build_mismatch(normal):
    normal.write_text(normal.read_text().replace("distant\tG", "distant\tN"))
    somatic = [Variant("1", 100, "T", "", genome=81)]
    ctx = GermlineContext.from_germline_vcf(normal, somatic_variants=somatic, window_bp=0)
    assert len(ctx) == 3
    assert any((g.start, g.ref, g.alt) == (100, "T", "") for g in ctx)
    with pytest.raises(ValueError, match="1 exact"):
        ctx.resolve_overlaps(somatic, "error")
    with pytest.raises(ValueError, match="Invalid character"):
        GermlineContext.from_germline_vcf(normal)
    with pytest.raises(GenomeBuildMismatchError):
        GermlineContext.from_germline_vcf(
            normal, somatic_variants=[Variant("X", 1, "T", "A", genome=75)])
    with pytest.raises(GenomeBuildMismatchError):
        GermlineContext.from_germline_vcf(
            normal, genome=75, somatic_variants=[Variant("X", 1, "T", "A", genome=75)])
    assert len(GermlineContext.from_germline_vcf(normal, somatic_variants=[])) == 0
    with pytest.raises(ValueError, match="window_bp"):
        GermlineContext.from_germline_vcf(normal, somatic_variants=somatic, window_bp=-1)


def test_cli_germline_windows_and_overlap_preserve_other_alleles(normal):
    parser = make_variants_parser(include_germline=True)
    base = ["--germline-vcf", str(normal)]
    somatic = [Variant("1", 99, "AT", "A", genome=81)]
    args = parser.parse_args(base + ["--germline-window-bp", "0", "--germline-overlap", "drop"])
    with pytest.warns(UserWarning, match="Dropping 1"):
        ctx = germline_context_from_args(args, somatic_variants=somatic)
    assert [(v.start, v.alt) for v in ctx] == [(81, ""), (100, "C")]
    full = parser.parse_args(base + ["--germline-window-bp", "all", "--include-filtered"])
    with pytest.warns(UserWarning, match="conflicting metadata"):
        ctx = germline_context_from_args(full, somatic_variants=somatic)
    assert ctx.completeness is Completeness.COMPLETE
    assert any(v.start == 50000 for v in ctx)


def test_default_window_for_repeated_normal_inputs(normal, tmp_path):
    second = tmp_path / "second.vcf"
    second.write_text(normal.read_text().split("chr1\t80")[0] +
                      "chr2\t10099\tinside\tA\tG\t60\tPASS\t.\tGT:PS\t0|1:90\n"
                      "chr2\t10100\tedge\tC\tT\t60\tPASS\t.\tGT:PS\t0|1:90\n")
    args = make_variants_parser(include_germline=True).parse_args([
        "--germline-vcf", str(normal), "--germline-vcf", str(second)])
    somatic = [Variant("2", 100, "C", "T", genome=81)]
    with pytest.warns(UserWarning, match="10000 bp"):
        ctx = germline_context_from_args(args, somatic_variants=somatic)
    assert [v.start for v in ctx] == [100, 10099, 10100]
    first, inside, edge = ctx
    phase = VCFPhaseResolver(ctx.variants, "NORMAL")
    assert [ctx.variants.genotype(v, "NORMAL").phase_set for v in ctx] == [90, 90, 90]
    assert phase.in_cis(first, edge) is None
    assert phase.in_cis(inside, edge) is True
    assert phase.cis_groups(ctx.variants) == ((inside, edge),)
    assert ctx.resolve_overlaps(somatic, "keep") is ctx
    with pytest.raises(ValueError, match="overlap_policy"):
        ctx.resolve_overlaps(somatic, "unknown")


def test_repeated_transcript_queries_resolve_the_normal_sample_once(normal):
    class CountingRecords(dict):
        scans = 0

        def values(self):
            self.scans += 1
            return super().values()

    vc = load_vcf(normal, max_variants=3)
    records = CountingRecords(vc.metadata)
    vc.source_to_metadata_dict[vc.source] = records
    ctx = GermlineContext.from_variants(vc)
    assert ctx.homozygous(ctx.variants_in_window("1", 95, 100)) == (vc[1],)
    assert ctx.homozygous(ctx.variants_in_window("1", 100, 120)) == ()
    assert records.scans == 1


@pytest.fixture
def normal_calls(tmp_path):
    path = tmp_path / "normal.vcf"
    path.write_text(
        '##fileformat=VCFv4.2\n##reference=GRCh38\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\n'
        'chr1\t100\t.\tA\tC,T\t60\tPASS\t.\tGT:PS\t0|1:100\n'
        'chr1\t103\t.\tA\tG\t60\tPASS\t.\tGT\t0/0\n'
        'chr1\t104\t.\tA\tC,T\t60\tPASS\t.\tGT:PS\t1|2:100\n'
        'chr1\t105\t.\tA\tC,T\t60\tPASS\t.\tGT\t./2\n'
        'chr1\t106\t.\tA\tG\t60\tPASS\t.\tGT\t./.\n'
        'chr1\t107\t.\tA\tG\t60\tPASS\t.\tGT\t0/.\n'
        'chr1\t108\t.\tA\tG\t60\tPASS\t.\tDP\t30\n')
    return path


@pytest.mark.parametrize("window", [None, 8])
def test_normal_carriers_before_overlap_resolution(normal_calls, window):
    somatic = [Variant("1", pos, "A", alt, genome=81) for pos, alt in [(100, "T"), (103, "G")]]
    ctx = GermlineContext.from_germline_vcf(
        normal_calls, somatic_variants=somatic, window_bp=window, overlap_policy="error")
    assert ctx.sample == "NORMAL"
    assert [(v.start, v.alt) for v in ctx] == [(100, "C"), (104, "C"), (104, "T"), (105, "T")]
    first, left, right, partial = ctx
    assert ctx.variants.genotype(right, ctx.sample).raw_gt == "1|2"
    assert ctx.variants.genotype(right, ctx.sample).phase_set == 100
    phase = VCFPhaseResolver(ctx.variants, ctx.sample)
    assert phase.in_cis(first, left) is False
    assert phase.in_cis(first, right) is True
    assert ctx.variants.metadata[partial]["alt_allele_index"] == 1
    assert ctx.variants.genotype(partial, ctx.sample).alleles == (None, 2)
    assert ctx.homozygous(ctx) == ()
    with pytest.raises(ValueError, match="1 exact"):
        ctx.resolve_overlaps([first], "error")


def test_cli_normal_selects_carriers_and_preserves_sites_only_input(normal_calls, tmp_path):
    sites = tmp_path / "sites.vcf"
    sites.write_text(
        "##fileformat=VCFv4.2\n##reference=GRCh38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t101\t.\tG\tA,T\t60\tPASS\t.\n")
    args = make_variants_parser(include_germline=True).parse_args([
        "--germline-vcf", str(normal_calls), "--germline-vcf", str(sites),
        "--germline-window-bp", "3", "--germline-overlap", "error"])
    with pytest.warns(UserWarning, match="3 bp"):
        ctx = germline_context_from_args(args, somatic_variants=[Variant("1", 100, "A", "T", genome=81)])
    assert ctx.sample == "NORMAL"
    assert [(v.start, v.alt) for v in ctx] == [(100, "C"), (101, "A"), (101, "T")]


def test_normal_no_calls_keep_sample_and_reference(normal_calls):
    ctx = GermlineContext.from_germline_vcf(
        normal_calls, somatic_variants=[Variant("1", 107, "A", "G", genome=81)], window_bp=1)
    assert not ctx and ctx.sample == "NORMAL" and ctx.reference_name == "GRCh38"
    with pytest.raises(ValueError, match="include_info"):
        GermlineContext.from_germline_vcf(normal_calls, include_info=False)


def test_normal_sample_does_not_create_overlap_with_tumor_only_alt(tmp_path):
    path = tmp_path / "paired.vcf"
    path.write_text(
        '##fileformat=VCFv4.2\n##reference=GRCh38\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOR\n'
        'chr1\t99\trepeat\tAT\tA,AC\t60\tPASS\t.\tGT:PS\t2|2:80\t1|2:80\n')
    with pytest.raises(ValueError, match="from_multi_sample_vcf"):
        GermlineContext.from_germline_vcf(path, genome=81)
    with pytest.raises(SampleNotFoundError, match="UNKNOWN"):
        GermlineContext.from_germline_vcf(path, genome=81, metadata={"sample": "UNKNOWN"})
    ctx = GermlineContext.from_multi_sample_vcf(
        path, sample="NORMAL", completeness=Completeness.SPARSE, genome=81)
    selected = GermlineContext.from_germline_vcf(path, genome=81, metadata={"sample": "NORMAL"})
    assert list(selected) == list(ctx)
    tumor = Variant("1", 99, "AT", "A", genome=81)
    assert ctx.resolve_overlaps([tumor], "error") is ctx
    assert [v.alt for v in ctx] == ["C"]
    assert ctx.homozygous(ctx) == tuple(ctx)
    assert ctx.variants.genotype(ctx.variants[0], "NORMAL").phase_set == 80


def test_strelka_padded_deletion_overlap_and_original_metadata():
    path = Path(__file__).parent / "data/strelka-example.vcf"
    somatic = Variant("1", 16385739, "C", "", genome=75)
    # This paired somatic export has depth measurements but no GT.
    normal = GermlineContext.from_germline_vcf(
        path, genome=75, somatic_variants=[somatic], window_bp=0, metadata={"sample": "NORMAL"})
    assert not normal
    # Explicitly supply the site to test overlap with its padded representation.
    ctx = GermlineContext.from_variants(load_vcf(path, genome=75, near_variants=[somatic], window_bp=0))
    assert list(ctx) == [somatic]
    assert ctx.variants.metadata[somatic]["info"]["NT"] == "ref"
    with pytest.warns(UserWarning, match="Dropping 1"):
        assert len(ctx.resolve_overlaps([somatic], "drop")) == 0
    assert len(ctx) == 1


@pytest.mark.parametrize("include_info", [True, False])
def test_legacy_pbsv_deletion_matches_padded_and_symbolic_dna(tmp_path, include_info):
    from varcode.genomic_layout import GenomicLayout

    # SEQC2 HCC1395BL, pbsv 2.0.1. GRCh38 has a T before the 20 deleted bases.
    deleted = "ATTCATGCACACATGTTCAC"
    path = tmp_path / "pb.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n##source=pbsv 2.0.1 (commit v2.0.1-7-g9f055b8)\n"
        '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="Length">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        + "".join(
            f"chr1\t367610\t{name}\t{ref}\t{alt}\t.\tPASS\tSVTYPE=DEL;END=367630;SVLEN=-20\n"
            for name, ref, alt in [
                ("legacy", deleted, "A"), ("padded", "T" + deleted, "T"),
                ("symbolic", "T", "<DEL>")]))
    vc = load_vcf(path, genome=115, sort_key=None, include_info=include_info,
                  parse_structural_variants=True)
    legacy, padded, symbolic = vc
    assert legacy.original_ref == deleted and legacy.original_alt == "A"
    assert (legacy.affected_start, legacy.affected_end, legacy.length) == (367611, 367630, 20)
    assert legacy.junctions == symbolic.junctions
    assert not isinstance(padded, StructuralVariant)
    assert padded.ref == deleted
    dna = "T" + deleted + "G"
    layout = GenomicLayout.from_interval(
        "1", 367610, 367631, sequence_provider=lambda c, a, b: dna[a-367610:b-367609])
    assert [layout.apply_variants([v]).materialize() for v in vc] == ["TG"] * 3
    assert VariantCollection.from_json(vc.to_json())[0] == legacy
    with pytest.warns(UserWarning, match="Skipped 2"):
        assert list(load_vcf(path, genome=115)) == [padded]


def test_legacy_pbsv_contradictory_deletion_is_rejected():
    with pytest.raises(ValueError, match="END and SVLEN"):
        parse_symbolic_alt("1", 10, "ACGT", "A", dict(SVTYPE="DEL", END=13, SVLEN=-4),
                           genome=115, vcf_sources=("pbsv 2.0.1",))


def test_suffix_insertion_preserves_sequence_and_original_alleles(tmp_path):
    path = tmp_path / "right.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t121269\tright\tC\tTC\t.\tPASS\t.\n"
        "1\t121268\tleft\tA\tAT\t.\tPASS\t.\n")
    vc = load_vcf(path, genome=115, distinct=False, sort_key=None)
    right, left = VariantCollection.from_json(vc.to_json())
    assert right == left == Variant("1", 121268, "", "T", genome=115)
    assert (right.original_start, right.original_ref, right.original_alt) == (121269, "C", "TC")
    assert Variant("1", 121268, "AC", "ATC", genome=115) == left
    with pytest.raises(ValueError, match="before position 1"):
        Variant("1", 1, "C", "TC", genome=115)


@pytest.mark.parametrize("regional", [False, True])
def test_legacy_clair3_multiallelic_af(tmp_path, regional):
    path = tmp_path / "clair.vcf.gz"
    body = (
        "##fileformat=VCFv4.2\n##source=Clair3\n"
        '##FORMAT=<ID=AF,Number=1,Type=Float,Description="Observed frequency per ALT">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t10805\t.\tT\tC,G\t.\tPASS\t.\tGT:AF\t1/2:0.7500,0.8125\n"
        "chr1\t10810\t.\tT\tC\t.\tPASS\t.\tGT:AF\t0/1:0.5\n")
    path.write_bytes(gzip.compress(body.encode()))
    near = [Variant("1", 10805, "T", "C", genome=115)] if regional else None
    with pytest.warns(UserWarning, match="Clair3 FORMAT/AF"):
        vc = load_vcf(path, genome=115, near_variants=near, chunk_size=1, sort_key=None)
    assert [vc.metadata[v]["sample_info"]["S1"]["AF"] for v in vc] == [
        [0.75, 0.8125], [0.75, 0.8125], 0.5]
    assert [vc.metadata[v]["alt_allele_index"] for v in vc] == [0, 1, 0]
    for bad in (body.replace("Clair3", "other"), body.replace("C,G", "C,G,A")):
        path.write_bytes(gzip.compress(bad.encode()))
        with pytest.raises(ValueError, match=r"clair.vcf.gz chr1:10805 Sample S1 FORMAT/AF"):
            load_vcf(path, genome=115, near_variants=near)


@pytest.mark.parametrize("indexed", [None, False, True])
@pytest.mark.parametrize("include_info", [True, False])
@pytest.mark.parametrize("samples,width", [("", 9), ("\t0/1\t1/1", 11)])
def test_vcf_sample_width_before_projection(tmp_path, indexed, include_info, samples, width):
    path = tmp_path / "extra.vcf"
    body = (
        "##fileformat=VCFv4.2\n##source=SURVIVOR\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t101\ta\tT\tG\t.\tPASS\t.\tGT\t0/0\t./.\n"
        f"chr1\t102\tb\tT\tC\t.\tPASS\t.\tGT{samples}\n")
    path.write_text(body)
    if indexed:
        path = Path(pysam.tabix_index(str(path), preset="vcf"))
    near = None if indexed is None else [Variant("1", 101, "T", "G", genome=115)]
    with pytest.warns(UserWarning, match="missing GT"):
        with pytest.raises(ValueError, match=rf"extra.vcf.*record 2 .*chr1:102.*expected 10.*found {width}"):
            load_vcf(path, genome=115, near_variants=near, chunk_size=1, include_info=include_info)


@pytest.mark.parametrize("include_info", [True, False])
def test_sites_only_width_and_undeclared_missing_sample(tmp_path, include_info):
    path = tmp_path / "sites.vcf"
    body = (
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t101\ta\tT\tG\t.\tPASS\t.")
    path.write_text(body + "\n")
    assert len(load_vcf(path, genome=81, include_info=include_info)) == 1
    path.write_text(body + "\tGT\t./.\n")
    with pytest.raises(ValueError, match="expected 8 VCF columns, found 10"):
        load_vcf(path, genome=81, include_info=include_info)


@pytest.mark.parametrize("alt", ["AAG[chr6:500[", "]chr6:500]TC"])
def test_breakend_overlap_uses_resolved_mate_and_preserves_local_bases(alt):
    from varcode.germline import detect_germline_overlap

    def bnd(value, **info):
        return parse_symbolic_alt("1", 200, "A", value, dict(SVTYPE="BND", **info), genome=81, convert_ucsc_contig_names=True)

    a, b = bnd(alt), bnd(alt.replace("chr", "CHR"))
    assert a != b and a.original_alt == alt
    assert detect_germline_overlap(a, [b])
    assert not detect_germline_overlap(a, [bnd(b.alt.replace("500", "501"))])
    assert not detect_germline_overlap(a, [bnd(b.alt.replace("AG", "AT").replace("TC", "TA"))])
    assert not detect_germline_overlap(a, [bnd(b.alt.translate(str.maketrans("[]", "][")))])
    assert not detect_germline_overlap(a, [bnd(b.alt, CIPOS=[-2, 3])])


@pytest.mark.parametrize("include_info", [True, False])
def test_pbsv_shifted_ref_preserves_insertion_junction_and_matches_ont(tmp_path, include_info):
    from varcode import compare_variant_sequences

    # SEQC2 HCC1395BL. GRCh38 chr14:79540265-79540266 is TG.
    pos = 79540265
    payload = "ATAAATATATACTTATATATATATTTATTATATAAATATATATATTTATATA"
    path = tmp_path / "pbsv.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n##source=pbsv 2.0.1 (commit v2.0.1-7-g9f055b8)\n"
        '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="Length">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"chr14\t{pos}\tpbsv.INS.32142\tG\tG{payload}\t.\tPASS\tSVTYPE=INS;END={pos};SVLEN=52\n")
    calls = load_vcf(path, genome=115, parse_structural_variants=True, include_info=include_info)
    pbsv, = calls
    assert pbsv.start == pbsv.end == pos
    assert pbsv.original_ref == "G" and pbsv.original_alt == "G" + payload
    assert pbsv.alt_assembly == payload
    assert calls.metadata[pbsv]["vcf_alt_alleles"] == ("G" + payload,)
    # ONT Sniffles 14920 independently supplies the unpadded sequence at POS.
    ont = parse_symbolic_alt("14", pos, "N", payload, {"SVTYPE": "INS"},
                             genome=115, vcf_sources=("Snifflesv1.0.11",))

    def reference(contig, start, end):
        assert (contig, start, end) == ("14", pos, pos + 1)
        return "TG"

    restored, = VariantCollection.from_json(calls.to_json())
    for call in (pbsv, restored):
        match = compare_variant_sequences(call, ont, sequence_provider=reference)
        assert match.status == "equivalent" and match.left_sequence == "T" + payload + "G"
        moved = Variant("14", pos + 1, "", payload, genome=115)
        assert compare_variant_sequences(call, moved, sequence_provider=reference).status == "different"
        wrong = compare_variant_sequences(call, ont, sequence_provider=lambda c, s, e: "TA")
        assert wrong.status == "unresolved" and "79540266" in wrong.reason
    literal, = load_vcf(path, genome=115)
    assert not isinstance(literal, StructuralVariant)
    assert literal.start == pos and literal.alt == payload


def test_shifted_insertion_requires_legacy_source_and_consistent_span():
    info = {"SVTYPE": "INS", "SVLEN": 3, "END": 10}
    for source in ((), ("pbsv 2.1.0",), ("pbsv 2.0.10",)):
        assert parse_symbolic_alt("1", 10, "G", "GACT", info, vcf_sources=source) is None
    for wrong in ({"END": 11}, {"SVLEN": 4}):
        with pytest.raises(ValueError, match="Legacy pbsv INS"):
            parse_symbolic_alt("1", 10, "G", "GACT", {**info, **wrong}, vcf_sources=("pbsv 2.0.1",))


def test_one_500_base_insertion_across_vcf_encodings(tmp_path):
    from varcode import EffectCollection, allele_key, detect_germline_overlap, local_edit
    from varcode import iter_transcript_outcomes, product_coordinate_map, compare_translation_start_sites
    from varcode.transcript_model import predict_transcript_model_effect

    # Same CFTR junction encoded literally, with INSSEQ and with Severus REF=N.
    seq = "ACGT" * 125
    path = tmp_path / "insertions.vcf"
    path.write_text(
        '##fileformat=VCFv4.2\n'
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n'
        '##INFO=<ID=INSSEQ,Number=1,Type=String,Description="Inserted bases">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
        f'7\t117530914\tliteral\tG\tG{seq}\t.\tPASS\t.\n'
        f'7\t117530914\tsymbolic\tG\t<INS>\t.\tPASS\tSVTYPE=INS;INSSEQ={seq}\n'
        f'7\t117530914\tseverus\tN\t{seq}\t.\tPASS\tSVTYPE=INS\n')
    calls = load_vcf(path, genome=81, parse_structural_variants=True, sort_key=None)
    literal, symbolic, severus = calls
    assert not isinstance(literal, StructuralVariant)
    assert symbolic.alt == "<INS>" and severus.alt == seq
    assert len(set(calls)) == 3
    edit, = {local_edit(v) for v in calls}
    assert (edit.start0, edit.end0, edit.alt) == (117530914, 117530914, seq)
    contexts = [next(c for c in v.exon_contexts() if c.transcript.id == "ENST00000003084")
                for v in calls]
    assert contexts[0] == contexts[1] == contexts[2]
    before, after = contexts[0].upstream_boundaries[0], contexts[0].downstream_boundaries[0]
    assert before.exon == after.exon
    assert (before.position, after.position) == (117530914, 117530915)
    assert len({allele_key(v) for v in calls}) == 1
    assert detect_germline_overlap(literal, [symbolic])
    assert detect_germline_overlap(severus, [literal])
    assert not detect_germline_overlap(symbolic, [Variant("7", literal.start, "", seq[:-1] + "G", genome=81)])

    effects = calls.effects()
    coding = effects.groupby_transcript_id()["ENST00000003084"]
    assert {e.variant for e in coding} == set(calls)
    assert {e.short_description for e in coding} == {"p.V97fs"}
    pairs = [next(iter_transcript_outcomes(e))[0] for e in coding]
    assert len({p.mutant.cdna_sequence for p in pairs}) == 1
    maps = [product_coordinate_map(p.baseline, p.mutant) for p in pairs]
    assert maps[0] == maps[1] == maps[2]
    assert maps[0].count(()) == 500
    comparisons = [compare_translation_start_sites(p.baseline, p.mutant) for p in pairs]
    assert comparisons[0] == comparisons[1] == comparisons[2]
    assert {e.mutant_transcript.evidence["last_intact_exon"] for e in coding} == {before.exon_number}
    assert {e.mutant_transcript.evidence["three_prime_reentry_exon"] for e in coding} == {after.exon_number}
    segments, = {e.mutant_transcript.evidence["template_segments"] for e in coding}
    assert segments[0][3] == 117530914 and segments[-1][2] == 117530915
    assert {e.mutant_transcript.evidence["inserted_sequence"] for e in coding} == {seq}
    protein, = {e.mutant_protein_sequence for e in coding}
    assert protein
    # A joint prediction must apply the repeated edit only once.
    joint = predict_transcript_model_effect(calls, coding[0].transcript)
    assert joint.mutant_protein_sequence == protein
    for collection in (effects, EffectCollection.from_json(effects.to_json())):
        for members in (True, False):
            group, = collection.groupby_variant(include_haplotype_members=members).values()
            assert len(group) == len(effects)
            for call in calls:
                assert len(collection.effects_for_variant(call, include_haplotype_members=members)) == len(effects)


def test_deletion_overlap_uses_deleted_interval_from_either_side():
    from varcode import allele_key

    structural = parse_symbolic_alt("chr7", 117530914, "N", "<DEL>", {"END": 117530916}, genome=81)
    literal = Variant("7", 117530914, "GTT", "G", genome=81)
    assert allele_key(literal) == allele_key(structural)
    for tumor, normal in ((literal, structural), (structural, literal)):
        with pytest.raises(ValueError, match="1 exact somatic/germline overlap"):
            GermlineContext.from_variants([normal]).resolve_overlaps([tumor], "error")
