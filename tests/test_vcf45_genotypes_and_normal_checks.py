"""Regression tests for VCF 4.5 genotypes, empty sample columns, cross-VCF
matched-normal conflicts, and breakend genotype merging (#983-#986)."""

import pysam
import pytest

from varcode import (
    Genotype,
    GenotypeConflictError,
    GermlineContext,
    VCFPhaseResolver,
    Variant,
    VariantCollection,
    load_vcf,
)
from varcode.genotype import consensus_call, parse_gt, parse_gt_string
from varcode.phasing import query_cis_groups, query_in_cis
from varcode.product_comparison import germline_transcript_products
from varcode.transforms import combine_cis_snvs, pair_breakends


def _write_vcf(path, rows, *, samples="NORMAL", fmt="GT", header_extra="", version="4.5"):
    header = (
        f"##fileformat=VCFv{version}\n"
        "##reference=GRCh38\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        f"{header_extra}"
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n"
    )
    path.write_text(header + "".join(rows))
    return path


# ------------------------------------------------------------------
# #986: VCF 4.5 leading phase prefixes and partial phasing
# ------------------------------------------------------------------


@pytest.mark.parametrize(
    "gt,expected_alleles,expected_flags,expected_phased,expected_partial",
    [
        ("0/1", (0, 1), (False, False), False, False),
        ("/0/1", (0, 1), (False, False), False, False),
        ("0|1", (0, 1), (True, True), True, False),
        ("|0|1", (0, 1), (True, True), True, False),
        ("1", (1,), (False,), False, False),
        ("/1", (1,), (False,), False, False),
        ("|1", (1,), (True,), True, False),
        ("|0/1/2", (0, 1, 2), (True, False, False), False, True),
        ("0|0/1", (0, 0, 1), (False, True, False), False, True),
        ("/0|1", (0, 1), (False, True), False, True),
        ("|0/1", (0, 1), (True, False), False, True),
        ("0/1|2", (0, 1, 2), (False, False, True), False, True),
        ("0|1|2", (0, 1, 2), (True, True, True), True, False),
        ("./.", (None, None), (False, False), False, False),
        (".", (None,), (False,), False, False),
        ("|.", (None,), (True,), True, False),
    ],
)
def test_parse_gt_vcf45_prefixes_and_partial_phasing(
    gt, expected_alleles, expected_flags, expected_phased, expected_partial
):
    alleles, flags = parse_gt(gt)
    assert alleles == expected_alleles
    assert flags == expected_flags
    assert parse_gt_string(gt) == (expected_alleles, expected_phased)
    parsed = Genotype.from_sample_info({"GT": gt})
    assert parsed.raw_gt == gt
    assert parsed.alleles == expected_alleles
    assert parsed.copy_phased == expected_flags
    assert parsed.phased is expected_phased
    assert parsed.is_fully_phased is expected_phased
    assert parsed.is_partially_phased is expected_partial


@pytest.mark.parametrize(
    "bad_gt",
    ["/", "|", "0//1", "0||1", "0/1/", "0/1|", "+1/0", "a/b", "|/0"],
)
def test_parse_gt_rejects_malformed_syntax(bad_gt):
    with pytest.raises(ValueError):
        parse_gt(bad_gt)


def test_load_vcf_supports_vcf45_prefixes_and_partial_phasing(tmp_path):
    p = _write_vcf(
        tmp_path / "vcf45.vcf",
        [
            "7\t117531101\trs1\tT\tC\t.\tPASS\t.\tGT\t/0/1\n",
            "7\t117531102\trs2\tA\tG\t.\tPASS\t.\tGT\t|0|1\n",
            "7\t117531103\trs3\tT\tC,G\t.\tPASS\t.\tGT\t|0/1/2\n",
            "7\t117531104\trs4\tG\tA\t.\tPASS\t.\tGT\t0|0/1\n",
        ],
    )
    vc = load_vcf(p, genome=81)
    assert len(vc) == 5

    v1 = Variant("7", 117531101, "T", "C", 81)
    v2 = Variant("7", 117531102, "A", "G", 81)
    v3c = Variant("7", 117531103, "T", "C", 81)
    v3g = Variant("7", 117531103, "T", "G", 81)
    v4 = Variant("7", 117531104, "G", "A", 81)

    gt1 = vc.genotype(v1, "NORMAL")
    assert gt1.alleles == (0, 1) and gt1.copy_phased == (False, False) and not gt1.phased
    gt2 = vc.genotype(v2, "NORMAL")
    assert gt2.alleles == (0, 1) and gt2.copy_phased == (True, True) and gt2.phased
    gt3c = vc.genotype(v3c, "NORMAL")
    assert gt3c.alleles == (0, 1, 2) and gt3c.copy_phased == (True, False, False)
    assert not gt3c.phased and gt3c.is_partially_phased
    assert vc.genotype(v3g, "NORMAL") == gt3c
    gt4 = vc.genotype(v4, "NORMAL")
    assert gt4.alleles == (0, 0, 1) and gt4.copy_phased == (False, True, False)
    assert not gt4.phased and gt4.is_partially_phased

    reloaded = VariantCollection.from_json(vc.to_json())
    assert reloaded.genotype(v3c, "NORMAL").copy_phased == (True, False, False)
    assert reloaded.genotype(v4, "NORMAL").copy_phased == (False, True, False)


def test_vcf_phase_resolver_accepts_explicit_full_prefix_and_rejects_partial_phase(tmp_path):
    p = _write_vcf(
        tmp_path / "phase45.vcf",
        [
            "7\t117531100\t.\tT\tA\t100\tPASS\t.\tGT:PS\t|0|1:100\n",
            "7\t117531114\t.\tG\tT\t100\tPASS\t.\tGT:PS\t0|1:100\n",
            "7\t117531120\t.\tG\tA\t100\tPASS\t.\tGT:PS\t|1|0:100\n",
            "7\t117531126\t.\tC\tT,A\t100\tPASS\t.\tGT:PS\t|0/1/2:100\n",
        ],
        samples="tumor",
    )
    vc = load_vcf(p, genome=81)
    resolver = VCFPhaseResolver(vc, sample="tumor")

    v1 = Variant("7", 117531100, "T", "A", 81)
    v2 = Variant("7", 117531114, "G", "T", 81)
    v3 = Variant("7", 117531120, "G", "A", 81)
    v_partial = Variant("7", 117531126, "C", "T", 81)

    assert resolver.in_cis(v1, v2) is True
    assert resolver.in_cis(v1, v3) is False
    assert resolver.cis_groups([v1, v2, v3]) == ((v1, v2),)

    # Consensus call preserves full phase across equivalent 0|1 and |0|1 spellings.
    gt_a = Genotype.from_sample_info({"GT": "0|1", "PS": 100})
    gt_b = Genotype.from_sample_info({"GT": "|0|1", "PS": 100})
    merged_gt, _ = consensus_call({"a": (gt_a, 1), "b": (gt_b, 1)}, v1, "tumor")
    assert merged_gt.phased is True
    assert merged_gt.phase_set == 100

    # Partially phased calls raise an explicit capability error instead of
    # silently collapsing to unphased or promoting to fully phased.
    with pytest.raises(NotImplementedError, match="partially phased"):
        resolver.in_cis(v1, v_partial)
    with pytest.raises(NotImplementedError, match="partially phased"):
        query_in_cis(resolver, v1, v_partial)
    with pytest.raises(NotImplementedError, match="partially phased"):
        resolver.cis_groups([v1, v_partial])
    with pytest.raises(NotImplementedError, match="partially phased"):
        query_cis_groups(resolver, [v1, v_partial])
    with pytest.raises(NotImplementedError, match="partially phased"):
        vc.effects(phase_resolver=resolver)


def test_germline_products_and_combine_cis_snvs_reject_partial_phasing(tmp_path):
    # CFTR exon 1 coding variants on GRCh38 (chr7:117480095..117480147)
    p = _write_vcf(
        tmp_path / "partial_exon.vcf",
        [
            "7\t117531101\t.\tT\tC\t100\tPASS\t.\tGT:PS\t/0|1:100\n",
            "7\t117531102\t.\tA\tG\t100\tPASS\t.\tGT:PS\t0|1:100\n",
        ],
        samples="NORMAL",
    )
    ctx = GermlineContext.from_germline_vcf(p, genome=81)
    v1 = Variant("7", 117531101, "T", "C", 81)
    transcript = next(t for t in v1.transcripts if t.complete and t.is_protein_coding)
    with pytest.raises(NotImplementedError, match="partially phased"):
        germline_transcript_products(transcript, ctx)

    # combine_cis_snvs with a molecular resolver still checks sample genotypes.
    vc = load_vcf(p, genome=81)
    v2 = Variant("7", 117531102, "A", "G", 81)

    class _AlwaysCis:
        def in_cis(self, a, b, transcript=None):
            return True

    with pytest.raises(NotImplementedError, match="partially phased"):
        combine_cis_snvs(vc, phase_resolver=_AlwaysCis())


# ------------------------------------------------------------------
# #984: Empty sample columns and empty FORMAT/GT subfields
# ------------------------------------------------------------------


def test_empty_final_sample_column_rejected_across_modes(tmp_path):
    p = _write_vcf(
        tmp_path / "empty_normal.vcf",
        ["7\t117531101\trs1\tT\tC\t.\tPASS\t.\tGT\t0/1\t\n"],
        samples="Tumor\tNormal",
    )
    somatic = Variant("7", 117531101, "T", "C", 81)

    with pytest.raises(ValueError, match="empty sample column"):
        GermlineContext.from_germline_vcf(p, genome=81, sample="Normal")
    with pytest.raises(ValueError, match="empty sample column"):
        load_vcf(p, genome=81, include_info=True)
    with pytest.raises(ValueError, match="empty sample column"):
        load_vcf(p, genome=81, include_info=False)
    with pytest.raises(ValueError, match="empty sample column"):
        load_vcf(p, genome=81, include_info=False, near_variants=[somatic], window_bp=50)
    with pytest.raises(ValueError, match="empty sample column"):
        load_vcf(p, genome=81, include_info=True, near_variants=[somatic], window_bp=50)

    # Tabix-indexed bgzipped VCF also rejects the empty sample column.
    gz = tmp_path / "empty_normal.vcf.gz"
    pysam.tabix_compress(str(p), str(gz), force=True)
    pysam.tabix_index(str(gz), preset="vcf", force=True)
    with pytest.raises(ValueError, match="empty sample column"):
        load_vcf(gz, genome=81, include_info=False, near_variants=[somatic], window_bp=50)
    with pytest.raises(ValueError, match="empty sample column"):
        load_vcf(gz, genome=81, include_info=True, near_variants=[somatic], window_bp=50)


def test_empty_intermediate_sample_and_empty_gt_rejected_but_omitted_trailing_format_allowed(
    tmp_path,
):
    mid = _write_vcf(
        tmp_path / "empty_mid.vcf",
        ["7\t117531101\trs1\tT\tC\t.\tPASS\t.\tGT\t\t0/1\n"],
        samples="Tumor\tNormal",
    )
    with pytest.raises(ValueError, match="empty sample column"):
        load_vcf(mid, genome=81, include_info=True)
    with pytest.raises(ValueError, match="empty sample column"):
        load_vcf(mid, genome=81, include_info=False)

    empty_gt = _write_vcf(
        tmp_path / "empty_gt.vcf",
        ["7\t117531101\trs1\tT\tC\t.\tPASS\t.\tGT:DP\t:30\n"],
        samples="Normal",
    )
    with pytest.raises(ValueError, match="empty GT"):
        load_vcf(empty_gt, genome=81, include_info=True)

    # Positive controls: explicit missing calls (., ./.) and omitted trailing
    # FORMAT subfields in an otherwise populated sample remain valid.
    valid = _write_vcf(
        tmp_path / "valid_trailing.vcf",
        [
            "7\t117531101\trs1\tT\tC\t.\tPASS\t.\tGT:DP:GQ\t0/1\t.\n",
            "7\t117531102\trs2\tA\tG\t.\tPASS\t.\tGT:DP:GQ\t0/1:25\t./.\n",
        ],
        samples="Tumor\tNormal",
    )
    vc = load_vcf(valid, genome=81, include_info=True)
    assert len(vc) == 2
    assert vc.genotype(Variant("7", 117531101, "T", "C", 81), "Tumor").total_depth is None
    assert vc.genotype(Variant("7", 117531101, "T", "C", 81), "Normal").is_missing
    assert vc.genotype(Variant("7", 117531102, "A", "G", 81), "Tumor").total_depth == 25
    assert vc.genotype(Variant("7", 117531102, "A", "G", 81), "Normal").is_missing
    assert len(load_vcf(valid, genome=81, include_info=False)) == 2


# ------------------------------------------------------------------
# #983: Cross-VCF contradictory matched-normal genotypes
# ------------------------------------------------------------------


@pytest.mark.parametrize("call_a,call_b", [("0/1", "0/0"), ("0/1", "1/1"), ("0/1", "./."), ("0/1", "./1")])
@pytest.mark.parametrize("distinct", [True, False])
def test_contradictory_normal_genotypes_across_vcfs_raise_before_overlap_drop(
    tmp_path, call_a, call_b, distinct
):
    a = _write_vcf(
        tmp_path / "a.vcf",
        [f"7\t117531101\trs1\tT\tC\t.\tPASS\t.\tGT\t{call_a}\n"],
    )
    b = _write_vcf(
        tmp_path / "b.vcf",
        [f"7\t117531101\trs1\tT\tC\t.\tPASS\t.\tGT\t{call_b}\n"],
    )
    somatic = Variant("7", 117531101, "T", "C", 81)

    for order in ([a, b], [b, a]):
        with pytest.raises(GenotypeConflictError):
            GermlineContext.from_germline_vcf(order, genome=81, distinct=distinct)
        with pytest.raises(GenotypeConflictError):
            GermlineContext.from_germline_vcf(
                order,
                genome=81,
                distinct=distinct,
                somatic_variants=[somatic],
                overlap_policy="drop",
            )

    # Raw records remain inspectable through load_vcf.
    raw_a = load_vcf(a, genome=81)
    raw_b = load_vcf(b, genome=81)
    raw_union = raw_a.union(raw_b)
    calls = raw_union.genotype_calls(somatic, "NORMAL")
    assert len(calls) == 2
    with pytest.raises(GenotypeConflictError):
        raw_union.genotype(somatic, "NORMAL")


def test_compatible_unphased_calls_and_depths_across_vcfs_succeed(tmp_path):
    a = _write_vcf(
        tmp_path / "compat_a.vcf",
        ["7\t117531101\trs1\tT\tC\t.\tPASS\t.\tGT:DP\t/0/1:20\n"],
    )
    b = _write_vcf(
        tmp_path / "compat_b.vcf",
        ["7\t117531101\trs1\tT\tC\t.\tPASS\t.\tGT:DP\t1/0:40\n"],
    )
    somatic = Variant("7", 117531101, "T", "C", 81)
    ctx = GermlineContext.from_germline_vcf([a, b], genome=81)
    assert len(ctx) == 1
    assert ctx.variants.genotype(somatic, "NORMAL").alleles == (0, 1)
    depths = sorted(gt.total_depth for gt, _ in ctx.variants.genotype_calls(somatic, "NORMAL").values())
    assert depths == [20, 40]

    dropped = GermlineContext.from_germline_vcf(
        [a, b], genome=81, somatic_variants=[somatic], overlap_policy="drop"
    )
    assert len(dropped) == 0


# ------------------------------------------------------------------
# #985: pair_breakends genotype merging
# ------------------------------------------------------------------


_SV_INFO = (
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n'
    '##INFO=<ID=MATEID,Number=1,Type=String,Description="Mate ID">\n'
)


@pytest.mark.parametrize(
    "fmt,gt_a,gt_b",
    [
        ("GT", "0/1", "1/0"),
        ("GT", "/0/1", "1/0"),
        ("GT:PS", "0|1:100", "|0|1:100"),
    ],
)
def test_pair_breakends_accepts_equivalent_genotypes(tmp_path, fmt, gt_a, gt_b):
    p = _write_vcf(
        tmp_path / "bnd_ok.vcf",
        [
            f"1\t100\tA\tA\tA[2:200[\t.\tPASS\tSVTYPE=BND;MATEID=B\t{fmt}\t{gt_a}\n",
            f"2\t200\tB\tC\t]1:100]C\t.\tPASS\tSVTYPE=BND;MATEID=A\t{fmt}\t{gt_b}\n",
        ],
        header_extra=_SV_INFO,
    )
    vc = load_vcf(p, genome=81, parse_structural_variants=True)
    paired = pair_breakends(vc)
    assert len(paired) == 1
    assert paired.genotype(paired[0], "NORMAL").copies_of_alt(1) == 1


def test_pair_breakends_accounts_for_multiallelic_alt_index(tmp_path):
    p = _write_vcf(
        tmp_path / "bnd_multi.vcf",
        [
            "1\t100\tA\tA\tT,A[2:200[\t.\tPASS\tSVTYPE=BND;MATEID=B\tGT\t0/2\n",
            "2\t200\tB\tC\t]1:100]C\t.\tPASS\tSVTYPE=BND;MATEID=A\tGT\t1/0\n",
        ],
        header_extra=_SV_INFO,
    )
    vc = load_vcf(p, genome=81, parse_structural_variants=True)
    paired = pair_breakends(vc)
    bnds = [v for v in paired if getattr(v, "sv_type", None) == "BND"]
    assert len(bnds) == 1
    assert paired.genotype(bnds[0], "NORMAL").copies_of_alt(2) == 1

    # Same raw string "0/1" on both rows disagrees when the BND is ALT #2 on row A (0 copies vs 1 copy).
    p_conflict = _write_vcf(
        tmp_path / "bnd_multi_conflict.vcf",
        [
            "1\t100\tA\tA\tT,A[2:200[\t.\tPASS\tSVTYPE=BND;MATEID=B\tGT\t0/1\n",
            "2\t200\tB\tC\t]1:100]C\t.\tPASS\tSVTYPE=BND;MATEID=A\tGT\t0/1\n",
        ],
        header_extra=_SV_INFO,
    )
    vc_conflict = load_vcf(p_conflict, genome=81, parse_structural_variants=True)
    with pytest.raises(ValueError, match="disagree on genotype"):
        pair_breakends(vc_conflict)


@pytest.mark.parametrize(
    "fmt,gt_a,gt_b",
    [
        ("GT", "0/1", "1/1"),
        ("GT", "0/1", "0/0"),
        ("GT", "0/1", "./1"),
        ("GT", "0/1", "0/0/1"),
        ("GT", "0|1", "1|0"),
        ("GT", "0|1", "0/1"),
        ("GT:PS", "0|1:10", "0|1:20"),
        ("GT", "0|0/1", "|0/0/1"),
    ],
)
def test_pair_breakends_preserves_dosage_and_phase_conflicts(tmp_path, fmt, gt_a, gt_b):
    p = _write_vcf(
        tmp_path / "bnd_conflict.vcf",
        [
            f"1\t100\tA\tA\tA[2:200[\t.\tPASS\tSVTYPE=BND;MATEID=B\t{fmt}\t{gt_a}\n",
            f"2\t200\tB\tC\t]1:100]C\t.\tPASS\tSVTYPE=BND;MATEID=A\t{fmt}\t{gt_b}\n",
        ],
        header_extra=_SV_INFO,
    )
    vc = load_vcf(p, genome=81, parse_structural_variants=True)
    with pytest.raises(ValueError, match="disagree on genotype"):
        pair_breakends(vc)
