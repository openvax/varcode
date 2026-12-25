"""Regression tests for VCF 4.5 SVCLAIM, SVLEN-only spans, CILEN / mixed-record
IMPRECISE precision, and symmetric typed-pair vs single-BND overlap (#979-#982)."""

import pysam
import pytest
from pyensembl import cached_release

from varcode import (
    GermlineContext,
    StructuralVariant,
    Variant,
    VariantCollection,
    allele_key,
    as_literal_variant,
    compare_variant_sequences,
    detect_germline_overlap,
    load_vcf,
    local_edit,
    parse_symbolic_alt,
)
from varcode.effects import Unresolved
from varcode.genomic_layout import GenomicLayout, UnsupportedLayoutEdit
from varcode.transforms import pair_breakends


def _write_vcf(path, rows, *, header_extra="", sample=True):
    sample_cols = "\tFORMAT\tNORMAL" if sample else ""
    fmt_header = (
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        if sample
        else ""
    )
    text = (
        "##fileformat=VCFv4.5\n"
        "##reference=GRCh38\n"
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n'
        '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="SV length">\n'
        '##INFO=<ID=SVCLAIM,Number=A,Type=String,Description="SV claim">\n'
        '##INFO=<ID=CIPOS,Number=.,Type=Integer,Description="Confidence interval around POS">\n'
        '##INFO=<ID=CIEND,Number=.,Type=Integer,Description="Confidence interval around END">\n'
        '##INFO=<ID=CILEN,Number=.,Type=Integer,Description="Confidence interval around SVLEN">\n'
        '##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise structural variation">\n'
        '##INFO=<ID=MATEID,Number=1,Type=String,Description="Mate breakend ID">\n'
        f"{header_extra}"
        f"{fmt_header}"
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO{sample_cols}\n"
        + "".join(rows)
    )
    path.write_text(text)
    return path


def _tabix_copy(plain_path, gz_path):
    pysam.tabix_compress(str(plain_path), str(gz_path), force=True)
    pysam.tabix_index(str(gz_path), preset="vcf", force=True)
    return gz_path


# ------------------------------------------------------------------
# #979: Depth-only SVCLAIM=D vs DJ / J / legacy VCFs
# ------------------------------------------------------------------


def test_svclaim_depth_only_del_excluded_from_exact_matching_and_excision(tmp_path):
    p_d = _write_vcf(
        tmp_path / "claim_d.vcf",
        ["7\t117559599\t.\tG\t<DEL>\t.\tPASS\tEND=117559601;SVLEN=2;SVCLAIM=D\tGT\t0/1\n"],
    )
    p_dj = _write_vcf(
        tmp_path / "claim_dj.vcf",
        ["7\t117559599\t.\tG\t<DEL>\t.\tPASS\tEND=117559601;SVLEN=2;SVCLAIM=DJ\tGT\t0/1\n"],
    )
    p_legacy = _write_vcf(
        tmp_path / "claim_legacy.vcf",
        ["7\t117559599\t.\tG\t<DEL>\t.\tPASS\tEND=117559601;SVLEN=-2\tGT\t0/1\n"],
    )

    calls_d = load_vcf(p_d, genome=81, parse_structural_variants=True)
    calls_dj = load_vcf(p_dj, genome=81, parse_structural_variants=True)
    calls_legacy = load_vcf(p_legacy, genome=81, parse_structural_variants=True)
    normal_d, = calls_d
    normal_dj, = calls_dj
    normal_legacy, = calls_legacy
    literal = Variant("7", 117559600, "TT", "", 81)

    # Depth-only DEL preserves SVCLAIM=D through parsing, identity, and serialization.
    assert normal_d.svclaim == "D"
    assert normal_d.info["svclaim"] == "D"
    assert normal_d.is_copy_number_only is True
    assert normal_d.junctions == ()
    assert normal_d != normal_dj
    assert normal_d != normal_legacy
    assert allele_key(normal_d) != allele_key(literal)
    assert allele_key(normal_d) != allele_key(normal_dj)

    # Kept out of exact sequence matching, literal recovery, layout excision, and overlap drop.
    assert local_edit(normal_d) is None
    assert as_literal_variant(normal_d, max_ref_bases=10) is None
    cmp_d = compare_variant_sequences(normal_d, literal)
    assert cmp_d.status == "unresolved"
    assert "SVCLAIM=D" in (cmp_d.reason or "")
    assert len(GermlineContext.from_variants(calls_d).resolve_overlaps([literal], "drop")) == 1
    with pytest.raises(UnsupportedLayoutEdit, match="SVCLAIM=D"):
        GenomicLayout.from_interval("7", 117559590, 117559610).apply_variants([normal_d])

    # Transcript annotation must not deterministically excise bases for SVCLAIM=D.
    cftr = cached_release(81).transcript_by_id("ENST00000003084")
    eff_d = normal_d.effect_on_transcript(cftr)
    primary_d = eff_d.primary_effects[0] if hasattr(eff_d, "primary_effects") else eff_d
    assert isinstance(primary_d, Unresolved)
    assert "SVCLAIM=D" in (primary_d.reason or "")
    assert eff_d.mutant_protein_sequence is None

    # Serialization and UCSC-free cloning preserve SVCLAIM.
    reloaded = VariantCollection.from_json(calls_d.to_json())[0]
    cloned = calls_d.clone_without_ucsc_data()[0]
    for copy in (reloaded, cloned):
        assert copy == normal_d
        assert copy.svclaim == "D"
        assert copy.is_copy_number_only is True
        assert local_edit(copy) is None

    # Positive controls: SVCLAIM=DJ and legacy VCFs lacking SVCLAIM remain exact deletions.
    for exact in (normal_dj, normal_legacy):
        assert exact.is_copy_number_only is False
        assert local_edit(exact) is not None
        assert compare_variant_sequences(exact, literal).status == "equivalent"
        assert allele_key(exact) == allele_key(literal)
        with pytest.warns(UserWarning, match="Dropping 1"):
            assert len(GermlineContext.from_variants([exact]).resolve_overlaps([literal], "drop")) == 0
    assert normal_dj.svclaim == "DJ"
    assert normal_legacy.svclaim is None
    eff_dj = normal_dj.effect_on_transcript(cftr)
    assert eff_dj.mutant_protein_sequence is not None


def test_svclaim_per_alt_on_multiallelic_and_dup_tandem(tmp_path):
    p = _write_vcf(
        tmp_path / "claim_multi.vcf",
        [
            "7\t117559599\t.\tG\t<DEL>,<DUP:TANDEM>\t.\tPASS\t"
            "END=117559601;SVLEN=2,2;SVCLAIM=DJ,D\tGT\t1/2\n"
        ],
    )
    calls = load_vcf(p, genome=81, parse_structural_variants=True, sort_key=None)
    del_v, dup_v = calls
    assert del_v.svclaim == "DJ" and not del_v.is_copy_number_only
    assert dup_v.svclaim == "D" and dup_v.is_copy_number_only
    assert dup_v.junctions == ()
    assert calls.metadata[del_v]["info"]["SVCLAIM"] == ["DJ", "D"]
    assert compare_variant_sequences(
        dup_v, [], sequence_provider=lambda *_: "GTT"
    ).status == "unresolved"
    with pytest.raises(UnsupportedLayoutEdit, match="SVCLAIM=D"):
        GenomicLayout.from_interval("7", 117559590, 117559610).apply_variants([dup_v])

    with pytest.raises(ValueError, match="INFO/SVCLAIM"):
        parse_symbolic_alt("7", 117559599, "G", "<DEL>", {"SVLEN": 2, "SVCLAIM": "X"}, genome=81)


# ------------------------------------------------------------------
# #980: VCF 4.5 SVLEN-only spans and mixed-length multiallelic rows
# ------------------------------------------------------------------


@pytest.mark.parametrize(
    "alt,svlen,claim,expected_sv_type",
    [
        ("<DEL>", 2, "DJ", "DEL"),
        ("<DUP>", 2, "DJ", "DUP"),
        ("<DUP:TANDEM>", 2, "DJ", "DUP"),
        ("<INV>", 2, "J", "INV"),
        ("<CNV>", 2, "D", "CNV"),
    ],
)
def test_svlen_only_symbolic_spans_consistent_across_full_plain_and_tabix(
    tmp_path, alt, svlen, claim, expected_sv_type
):
    safe_name = alt.strip("<>").replace(":", "_")
    p = _write_vcf(
        tmp_path / f"svlen_{expected_sv_type}_{safe_name}.vcf",
        [f"7\t117559599\t.\tG\t{alt}\t.\tPASS\tSVLEN={svlen};SVCLAIM={claim}\tGT\t0/1\n"],
    )
    gz = _tabix_copy(p, tmp_path / f"svlen_{expected_sv_type}_{safe_name}.vcf.gz")

    full = load_vcf(p, genome=81, parse_structural_variants=True)
    sv, = full
    assert sv.sv_type == expected_sv_type
    assert (sv.start, sv.end, sv.affected_start, sv.affected_end) == (
        117559599, 117559601, 117559600, 117559601
    )

    # Window over the affected bases AND over just the final base POS+SVLEN (117559601).
    for query_variant in (
        Variant("7", 117559600, "TT", "", 81),
        Variant("7", 117559601, "T", "A", 81),
    ):
        plain_win = load_vcf(
            p, genome=81, parse_structural_variants=True,
            near_variants=[query_variant], window_bp=0,
        )
        tabix_win = load_vcf(
            gz, genome=81, parse_structural_variants=True,
            near_variants=[query_variant], window_bp=0,
        )
        assert list(plain_win) == list(tabix_win) == list(full)

    # Just beyond POS + SVLEN (117559602) yields 0 records on both plain and tabix.
    past = Variant("7", 117559602, "A", "G", 81)
    assert len(load_vcf(p, genome=81, parse_structural_variants=True, near_variants=[past], window_bp=0)) == 0
    assert len(load_vcf(gz, genome=81, parse_structural_variants=True, near_variants=[past], window_bp=0)) == 0


def test_svlen_one_bp_and_ins_not_overexpanded_in_windows(tmp_path):
    p = _write_vcf(
        tmp_path / "svlen1_and_ins.vcf",
        [
            "7\t117559599\t.\tG\t<DEL>\t.\tPASS\tSVLEN=1;SVCLAIM=DJ\tGT\t0/1\n",
            "7\t117559700\t.\tG\t<INS>\t.\tPASS\tSVLEN=500;SVCLAIM=J\tGT\t0/1\n",
        ],
    )
    gz = _tabix_copy(p, tmp_path / "svlen1_and_ins.vcf.gz")

    at_1bp = Variant("7", 117559600, "T", "", 81)
    plain_1 = load_vcf(p, genome=81, parse_structural_variants=True, near_variants=[at_1bp], window_bp=0)
    tabix_1 = load_vcf(gz, genome=81, parse_structural_variants=True, near_variants=[at_1bp], window_bp=0)
    assert len(plain_1) == len(tabix_1) == 1
    assert allele_key(plain_1[0]) == allele_key(at_1bp)

    # <INS> with SVLEN=500 has zero reference width and must not match 200 bp downstream.
    downstream = Variant("7", 117559900, "A", "G", 81)
    assert len(load_vcf(p, genome=81, parse_structural_variants=True, near_variants=[downstream], window_bp=0)) == 0
    assert len(load_vcf(gz, genome=81, parse_structural_variants=True, near_variants=[downstream], window_bp=0)) == 0


@pytest.mark.parametrize("with_end", [True, False])
def test_mixed_length_multiallelic_svlen_uses_each_alts_own_span(tmp_path, with_end):
    end_prefix = "END=117559601;" if with_end else ""
    p = _write_vcf(
        tmp_path / f"mixed_end_{with_end}.vcf",
        [
            f"7\t117559599\t.\tG\t<DEL>,<DUP>\t.\tPASS\t"
            f"{end_prefix}SVLEN=1,2;SVCLAIM=DJ,DJ\tGT\t1/2\n"
        ],
    )
    gz = _tabix_copy(p, tmp_path / f"mixed_end_{with_end}.vcf.gz")

    full = load_vcf(p, genome=81, parse_structural_variants=True, sort_key=None)
    del_v, dup_v = full
    assert (del_v.sv_type, del_v.start, del_v.end, del_v.affected_start, del_v.affected_end) == (
        "DEL", 117559599, 117559600, 117559600, 117559600
    )
    assert (dup_v.sv_type, dup_v.start, dup_v.end, dup_v.affected_start, dup_v.affected_end) == (
        "DUP", 117559599, 117559601, 117559600, 117559601
    )
    assert allele_key(del_v) == allele_key(Variant("7", 117559600, "T", "", 81))
    assert allele_key(del_v) != allele_key(Variant("7", 117559600, "TT", "", 81))

    for pos in (117559600, 117559601):
        q = Variant("7", pos, "T", "A", 81)
        plain_w = load_vcf(p, genome=81, parse_structural_variants=True, near_variants=[q], window_bp=0, sort_key=None)
        tabix_w = load_vcf(gz, genome=81, parse_structural_variants=True, near_variants=[q], window_bp=0, sort_key=None)
        assert list(plain_w) == list(tabix_w) == list(full)


# ------------------------------------------------------------------
# #981: CILEN and VCF 4.5 mixed-record IMPRECISE precision rules
# ------------------------------------------------------------------


def test_cilen_marks_del_imprecise_and_blocks_exact_match_and_overlap_drop(tmp_path):
    p = _write_vcf(
        tmp_path / "cilen.vcf",
        ["7\t117559599\t.\tG\t<DEL>\t.\tPASS\tEND=117559601;SVLEN=2;SVCLAIM=DJ;CILEN=-1,1\tGT\t0/1\n"],
    )
    calls = load_vcf(p, genome=81, parse_structural_variants=True)
    normal, = calls
    literal = Variant("7", 117559600, "TT", "", 81)
    exact = parse_symbolic_alt("7", 117559599, "G", "<DEL>", {"END": 117559601, "SVLEN": 2, "SVCLAIM": "DJ"}, genome=81)

    assert normal.ci_len == (-1, 1)
    assert normal.imprecise is True
    assert normal != exact
    assert local_edit(normal) is None
    assert compare_variant_sequences(normal, literal).status == "unresolved"
    assert len(GermlineContext.from_variants(calls).resolve_overlaps([literal], "drop")) == 1

    reloaded = VariantCollection.from_json(calls.to_json())[0]
    cloned = calls.clone_without_ucsc_data()[0]
    assert reloaded.ci_len == (-1, 1) and reloaded.imprecise is True
    assert cloned.ci_len == (-1, 1) and cloned.imprecise is True


@pytest.mark.parametrize(
    "cipos,del_imprecise,dup_imprecise",
    [
        ("-5,5,0,0", True, False),
        ("0,0,-5,5", False, True),
        ("-5,5,.,.", True, True),
        ("0,0,0,0", True, True),
    ],
)
def test_mixed_record_imprecise_respects_explicit_zero_sibling(
    tmp_path, cipos, del_imprecise, dup_imprecise
):
    p = _write_vcf(
        tmp_path / "mixed_imprecise.vcf",
        [
            f"7\t117559599\t.\tG\t<DEL>,<DUP>\t.\tPASS\t"
            f"END=117559601;SVLEN=2,2;SVCLAIM=DJ,DJ;IMPRECISE;CIPOS={cipos}\tGT\t1/2\n"
        ],
    )
    del_v, dup_v = load_vcf(p, genome=81, parse_structural_variants=True, sort_key=None)
    assert del_v.imprecise is del_imprecise
    assert dup_v.imprecise is dup_imprecise

    literal = Variant("7", 117559600, "TT", "", 81)
    expected_status = "unresolved" if del_imprecise else "equivalent"
    assert compare_variant_sequences(del_v, literal).status == expected_status


def test_mixed_record_imprecise_combines_cipos_and_cilen_and_rejects_bad_cilen(tmp_path):
    p_both = _write_vcf(
        tmp_path / "both_ci.vcf",
        [
            "7\t117559599\t.\tG\t<DEL>,<DUP>\t.\tPASS\t"
            "SVLEN=2,2;SVCLAIM=DJ,DJ;IMPRECISE;CIPOS=0,0,-5,5;CILEN=-1,1,0,0\tGT\t1/2\n"
        ],
    )
    del_v, dup_v = load_vcf(p_both, genome=81, parse_structural_variants=True, sort_key=None)
    assert del_v.ci_start == (0, 0) and del_v.ci_len == (-1, 1) and del_v.imprecise is True
    assert dup_v.ci_start == (-5, 5) and dup_v.ci_len == (0, 0) and dup_v.imprecise is True

    p_one_exact = _write_vcf(
        tmp_path / "one_exact_ci.vcf",
        [
            "7\t117559599\t.\tG\t<DEL>,<DUP>\t.\tPASS\t"
            "SVLEN=2,2;SVCLAIM=DJ,DJ;IMPRECISE;CIPOS=0,0,-5,5;CILEN=0,0,-1,1\tGT\t1/2\n"
        ],
    )
    del_exact, dup_imp = load_vcf(p_one_exact, genome=81, parse_structural_variants=True, sort_key=None)
    assert del_exact.ci_start == (0, 0) and del_exact.ci_len == (0, 0) and del_exact.imprecise is False
    assert dup_imp.ci_start == (-5, 5) and dup_imp.ci_len == (-1, 1) and dup_imp.imprecise is True

    # Single-ALT IMPRECISE with zero CIs stays imprecise (never assumes exactness).
    p_single_contradict = _write_vcf(
        tmp_path / "single_contradict.vcf",
        [
            "7\t117559599\t.\tG\t<DEL>\t.\tPASS\t"
            "SVLEN=2;SVCLAIM=DJ;IMPRECISE;CIPOS=0,0;CILEN=0,0\tGT\t0/1\n"
        ],
    )
    single, = load_vcf(p_single_contradict, genome=81, parse_structural_variants=True)
    assert single.imprecise is True

    with pytest.raises(ValueError, match="INFO/CILEN"):
        parse_symbolic_alt("7", 117559599, "G", "<DEL>", {"SVLEN": 2, "CILEN": [2, -1]}, genome=81)


# ------------------------------------------------------------------
# #982: Symmetric exact junction overlap for typed pairs vs single BNDs
# ------------------------------------------------------------------


@pytest.mark.parametrize(
    "kind,pos_a,ref_a,alt_a,pos_b,ref_b,alt_b",
    [
        ("INV", 100, "A", "A]1:104]", 104, "C", "C]1:100]"),
        ("INV", 101, "A", "[1:105[A", 105, "C", "[1:101[C"),
        ("DUP", 101, "A", "]1:104]A", 104, "C", "C[1:101["),
        ("DEL", 100, "A", "AC[1:104[", 104, "G", "]1:100]CG"),
    ],
)
def test_exact_junction_overlap_is_symmetric_between_typed_pair_and_either_bnd_half(
    tmp_path, kind, pos_a, ref_a, alt_a, pos_b, ref_b, alt_b
):
    p = _write_vcf(
        tmp_path / f"pair_{kind}_{pos_a}.vcf",
        [
            f"1\t{pos_a}\tA\t{ref_a}\t{alt_a}\t.\tPASS\tSVTYPE={kind};MATEID=B\tGT\t0/1\n",
            f"1\t{pos_b}\tB\t{ref_b}\t{alt_b}\t.\tPASS\tSVTYPE={kind};MATEID=A\tGT\t0/1\n",
        ],
    )
    rows = load_vcf(p, genome=81, parse_structural_variants=True, sort_key=None)
    event, = pair_breakends(rows)
    assert event.sv_type == kind

    for half in rows:
        assert allele_key(event) == allele_key(half)
        assert detect_germline_overlap(event, [half])
        assert detect_germline_overlap(half, [event])

        for normal, somatic in ((half, event), (event, half)):
            with pytest.warns(UserWarning, match="Dropping 1"):
                assert len(GermlineContext.from_variants([normal]).resolve_overlaps([somatic], "drop")) == 0
            with pytest.raises(ValueError, match="1 exact somatic/germline overlap"):
                GermlineContext.from_variants([normal]).resolve_overlaps([somatic], "error")

    # Preserve distinction between a single inversion junction and a complete symbolic INV.
    if kind == "INV":
        complete_inv = parse_symbolic_alt(
            "1", event.start, "A", "<INV>", {"END": event.end}, genome=81
        )
        assert allele_key(complete_inv) != allele_key(event)
        assert not detect_germline_overlap(complete_inv, [event, *rows])
        assert len(GermlineContext.from_variants([complete_inv]).resolve_overlaps([event], "drop")) == 1
        assert len(GermlineContext.from_variants([event]).resolve_overlaps([complete_inv], "drop")) == 1

    # Windowed from_germline_vcf with window_bp=0 also discovers a single-end normal row.
    single_half_vcf = _write_vcf(
        tmp_path / f"single_half_{kind}_{pos_b}.vcf",
        [f"1\t{pos_b}\tB\t{ref_b}\t{alt_b}\t.\tPASS\tSVTYPE={kind};MATEID=A\tGT\t0/1\n"],
    )
    with pytest.warns(UserWarning, match="Dropping 1"):
        ctx = GermlineContext.from_germline_vcf(
            single_half_vcf,
            genome=81,
            parse_structural_variants=True,
            somatic_variants=[event],
            window_bp=0,
            overlap_policy="drop",
        )
    assert len(ctx) == 0


# ------------------------------------------------------------------
# #989: Explicit contradictory END <= POS must still be rejected
# ------------------------------------------------------------------


@pytest.mark.parametrize("sv_type,svlen", [
    ("DEL", -500),
    ("DEL", 500),
    ("DUP", 500),
    ("INV", 27305),
    ("CNV", 500),
])
@pytest.mark.parametrize("end_delta", [0, -10])
def test_explicit_end_not_greater_than_pos_rejected_even_with_svlen(sv_type, svlen, end_delta):
    pos = 28031837
    with pytest.raises(ValueError, match="END greater than POS"):
        parse_symbolic_alt(
            "chr9",
            pos,
            "N",
            f"<{sv_type}>",
            {"SVTYPE": sv_type, "SVLEN": str(svlen), "END": str(pos + end_delta)},
            genome="GRCh38",
            normalize_contig_names=False,
            convert_ucsc_contig_names=False,
        )


def test_real_colo829_and_hcc1395_end_eq_pos_rows_rejected_and_not_overexpanded():
    from varcode.sv_allele_parser import vcf_record_span_end

    # COLO829_SOMATIC_SV25_INV and HCC1395 Minda_192 carry explicit END == POS
    # alongside caller-averaged SVLEN (Minda_192 POS+SVLEN is 7 bp off).
    for contig, pos, svlen in (
        ("chr9", 28031837, 27305),
        ("chr1", 157982548, 11174710),
    ):
        with pytest.raises(ValueError, match="END greater than POS"):
            parse_symbolic_alt(
                contig,
                pos,
                "N",
                "<INV>",
                {"END": str(pos), "SVLEN": str(svlen), "SVTYPE": "INV"},
                genome="GRCh38",
                normalize_contig_names=False,
                convert_ucsc_contig_names=False,
            )
        assert vcf_record_span_end(pos, "N", "<INV>", f"END={pos};SVLEN={svlen};SVTYPE=INV") == pos
