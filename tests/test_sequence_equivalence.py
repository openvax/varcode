"""DNA comparisons independent of the variant caller and event label."""

from pyensembl import cached_release
import pytest

from varcode import (
    Genome, StructuralVariant, Variant, compare_variant_sequences, load_vcf, parse_symbolic_alt,
)


def reference(contig, start, end):
    assert contig == "1"
    return "AAGTCGTTAACC"[start - 1:end]


def test_tandem_duplication_matches_a_rotated_insertion_using_one_shared_window():
    dup = parse_symbolic_alt("chr1", 2, "A", "<DUP:TANDEM>", {"END": 5},
                             genome=81, normalize_contig_names=False)
    for pos, alt in [(2, "GTC"), (3, "TCG"), (4, "CGT"), (5, "GTC")]:
        ins = Variant("1", pos, "", alt, genome=81)
        result = compare_variant_sequences(dup, ins, sequence_provider=reference)
        assert result.status == "equivalent" and result.reason is None
        assert (result.contig, result.start, result.end) == ("1", 2, 5)
        assert result.left_sequence == result.right_sequence == "AGTCGTC"
    assert dup.contig == "chr1" and dup.alt == "<DUP:TANDEM>"
    wrong = Variant("1", 3, "", "GTC", genome=81)
    result = compare_variant_sequences(dup, wrong, sequence_provider=reference)
    assert result.status == "different"
    assert result.right_sequence == "AGGTCTC"


def test_inversion_matches_reverse_complement_and_cis_substitutions():
    inv = parse_symbolic_alt("1", 2, "N", "<INV>", {"END": 5}, genome=81)
    replacement = Variant("1", 3, "GTC", "GAC", genome=81)
    result = compare_variant_sequences(inv, replacement, sequence_provider=reference)
    assert result.status == "equivalent"
    assert result.left_sequence == "AGAC"
    mnv = Variant("1", 3, "GTC", "AAC", genome=81)
    snvs = [Variant("1", 3, "G", "A", genome=81), Variant("1", 4, "T", "A", genome=81)]
    result = compare_variant_sequences(reversed(snvs), mnv, sequence_provider=reference)
    assert result.status == "equivalent"
    assert result.right_sequence == "AAC"
    assert compare_variant_sequences(snvs[0], mnv, sequence_provider=reference).status == "different"


def test_disjoint_deletion_and_inversion_match_one_replacement():
    deletion = parse_symbolic_alt("1", 1, "A", "<DEL>", {"END": 2}, genome=81)
    inversion = parse_symbolic_alt("1", 2, "A", "<INV>", {"END": 5}, genome=81)
    result = compare_variant_sequences(
        (inversion, deletion), Variant("1", 2, "AGTC", "GAC", genome=81), sequence_provider=reference)
    assert result.status == "equivalent"
    assert result.left_sequence == result.right_sequence == "AGAC"


def test_hcc1395bl_pbsv_insertion_and_literal_allele():
    # SEQC2 pbsv.INS.39705, GRCh38 chr20:28875884 is G.
    alt = "NTTTCCAAGCTGCTCAGTCAAAAGAAAGCTTCAACTTTGTGAGAT"
    sv = parse_symbolic_alt("20", 28875884, "N", alt, {"SVTYPE": "INS", "SVLEN": 44},
                            genome=81, vcf_sources=("pbsv 2.0.1",))
    literal = Variant("20", 28875884, "G", "G" + alt[1:], genome=81)
    result = compare_variant_sequences(sv, literal, sequence_provider=lambda c, s, e: "g")
    assert result.status == "equivalent"
    assert result.left_sequence == literal.original_alt
    assert sv.original_alt == alt


def test_hcc1395bl_both_deletions_excise_the_same_reference_gap():
    # pbsv.DEL.15326 at chr6:61381502. All 84 deleted bases are N.
    info = {"SVTYPE": "DEL", "END": 61381586, "SVLEN": -84}
    pbsv = parse_symbolic_alt("6", 61381502, "N" * 84, "N", info,
                              genome=81, vcf_sources=("pbsv 2.0.1",))
    deletion = parse_symbolic_alt("6", 61381502, "N", "<DEL>", info, genome=81)
    result = compare_variant_sequences(pbsv, deletion, sequence_provider=lambda c, s, e: "T" + "N" * 84)
    assert result.status == "equivalent" and result.left_sequence == "T"
    result = compare_variant_sequences(pbsv, [], sequence_provider=lambda c, s, e: "T" + "N" * 84)
    assert result.status == "unresolved" and "ambiguous" in result.reason


def test_genome_dna_and_empty_reference_haplotype():
    genome = Genome(cached_release(81), fasta={"1": "AAGTCG"}, verify=False)
    deletion = Variant("1", 3, "GTC", "", genome=genome)
    result = compare_variant_sequences(deletion, ())
    assert result.status == "different" and result.left_sequence == ""
    assert result.right_sequence == "GTC"
    same = Variant("1", 3, "GTC", "GTC", genome=genome)
    assert compare_variant_sequences([], same).status == "equivalent"
    assert compare_variant_sequences([], []).status == "unresolved"
    other = Genome(cached_release(81), fasta={"1": "AACCCG"}, verify=False)
    mismatch = compare_variant_sequences(deletion, Variant("1", 3, "CCC", "", genome=other))
    assert mismatch.status == "unresolved" and "disagree" in mismatch.reason


@pytest.mark.parametrize("alt,info", [
    ("<INVDUP>", {"END": 5}), ("<DEL/INV>", {"SVTYPE": "DEL", "END": 5}),
    ("<CNV>", {"END": 5}), ("N]2:5]", {}), ("<INS>", {}),
    ("<INS>", {"INSSEQ": "GNA"}), ("<DUP:DISPERSED>", {"END": 5}), ("<DUP>", {"END": 5}),
    ("<DEL>", {"END": 5, "CIPOS": [-1, 0]}), ("<INV>", {"END": 5, "STRANDS": "++"}),
])
def test_insufficient_path_never_matches_itself(alt, info):
    sv = parse_symbolic_alt("1", 2, "N", alt, info, genome=81)
    result = compare_variant_sequences(sv, sv, sequence_provider=reference)
    assert result.status == "unresolved" and result.reason
    assert result.left_sequence is result.right_sequence is None


def test_imprecise_without_intervals_survives_vcf_metadata_opt_out(tmp_path):
    vcf = tmp_path / "imprecise.vcf"
    vcf.write_text(
        '##fileformat=VCFv4.2\n'
        '##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Uncertain breakpoint">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
        '1\t2\t.\tN\t<DEL>\t.\tPASS\tEND=5;IMPRECISE\n')
    sv, = load_vcf(vcf, genome=81, parse_structural_variants=True, include_info=False)
    exact = Variant("1", 3, "GTC", "", genome=81)
    result = compare_variant_sequences(sv, exact, sequence_provider=reference)
    assert result.status == "unresolved" and "Imprecise" in result.reason
    with pytest.raises(TypeError, match="status"):
        bool(result)


def test_conflicting_edits_and_mismatched_padding_are_unresolved():
    a = Variant("1", 3, "", "AA", genome=81)
    b = StructuralVariant("1", 3, "INS", alt_assembly="T", genome=81)
    for path in [(a, b), (b, a), (a, Variant("1", 2, "AG", "", genome=81))]:
        result = compare_variant_sequences(path, a, sequence_provider=reference)
        assert result.status == "unresolved" and "Overlapping" in result.reason
    padded = Variant("1", 3, "C", "CAA", genome=81)
    result = compare_variant_sequences(a, padded, sequence_provider=reference)
    assert result.status == "unresolved" and "REF mismatch" in result.reason
    assert compare_variant_sequences(a, b, sequence_provider=lambda c, s, e: "").status == "unresolved"


def test_different_contigs_and_builds_cannot_share_a_window():
    v = Variant("1", 3, "G", "T", genome=81)
    for other in (Variant("2", 3, "G", "T", genome=81), Variant("1", 3, "G", "T", genome=75)):
        assert compare_variant_sequences(v, other, sequence_provider=reference).status == "unresolved"
    with pytest.raises(TypeError, match="Variant"):
        compare_variant_sequences(v, ["G"])
    with pytest.raises(TypeError, match="Variant"):
        compare_variant_sequences(v, "")


@pytest.mark.parametrize("length", [10, 500, 2_630_382])
def test_deletion_retained_bases_are_independent_of_format_and_size(length):
    from varcode import allele_key, local_edit

    # A symbolic call needs only its bounds, regardless of deletion length.
    symbolic = parse_symbolic_alt("1", 100, "N", "<DEL>", {"END": 100 + length}, genome=81)
    edit = local_edit(symbolic)
    assert edit.alt == ""
    assert edit.retained_flanks == (("1", 100, "left"), ("1", 101 + length, "right"))
    assert edit.retained_flanks == symbolic.junctions[0]
    if length <= 500:
        literal = Variant("chr1", 100, "A" + "C" * length, "A", genome=81)
        assert local_edit(literal) == edit
        assert allele_key(literal) == allele_key(symbolic)


def test_local_edit_trims_both_flanks_and_keeps_unknowns_explicit():
    from varcode import local_edit

    edit = local_edit(Variant("1", 100, "AGCT", "AACT", genome=81))
    assert (edit.start0, edit.end0, edit.alt) == (100, 101, "A")
    assert edit.retained_flanks == (("1", 100, "left"), ("1", 102, "right"))
    assert local_edit(Variant("1", 1, "TC", "C", genome=81)).retained_flanks is None
    unknown = local_edit(StructuralVariant("1", 100, "INS", genome=81))
    assert unknown.alt is None and unknown.start0 == unknown.end0 == 100
    assert local_edit(StructuralVariant("1", 100, "DEL", end=600, ci_start=(-2, 1), genome=81)) is None
    assert local_edit(StructuralVariant("1", 100, "INV", end=600, genome=81)) is None
