"""Pairing and matching a DNA adjacency across VCF records."""

import pytest

from varcode import (
    GermlineContext, VariantCollection, allele_junctions, allele_key,
    detect_germline_overlap, load_vcf,
)
from varcode.transforms import pair_breakends


def calls(path, *rows):
    path.write_text(
        "##fileformat=VCFv4.5\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        + "".join(row.replace(" ", "\t") + "\n" for row in rows))
    return load_vcf(path, genome=81, parse_structural_variants=True)


A = "1 100 A A A[2:200[ . PASS SVTYPE=BND;MATEID=B"
B = "2 200 B C ]1:100]C . PASS SVTYPE=BND;MATEID=A"


def test_ids_are_scoped_to_their_file(tmp_path):
    one = calls(tmp_path / "one.vcf", A)
    two = calls(tmp_path / "two.vcf", B)
    with pytest.warns(UserWarning, match="left unpaired"):
        assert len(pair_breakends(one.union(two))) == 2

    one = calls(tmp_path / "one.vcf", A, B)
    two = calls(tmp_path / "two.vcf", A.replace("100", "101").replace("200", "210"),
                B.replace("100", "101").replace("200", "210"))
    union = pair_breakends(one.union(two))
    assert {(v.start, v.mate_start) for v in union} == {(100, 200), (101, 210)}
    for path, records in union.source_to_metadata_dict.items():
        event, = records
        assert event.start == (100 if str(path).endswith("one.vcf") else 101)
        assert records[event]["id"] == "A"


@pytest.mark.parametrize("remote", [
    B.replace("]1:100]C", "C]1:100]"),
    B.replace("1:100", "3:100"),
    B.replace("1:100", "1:106") + ";CIEND=-5,5",
])
def test_reciprocal_ids_require_compatible_adjacencies(tmp_path, remote):
    vc = calls(tmp_path / "bad.vcf", A, remote)
    with pytest.warns(UserWarning, match="incompatible"):
        assert len(pair_breakends(vc)) == 2


def test_partners_across_an_original_cut_are_not_mates(tmp_path):
    vc = calls(tmp_path / "cut.vcf",
               "1 100 p A A[2:200[ . PASS SVTYPE=BND;PARID=q",
               "1 101 q C ]2:199]C . PASS SVTYPE=BND;PARID=p")
    assert vc[0].info["parid"] == "q" and vc[0].info["mateid"] is None
    with pytest.warns(UserWarning, match="incompatible"):
        assert len(pair_breakends(vc)) == 2
    joined, = pair_breakends(calls(tmp_path / "both.vcf", A + ";PARID=X", B + ";PARID=Y"))
    assert [v.info["parid"] for v in joined.source_variants] == ["X", "Y"]


@pytest.mark.parametrize("name", ["A", "Z"])
def test_second_breakpoint_remains_imprecise(tmp_path, name):
    vc = calls(tmp_path / "ci.vcf", A.replace(" A A ", f" {name} A "),
               B.replace("MATEID=A", f"MATEID={name}") + ";CIPOS=-5,5")
    paired = pair_breakends(vc)
    joined, = paired
    info = paired.metadata[joined]["info"]
    assert info["CIEND" if name == "A" else "CIPOS"] == [-5, 5]
    assert ("CIPOS" if name == "A" else "CIEND") not in info
    assert joined.imprecise and not allele_junctions(joined)
    assert (joined.ci_start, joined.ci_end) == (
        (None, (-5, 5)) if name == "A" else ((-5, 5), None))
    assert allele_key(joined) != allele_key(pair_breakends(calls(tmp_path / "exact.vcf", A, B))[0])


def test_vcf_45_microhomology_with_offset_mate_anchors(tmp_path):
    # VCF 4.5, breakends with sequence homology at their breakpoints.
    vc = calls(tmp_path / "homology.vcf",
               "2 321681 bnd_V T T]13:123462] 6 PASS MATEID=bnd_U;CIPOS=0,6",
               "13 123456 bnd_U A A]2:321687] 6 PASS MATEID=bnd_V;CIPOS=0,6")
    event, = pair_breakends(vc)
    assert (event.start, event.mate_start) == (123456, 321687)
    assert (event.ci_start, event.ci_end) == ((0, 6), (-6, 0))
    assert not allele_junctions(event)


def test_confidence_follows_typed_span_when_high_id_sorts_first(tmp_path):
    event, = pair_breakends(calls(
        tmp_path / "del.vcf",
        "1 100 z A A[1:200[ . PASS SVTYPE=DEL;MATEID=a;CIPOS=-3,4",
        "1 200 a C ]1:100]C . PASS SVTYPE=DEL;MATEID=z;CIPOS=-1,1;CIEND=-5,2"))
    assert (event.sv_type, event.start, event.end) == ("DEL", 100, 199)
    assert (event.ci_start, event.ci_end) == ((-5, 4), (-1, 1))


@pytest.mark.parametrize("mate_insert, expected", [("AC", "AC"), ("TA", None)])
def test_archive_preserves_both_gene_loci_and_insert_evidence(tmp_path, mate_insert, expected):
    vc = calls(tmp_path / "genes.vcf",
               "7 117531100 A T TAC[17:7674220[ . PASS SVTYPE=BND;MATEID=B",
               f"17 7674220 B C ]7:117531100]{mate_insert}C . PASS SVTYPE=BND;MATEID=A")
    paired = pair_breakends(vc)
    event, = VariantCollection.from_json(paired.to_json())
    assert event.source_variants == paired[0].source_variants
    assert set(event.source_variants) == set(vc)
    assert event.includes_mate_locus and not any(v.includes_mate_locus for v in event.source_variants)
    for call in (paired[0], event):
        assert {"CFTR", "TP53"} <= set(call.gene_names)
        assert set(call.gene_names) == {gene.name for gene in call.genes}
        assert set(call.gene_ids) == {gene.id for gene in call.genes}
    assert "TP53" not in event.source_variants[0].gene_names
    assert {t.id for t in paired[0].transcripts} == {t.id for t in event.transcripts}
    assert allele_junctions(event) == allele_junctions(paired[0])
    assert allele_junctions(event)[0].inserted_sequence == expected
    if expected is None:
        assert allele_key(event) != allele_key(event.source_variants[0])


def test_exact_overlap_across_reversed_traversals(tmp_path):
    a = A.replace("A[", "AAC[")
    b = B.replace("]C ", "]ACC ")
    normal = pair_breakends(calls(tmp_path / "normal.vcf", a, b))
    tumor = pair_breakends(calls(tmp_path / "tumor.vcf", a.replace(" A A ", " Z A "),
                                 b.replace("MATEID=A", "MATEID=Z")))
    left, right = normal[0], tumor[0]
    assert left != right
    assert [allele_junctions(v)[0].inserted_sequence for v in (left, right)] == ["AC", "GT"]
    assert allele_key(left) == allele_key(right)
    assert detect_germline_overlap(right, [left])
    assert not detect_germline_overlap(right, calls(tmp_path / "simple.vcf", A, B))
    context = GermlineContext.from_variants(normal)
    with pytest.raises(ValueError, match="exact somatic/germline overlap"):
        context.resolve_overlaps(tumor, "error")
    with pytest.warns(UserWarning, match="Dropping 1"):
        assert len(context.resolve_overlaps(tumor, "drop").variants) == 0


@pytest.mark.parametrize("remote,first,second,product", [
    ("GATC", "C[2:2[", "A[2:3[", "CAT"),
    ("GGT", "C]2:3]", "A]2:2]", "CAC"),
    ("GGT", "[2:3[C", "[2:2[A", "TGT"),
    ("GGC", "]2:2]C", "]2:3]A", "TGC"),
])
def test_shifted_junctions_compare_oriented_reference_arms(remote, first, second, product):
    from varcode import Genome, compare_junction_sequences, parse_symbolic_alt

    genome = Genome(81, fasta={"1": "GCAT", "2": remote}, verify=False)
    x = parse_symbolic_alt("1", 2, "C", first, genome=genome)
    y = parse_symbolic_alt("1", 3, "A", second, genome=genome)
    assert allele_key(x) != allele_key(y)
    assert compare_junction_sequences(x, y, max_shift_bp=0).status == "unresolved"
    for a, b in ((x, y), (y, x)):
        result = compare_junction_sequences(a, b, max_shift_bp=1)
        assert result.status == "equivalent"
        assert result.left_sequence == result.right_sequence == product


def test_junction_comparison_distinguishes_mismatch_from_missing_evidence():
    from varcode import compare_junction_sequences, parse_symbolic_alt

    def compare(x, y, dna):
        return compare_junction_sequences(
            x, y, max_shift_bp=2, sequence_provider=lambda c, i, j: dna[c][i-1:j])

    x = parse_symbolic_alt("1", 2, "C", "C[2:2[", genome=81)
    y = parse_symbolic_alt("2", 3, "T", "]1:3]T", genome=81)
    dna = {"1": "GCAT", "2": "GATC"}
    assert compare(x, y, dna).status == "equivalent"
    result = compare(x, y, {**dna, "2": "GGTC"})
    assert result.status == "different"
    assert (result.left_sequence, result.right_sequence) == ("CGT", "CAT")
    inserted = parse_symbolic_alt("1", 2, "C", "CAT[2:2[", genome=81)
    assert compare(x, inserted, dna).right_sequence == "CATA"
    for bad in ({"1": ""}, {"1": "GTTT"}, {"1": "GCNT"}, {"2": "GACC"}):
        assert compare(x, y, {**dna, **bad}).status == "unresolved"
    for other in (
        parse_symbolic_alt("1", 2, "C", "C[2:2[", {"CIPOS": (-1, 2)}, genome=81),
        parse_symbolic_alt("1", 2, "C", "C[2:2[", genome=75),
        parse_symbolic_alt("1", 2, "C", "C]2:2]", genome=81),
        parse_symbolic_alt("1", 2, "C", "<TRA>", {"CHR2": "2", "END": 2, "CT": "3to5"}, genome=81),
        parse_symbolic_alt("1", 2, "C", "CN[2:2[", genome=81),
    ):
        assert allele_key(x) != allele_key(other)
        assert compare(x, other, dna).status == "unresolved"
    with pytest.raises(ValueError, match="max_shift_bp"):
        compare_junction_sequences(x, y, max_shift_bp=-1)


def test_manual_pair_can_reuse_one_of_its_own_halves(tmp_path):
    one, two = calls(tmp_path / "manual.vcf", A, B)
    one.source_variants = (one, two)
    restored, = VariantCollection.from_json(VariantCollection([one]).to_json())
    assert restored.includes_mate_locus
    assert restored.source_variants == (one, two)
    assert not any(v.source_variants for v in restored.source_variants)
    assert allele_junctions(restored) == allele_junctions(one)


@pytest.mark.parametrize("reverse", [False, True])
def test_drop_preserves_discordant_mate_and_its_metadata(tmp_path, reverse):
    exact, = pair_breakends(calls(tmp_path / "clean.vcf", A, B))
    discordant, = pair_breakends(calls(tmp_path / "conflict.vcf", A, B.replace("]C", "]TC")))
    other, = pair_breakends(calls(tmp_path / "other.vcf", A, B.replace("]C", "]GC")))
    assert exact == discordant  # The same primary record.
    assert len({allele_key(v) for v in (exact, discordant, other)}) == 3
    from varcode.variant_collection import RecordMetadataDict
    pairs = [(exact, {"id": "exact"}), (discordant, {"id": "discordant"})]
    if reverse:
        pairs.reverse()
    normal = VariantCollection([v for v, _ in pairs], distinct=False,
                               source_to_metadata_dict={"combined": RecordMetadataDict(pairs)})
    with pytest.warns(UserWarning, match="Dropping 1"):
        kept = GermlineContext.from_variants(normal).resolve_overlaps([exact], "drop").variants
    assert len(kept) == 1 and kept[0] is discordant
    assert kept.metadata.all_metadata() == [{"id": "discordant"}]
    assert len(normal.metadata.all_metadata()) == 2


@pytest.mark.parametrize("kind,low,high", [
    ("DEL", "A[1:104[", "]1:100]C"),
    ("DUP", "]1:104]A", "C[1:100["),
    ("INV", "A]1:104]", "C]1:100]"),
    ("DEL", "ATG[1:104[", "]1:100]TGC"),
])
def test_typed_pairs_match_when_the_opposite_record_sorts_first(tmp_path, kind, low, high):
    from varcode import Variant, compare_variant_sequences, parse_symbolic_alt

    def pair(name):
        event, = pair_breakends(calls(
            tmp_path / f"{name}.vcf",
            f"1 100 {name} A {low} . PASS SVTYPE={kind};MATEID=B",
            f"1 104 B C {high} . PASS SVTYPE={kind};MATEID={name}"))
        return event
    first, second = pair("A"), pair("Z")
    assert first.sv_type == second.sv_type == kind
    assert first != second
    assert detect_germline_overlap(first, [second])
    with pytest.warns(UserWarning, match="Dropping 1"):
        assert not GermlineContext.from_variants([first]).resolve_overlaps([second], "drop")

    symbolic = parse_symbolic_alt("1", 100, "A", f"<{kind}>", {"END": first.end}, genome=81)
    literal = Variant("1", 101, "GTA", "", genome=81)
    if kind == "DEL" and low == "A[1:104[":
        assert allele_key(first) == allele_key(symbolic) == allele_key(literal)
        for event in (first, second):
            result = compare_variant_sequences(event, literal, sequence_provider=lambda *_: "AGTAC")
            assert result.status == "equivalent" and result.left_sequence == "AC"
            mismatch = compare_variant_sequences(event, literal, sequence_provider=lambda *_: "AGTAT")
            assert mismatch.status == "unresolved" and "REF mismatch" in mismatch.reason
    else:
        # An insertion at a deletion junction changes the product.
        # A single edge cannot stand in for an entire inversion or generic DUP.
        assert allele_key(first) != allele_key(symbolic)
        assert allele_key(first) != allele_key(literal)


@pytest.mark.parametrize("alt", ["AC", "<INS>"])
def test_clone_retains_structural_edit_and_duplicate_sample_rows(tmp_path, alt):
    from varcode import StructuralVariant, local_edit

    path = tmp_path / "insertion.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\n"
        + "".join(f"chr1\t100\tx\tN\t{alt}\t.\tPASS\tSVTYPE=INS;SVLEN=2;INSSEQ=AC\tGT\t{gt}\n"
                  for gt in ("0/1", "1/1")))
    originals = load_vcf(path, genome=81, parse_structural_variants=True, distinct=False)
    clones = originals.clone_without_ucsc_data()
    assert len(clones) == 2
    for original, clone in zip(originals, clones):
        assert isinstance(clone, StructuralVariant)
        assert clone.original_contig == original.contig == "1"
        assert allele_key(clone) == allele_key(original)
        edit = local_edit(clone)
        assert (edit.start0, edit.end0, edit.alt) == (100, 100, "AC")
    assert [clones.genotype(v, "NORMAL").alleles for v in clones] == [(0, 1), (1, 1)]


def test_clone_keeps_both_breakend_records_and_confidence(tmp_path):
    pair = pair_breakends(calls(tmp_path / "pair.vcf", A + ";CIPOS=-2,2", B + ";CIPOS=-3,3"))
    copy, = pair.clone_without_ucsc_data()
    assert copy.source_variants == pair[0].source_variants
    assert (copy.ci_start, copy.ci_end) == ((-2, 2), (-3, 3))
    assert (copy.mate_contig, copy.mate_start, copy.mate_orientation) == (
        pair[0].mate_contig, pair[0].mate_start, pair[0].mate_orientation)
    assert allele_key(copy) == allele_key(pair[0])
