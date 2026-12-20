"""Assembly, orientation and record provenance in allele liftover."""

import pytest
from orfdata.liftover import ChainFile

from varcode import Genome, StructuralVariant, Variant, VariantCollection, load_vcf


@pytest.fixture
def chain(tmp_path):
    # Source 1..6 maps to 3..8, 11..16 maps to 15..10, 19..20 maps twice.
    path = tmp_path / "test.chain"
    path.write_text(
        "chain 100 chr1 20 + 0 6 chr1 20 + 2 8 1\n6\n\n"
        "chain 100 chr1 20 + 10 16 chr1 20 - 5 11 2\n6\n\n"
        "chain 100 chr1 20 + 18 20 chr1 20 + 16 18 3\n2\n\n"
        "chain 100 chr1 20 + 18 20 chr1 20 + 18 20 4\n2\n")
    return ChainFile(path, source_build="GRCh37", target_build="GRCh38")


@pytest.fixture(scope="module")
def genomes():
    return (Genome(75, fasta={"1": "AACCGGTTTTAACCGGTTAA"}),
            Genome(93, fasta={"chr1": "TTAACCGGTCCGGTTTAAAA"}))


def test_alias_only_requires_no_chain_and_validates_reference(genomes, chain):
    source, target = genomes
    v = Variant("chr1", 3, "C", "T", genome="hg19")
    identity = v.liftover(source)
    assert identity.status == "identity"
    assert identity.resource is None
    assert identity.original.original_contig == "chr1"
    assert identity.variant == Variant("1", 3, "C", "T", genome=source)
    with pytest.raises(ValueError, match="same assembly"):
        v.liftover(source, chain=chain)
    with pytest.raises(ValueError, match="GRCh37 to GRCh38"):
        v.liftover(target)
    with pytest.raises(ValueError, match="GRCh38 to GRCh37"):
        Variant("1", 3, "A", "T", genome=target).liftover(source, chain=chain)


@pytest.mark.parametrize("start,ref,alt,pos,new_ref,new_alt", [
    (3, "C", "G", 5, "C", "G"),
    (2, "ACC", "A", 5, "CC", ""),
    (3, "C", "CTG", 5, "", "TG"),
    (11, "AA", "CT", 14, "TT", "AG"),
    (12, "AC", "", 13, "GT", ""),
    (12, "", "AC", 13, "", "GT"),
])
def test_full_placement_and_reverse_cut(genomes, chain, start, ref, alt, pos, new_ref, new_alt):
    source, target = genomes
    original = Variant("1", start, ref, alt, genome=source)
    result = original.liftover(target, chain=chain)
    assert result.status == "mapped"
    assert result.original is original
    assert result.resource.chain == "test.chain" and len(result.resource.sha256) == 64
    assert result.placements[0][1] == ("-" if start >= 11 else "+")
    assert result.variant == Variant("1", pos, new_ref, new_alt, genome=target)


def test_failures_are_retained(genomes, chain):
    source, target = genomes
    calls = VariantCollection([
        Variant("1", 6, "", "G", genome=source),
        Variant("1", 7, "T", "A", genome=source),
        Variant("1", 19, "A", "G", genome=source),
        Variant("1", 3, "G", "A", genome=source),
        StructuralVariant("1", 3, "DEL", end=5, genome=source),
        StructuralVariant("1", 4, "BND", mate_contig="2", mate_start=5, genome=source),
    ], sort_key=None)
    batch = calls.liftover(target, chain=chain)
    assert [r.status for r in batch.results] == [
        "partial", "unmapped", "ambiguous", "reference_mismatch", "unsupported", "unsupported"]
    assert all(r.reason and r.variant is None for r in batch.results)
    assert not batch.mapped
    assert len(batch.results[2].placements) == 2
    assert not VariantCollection([]).liftover(target, chain=chain).results
    unavailable = Genome(93, fasta={"1": "N" * 20})
    valid = Variant("1", 3, "C", "T", genome=source)
    assert valid.liftover(unavailable, chain=chain).status == "reference_unavailable"
    wrong = Genome(93, fasta={"1": "A" * 20})
    assert valid.liftover(wrong, chain=chain).status == "reference_mismatch"


def test_same_contig_hit_does_not_hide_a_second_placement(tmp_path, genomes):
    path = tmp_path / "two.chain"
    path.write_text(
        "chain 10 1 20 + 0 6 1 20 + 0 6 1\n6\n\n"
        "chain 10 1 20 + 0 6 2 20 + 0 6 2\n6\n")
    chain = ChainFile(path, source_build="GRCh37", target_build="GRCh38")
    source, target = genomes
    result = Variant("1", 3, "C", "T", genome=source).liftover(target, chain=chain)
    assert result.status == "ambiguous"
    assert result.placements == (("1", "+", 3, 3), ("2", "+", 3, 3))


def test_duplicate_source_rows_survive_mapping(tmp_path, genomes, chain):
    source, target = genomes
    path = tmp_path / "calls.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "1\t3\ta\tC\tG\t.\tPASS\t.\tGT\t0/1\n"
        "1\t3\tb\tC\tG\t.\tPASS\t.\tGT\t1/1\n"
        "1\t7\tc\tT\tA\t.\tPASS\t.\tGT\t1/1\n")
    calls = load_vcf(path, genome=source, distinct=False)
    result = calls.liftover(target, chain=chain)
    assert result.original is calls and len(result.results) == 3
    mapped = result.mapped
    assert len(mapped) == 2 and mapped[0] == mapped[1]
    assert [mapped.genotype(v, "S").alleles for v in mapped] == [(0, 1), (1, 1)]
    assert result.results[-1].status == "unmapped"


def test_liftover_cli_includes_failures_and_chain(tmp_path, chain, capsys):
    import csv
    from varcode.cli.main import main

    for name, sequence in (("source", "AACCGGTTTTAACCGGTTAA"), ("target", "TTAACCGGTCCGGTTTAAAA")):
        (tmp_path / name).write_text(">1\n" + sequence + "\n")
    vcf = tmp_path / "calls.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t3\ta\tC\tG\t.\tPASS\t.\n"
        "1\t7\tb\tT\tA\t.\tPASS\t.\n"
        "1\t8\tc\tT\t*\t.\tPASS\t.\n")
    assert main(["liftover", "--source", "75", "--target", "93",
                 "--source-fasta", str(tmp_path / "source"),
                 "--target-fasta", str(tmp_path / "target"),
                 "--vcf", str(vcf), "--chain", str(tmp_path / "test.chain")]) == 0
    rows = list(csv.DictReader(capsys.readouterr().out.splitlines(), delimiter="\t"))
    assert [row["status"] for row in rows] == ["mapped", "unmapped", "unsupported"]
    assert rows[0]["sha256"] == chain.liftover.sha256 and rows[0]["target_pos"] == "5"
