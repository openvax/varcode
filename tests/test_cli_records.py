"""CLI input/diagnostic regressions; synthetic VCF construction lives here."""

import pandas as pd
import pytest
from pathlib import Path

from varcode import EffectCollection, Variant, VariantCollection
from varcode.cli.effects_script import main as effects_main
from varcode.cli.genes_script import main as genes_main
from varcode.cli.variant_args import make_variants_parser, variant_collection_from_args
from varcode.effects import Failure


@pytest.fixture
def mixed_vcf(tmp_path):
    path = tmp_path / "mixed.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
        '##FILTER=<ID=REJECT,Description="Rejected">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr12\t25245350\tpass\tC\tT\t.\tPASS\t.\n"
        "chr12\t25245349\tfiltered\tC\tA,G\t.\tREJECT\t.\n"
        "chr12\t25245340\tsv\tN\t<DEL>\t.\t.\tEND=25245342\n")
    return str(path)


def test_filter_record_count_and_cli_sv_default(mixed_vcf):
    parser = make_variants_parser()
    args = ["--genome", "GRCh38", "--vcf", mixed_vcf]
    with pytest.warns(UserWarning, match=r"Skipped 1 VCF record.*--include-filtered"):
        variants = variant_collection_from_args(parser.parse_args(args))
    assert len(variants) == 2
    assert sum(getattr(v, "is_structural", False) for v in variants) == 1
    variants = variant_collection_from_args(parser.parse_args(args + ["--include-filtered"]))
    assert len(variants) == 4
    assert {v.contig for v in variants} == {"12"}


def test_genome_argument_can_choose_an_ensembl_release(mixed_vcf):
    parser = make_variants_parser()
    args = ["--genome", "GRCh38:93", "--vcf", mixed_vcf, "--variant", "chr7", "140753336", "A", "T"]
    with pytest.warns(UserWarning, match="Skipped 1 VCF record"):
        variants = variant_collection_from_args(parser.parse_args(args))
    assert {v.genome.release for v in variants} == {93}


@pytest.mark.parametrize("alias", ["direct", "relative", "symlink", "hardlink"])
def test_genes_protects_input_vcf(tmp_path, monkeypatch, capsys, alias):
    monkeypatch.chdir(tmp_path)
    source = tmp_path / "input.vcf"
    original = b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    source.write_bytes(original)
    output = tmp_path / "genes.csv"
    if alias == "direct":
        output = source
    elif alias == "relative":
        output = Path(source.name)
    elif alias == "symlink":
        output.symlink_to(source)
    else:
        output.hardlink_to(source)

    with pytest.raises(SystemExit) as error:
        genes_main(["--genome", "GRCh38", "--vcf", str(source), "--output-csv", str(output)])
    assert error.value.code == 1
    assert "--output-csv requires a separate path" in capsys.readouterr().err
    assert source.read_bytes() == original


def test_genes_protects_json_input_and_allows_separate_csv(tmp_path, capsys):
    source = tmp_path / "variants.json"
    original = VariantCollection([]).to_json().encode()
    source.write_bytes(original)
    args = ["--json-variants", str(source)]
    with pytest.raises(SystemExit) as error:
        genes_main([*args, "-o", str(source)])
    assert error.value.code == 1
    assert "separate path" in capsys.readouterr().err
    output = tmp_path / "genes.csv"
    genes_main([*args, "--output", str(output)])
    assert "gene_id" in pd.read_csv(output).columns
    assert source.read_bytes() == original


@pytest.mark.parametrize("main", [effects_main, genes_main])
def test_all_esvee_structural_records_reach_output(main, tmp_path):
    output = tmp_path / "sv.csv"
    main(["--genome", "GRCh38", "--vcf", str(Path(__file__).parent / "data/osteosarc_esvee_somatic.vcf"),
          "--output-csv", str(output)])
    table = pd.read_csv(output)
    assert len(table[["sv_type", "start", "end", "mate_contig", "mate_start"]].drop_duplicates()) == 8


@pytest.mark.parametrize("main", [effects_main, genes_main])
def test_skip_errors_retains_bad_contig_and_valid_chr_variant(main, tmp_path):
    output = tmp_path / "result.csv"
    args = ["--genome", "GRCh38", "--variant", "chr12", "25245350", "C", "T",
            "--variant", "99", "150", "A", "T", "--output-csv", str(output)]
    with pytest.warns(UserWarning, match="contigs absent"):
        main(args)
    if main is effects_main:
        args += ["--only-coding", "--one-per-variant"]
    with pytest.warns(UserWarning, match="contigs absent"):
        main(args + ["--skip-errors"])
    table = pd.read_csv(output)
    status = "effect_type" if main is effects_main else "annotation_status"
    failed = table[table[status] == "Failure"]
    assert len(failed) == 1
    assert "Invalid contig" in failed.iloc[0].annotation_error
    assert "KRAS" in set(table.gene_name)
    if main is effects_main:
        assert "p.G12D" in set(table.effect)


def test_reference_mismatch_keeps_failures_with_coding_and_priority_filters(tmp_path):
    output = tmp_path / "mismatch.csv"
    effects_main([
        "--genome", "GRCh38", "--variant", "chr12", "25245350", "A", "T",
        "--only-coding", "--one-per-variant", "--skip-errors", "--output-csv", str(output)])
    table = pd.read_csv(output)
    failures = table[table.effect_type == "Failure"]
    assert len(failures) > 1  # keep each transcript's error, not just one
    assert failures.annotation_error.notna().all()
    assert failures.annotation_error.str.contains("variant ref='A'", regex=False).all()
    assert failures.annotation_error.str.contains("reference genome has 'C'", regex=False).all()


def test_reference_mismatch_cli_reports_genomic_bases_and_skip_option(capsys):
    with pytest.raises(SystemExit) as caught:
        effects_main(["--genome", "GRCh38:81", "--variant", "12", "25245350", "G", "T"])
    assert caught.value.code == 1
    error = capsys.readouterr().err
    assert len(error.splitlines()) == 1
    assert "12:25245350" in error
    assert "variant ref='G'" in error
    assert "reference genome has 'C'" in error
    assert "--skip-errors" in error
    assert "raise_on_error" not in error


def test_transcript_free_failure_json_round_trip():
    variant = Variant("99", 150, "A", "T", genome=81)
    effects = EffectCollection([Failure(variant, error="unknown contig")])
    restored = EffectCollection.from_json(effects.to_json())
    assert restored[0].variant == variant
    assert restored[0].transcript is None
    assert restored[0].error == "unknown contig"


@pytest.mark.parametrize("main", [effects_main, genes_main])
def test_strelka_cli_keeps_unplaced_and_unannotatable_records(main, tmp_path):
    output = tmp_path / "strelka.csv"
    with pytest.warns(UserWarning, match="GL000226.1"):
        main(["--genome", "GRCh37:75", "--vcf", str(Path(__file__).parent / "data/strelka-example.vcf"),
              "--output-csv", str(output)])
    table = pd.read_csv(output)
    assert len(table[["contig", "start", "ref", "alt"]].drop_duplicates()) == 20
    assert {"GL000216.1", "GL000226.1"} <= set(table["contig"])
    missing = table[table["contig"] == "GL000226.1"]
    assert len(missing) == 1
    assert "Invalid contig" in missing.iloc[0].annotation_error
