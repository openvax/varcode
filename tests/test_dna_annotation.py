"""Exercise the downstream parser and Varcode CLI on identical DNA inputs."""

from pathlib import Path

import pandas as pd
from pyensembl import cached_release
import pytest

from varcode import DNAAnnotation, VCFPhaseResolver, annotate_variants, effect_from_json
from varcode.cli import add_annotation_args, annotation_kwargs_from_args, make_variants_parser, variant_collection_from_args
from varcode.cli.effects_script import main
from varcode.effects import Failure


def effect_key(effect):
    return (str(effect.variant), effect.transcript_id, type(effect).__name__, effect.short_description,
            getattr(effect, "error", None), getattr(effect.orf, "orf_id", None),
            tuple((c.source, c.mechanisms, c.probability) for c in effect.candidates))


def compare_exports(tmp_path, options):
    parser = add_annotation_args(make_variants_parser(include_germline=True))
    args = parser.parse_args(options)
    calls = variant_collection_from_args(args)
    resolved = annotation_kwargs_from_args(args, calls)
    baseline = annotate_variants(calls, **resolved)
    archive = tmp_path / "all.json"
    summary = tmp_path / "selected.csv"
    main([*options, "--one-per-variant", "-o", str(summary), "--output-effects-json", str(archive)])
    result = DNAAnnotation.from_json(archive.read_bytes())
    assert result.settings == baseline.settings
    assert sorted(map(effect_key, result.effects), key=repr) == sorted(map(effect_key, baseline.effects), key=repr)
    rows = pd.read_csv(summary)
    assert list(rows.effect_type) == [type(e).__name__ for e in baseline.select(one_per_variant=True)]
    return result


def test_dna_archive_before_selection(tmp_path):
    data = compare_exports(tmp_path, ["--genome", "GRCh38:81", "--variant", "7", "117531100", "T", "A"])
    assert len(data.effects) > 1
    assert len(data.select(one_per_variant=True)) == 1
    ref, = data.settings["references"]
    assert (ref["reference_name"], ref["annotation_version"]) == ("GRCh38", "81")
    assert ref["extra_orfs"]["status"] == "disabled"
    frame = data.effects.to_dataframe(include_archive=True)
    assert [effect_key(effect_from_json(s)) for s in frame.effect_json] == list(map(effect_key, data.effects))


def test_dna_failures_survive_export_and_coding_selection(tmp_path):
    data = compare_exports(tmp_path, ["--genome", "GRCh38:81", "--skip-errors",
                                     "--variant", "7", "117531100", "G", "A",
                                     "--variant", "99", "1", "A", "G"])
    failed = [e for e in data.select(only_coding=True, one_per_variant=True) if isinstance(e, Failure)]
    assert {e.variant.contig for e in failed if e.error} == {"7", "99"}
    assert data.settings["raise_on_error"] is False


def test_phase_refined_archive_is_separate(tmp_path):
    vcf = tmp_path / "phase.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tT\n"
        "7\t117531100\t.\tT\tA\t.\tPASS\t.\tGT:PS\t0|1:2\n"
        "7\t117534280\t.\tT\tG\t.\tPASS\t.\tGT:PS\t0|1:2\n")
    options = ["--genome", "GRCh38:81", "--vcf", str(vcf)]
    baseline = compare_exports(tmp_path, options)
    args = add_annotation_args(make_variants_parser()).parse_args(options)
    calls = variant_collection_from_args(args)
    original = annotate_variants(calls, phase_resolver=VCFPhaseResolver(calls, "T"), stage="phase_refined")
    phased = DNAAnnotation.from_json(original.to_json())
    assert baseline.settings["stage"] == "input"
    assert phased.settings["stage"] == "phase_refined"
    assert phased.settings["phase"]["source"] == "vcf_ps"
    assert any(len(e.variants) == 2 for e in phased.effects)
    assert list(map(effect_key, original.effects)) == list(map(effect_key, phased.effects))
    with pytest.raises(ValueError, match="separate path"):
        annotation_kwargs_from_args(add_annotation_args(make_variants_parser()).parse_args(
            [*options, "--output-effects-json", str(vcf)]), calls)


def test_extra_orf_archive(tmp_path):
    data = compare_exports(tmp_path, ["--genome", "GRCh38:95", "--variant", "7", "66205486", "C", "G",
                                     "--extra-orfs", "ms"])
    scope = data.settings["references"][0]["extra_orfs"]
    assert scope["status"] == "assessed" and scope["catalog"]["source"]
    assert scope["evidence"] != "all"
    assert any(a.orf_id == "c7riboseqorf56" for a in data.effects.orf_annotations)


def test_b16_and_dynll2_on_original_annotation_releases(tmp_path):
    # These two releases are optional for the standard CI reference panel.
    if not all(g.required_local_files_exist() for g in (cached_release(102, species="mouse"), cached_release(87))):
        pytest.skip("Requires GRCm38:102 and GRCh38:87")
    b16 = Path(__file__).parent / "data" / "documentation" / "b16.vcf"
    mouse = compare_exports(tmp_path, ["--genome", "GRCm38:102", "--vcf", str(b16)])
    assert len(mouse.effects) == 18
    assert len(mouse.select(one_per_variant=True)) == 5
    args = ["--genome", "GRCh38:87", "--variant", "17", "58089866", "G", "A"]
    assert len(compare_exports(tmp_path, args).effects) == 1
    data = compare_exports(tmp_path, [*args, "--extra-orfs", "all"])
    assert {"c17norep133", "c17riboseqorf123"} <= {a.orf_id for a in data.effects.orf_annotations}


@pytest.mark.parametrize(("names", "requested", "expected"), [
    (["NORMAL"], None, "NORMAL"),
    (["T", "NORMAL"], "NORMAL", "NORMAL"),
    (["T", "NORMAL"], None, None),
    ([], None, None),
])
def test_archive_records_effective_germline_sample(tmp_path, names, requested, expected):
    from varcode import GermlineContext, VariantCollection, load_vcf

    path = tmp_path / "normal.vcf"
    columns = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
    row = ["1", "10", ".", "A", "C", ".", "PASS", "."]
    if names:
        columns.extend(["FORMAT", *names])
        row.extend(["GT", *(["0/1"] * len(names))])
    path.write_text("##fileformat=VCFv4.2\n" + "\t".join(columns) + "\n" + "\t".join(row) + "\n")
    context = GermlineContext.from_variants(
        load_vcf(str(path), genome=81), metadata={"sample": requested})
    result = annotate_variants(VariantCollection([]), germline=context)
    restored = DNAAnnotation.from_json(result.to_json())
    assert restored.settings["germline"]["sample"] == expected


@pytest.mark.parametrize("alias", ["direct", "symlink", "hardlink", "distinct"])
def test_archive_protects_separate_phasing_vcf(tmp_path, monkeypatch, alias):
    from varcode import VariantCollection, load_vcf

    path = tmp_path / "phase.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tT\n"
        "1\t10\t.\tA\tC\t.\tPASS\t.\tGT:PS\t1|0:10\n"
        "1\t12\t.\tA\tG\t.\tPASS\t.\tGT:PS\t0|1:10\n")
    original = path.read_bytes()
    monkeypatch.chdir(tmp_path)
    phasing = load_vcf(path.name, genome=81)
    resolver = VCFPhaseResolver(phasing, sample="T")
    assert resolver.in_cis(*phasing) is False
    monkeypatch.chdir(tmp_path.parent)
    output = tmp_path / "archive.json"
    if alias == "symlink":
        output.symlink_to(path)
    elif alias == "hardlink":
        output.hardlink_to(path)
    elif alias == "direct":
        output = path

    calls = VariantCollection([])
    if alias == "distinct":
        annotate_variants(calls, phase_resolver=resolver, output_effects_json=output)
        phase = DNAAnnotation.from_json(output.read_bytes()).settings["phase"]
        assert phase["sources"] == [str(path)]
        assert phase["sample"] == "T"
    else:
        with pytest.raises(ValueError, match="separate path"):
            annotate_variants(calls, phase_resolver=resolver, output_effects_json=output)
    assert path.read_bytes() == original


@pytest.mark.parametrize("alias", ["direct", "hardlink", "symlink"])
@pytest.mark.parametrize("source", ["somatic", "normal", "fasta"])
def test_archive_writer_protects_all_known_sources(tmp_path, source, alias):
    from varcode import Genome, GermlineContext, Variant, VariantCollection, load_vcf

    path = tmp_path / "input"
    calls = VariantCollection([])
    germline = None
    if source == "fasta":
        path.write_text(">1\nACTG\n")
        genome = Genome(81, fasta=path, verify=False)
        calls = VariantCollection([Variant("1", 2, "C", "A", genome)])
    else:
        path.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                        "7\t117531100\t.\tT\tA\t.\tPASS\t.\n")
        if source == "somatic":
            calls = load_vcf(str(path), genome=81)
        else:
            germline = GermlineContext.from_germline_vcf(path, genome=81)
    output = tmp_path / "results.json"
    if alias == "direct":
        output = path
    elif alias == "symlink":
        output.symlink_to(path)
    else:
        output.hardlink_to(path)
    original = path.read_bytes()
    try:
        with pytest.raises(ValueError, match="separate path"):
            annotate_variants(calls, germline=germline, output_effects_json=output)
        assert output.read_bytes() == path.read_bytes() == original
    finally:
        if source == "fasta":
            genome.close()


@pytest.mark.parametrize("alias", ["direct", "hardlink", "symlink"])
def test_archive_protects_relative_fasta_after_chdir(tmp_path, monkeypatch, alias):
    from varcode import Genome, Variant, VariantCollection

    monkeypatch.chdir(tmp_path)
    path = tmp_path / "input.fa"
    path.write_text(">1\nACGT\n")
    genome = Genome(81, fasta=path.name, verify=False)
    calls = VariantCollection([Variant("1", 2, "C", "A", genome)])
    work = tmp_path / "other"
    work.mkdir()
    monkeypatch.chdir(work)
    other = work / path.name
    other.write_text(">1\nGGGG\n")
    before = path.read_bytes(), other.read_bytes()
    output = work / "archive.json"
    if alias == "direct":
        output = path
    elif alias == "symlink":
        output.symlink_to(path)
    else:
        output.hardlink_to(path)
    try:
        with pytest.raises(ValueError, match="separate path"):
            annotate_variants(calls, output_effects_json=output)
        assert (path.read_bytes(), other.read_bytes()) == before
    finally:
        genome.close()


def test_archive_writer_allows_independent_destination(tmp_path):
    import gzip
    from varcode import VariantCollection

    dest = tmp_path / "out.json"
    result = annotate_variants(VariantCollection([]), output_effects_json=dest)
    assert DNAAnnotation.from_json(dest.read_bytes()).settings == result.settings

    # Regression for #995: create missing parents and gzip-compress .json.gz outputs.
    gz_dest = tmp_path / "nested" / "dir" / "out.json.gz"
    gz_result = annotate_variants(VariantCollection([]), output_effects_json=gz_dest)
    raw = gz_dest.read_bytes()
    assert raw[:2] == b"\x1f\x8b"
    assert DNAAnnotation.from_json(gzip.decompress(raw)).settings == gz_result.settings


def test_validate_annotation_outputs_expands_tilde(tmp_path, monkeypatch):
    """Regression for #995: tilde output paths must not bypass input-overwrite validation."""
    from varcode import VariantCollection
    from varcode.annotation import validate_annotation_outputs

    monkeypatch.setenv("HOME", str(tmp_path))
    source = tmp_path / "input.vcf"
    source.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    with pytest.raises(ValueError, match="separate path"):
        validate_annotation_outputs(
            VariantCollection([]),
            {"output_effects_json": "~/input.vcf"},
            inputs=(source,),
        )


def test_cli_rejects_hard_link_between_output_files(tmp_path, capsys):
    first, second = tmp_path / "out.csv", tmp_path / "out.json"
    first.write_text("previous results")
    second.hardlink_to(first)
    with pytest.raises(SystemExit):
        main(["--genome", "GRCh38:81", "--variant", "7", "117531100", "T", "A",
              "-o", str(first), "--output-effects-json", str(second)])
    assert "separate path" in capsys.readouterr().err
    assert first.read_text() == second.read_text() == "previous results"


@pytest.mark.parametrize("normal", [True, False])
@pytest.mark.parametrize("alias", ["direct", "symlink", "hardlink"])
def test_archive_protects_relative_input_after_chdir(tmp_path, monkeypatch, normal, alias):
    from varcode import GermlineContext, VariantCollection, load_vcf

    source = tmp_path / "input.vcf"
    source.write_text(
        "##fileformat=VCFv4.3\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\n"
        "7\t117531101\tx\tT\tC\t.\tPASS\t.\tGT\t0/0\n")
    original = source.read_bytes()
    monkeypatch.chdir(tmp_path)
    if normal:
        baseline = GermlineContext.from_germline_vcf(source.name, genome=81)
        assert len(baseline) == 0
        variants = VariantCollection([])
    else:
        baseline = None
        variants = load_vcf(source.name, genome=81)
    work = tmp_path / "work"
    work.mkdir()
    monkeypatch.chdir(work)
    destination = work / "archive.json"
    if alias == "direct":
        destination = source
    elif alias == "symlink":
        destination.symlink_to(source)
    else:
        destination.hardlink_to(source)
    with pytest.raises(ValueError, match="separate path"):
        annotate_variants(variants, germline=baseline, output_effects_json=destination)
    assert source.read_bytes() == original
