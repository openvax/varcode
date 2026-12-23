"""A consumer and varcode effects must see the same unfiltered DNA consequences."""

from argparse import ArgumentParser
from hashlib import sha256
import json

import pandas as pd
import pytest

from varcode import EffectCollection
from varcode.cli import (
    add_effect_annotation_args,
    add_variant_args,
    effect_request_from_args,
    variant_collection_from_args,
)
from varcode.cli.effects_script import main
from varcode.effects.effect_ordering import transcript_tags


def consumer(options):
    parser = ArgumentParser()
    add_variant_args(parser, include_germline=True)
    add_effect_annotation_args(parser)
    args = parser.parse_args(options)
    return effect_request_from_args(args, variant_collection_from_args(args)).annotate()


def effect_content(effect):
    # The same transcript can also occur inside a phased path. PyEnsembl
    # writes lazy tags only if they have been read, e.g. by ranking.
    def normalize(record):
        if record.get("__class__", {}).get("__name__") == "Transcript":
            record.pop("tags", None)
        return record

    graph = json.loads(effect.to_json(), object_hook=normalize)
    return json.dumps(graph, sort_keys=True), sorted(transcript_tags(getattr(effect, "transcript", None)))


def compare_exports(tmp_path, options):
    archive = tmp_path / "all.json"
    summary = tmp_path / "selected.csv"
    main(options + ["--one-per-variant", "--output-csv", str(summary), "--output-effects-json", str(archive)])
    original = consumer(options)
    copies = EffectCollection.from_json(archive.read_bytes())
    assert (copies.annotator, copies.annotator_version) == (original.annotator, original.annotator_version)
    assert copies.annotation_settings == original.annotation_settings
    assert copies.annotation_settings["stage"] == "input_dna"
    assert sorted(map(effect_content, copies)) == sorted(map(effect_content, original))
    return copies, pd.read_csv(summary)


def test_effect_export_preserves_the_input_before_selection(tmp_path):
    # Vaxrank tests/data/b16.f10/b16.vcf on the mouse reference installed in CI.
    options = ["--genome", "GRCm38:95"]
    for row in ("4 45802539 G C", "9 82927102 G T", "11 101177505 T C",
                "13 5864876 C CG", "X 8125624 C A"):
        options.extend(["--variant", *row.split()])
    effects, summary = compare_exports(tmp_path, options)
    assert len(effects) > len(summary) == 5
    assert effects.annotation_settings["input_count"] == 5
    ref, = effects.annotation_settings["references"]
    assert ref["annotation_version"] == "95"
    assert ref["extra_orfs"]["status"] == "disabled"
    assert set(summary.effect) == {e.short_description for e in effects.top_priority_effect_per_variant().values()}


def test_effect_export_includes_reference_and_contig_failures(tmp_path):
    options = ["--genome", "GRCh38:81", "--variant", "12", "25245350", "A", "T",
               "--variant", "99", "150", "A", "T", "--skip-errors"]
    with pytest.warns(UserWarning, match="contigs absent"):
        effects, summary = compare_exports(tmp_path, options)
    assert effects.annotation_settings["raise_on_error"] is False
    assert any("Invalid contig" in str(getattr(e, "error", "")) for e in effects)
    assert any("variant ref" in str(getattr(e, "error", "")) for e in effects)
    assert sorted(summary.annotation_error.dropna()) == sorted(str(e.error) for e in effects if getattr(e, "error", None))
    table = effects.to_dataframe(include_archive=True)
    assert all(table.effect_json.str.len() > 0)


def test_effect_export_keeps_phased_paths(tmp_path):
    path = tmp_path / "phased.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tT\n"
        "7\t140753335\ta\tC\tT\t.\tPASS\t.\tGT:PS\t0|1:5\n"
        "7\t140753336\tb\tA\tT\t.\tPASS\t.\tGT:PS\t0|1:5\n"
    )
    options = ["--genome", "GRCh38:81", "--vcf", str(path)]
    effects, _ = compare_exports(tmp_path, options + ["--effect-phase-sample", "T"])
    assert effects.annotation_settings["phase_sample"] == "T"
    assert any(len(getattr(effect, "variants", ())) == 2 for effect in effects)
    assert not any(len(getattr(effect, "variants", ())) == 2 for effect in consumer(options))
    original = path.read_bytes()
    with pytest.raises(ValueError, match="separate path"):
        consumer(options + ["--output-effects-json", str(path)])
    assert path.read_bytes() == original


def test_effect_export_preserves_fasta_and_germline_settings(tmp_path):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">1\nACGT\n")
    normal = tmp_path / "normal.vcf"
    normal.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                      "1\t2\tg\tC\tT\t.\tPASS\t.\n")
    options = ["--genome", "GRCh38:81", "--variant", "1", "3", "G", "T",
               "--germline-vcf", str(normal), "--genome-fasta", str(fasta), "--germline-window-bp", "17"]
    with pytest.warns(UserWarning, match="Limiting the germline"):
        effects, _ = compare_exports(tmp_path, options)
    assert effects.annotation_settings["fasta"]["sha256"] == sha256(fasta.read_bytes()).hexdigest()
    assert effects.annotation_settings["germline"]["window_bp"] == 17


def test_dynll2_extra_orfs_require_explicit_selection(tmp_path):
    options = ["--genome", "GRCh38:81", "--variant", "17", "58089866", "G", "A"]
    canonical, _ = compare_exports(tmp_path, options)
    assert not canonical.orf_annotations
    expanded, selected = compare_exports(tmp_path, options + [
        "--extra-orfs", "all", "--extra-orf-catalog", "bundled",
    ])
    metadata = expanded.annotation_settings["references"][0]["extra_orfs"]
    assert metadata["status"] == "assessed"
    assert metadata["catalogs"] == ["bundled"] and metadata["catalog"]
    assert {(e.orf.orf_id, type(e).__name__) for e in expanded if e.orf is not None} == {
        ("c17norep133", "Substitution"), ("c17riboseqorf123", "Silent"),
    }
    assert len(selected) == 1
    with pytest.raises(ValueError, match="requires --extra-orfs"):
        consumer(options + ["--extra-orf-catalog", "bundled"])
