# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Tests for openvax/varcode#877: shared --germline-vcf CLI helpers,
VariantCollection.partition_structural_variants(), and symbolic TRA CHR2 parsing.
"""

from types import SimpleNamespace
import pandas as pd
import pytest

from varcode import Completeness, StructuralVariant, Variant, load_vcf
from varcode.cli import (
    add_germline_args,
    add_variant_args,
    collection_raise_on_error_from_args,
    germline_context_from_args,
    make_variants_parser,
    variant_collection_from_args,
)
from varcode.cli.effects_script import main as run_effects_cli


def _write_vcf(path, rows, *, reference="GRCh38", extra_headers=()):
    lines = [
        "##fileformat=VCFv4.2",
        f"##reference={reference}",
        "##contig=<ID=chr1,length=248956422>",
        "##contig=<ID=chr3,length=198295559>",
        "##contig=<ID=chr8,length=145138636>",
        "##contig=<ID=chr12,length=133275309>",
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">',
        '##INFO=<ID=CHR2,Number=1,Type=String,Description="Mate contig">',
        '##INFO=<ID=POS2,Number=1,Type=Integer,Description="Mate position">',
        '##INFO=<ID=CT,Number=1,Type=String,Description="Connection type">',
        '##INFO=<ID=MATEID,Number=.,Type=String,Description="Mate breakend ID">',
        '##ALT=<ID=DEL,Description="Deletion">',
        '##ALT=<ID=TRA,Description="Translocation">',
        *extra_headers,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        *rows,
    ]
    path.write_text("\n".join(lines) + "\n")
    return path


def test_make_variants_parser_keeps_germline_opt_in_for_downstream_compatibility():
    # Default parser must not conflict with downstream CLIs that still declare --germline-vcf.
    base = make_variants_parser()
    base.add_argument("--germline-vcf", default=None)
    parsed_base = base.parse_args(["--germline-vcf", "normal.vcf"])
    assert parsed_base.germline_vcf == "normal.vcf"

    # Opt-in include_germline=True exposes repeatable --germline-vcf cleanly.
    with_germline = make_variants_parser(include_germline=True)
    parsed = with_germline.parse_args([
        "--vcf", "somatic.vcf",
        "--germline-vcf", "normal1.vcf",
        "--germline-vcf", "normal2.vcf",
    ])
    assert parsed.germline_vcf == ["normal1.vcf", "normal2.vcf"]


def test_germline_context_from_args_combines_repeatable_vcfs_and_handles_none(tmp_path):
    parser = make_variants_parser()
    add_germline_args(parser)

    assert germline_context_from_args(parser.parse_args([])) is None

    g1 = _write_vcf(
        tmp_path / "germline1.vcf",
        ["chr12\t25398281\tg1\tC\tT\t99\tPASS\t."],
        reference="GRCh37",
    )
    g2 = _write_vcf(
        tmp_path / "germline2.vcf",
        ["chr12\t25398285\tg2\tG\tA\t99\tPASS\t."],
        reference="GRCh37",
    )
    args = parser.parse_args([
        "--genome", "GRCh37",
        "--germline-vcf", str(g1),
        "--germline-vcf", str(g2),
    ])
    ctx = germline_context_from_args(args)
    assert ctx is not None
    assert ctx.completeness == Completeness.COMPLETE
    assert ctx.reference_name == "GRCh37"
    assert len(ctx.variants) == 2
    assert ctx.metadata["source_paths"] == (str(g1), str(g2))

    # Also accepts a single string path (e.g. from legacy single-value argparse).
    single = germline_context_from_args(
        SimpleNamespace(germline_vcf=str(g1), genome="GRCh37", include_filtered=False)
    )
    assert single is not None
    assert len(single.variants) == 1


def test_germline_context_from_args_rejects_mismatched_assemblies(tmp_path):
    g37 = _write_vcf(
        tmp_path / "g37.vcf",
        ["chr12\t25398281\tg1\tC\tT\t99\tPASS\t."],
        reference="GRCh37",
    )
    g38 = _write_vcf(
        tmp_path / "g38.vcf",
        ["chr12\t25245350\tg2\tC\tT\t99\tPASS\t."],
        reference="GRCh38",
    )
    args = SimpleNamespace(
        germline_vcf=[str(g37), str(g38)],
        genome=None,
        include_filtered=False,
    )
    with pytest.raises(ValueError, match="multiple reference assemblies"):
        germline_context_from_args(args)


def test_varcode_effects_cli_accepts_germline_vcf(tmp_path):
    somatic = _write_vcf(
        tmp_path / "somatic.vcf",
        ["chr12\t25398284\tkras\tC\tT\t99\tPASS\t."],
        reference="GRCh37",
    )
    germline = _write_vcf(
        tmp_path / "germline.vcf",
        ["chr12\t25398281\tg1\tC\tT\t99\tPASS\t."],
        reference="GRCh37",
    )
    out_csv = tmp_path / "effects.csv"
    run_effects_cli([
        "--genome", "GRCh37",
        "--vcf", str(somatic),
        "--germline-vcf", str(germline),
        "--only-coding",
        "--one-per-variant",
        "--output-csv", str(out_csv),
    ])
    df = pd.read_csv(out_csv)
    assert len(df) == 1
    assert df.loc[0, "gene_name"] == "KRAS"


def test_symbolic_tra_with_chr2_sets_mate_coordinates_even_when_end_lt_start(tmp_path):
    sv_vcf = _write_vcf(
        tmp_path / "sniffles_tra.vcf",
        [
            "chr3\t75643343\ttra_gt\tA\t<TRA>\t99\tPASS\tSVTYPE=TRA;CHR2=chr8;END=98590122;CT=3to5",
            "chr3\t75643343\ttra_lt\tA\t<TRA>\t99\tPASS\tSVTYPE=TRA;CHR2=chr8;END=10000",
            "chr3\t75643343\ttra_pos2\tA\t<TRA>\t99\tPASS\tSVTYPE=TRA;CHR2=chr8;POS2=55555;END=75643343",
        ],
        reference="GRCh38",
    )
    vc = load_vcf(sv_vcf, genome="GRCh38", parse_structural_variants=True)
    assert len(vc) == 3
    by_id = {vc.metadata[v]["id"]: v for v in vc}

    gt = by_id["tra_gt"]
    assert isinstance(gt, StructuralVariant)
    assert gt.sv_type == "BND"
    assert gt.contig == "3" and gt.start == 75643343 and gt.end == 75643343
    assert gt.mate_contig == "8" and gt.mate_start == 98590122
    assert gt.info["connection_type"] == "3to5"

    lt = by_id["tra_lt"]
    assert isinstance(lt, StructuralVariant)
    assert lt.start == 75643343 and lt.end == 75643343
    assert lt.mate_contig == "8" and lt.mate_start == 10000

    pos2 = by_id["tra_pos2"]
    assert isinstance(pos2, StructuralVariant)
    assert pos2.mate_contig == "8" and pos2.mate_start == 55555


def test_variant_collection_from_args_mixed_vcf_and_partition_structural_variants(tmp_path):
    somatic_vcf = _write_vcf(
        tmp_path / "somatic.vcf",
        ["chr1\t100000\tsnv1\tA\tG\t99\tPASS\t."],
        reference="GRCh38",
    )
    manta_vcf = _write_vcf(
        tmp_path / "manta.vcf",
        [
            "chr1\t200000\tdel1\tC\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=205000",
            "chr3\t75643343\tbnd1\tA\tA[chr8:98590122[\t99\tPASS\tSVTYPE=BND;MATEID=bnd2",
        ],
        reference="GRCh38",
    )
    parser = make_variants_parser()
    add_variant_args  # exported from varcode.cli
    args = parser.parse_args([
        "--genome", "GRCh38",
        "--vcf", str(somatic_vcf),
        "--vcf", str(manta_vcf),
    ])
    combined = variant_collection_from_args(args)
    assert len(combined) == 3

    small, structural = combined.partition_structural_variants()
    assert len(small) == 1
    assert len(structural) == 2
    assert all(not isinstance(v, StructuralVariant) and isinstance(v, Variant) for v in small)
    assert all(isinstance(v, StructuralVariant) for v in structural)
    assert small.source_to_metadata_dict[str(somatic_vcf)][small[0]]["id"] == "snv1"
    assert {
        structural.source_to_metadata_dict[str(manta_vcf)][v]["id"]
        for v in structural
    } == {"del1", "bnd1"}


def test_public_defaults_match_loaders_and_composed_parser():
    from inspect import signature

    import varcode

    load = signature(varcode.load_vcf).parameters
    normal = signature(varcode.GermlineContext.from_germline_vcf).parameters
    effects = signature(varcode.VariantCollection.effects).parameters
    parser = make_variants_parser(include_germline=True)
    args = parser.parse_args([])
    assert load["only_passing"].default == varcode.DEFAULT_ONLY_PASSING == (not args.include_filtered)
    assert load["window_bp"].default == normal["window_bp"].default == varcode.DEFAULT_GERMLINE_WINDOW_BP
    assert normal["overlap_policy"].default == varcode.DEFAULT_GERMLINE_OVERLAP == args.germline_overlap
    assert effects["raise_on_error"].default is varcode.DEFAULT_RAISE_ON_ERROR
    table = signature(varcode.VariantCollection.to_dataframe).parameters
    assert table["raise_on_error"].default is varcode.DEFAULT_RAISE_ON_ERROR
    assert collection_raise_on_error_from_args(args) is effects["raise_on_error"].default
    explicit = parser.parse_args(["--include-filtered", "--germline-overlap", "drop", "--skip-errors"])
    assert collection_raise_on_error_from_args(explicit) is False
    assert explicit.include_filtered and explicit.germline_overlap == "drop"
