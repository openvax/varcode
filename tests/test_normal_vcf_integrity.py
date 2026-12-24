"""A matched-normal sample and its genotype must survive record selection."""

import pytest

from varcode import (
    Completeness, GenotypeConflictError, GermlineContext, SampleNotFoundError,
    Variant, VariantCollection, load_vcf,
)
from varcode.cli import germline_context_from_args, make_variants_parser


def normal_vcf(tmp_path, *calls, samples="NORMAL", alt="C", fmt="GT"):
    path = tmp_path / "normal.vcf"
    path.write_text(
        "##fileformat=VCFv4.3\n##reference=GRCh38\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n"
        + "".join(f"7\t117531101\tr{i}\tT\t{alt}\t.\tPASS\t.\t{fmt}\t{call}\n"
                  for i, call in enumerate(calls)))
    return path


@pytest.mark.parametrize("samples,fmt,call,reason", [
    ("NORMAL\tNORMAL", "GT", "0/0\t0/1", "Duplicate VCF sample"),
    ("NORMAL", "GT:GT", "0/0:0/1", "Duplicate FORMAT"),
    ("NORMAL", "GT:DP", "0/1:20:3", "3 values"),
    ("NORMAL", "GT", "0/2", "unavailable ALT"),
    ("NORMAL", "GT", "-1/1", "unavailable ALT"),
    ("NORMAL", "GT", "1/2", "unavailable ALT"),
])
def test_invalid_sample_data_fails_before_selection(tmp_path, samples, fmt, call, reason):
    path = normal_vcf(tmp_path, call, samples=samples, fmt=fmt)
    with pytest.raises(ValueError, match=reason) as exc:
        GermlineContext.from_germline_vcf(path, genome=81)
    assert str(path) in str(exc.value)


def test_partial_call_counts_placeholder_in_source_alt_indices(tmp_path):
    path = normal_vcf(tmp_path, ".|2", alt="*,C", fmt="GT:DP")
    ctx = GermlineContext.from_germline_vcf(path, genome=81)
    allele, = ctx
    assert allele.alt == "C"
    assert ctx.variants.genotype(allele, "NORMAL").alleles == (None, 2)


@pytest.mark.parametrize("distinct", [True, False])
@pytest.mark.parametrize("calls", [("0/0", "0/1"), ("0/1", "0/0"), ("0/1", "1/1")])
def test_conflict_precedes_carrier_selection(tmp_path, distinct, calls):
    path = normal_vcf(tmp_path, *calls)
    with pytest.raises(GenotypeConflictError):
        GermlineContext.from_germline_vcf(
            path, genome=81, distinct=distinct, window_bp=0,
            somatic_variants=[Variant("7", 117531101, "T", "C", 81)])
    with pytest.raises(GenotypeConflictError):
        GermlineContext.from_multi_sample_vcf(
            str(path), "NORMAL", genome=81, completeness=Completeness.COMPLETE, distinct=distinct)


def test_cli_rejects_conflict_and_compatible_depths_remain_available(tmp_path):
    path = normal_vcf(tmp_path, "0/0", "0/1")
    args = make_variants_parser(include_germline=True).parse_args(["--germline-vcf", str(path)])
    with pytest.raises(GenotypeConflictError):
        germline_context_from_args(args)
    path = normal_vcf(tmp_path, "0/1:20", "1/0:40", fmt="GT:DP")
    ctx = GermlineContext.from_germline_vcf(path, genome=81, distinct=False)
    assert [ctx.variants.genotype(v, ctx.sample).total_depth for v in ctx] == [20, 40]


def test_empty_window_validates_sample_against_header(tmp_path):
    path = normal_vcf(tmp_path, "0/1\t0/0", samples="NORMAL\tTUMOR")
    options = dict(genome=81, window_bp=0, somatic_variants=[Variant("7", 117532101, "T", "C", 81)])
    with pytest.raises(ValueError, match="Multiple germline samples"):
        GermlineContext.from_germline_vcf(path, **options)
    with pytest.raises(SampleNotFoundError, match="TYPO"):
        GermlineContext.from_germline_vcf(path, metadata={"sample": "TYPO"}, **options)
    ctx = GermlineContext.from_germline_vcf(path, sample="NORMAL", **options)
    assert not ctx and ctx.sample == "NORMAL"
    assert VariantCollection.from_json(ctx.variants.to_json()).samples == ["NORMAL", "TUMOR"]
    with pytest.raises(ValueError, match="metadata"):
        GermlineContext.from_multi_sample_vcf(
            str(path), "NORMAL", genome=81, completeness=Completeness.COMPLETE,
            metadata={"sample": "TUMOR"})
