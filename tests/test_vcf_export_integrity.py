"""VCF output integrity for caller records and normalized alleles."""

from io import StringIO
import os
from pathlib import Path
import subprocess
import sys

import pysam
import pytest

from varcode import Genome, Variant, VariantCollection, load_vcf, variants_to_vcf, vcf_alleles
from varcode.transforms import left_align_indels
from varcode.vcf_parsing import VCFHeader


def _variant(pos=100, alt="C"):
    return Variant("1", pos, "A", alt, genome=81)


def _export(variants, metadata, **kwargs):
    out = StringIO()
    variants_to_vcf(variants, metadata, out=out, **kwargs)
    return out.getvalue()


def _reload(tmp_path, text):
    path = tmp_path / "export.vcf"
    path.write_text(text)
    return load_vcf(str(path), genome=81)


def test_samples_and_fields_are_selected_by_name(tmp_path):
    a, b = _variant(2), _variant(10)
    metadata = {
        a: {"sample_info": {"tumor": {"GT": "0/1", "DP": 11, "AD": [6, 5]},
                            "normal": {"AD": [22, 0], "DP": 22, "GT": "0/0"}}},
        b: {"sample_info": {"normal": {"GT": "0/0", "DP": 33, "AD": [33, 0]},
                            "tumor": {"DP": 44, "AD": [20, 24], "GT": "0/1"}}},
    }
    text = _export(iter([b, a]), metadata)
    rows = [line.split("\t") for line in text.splitlines() if not line.startswith("##")]
    assert rows[0][9:] == ["normal", "tumor"]
    assert [r[1] for r in rows[1:]] == ["2", "10"]
    assert all(r[8].split(":")[0] == "GT" for r in rows[1:])
    loaded = _reload(tmp_path, text)
    for variant in loaded:
        assert loaded.metadata[variant]["sample_info"] == metadata[variant]["sample_info"]


def test_union_of_samples_and_format_fields_preserves_missing_values(tmp_path):
    a, b, c = [_variant(p) for p in (2, 10, 20)]
    metadata = {
        a: {"sample_info": {"tumor": {"GT": "0|1", "AD": [None, 8]},
                            "normal": {"GT": "0/0", "DP": 30}}},
        b: {"sample_info": {"normal": {"GT": "0/1", "DP": 20}}},
        c: {},
    }
    loaded = _reload(tmp_path, _export([a, b, c], metadata))
    assert loaded.samples == ["normal", "tumor"]
    assert loaded.metadata[a]["sample_info"]["tumor"] == {"GT": "0|1", "AD": [None, 8], "DP": None}
    assert loaded.metadata[a]["sample_info"]["normal"] == {"GT": "0/0", "AD": None, "DP": 30}
    assert loaded.metadata[b]["sample_info"]["tumor"] == {"GT": ".", "DP": None}
    row = [r for r in _export([a, b, c], metadata).splitlines() if r.startswith("1\t20\t")][0]
    assert row.split("\t")[8:] == [".", ".", "."]


def _multiallelic(tmp_path, identifier="."):
    path = tmp_path / "source.vcf"
    path.write_text(
        '##fileformat=VCFv4.2\n'
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="Counts">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Depths">\n'
        '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihoods">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttumor\tnormal\n'
        '1\t100\t' + identifier + '\tA\tG,C\t.\tPASS\tAC=1,1\tGT:AD:PL\t0|2:20,0,10:0,1,2,3,4,5\t0/1:15,8,0:5,4,3,2,1,0\n'
    )
    return load_vcf(str(path), genome=81), VCFHeader.from_path(str(path))


@pytest.mark.parametrize("identifier", [".", "rs123"])
def test_multiallelic_order_and_cardinality_survive_reordered_input(tmp_path, identifier):
    variants, header = _multiallelic(tmp_path, identifier)
    text = _export(sorted(variants, key=lambda v: v.alt), variants.metadata, header=header)
    row, = [r for r in text.splitlines() if not r.startswith("#")]
    assert row.split("\t")[4] == "G,C"
    assert 'ID=AC,Number=A,Type=Integer' in text
    loaded = _reload(tmp_path, text)
    for v in loaded:
        for sample in ("tumor", "normal"):
            assert dict(loaded.metadata[v]["sample_info"][sample]) == dict(
                variants.metadata[v]["sample_info"][sample])
        assert loaded.metadata[v]["info"] == variants.metadata[v]["info"]
    assert [v.alt for v in loaded.for_sample("tumor")] == ["C"]
    assert [v.alt for v in loaded.for_sample("normal")] == ["G"]


def test_filtered_multiallelic_group_is_rejected_before_writing(tmp_path):
    variants, _ = _multiallelic(tmp_path)
    out = StringIO()
    with pytest.raises(ValueError, match="incomplete source ALT list"):
        variants_to_vcf([variants[0]], variants.metadata, out=out)
    assert out.getvalue() == ""


def test_old_multiallelic_metadata_is_rejected():
    v = _variant()
    with pytest.raises(ValueError, match="source ALT list"):
        _export([v], {v: {"alt_allele_index": 1, "sample_info": {"tumor": {"GT": "0/2"}}}})
    with pytest.raises(ValueError, match="unavailable ALT"):
        _export([v], {v: {"sample_info": {"tumor": {"GT": "0/2"}}}})


def test_conflicting_multiallelic_metadata_is_rejected(tmp_path):
    variants, _ = _multiallelic(tmp_path)
    metadata = {v: dict(variants.metadata[v]) for v in variants}
    metadata[variants[0]]["qual"] = 42
    with pytest.raises(ValueError, match="Conflicting source metadata"):
        _export(variants, metadata)


def test_missing_info_and_sample_filters_are_valid_vcf(tmp_path):
    v = _variant()
    metadata = {v: {"info": {"X": [1, None], "SOMATIC": False}, "sample_info": {
        "tumor": {"GT": "0/1", "FT": ["LowDepth", "LowGQ"]},
        "normal": {"GT": "0/0", "FT": []}}}}
    text = _export([v], metadata)
    assert "X=1,." in text
    assert "LowDepth;LowGQ" in text
    loaded = _reload(tmp_path, text)
    assert loaded.metadata[v]["info"] == {"X": [1, None]}
    assert loaded.metadata[v]["sample_info"] == metadata[v]["sample_info"]


def test_empty_input_and_runtime_stdout(capsys):
    variants_to_vcf(iter([]), {})
    assert capsys.readouterr().out == (
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")


def test_hash_seed_does_not_change_sample_columns():
    script = '''
from varcode import Variant
from varcode.vcf_output import variants_to_vcf
v = Variant("1", 100, "A", "C", genome=81)
values = {"tumor": "0/1", "normal": "0/0", "replicate": "1/1"}
metadata = {v: {"sample_info": {s: {"GT": values[s]} for s in set(values)}}}
variants_to_vcf([v], metadata)
'''
    outputs = [subprocess.check_output(
        [sys.executable, "-c", script], text=True,
        cwd=Path(__file__).resolve().parents[1],
        env=dict(os.environ, PYTHONHASHSEED=str(seed))) for seed in (1, 2, 42)]
    assert len(set(outputs)) == 1
    assert outputs[0].splitlines()[-1].split("\t")[9:] == ["0/0", "1/1", "0/1"]


@pytest.mark.parametrize("index", [0, 1])
def test_indexed_legacy_metadata_requires_source_alleles(index):
    v = _variant()
    with pytest.raises(ValueError, match="reload the VCF"):
        _export([v], {v: {"alt_allele_index": index, "sample_info": {"s": {"GT": "0/1"}}}})


def test_likelihoods_must_agree_with_allele_count_and_ploidy():
    v = _variant()
    with pytest.raises(ValueError, match="ALT/ploidy"):
        _export([v], {v: {"sample_info": {"s": {"GT": "0/1", "PL": [0, 1, 2, 3, 4, 5]}}}})


@pytest.mark.parametrize("alts", ["C", "G,C"])
@pytest.mark.parametrize("second_gt", ["0/1", "1/1"])
def test_vcf_export_preserves_repeated_source_rows(tmp_path, alts, second_gt):
    path = tmp_path / "repeat.vcf"
    path.write_text(
        '##fileformat=VCFv4.3\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
        f'1\t100\t.\tA\t{alts}\t.\tPASS\t.\tGT\t0/1\n'
        f'1\t100\t.\tA\t{alts}\t.\tPASS\t.\tGT\t{second_gt}\n')
    vc = load_vcf(path, genome=81, distinct=False, chunk_size=1)
    for calls in (vc, VariantCollection.from_json(vc.to_json())):
        text = _export(calls, calls.metadata)
        fields = [line.split("\t") for line in text.splitlines() if not line.startswith("#")]
        assert [(row[4], row[-1]) for row in fields] == [(alts, "0/1"), (alts, second_gt)]
        if alts == "G,C":
            # Two halves from different records must not form one complete row.
            variants = [v for v in calls if v.alt == "G"][:1] + [v for v in calls if v.alt == "C"][1:]
            with pytest.raises(ValueError, match="incomplete source ALT list"):
                _export(variants, calls.metadata)


def test_escaped_header_descriptions_cannot_change_declared_types():
    desc = r'From \"source\", Type=String, path C:\\data'
    header = VCFHeader.from_lines([
        f'##INFO=<ID=X,Number=1,Type=Integer,Description="{desc}">',
        f'##FORMAT=<ID=DP,Number=1,Type=Integer,Description="{desc}">',
    ])
    v = _variant()
    text = _export([v], {v: {"info": {"X": 12}, "sample_info": {"S": {"DP": 7}}}}, header=header)
    for h in (header, VCFHeader.from_lines(text.splitlines())):
        assert h.parse_info("X=12")["X"] == 12
        for field in (h.info_fields["X"], h.format_fields["DP"]):
            assert field.type == "Integer"
            assert field.description == r'From "source", Type=String, path C:\data'


@pytest.mark.parametrize("start,ref,alt,expected", [
    (2, "A", "", (1, "CA", "C")),
    (1, "", "A", (1, "C", "CA")),
    (1, "C", "", (1, "CA", "A")),
])
def test_unpadded_indels_have_a_reference_anchor(tmp_path, start, ref, alt, expected):
    genome = Genome(81, fasta={"1": "CAAAAAG"}, verify=False)
    variant = Variant("1", start, ref, alt, genome)
    assert vcf_alleles(variant) == expected
    path = tmp_path / "padded.vcf"
    path.write_text(_export([variant], {variant: {}}))
    with pysam.VariantFile(str(path)) as records:
        row, = records
        assert (row.pos, row.ref, row.alts[0]) == expected


@pytest.mark.parametrize("ref,alt", [("", ""), ("", "A"), ("A", "")])
def test_missing_allele_or_ambiguous_anchor_fails_before_writing(ref, alt):
    genome = Genome(81, fasta={"1": "NN"}, verify=False)
    bad = Variant("1", 2, ref, alt, genome)
    good = Variant("1", 1, "C", "T", genome)
    out = StringIO()
    with pytest.raises(ValueError, match="empty|padding"):
        variants_to_vcf([good, bad], {good: {}, bad: {}}, out)
    assert out.getvalue() == ""


@pytest.mark.parametrize("ref,alt", [("TT", "T"), ("T", "TT")])
def test_aligned_cftr_call_retains_row_and_exports_new_placement(tmp_path, ref, alt):
    path = tmp_path / "cftr.vcf"
    end = 117559600 + len(ref) - 1
    path.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\n"
        f"7\t117559600\trsAudit\t{ref}\t{alt}\t.\tPASS\tEND={end}\tGT\t0/1\n")
    calls = load_vcf(path, genome=81)
    restored = VariantCollection.from_json(left_align_indels(calls).to_json())
    aligned, = restored
    original, = aligned.source_variants
    assert original == calls[0]
    assert (original.original_start, original.original_ref, original.original_alt) == (117559600, ref, alt)
    text = _export(restored, restored.metadata)
    fields = text.splitlines()[-1].split("\t")
    assert fields[1:3] == ["117559599", "rsAudit"]
    assert fields[3:5] == ["G" + ref[1:], "G" + alt[1:]]
    assert set(fields[7].split(";")) == {f"END={end - 1}", f"original_start={calls[0].start}"}
    assert fields[8:] == ["GT", "0/1"]
    assert restored.metadata[aligned]["info"]["END"] == end
    reloaded = _reload(tmp_path, text)
    assert reloaded[0] == aligned
    assert reloaded.genotype(reloaded[0], "NORMAL").alleles == (0, 1)


def test_shifted_multiallelic_record_requires_joint_alt_remapping(tmp_path):
    path = tmp_path / "multi.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\n"
        "7\t117559600\t.\tTT\tT,TC\t.\tPASS\t.\tGT\t1/2\n")
    aligned = left_align_indels(load_vcf(path, genome=81))
    out = StringIO()
    with pytest.raises(ValueError, match="incomplete source ALT list"):
        variants_to_vcf(aligned, aligned.metadata, out)
    assert out.getvalue() == ""
