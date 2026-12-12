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

from contextlib import nullcontext
import tempfile
from pathlib import Path

import pytest 

from varcode import load_vcf, load_maf
from varcode.vcf_output import variants_to_vcf

from .data import data_path


TEST_FILENAMES_HUMAN = [
    'duplicates.maf',
    'multiallelic.vcf',
    'mutect-example.vcf',
    'ov.wustle.subset5.maf',
    'somatic_hg19_14muts.space_in_sample_name.vcf',
    'somatic_hg19_14muts.vcf',
    'strelka-example.vcf',
    'tcga_ov.head.maf',
    'tcga_ov.head.xychr.maf',
    # 'dbnsfp_validation_set.csv',      # csv
    # 'duplicates.vcf',                 # no ref genome header
    # 'mutect-example-headerless.vcf',  # no ref genome header
    # 'somatic_hg19_14muts.vcf.gz',     # gzip
]

TEST_FILENAMES_MOUSE = [
    'mouse_vcf_dbsnp_chr1_partial.vcf',
]

TEST_FILENAMES = TEST_FILENAMES_HUMAN + TEST_FILENAMES_MOUSE


@pytest.mark.parametrize("reverse", [False, True])
def test_deduplication_keeps_first_vcf_record_intact(tmp_path, reverse):
    path = tmp_path / "padded.vcf"
    rows = [
        "1\t100\tfirst\tA\tC\t42\tPASS\t.\tGT\t0/1\n",
        "1\t99\tsecond\tGA\tGC\t87\tPASS\t.\tGT\t1/1\n",
    ]
    if reverse:
        rows.reverse()
    path.write_text(
        "##fileformat=VCFv4.3\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        + "".join(rows)
    )
    with pytest.warns(UserWarning, match="distinct=False"):
        calls = load_vcf(path, genome=81, chunk_size=1)
    assert len(calls) == 1
    exported = tmp_path / "out.vcf"
    with exported.open("w") as stream:
        variants_to_vcf(calls, calls.metadata, out=stream)
    for collection in (calls, load_vcf(exported)):
        variant, = collection
        record = collection.metadata[variant]
        assert (variant.original_start, variant.original_ref, variant.original_alt,
                record["id"], record["qual"], record["vcf_alt_alleles"],
                collection.genotype(variant, "S").raw_gt) == (
            (99, "GA", "GC", "second", 87, ("GC",), "1/1") if reverse else
            (100, "A", "C", "first", 42, ("C",), "0/1")
        )
    retained = load_vcf(path, genome=81, distinct=False, chunk_size=1)
    assert {retained.metadata[v]["id"] for v in retained} == {"first", "second"}


def _merge_metadata_naive(variants):
    return {
        k: v
        for d in variants.source_to_metadata_dict.values()
        for k, v in d.items()
    }



# Each has one REF == ALT record, which load_vcf skips with a warning.
REF_IDENTICAL_FIXTURES = {
    'somatic_hg19_14muts.space_in_sample_name.vcf',
    'somatic_hg19_14muts.vcf',
}


def _do_roundtrip_test(filenames, convert_ucsc_to_grch37=False):

    def load_fn(filename):
        return {
            'vcf': load_vcf,
            'maf': load_maf
        }[filename.split('.')[-1]]

    def load_variants():
        variant_collections = []
        for filename in filenames:
            skipped = (
                pytest.warns(UserWarning, match="reference-identical ALT")
                if filename in REF_IDENTICAL_FIXTURES else nullcontext())
            with skipped:
                variant_collections.append(load_fn(filename)(data_path(filename)))
        return variant_collections[0].union(*variant_collections[1:])

    variants = load_variants()
    if convert_ucsc_to_grch37:
        variants = variants.clone_without_ucsc_data()

    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "roundtrip.vcf"
        with path.open("w") as out:
            metadata = _merge_metadata_naive(variants)
            variants_to_vcf(variants, metadata, out=out)
        reparsed_variants = load_vcf(str(path))

    # Compare every allele and the total count. Genome objects may differ
    # after reference-name resolution; metadata preservation is a separate
    # contract (see #502).
    def alleles(collection):
        return sorted((v.contig, v.start, v.ref, v.alt) for v in collection)

    assert alleles(variants) == alleles(reparsed_variants)

    return (variants, reparsed_variants)


@pytest.mark.parametrize(['filename'], [(f,) for f in TEST_FILENAMES])
def test_roundtrip_serialization_single_file(filename):
    _do_roundtrip_test([filename])

FILENAME_PAIRS = (
    ['simple.1.vcf', 'simple.2.vcf'],  # basic multi-file VCF test
    ['duplicates.maf', 'ov.wustle.subset5.maf'],  # multiple MAF files
    ['duplicate-id.1.vcf', 'duplicate-id.2.vcf'],
)

@pytest.mark.parametrize(['file_group'], [(f,) for f in FILENAME_PAIRS])
def test_multiple_file_roundtrip_conversion(file_group):
    _do_roundtrip_test(file_group)

def test_multiple_file_roundtrip_conversion_mixed_references():
    # testing roundtrip serialization of hg19 VCF files
    # converted to GRCh37 combined with b37 MAFs
    _do_roundtrip_test(TEST_FILENAMES_HUMAN, convert_ucsc_to_grch37=True)

def test_same_samples_produce_samples():
    """test_same_samples_produce_samples

    Ensures that, if a set of variants have the same samples, the reparsed
    collection will output these samples.
    """
    (variants, reparsed_variants) = _do_roundtrip_test(
        ['same-samples.1.vcf', 'same-samples.2.vcf'])

    original_metadata = _merge_metadata_naive(variants)
    reparsed_metadata = _merge_metadata_naive(reparsed_variants)

    sample_names = set(list(original_metadata.values())[0]['sample_info'].keys())
    assert all(
        set(d.get('sample_info', {}).keys()) == sample_names
        for d in reparsed_metadata.values())


def test_different_samples_are_preserved():
    variants, reparsed = _do_roundtrip_test(
        ['different-samples.1.vcf', 'different-samples.2.vcf'])
    original = _merge_metadata_naive(variants)
    exported = _merge_metadata_naive(reparsed)
    assert reparsed.samples == ["metastasis", "normal"]
    for variant in variants:
        for sample, fields in original[variant]["sample_info"].items():
            assert exported[variant]["sample_info"][sample]["GT"] == fields["GT"]
        absent = set(reparsed.samples) - set(original[variant]["sample_info"])
        for sample in absent:
            assert exported[variant]["sample_info"][sample]["GT"] == "."
