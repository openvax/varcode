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

import os
import warnings

import pytest 

from pyensembl import cached_release
from varcode import load_vcf, Variant

from .common import eq_
from .data import data_path



# Set to 1 to enable, 0 to disable.
# TODO: consider running in an in-process HTTP server instead for these tests.
RUN_TESTS_REQUIRING_INTERNET = bool(int(
    os.environ.get("RUN_TESTS_REQUIRING_INTERNET", 0)))

HG19_VCF_FILENAME = data_path("somatic_hg19_14muts.vcf")
# One of its 14 records has REF == ALT, which load_vcf skips with a warning.
# test_load_vcf_local checks the warning; other tests here just load the file.
REF_IDENTICAL_SKIP = "Skipped 1 reference-identical ALT allele"
pytestmark = pytest.mark.filterwarnings("ignore:%s:UserWarning" % REF_IDENTICAL_SKIP)
HG19_VCF_EXTERNAL_URL = (
    "https://raw.githubusercontent.com/hammerlab/varcode/master/test/data/somatic_hg19_14muts.vcf")

# To load from the branch that introduced these changs:
# (needed before this gets merged to master, can be removed after)
# VCF_EXTERNAL_URL = (
#   "https://raw.githubusercontent.com/hammerlab/varcode/faster-vcf-parsing/test/data/somatic_hg19_14muts.vcf")

def test_load_vcf_local():
    with pytest.warns(UserWarning, match=REF_IDENTICAL_SKIP):
        variants = load_vcf(HG19_VCF_FILENAME)
    assert variants.reference_names() == {"GRCh37"}
    assert len(variants) == 13

    with pytest.warns(UserWarning, match=REF_IDENTICAL_SKIP):
        variants = load_vcf(HG19_VCF_FILENAME + ".gz")
    assert variants.reference_names() == {"GRCh37"}
    assert len(variants) == 13

    with pytest.warns(UserWarning, match=REF_IDENTICAL_SKIP):
        variants = load_vcf("file://%s" % HG19_VCF_FILENAME)
    assert variants.reference_names() == {"GRCh37"}
    assert len(variants) == 13

    with pytest.warns(UserWarning, match=REF_IDENTICAL_SKIP):
        variants = load_vcf("file://%s.gz" % HG19_VCF_FILENAME)
    assert variants.reference_names() == {"GRCh37"}
    assert len(variants) == 13

    # An extra slashe before an absolute path can confuse URL parsing.
    # Test that it can still be opened:
    with pytest.warns(UserWarning, match=REF_IDENTICAL_SKIP):
        variants = load_vcf("/%s" % HG19_VCF_FILENAME)
    assert variants.reference_names() == {"GRCh37"}
    assert len(variants) == 13

if RUN_TESTS_REQUIRING_INTERNET:
    def test_load_vcf_external():
        variants = load_vcf(HG19_VCF_FILENAME)
        eq_(variants.reference_names(), {"GRCh37"})
        eq_(variants.original_reference_names(), {"hg19"})
        eq_(len(variants), 13)

        variants = load_vcf(HG19_VCF_FILENAME + ".gz")
        eq_(variants.reference_names(), {"GRCh37"})
        eq_(len(variants), 13)

def test_vcf_reference_name():
    variants = load_vcf(HG19_VCF_FILENAME)

    # after normalization, hg19 should be remapped to GRCh37
    assert variants.reference_names() == {"GRCh37"}

def test_genome_arg_to_load_vcf_hg19():
    eq_(load_vcf(HG19_VCF_FILENAME),
        load_vcf(HG19_VCF_FILENAME, genome="hg19"))

def test_genome_arg_to_load_vcf_int_75():
    # if we use Ensembl 75 -- which is backed by GRCh37 -- then the two variant
    # collections will be the same as long as we also convert the contig names
    eq_(load_vcf(HG19_VCF_FILENAME),
        load_vcf(HG19_VCF_FILENAME, genome=75, convert_ucsc_contig_names=True))

    assert load_vcf(HG19_VCF_FILENAME) != load_vcf(
        HG19_VCF_FILENAME,
        genome=75,
        convert_ucsc_contig_names=False)

def test_genome_arg_to_load_vcf_cached_75():
    eq_(load_vcf(HG19_VCF_FILENAME),
        load_vcf(HG19_VCF_FILENAME,
                 genome=cached_release(75), convert_ucsc_contig_names=True))
    assert load_vcf(HG19_VCF_FILENAME) != load_vcf(
        HG19_VCF_FILENAME,
        genome=cached_release(75),
        convert_ucsc_contig_names=False)

def test_genome_arg_to_load_vcf_grch37():
    eq_(load_vcf(HG19_VCF_FILENAME),
        load_vcf(
            HG19_VCF_FILENAME,
            genome="grch37",
            convert_ucsc_contig_names=True))
    eq_(load_vcf(HG19_VCF_FILENAME), load_vcf(
        HG19_VCF_FILENAME,
        genome="GRCh37",
        convert_ucsc_contig_names=True))

    assert load_vcf(HG19_VCF_FILENAME) != load_vcf(
        HG19_VCF_FILENAME,
        genome="grch37",
        convert_ucsc_contig_names=False)

def test_genome_arg_to_load_vcf_b37():
    eq_(load_vcf(HG19_VCF_FILENAME),
        load_vcf(HG19_VCF_FILENAME, genome="b37", convert_ucsc_contig_names=True))

def test_vcf_number_entries():
    # The 14 records include one REF == ALT entry, which is not a variant.
    variants = load_vcf(HG19_VCF_FILENAME)
    assert len(variants) == 13, \
        "Expected 13 sequence changes, got %d" % (len(variants),)

def test_vcf_number_entries_duplicates():
    # There are 3 duplicated mutations listed in the VCF
    path_to_vcf_with_duplicates = data_path("duplicates.vcf")
    variants = load_vcf(
        path_to_vcf_with_duplicates,
        genome='hg38',
        distinct=True)
    assert len(variants) == 1
    variants = load_vcf(
        path_to_vcf_with_duplicates,
        genome='hg38',
        distinct=False)
    assert len(variants) == 3

def generate_vcf_gene_names():
    # Parameters load at collection, outside pytestmark's filter.
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", REF_IDENTICAL_SKIP, UserWarning)
        variants = load_vcf(HG19_VCF_FILENAME)
    for variant in variants:
        yield (variants, variant)

@pytest.mark.parametrize(['collection', 'variant'], list(generate_vcf_gene_names()))
def test_vcf_gene_names(collection, variant):
    expected_gene_names = collection.metadata[variant]['info']['GE']
    assert variant.gene_names == expected_gene_names, \
        "Expected gene name %s for variant %s, got %s" % (
            expected_gene_names, variant, variant.gene_names)


def test_multiple_alleles_per_line():
    variants = load_vcf(data_path("multiallelic.vcf"))
    assert len(variants) == 2, "Expected 2 variants but got %s" % variants
    variant_list = list(variants)
    expected_variants = [
        Variant(1, 1431105, "A", "C", genome="GRCh37"),
        Variant(1, 1431105, "A", "G", genome="GRCh37"),
    ]
    eq_(set(variant_list), set(expected_variants))

def test_sample_info_genotype():
    variants = load_vcf(data_path("multiallelic.vcf"))
    assert len(variants) == 2, "Expected 2 variants but got %s" % variants
    eq_(variants.metadata[variants[0]]['sample_info']['metastasis']['GT'],
        '0/1')
    eq_(variants.metadata[variants[1]]['sample_info']['metastasis']['GT'],
        '0/1')


@pytest.mark.parametrize("env_key", ["OPENVAX_OFFLINE", "DATACACHE_OFFLINE"])
@pytest.mark.parametrize(
    "url",
    [
        "https://example.invalid/calls.vcf.gz",
        "http://example.invalid/calls.vcf",
        "ftp://example.invalid/calls.vcf.gz",
    ],
)
def test_load_remote_vcf_blocked_before_transport_when_offline(monkeypatch, env_key, url):
    """Remote VCF URLs raise datacache.OfflineError before any network transport (#849)."""
    from unittest.mock import patch

    import datacache

    monkeypatch.delenv("OPENVAX_OFFLINE", raising=False)
    monkeypatch.delenv("DATACACHE_OFFLINE", raising=False)
    monkeypatch.setenv(env_key, "1")

    with patch("urllib.request.urlretrieve", side_effect=AssertionError("urlretrieve attempted")):
        with patch("datacache.fetch_file", side_effect=AssertionError("fetch_file attempted")):
            with pytest.raises(datacache.OfflineError, match=env_key):
                load_vcf(url, genome=81)


def test_load_local_vcf_allowed_when_offline(monkeypatch):
    """Local paths and file:// URIs continue to load when OPENVAX_OFFLINE=1 (#849)."""
    monkeypatch.setenv("OPENVAX_OFFLINE", "1")
    for path in (
        HG19_VCF_FILENAME,
        HG19_VCF_FILENAME + ".gz",
        f"file://{HG19_VCF_FILENAME}",
        f"file://{HG19_VCF_FILENAME}.gz",
    ):
        variants = load_vcf(path)
        assert variants.reference_names() == {"GRCh37"}
        assert len(variants) == 13


def test_load_remote_vcf_via_local_http_preserves_gzip_suffix_and_cleans_up(monkeypatch):
    """Remote VCF/VCF.GZ downloads via datacache preserve gzip bytes, suffix, and temp cleanup (#849)."""
    from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
    import threading

    import datacache

    plain_bytes = open(HG19_VCF_FILENAME, "rb").read()
    gzip_bytes = open(HG19_VCF_FILENAME + ".gz", "rb").read()
    request_paths: list[str] = []

    class _Handler(BaseHTTPRequestHandler):
        def do_GET(self):
            request_paths.append(self.path)
            route = self.path.split("?", 1)[0]
            if route == "/somatic_hg19_14muts.vcf":
                body = plain_bytes
                headers = {"Content-Type": "text/plain"}
            elif route == "/somatic_hg19_14muts.vcf.gz":
                body = gzip_bytes
                headers = {"Content-Type": "application/gzip"}
            elif route == "/encoded/somatic_hg19_14muts.vcf.gz":
                body = gzip_bytes
                headers = {
                    "Content-Type": "application/octet-stream",
                    "Content-Encoding": "gzip",
                }
            else:
                self.send_response(404)
                self.end_headers()
                return
            self.send_response(200)
            for key, val in headers.items():
                self.send_header(key, val)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, format, *args):
            return

    server = ThreadingHTTPServer(("127.0.0.1", 0), _Handler)
    port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        monkeypatch.delenv("OPENVAX_OFFLINE", raising=False)
        monkeypatch.delenv("DATACACHE_OFFLINE", raising=False)

        local_variants = load_vcf(HG19_VCF_FILENAME)
        for route in (
            "/somatic_hg19_14muts.vcf",
            "/somatic_hg19_14muts.vcf.gz",
            "/encoded/somatic_hg19_14muts.vcf.gz?token=abc#frag",
        ):
            variants = load_vcf(f"http://127.0.0.1:{port}{route}")
            assert list(variants) == list(local_variants)
            assert variants.reference_names() == {"GRCh37"}
            assert variants.path is not None
            assert not os.path.exists(variants.path)
            assert not os.path.exists(os.path.dirname(variants.path))

        # Offline mode rejects remote HTTP before hitting the server.
        before = len(request_paths)
        monkeypatch.setenv("OPENVAX_OFFLINE", "1")
        with pytest.raises(datacache.OfflineError, match="OPENVAX_OFFLINE=1"):
            load_vcf(f"http://127.0.0.1:{port}/somatic_hg19_14muts.vcf.gz")
        assert len(request_paths) == before
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=5)
