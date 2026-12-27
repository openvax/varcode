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

"""Tests for :class:`VCFPhaseResolver` — DNA phase via VCF
``GT`` + ``PS`` FORMAT fields (#269).

Uses a hand-rolled VCF with a mix of phased, unphased, multi-allelic,
and cross-block cases. No Isovar or other external deps.
"""

from copy import deepcopy
import os
import pickle
import tempfile

import pytest

from varcode import Variant, VariantCollection, VCFPhaseResolver, load_vcf


# Two samples, two phase sets, mix of phased/unphased/homozygous/
# multi-allelic. Positions picked to land on CFTR (chr7) and BRCA1
# (chr17) so the variants are real enough to load.
VCF_BODY = """##fileformat=VCFv4.1
##reference=GRCh38
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttumor
7\t117531100\t.\tT\tA\t100\tPASS\t.\tGT:PS\t0|1:100
7\t117531114\t.\tG\tT\t100\tPASS\t.\tGT:PS\t0|1:100
7\t117531120\t.\tG\tA\t100\tPASS\t.\tGT:PS\t1|0:100
7\t117531130\t.\tC\tT\t100\tPASS\t.\tGT:PS\t0|1:200
7\t117531140\t.\tA\tG\t100\tPASS\t.\tGT\t0/1
7\t117531150\t.\tA\tT\t100\tPASS\t.\tGT\t1/1
17\t43082575\t.\tC\tT,G\t100\tPASS\t.\tGT:PS\t1|2:500
17\t43082580\t.\tA\tG\t100\tPASS\t.\tGT:PS\t0|1:500
"""


@pytest.fixture
def phased_vcf():
    fd, path = tempfile.mkstemp(suffix=".vcf")
    with os.fdopen(fd, "w") as f:
        f.write(VCF_BODY)
    yield path
    os.unlink(path)


# Convenience lookup helpers — keep tests terse.


def _lookup(vc, contig, start, ref, alt):
    """Find a specific Variant in the loaded collection."""
    for v in vc:
        if (str(v.contig) == contig and v.start == start
                and v.ref == ref and v.alt == alt):
            return v
    raise AssertionError(
        "Variant %s:%d %s>%s not in collection" % (contig, start, ref, alt))


# ------------------------------------------------------------------
# Phased-cis and phased-trans within the same phase set
# ------------------------------------------------------------------


def test_two_phased_variants_same_slot_are_cis(phased_vcf):
    vc = load_vcf(phased_vcf, genome="GRCh38")
    resolver = VCFPhaseResolver(vc, sample="tumor")
    v1 = _lookup(vc, "7", 117531100, "T", "A")
    v2 = _lookup(vc, "7", 117531114, "G", "T")
    # Both are GT=0|1 PS=100 → alt on haplotype slot 1 for each. Cis.
    assert resolver.in_cis(v1, v2) is True


def test_two_phased_variants_different_slots_are_trans(phased_vcf):
    vc = load_vcf(phased_vcf, genome="GRCh38")
    resolver = VCFPhaseResolver(vc, sample="tumor")
    v1 = _lookup(vc, "7", 117531100, "T", "A")    # GT=0|1 → alt at slot 1
    v3 = _lookup(vc, "7", 117531120, "G", "A")    # GT=1|0 → alt at slot 0
    # Same phase set (PS=100) but opposite haplotype slots. Trans.
    assert resolver.in_cis(v1, v3) is False


# ------------------------------------------------------------------
# Cross-block and unphased cases return None
# ------------------------------------------------------------------


def test_different_phase_sets_returns_none(phased_vcf):
    vc = load_vcf(phased_vcf, genome="GRCh38")
    resolver = VCFPhaseResolver(vc, sample="tumor")
    v_block_a = _lookup(vc, "7", 117531100, "T", "A")  # PS=100
    v_block_b = _lookup(vc, "7", 117531130, "C", "T")  # PS=200
    assert resolver.in_cis(v_block_a, v_block_b) is None


def test_unphased_variant_returns_none(phased_vcf):
    vc = load_vcf(phased_vcf, genome="GRCh38")
    resolver = VCFPhaseResolver(vc, sample="tumor")
    v_phased = _lookup(vc, "7", 117531100, "T", "A")   # GT=0|1 PS=100
    v_unphased = _lookup(vc, "7", 117531140, "A", "G")  # GT=0/1 no PS
    assert resolver.in_cis(v_phased, v_unphased) is None


# ------------------------------------------------------------------
# Homozygous-alt short-circuit — phase is deterministic
# ------------------------------------------------------------------


def test_homozygous_alt_is_cis_with_any_called_variant(phased_vcf):
    vc = load_vcf(phased_vcf, genome="GRCh38")
    resolver = VCFPhaseResolver(vc, sample="tumor")
    v_hom = _lookup(vc, "7", 117531150, "A", "T")      # GT=1/1
    v_het = _lookup(vc, "7", 117531100, "T", "A")      # GT=0|1
    # Every haplotype carries the hom-alt, so it's cis with any other
    # variant the sample carries on any haplotype.
    assert resolver.in_cis(v_hom, v_het) is True
    # Commutative.
    assert resolver.in_cis(v_het, v_hom) is True


def test_two_homozygous_alt_are_cis(phased_vcf):
    vc = load_vcf(phased_vcf, genome="GRCh38")
    resolver = VCFPhaseResolver(vc, sample="tumor")
    v_hom = _lookup(vc, "7", 117531150, "A", "T")      # GT=1/1
    # Use the same variant as a stand-in for "both hom".
    assert resolver.in_cis(v_hom, v_hom) is True


# ------------------------------------------------------------------
# Multi-allelic: split Variants map to the right haplotype slot
# ------------------------------------------------------------------


def test_multi_allelic_variants_map_to_correct_slots(phased_vcf):
    """GT=1|2 on a multi-allelic row: first ALT sits on slot 0,
    second ALT on slot 1. Each split Variant should resolve its own
    slot via alt_allele_index."""
    vc = load_vcf(phased_vcf, genome="GRCh38")
    resolver = VCFPhaseResolver(vc, sample="tumor")
    v_alt1 = _lookup(vc, "17", 43082575, "C", "T")     # first ALT, slot 0
    v_alt2 = _lookup(vc, "17", 43082575, "C", "G")     # second ALT, slot 1
    v_nearby = _lookup(vc, "17", 43082580, "A", "G")   # GT=0|1 PS=500, slot 1

    # v_alt2 is on slot 1, same as v_nearby → cis
    assert resolver.in_cis(v_alt2, v_nearby) is True
    # v_alt1 is on slot 0, v_nearby is on slot 1 → trans
    assert resolver.in_cis(v_alt1, v_nearby) is False


# ------------------------------------------------------------------
# phased_partners walks the collection
# ------------------------------------------------------------------


def test_phased_partners_returns_cis_variants_only(phased_vcf):
    vc = load_vcf(phased_vcf, genome="GRCh38")
    resolver = VCFPhaseResolver(vc, sample="tumor")
    v1 = _lookup(vc, "7", 117531100, "T", "A")
    partners = resolver.phased_partners(v1)
    # v2 at 117531114 (same slot, same PS) should be a partner.
    v2 = _lookup(vc, "7", 117531114, "G", "T")
    assert v2 in partners
    # v3 at 117531120 (trans) should NOT.
    v3 = _lookup(vc, "7", 117531120, "G", "A")
    assert v3 not in partners


# ------------------------------------------------------------------
# Provenance
# ------------------------------------------------------------------


def test_vcf_resolver_phase_source_tag():
    from varcode import VariantCollection
    resolver = VCFPhaseResolver(VariantCollection([]), sample="x")
    assert resolver.phase_source == "vcf_ps"


# ------------------------------------------------------------------
# Behavioral parity with ReadPhaseResolver
# ------------------------------------------------------------------


def test_vcf_and_read_phase_resolvers_agree_on_cis_trans_and_partners(phased_vcf):
    from varcode.phasing import ReadPhaseResolver

    vc = load_vcf(phased_vcf, genome="GRCh38")
    v1 = _lookup(vc, "7", 117531100, "T", "A")  # GT=0|1 PS=100
    v2 = _lookup(vc, "7", 117531114, "G", "T")  # GT=0|1 PS=100 (cis with v1)
    v3 = _lookup(vc, "7", 117531120, "G", "A")  # GT=1|0 PS=100 (trans with v1)
    v_unphased = _lookup(vc, "7", 117531140, "A", "G")  # GT=0/1
    v_hom = _lookup(vc, "7", 117531150, "A", "T")  # GT=1/1 (deterministically cis)

    class _MatchingReadSource:
        def has_evidence(self, variant):
            return variant in (v1, v2, v3, v_hom)

        def partners_in_cis(self, variant):
            if variant == v1:
                return (v2, v_hom)
            if variant == v2:
                return (v1, v_hom)
            if variant == v_hom:
                return (v1, v2, v3)
            return ()

        def in_cis(self, a, b, transcript=None):
            pair = {a, b}
            if pair in ({v1, v2}, {v1, v_hom}, {v2, v_hom}, {v3, v_hom}):
                return True
            if pair in ({v1, v3}, {v2, v3}):
                return False
            return None

    vcf_resolver = VCFPhaseResolver(vc, sample="tumor")
    read_resolver = ReadPhaseResolver(_MatchingReadSource())

    for resolver in (vcf_resolver, read_resolver):
        assert resolver.in_cis(v1, v2) is True
        assert resolver.in_cis(v1, v3) is False
        assert resolver.in_cis(v1, v_unphased) is None
        assert set(resolver.phased_partners(v1)) == {v2, v_hom}
        assert isinstance(resolver.phase_source, str) and resolver.phase_source


def _load_synthetic_phased_vcf(tmp_path, name, records, sample="S"):
    path = tmp_path / f"{name}.vcf"
    header = [
        "##fileformat=VCFv4.3",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">',
        "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", sample]),
    ]
    path.write_text("\n".join(header + ["\t".join(r.split()) for r in records]) + "\n")
    return load_vcf(path, genome=81)


@pytest.mark.parametrize("annotator", ["dna"])
def test_trans_variants_not_joined_through_homozygous_site(tmp_path, annotator):
    """Two known-trans het variants sharing a 1|1 site emit two real haplotypes, never a 3-variant chimera (#841)."""
    from varcode.effects import ComplexSubstitution, PrematureStop

    vc = _load_synthetic_phased_vcf(tmp_path, "bridge", [
        "7 117530914 . G T . PASS . GT:PS 1|0:100",
        "7 117530915 . T A . PASS . GT:PS 0|1:100",
        "7 117531100 . T A . PASS . GT:PS 1|1:100",
    ])
    a, b, shared = vc
    resolver = VCFPhaseResolver(vc, "S")
    assert [resolver.in_cis(x, y) for x, y in [(a, b), (a, shared), (b, shared)]] == [
        False, True, True
    ]

    effects = vc.effects(annotator=annotator, phase_resolver=resolver)
    cftr_joint = [
        e for e in effects
        if e.transcript_id == "ENST00000003084" and len(getattr(e, "variants", ())) > 1
    ]
    # Must emit the two real diploid haplotypes (a, shared) and (b, shared),
    # and NEVER the chimeric 3-variant PrematureStop (a, b, shared).
    assert len(cftr_joint) == 2
    assert {tuple(v.start for v in e.variants) for e in cftr_joint} == {
        (117530914, 117531100),
        (117530915, 117531100),
    }
    assert all(isinstance(e, ComplexSubstitution) for e in cftr_joint)
    assert not any(isinstance(e, PrematureStop) for e in cftr_joint)

    # Verify each emitted joint effect matches annotating each real haplotype separately.
    for pair in ([a, shared], [b, shared]):
        subset = vc.filter(lambda v, p=pair: v in p)
        pair_joint = [
            e for e in subset.effects(annotator=annotator, phase_resolver=resolver)
            if e.transcript_id == "ENST00000003084" and len(getattr(e, "variants", ())) > 1
        ]
        assert len(pair_joint) == 1
        matching = next(
            e for e in cftr_joint if tuple(e.variants) == tuple(pair_joint[0].variants)
        )
        assert matching.mutant_protein_sequence == pair_joint[0].mutant_protein_sequence

    # collapse_cis=True retains both real haplotypes and member-aware lookup finds them accurately.
    collapsed = vc.effects(annotator=annotator, phase_resolver=resolver, collapse_cis=True)
    cftr_collapsed = [e for e in collapsed if e.transcript_id == "ENST00000003084"]
    assert len(cftr_collapsed) == 2
    assert len([e for e in collapsed.effects_for_variant(a) if e.transcript_id == "ENST00000003084"]) == 1
    assert len([e for e in collapsed.effects_for_variant(b) if e.transcript_id == "ENST00000003084"]) == 1
    assert len([e for e in collapsed.effects_for_variant(shared) if e.transcript_id == "ENST00000003084"]) == 2


def test_trans_bridge_prevented_for_generic_non_vcf_phase_resolver(tmp_path):
    """Any phase resolver reporting explicit False trans prevents chimeric merging (#841)."""
    from types import SimpleNamespace

    vc = _load_synthetic_phased_vcf(tmp_path, "generic_bridge", [
        "7 117530914 . G T . PASS . GT:PS 1|0:100",
        "7 117530915 . T A . PASS . GT:PS 0|1:100",
        "7 117531100 . T A . PASS . GT:PS 1|1:100",
    ])
    a, b, shared = vc

    def in_cis(x, y, transcript=None):
        pair = {x, y}
        if pair == {a, b}:
            return False
        if pair in ({a, shared}, {b, shared}):
            return True
        return None

    resolver = SimpleNamespace(in_cis=in_cis, phase_source="custom")
    effects = vc.effects(phase_resolver=resolver)
    cftr_joint = [
        e for e in effects
        if e.transcript_id == "ENST00000003084" and len(getattr(e, "variants", ())) > 1
    ]
    assert {tuple(v.start for v in e.variants) for e in cftr_joint} == {
        (117530914, 117531100),
        (117530915, 117531100),
    }


def test_unphased_hets_not_bridged_by_homozygous_site(tmp_path):
    """Unphased 0/1 variants sharing a 1/1 site must not be bridged into a 3-variant haplotype (#841)."""
    vc = _load_synthetic_phased_vcf(tmp_path, "unphased_bridge", [
        "7 117530914 . G T . PASS . GT:PS 0/1:.",
        "7 117530915 . T A . PASS . GT:PS 0/1:.",
        "7 117531100 . T A . PASS . GT:PS 1/1:.",
    ])
    a, b, shared = vc
    resolver = VCFPhaseResolver(vc, "S")
    assert [resolver.in_cis(x, y) for x, y in [(a, b), (a, shared), (b, shared)]] == [
        None, True, True
    ]
    effects = vc.effects(phase_resolver=resolver)
    cftr_joint = [
        e for e in effects
        if e.transcript_id == "ENST00000003084" and len(getattr(e, "variants", ())) > 1
    ]
    assert {tuple(v.start for v in e.variants) for e in cftr_joint} == {
        (117530914, 117531100),
        (117530915, 117531100),
    }


def test_vcf_phase_resolver_does_not_link_across_chromosomes(tmp_path):
    """Matching numeric PS values (or homozygous calls) on different chromosomes never imply cis (#842)."""
    vc = _load_synthetic_phased_vcf(tmp_path, "contigs", [
        "1 100 . A C . PASS . GT:PS 0|1:100",
        "1 110 . A C . PASS . GT:PS 0|1:100",
        "2 100 . A C . PASS . GT:PS 0|1:100",
        "2 110 . A C . PASS . GT:PS 1/1:100",
    ])
    a, same_chrom, other_chrom, other_chrom_hom = vc
    r = VCFPhaseResolver(vc, "S")
    assert r.in_cis(a, same_chrom) is True
    assert r.in_cis(a, other_chrom) is None
    assert r.in_cis(a, other_chrom_hom) is None
    assert r.in_cis(other_chrom_hom, a) is None
    assert [(v.contig, v.start) for v in r.phased_partners(a)] == [("1", 110)]


def test_partial_call_not_homozygous_and_does_not_force_cis(tmp_path):
    """Partially called ./1 is a carrier (for_sample) but not homozygous or deterministically cis (#843)."""
    vc = _load_synthetic_phased_vcf(tmp_path, "partial", [
        "1 100 . A C . PASS . GT ./1",
        "1 101 . A C . PASS . GT 1|0",
        "1 102 . A C . PASS . GT 1/1",
    ])
    partial, het, hom = vc
    r = VCFPhaseResolver(vc, "S")
    assert [v.start for v in vc.homozygous_alt_in("S")] == [102]
    assert [v.start for v in vc.for_sample("S")] == [100, 101, 102]
    assert r.in_cis(partial, het) is None
    assert r.in_cis(het, partial) is None
    assert r.in_cis(hom, het) is True
    assert r.in_cis(hom, partial) is True


def test_triploid_shared_alt_slot_is_cis(tmp_path):
    """Polyploid phased calls compare all ALT slots rather than only the first slot (#844)."""
    vc = _load_synthetic_phased_vcf(tmp_path, "triploid", [
        "1 100 . A C . PASS . GT:PS 1|1|0:100",
        "1 101 . A C . PASS . GT:PS 0|1|0:100",
        "1 102 . A C . PASS . GT:PS 0|0|1:100",
    ])
    a, b, c = vc
    r = VCFPhaseResolver(vc, "S")
    assert r.in_cis(a, b) is True
    assert [v.start for v in r.phased_partners(a)] == [101]
    assert r.in_cis(a, c) is False
    assert r.in_cis(b, c) is False


@pytest.mark.parametrize("left,right,expected", [
    ("1|0|.", "0|1|.", None),   # Both calls could carry ALT on the third copy.
    ("1|0|1", "0|1|1", True),
    ("1|0|0", "0|1|0", False),
    ("1|0|.", "1|0|.", True),   # An observed overlap takes precedence.
    ("1|0|.", "0|1|1", None),
    ("1|0|.", "0|1|0", False),
    ("1|0|.|0", "0|1|0|.", False),  # Missing copies cannot overlap.
])
def test_partial_polyploid_phase_requires_observed_or_impossible_overlap(
        tmp_path, left, right, expected):
    calls = _load_synthetic_phased_vcf(tmp_path, "partial", [
        f"1 100 . A C . PASS . GT:PS {left}:10",
        f"1 110 . G T . PASS . GT:PS {right}:10",
    ])
    a, b = calls
    resolver = VCFPhaseResolver(calls, "S")
    assert resolver.in_cis(a, b) is expected
    assert resolver.in_cis(b, a) is expected
    if expected is True:
        assert resolver.cis_groups([a, b]) == ((a, b),)
        assert resolver.phased_partners(a) == (b,)
    else:
        assert resolver.cis_groups([a, b]) == ()
        assert resolver.phased_partners(a) == ()


def test_shared_missing_copy_does_not_contradict_cis_in_another_source(tmp_path):
    uncertain = _load_synthetic_phased_vcf(tmp_path, "uncertain", [
        "1 100 . A C . PASS . GT:PS 1|0|.:10",
        "1 110 . G T . PASS . GT:PS 0|1|.:10",
    ])
    together = _load_synthetic_phased_vcf(tmp_path, "together", [
        "1 100 . A C . PASS . GT:PS 1|0|.:20",
        "1 110 . G T . PASS . GT:PS 1|0|.:20",
    ])
    a, b = uncertain
    for calls in (uncertain.union(together), together.union(uncertain)):
        resolver = VCFPhaseResolver(calls, "S")
        assert resolver.in_cis(a, b) is True
        assert resolver.cis_groups([a, b]) == ((a, b),)


def test_gt_only_phased_records_share_implicit_chromosome_phase_set(tmp_path):
    """Phased GT-only records without PS share an implicit chromosome-wide phase set (#845)."""
    for explicit in (False, True):
        fmt = "GT:PS" if explicit else "GT"
        suffix = ":100" if explicit else ""
        vc = _load_synthetic_phased_vcf(tmp_path, f"implicit_{explicit}", [
            f"1 100 . A C . PASS . {fmt} 0|1{suffix}",
            f"1 101 . A C . PASS . {fmt} 0|1{suffix}",
            f"1 102 . A C . PASS . {fmt} 1|0{suffix}",
            "1 103 . A C . PASS . GT 0/1",
            "2 100 . A C . PASS . GT 0|1",
        ])
        a, b, c, unphased, other_chr = vc
        r = VCFPhaseResolver(vc, "S")
        assert r.in_cis(a, b) is True
        assert r.in_cis(a, c) is False
        assert r.in_cis(a, unphased) is None
        assert r.in_cis(a, other_chr) is None


def test_homozygous_paired_with_no_call_returns_none_not_false(tmp_path):
    """A complete no-call ./. paired with 1/1 is undetermined (None), never trans (False) (#848)."""
    vc = _load_synthetic_phased_vcf(tmp_path, "nocall", [
        "1 100 . A C . PASS . GT 1/1",
        "1 101 . A C . PASS . GT ./.",
        "1 102 . A C . PASS . GT 0/1",
    ])
    hom, missing, het = vc
    r = VCFPhaseResolver(vc, "S")
    assert r.in_cis(hom, missing) is None
    assert r.in_cis(missing, hom) is None
    assert r.in_cis(het, missing) is None
    assert r.in_cis(hom, het) is True


def test_union_of_single_sample_vcfs_preserves_both_samples_order_independently(tmp_path):
    """Unioning two single-sample VCFs preserves both samples' genotypes and ALT indices (#846)."""
    a = _load_synthetic_phased_vcf(tmp_path, "a", [
        "1 100 . A C . PASS . GT 0/0",
    ], sample="A")
    # Put A>C as the 2nd ALT in sample B's VCF to verify alt_allele_index also comes from B's source!
    b = _load_synthetic_phased_vcf(tmp_path, "b", [
        "1 100 . A G,C . PASS . GT 0/2",
    ], sample="B")
    v_ac = a[0]
    for union in (a.union(b), b.union(a)):
        assert union.samples == ["A", "B"]
        assert union.genotype(v_ac, "A").raw_gt == "0/0"
        assert union.genotype(v_ac, "B").raw_gt == "0/2"
        from varcode import Zygosity
        assert union.zygosity(v_ac, "A") is Zygosity.ABSENT
        assert union.zygosity(v_ac, "B") is Zygosity.HETEROZYGOUS


@pytest.fixture
def repeated_calls(tmp_path):
    path = tmp_path / "repeat.vcf"
    path.write_text(
        "##fileformat=VCFv4.3\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "1\t100\tfirst\tA\tC\t.\tPASS\t.\tGT\t0/1\n"
        "1\t100\tsecond\tA\tC\t.\tPASS\t.\tGT\t1/1\n"
    )
    return load_vcf(path, genome=81, distinct=False)


@pytest.mark.parametrize("roundtrip", [
    pytest.param(lambda vc: vc, id="original"),
    pytest.param(lambda vc: VariantCollection.from_json(vc.to_json()), id="json"),
    pytest.param(lambda vc: pickle.loads(pickle.dumps(vc)), id="pickle"),
    pytest.param(deepcopy, id="deepcopy"),
])
def test_duplicate_vcf_records_with_distinct_false_preserve_per_row_metadata(repeated_calls, roundtrip):
    """Each row keeps its ID and genotype across serialization (#847, #861, #862)."""
    vc = roundtrip(repeated_calls)
    assert len(vc) == 2
    assert [(vc.metadata[v]["id"], vc.genotype(v, "S").raw_gt) for v in vc] == [
        ("first", "0/1"),
        ("second", "1/1"),
    ]
    # Fresh value-equal Variant cannot distinguish the two conflicting rows -> raises explicitly.
    fresh = Variant("1", 100, "A", "C", genome=81)
    with pytest.raises(ValueError, match="Ambiguous metadata lookup"):
        _ = vc.metadata[fresh]
    with pytest.raises(ValueError, match="Ambiguous metadata lookup"):
        vc.genotype(fresh, "S")


@pytest.mark.parametrize("positions", [[1], [1, 0]])
def test_json_matches_reordered_or_filtered_vcf_records(repeated_calls, positions):
    subset = repeated_calls.clone_with_new_elements(repeated_calls[i] for i in positions)
    restored = VariantCollection.from_json(subset.to_json())
    assert [restored.metadata[v]["id"] for v in restored] == [
        ["first", "second"][i] for i in positions
    ]
    assert [restored.genotype(v, "S").raw_gt for v in restored] == [
        ["0/1", "1/1"][i] for i in positions
    ]
    assert restored.metadata == repeated_calls.metadata


@pytest.mark.parametrize("annotator", ["dna"])
def test_triploid_pairwise_cis_triangle_emits_real_per_copy_pairs_not_triple(tmp_path, annotator):
    """Triploid 1|1|0, 0|1|1, 1|0|1 in one PS emits AB, AC, BC and never absent ABC (#851)."""
    vc = _load_synthetic_phased_vcf(tmp_path, "triploid_triangle", [
        "7 117530914 . G T . PASS . GT:PS 1|1|0:100",
        "7 117530915 . T A . PASS . GT:PS 0|1|1:100",
        "7 117531100 . T A . PASS . GT:PS 1|0|1:100",
    ])
    a, b, c = vc
    resolver = VCFPhaseResolver(vc, "S")
    assert [resolver.in_cis(x, y) for x, y in [(a, b), (b, c), (a, c)]] == [True, True, True]

    expected_groups = {
        (117530914, 117530915),
        (117530914, 117531100),
        (117530915, 117531100),
    }

    collapsed = vc.effects(annotator=annotator, phase_resolver=resolver, collapse_cis=True)
    cftr = [e for e in collapsed if e.transcript_id == "ENST00000003084"]
    assert len(cftr) == 3
    assert {tuple(v.start for v in e.variants) for e in cftr} == expected_groups
    assert not any(len(e.variants) == 3 for e in cftr)

    # Each emitted per-copy haplotype matches annotating that pair independently.
    for pair in ([a, b], [a, c], [b, c]):
        subset = vc.filter(lambda v, p=pair: v in p)
        pair_joint = [
            e for e in subset.effects(annotator=annotator, phase_resolver=resolver, collapse_cis=True)
            if e.transcript_id == "ENST00000003084"
        ]
        assert len(pair_joint) == 1
        matching = next(
            e for e in cftr if tuple(e.variants) == tuple(pair_joint[0].variants)
        )
        assert type(matching) is type(pair_joint[0])
        assert matching.mutant_protein_sequence == pair_joint[0].mutant_protein_sequence

    # Member-aware lookups find the exact 2 copies carrying each variant.
    for variant in (a, b, c):
        member_cftr = [
            e for e in collapsed.effects_for_variant(variant)
            if e.transcript_id == "ENST00000003084"
        ]
        assert len(member_cftr) == 2


def test_polyploid_per_copy_grouping_handles_subset_copies_uncalled_and_hom(tmp_path):
    """Per-copy VCF grouping preserves distinct subset copies, suppresses uncalled subsets, and attaches homs (#851)."""
    # 1) Triploid + homozygous alt without explicit PS (implicit chromosome-wide PS).
    vc_hom = _load_synthetic_phased_vcf(tmp_path, "triploid_hom", [
        "7 117530914 . G T . PASS . GT 1|1|0",
        "7 117530915 . T A . PASS . GT 0|1|1",
        "7 117531100 . T A . PASS . GT 1|0|1",
        "7 117531114 . G T . PASS . GT 1|1|1",
    ])
    r_hom = VCFPhaseResolver(vc_hom, "S")
    assert [tuple(v.start for v in g) for g in r_hom.cis_groups(list(vc_hom))] == [
        (117530914, 117530915, 117531114),
        (117530914, 117531100, 117531114),
        (117530915, 117531100, 117531114),
    ]

    # 2) Copy 0 genuinely carries (A, B) while Copy 1 carries (A, B, C) -> keep both!
    vc_subset = _load_synthetic_phased_vcf(tmp_path, "triploid_subset", [
        "7 117530914 . G T . PASS . GT:PS 1|1|0:100",
        "7 117530915 . T A . PASS . GT:PS 1|1|0:100",
        "7 117531100 . T A . PASS . GT:PS 0|1|0:100",
    ])
    r_subset = VCFPhaseResolver(vc_subset, "S")
    assert [tuple(v.start for v in g) for g in r_subset.cis_groups(list(vc_subset))] == [
        (117530914, 117530915),
        (117530914, 117530915, 117531100),
    ]

    # 3) Copy 0 has C uncalled ('.') -> do not assert a distinct copy lacking C.
    vc_uncalled = _load_synthetic_phased_vcf(tmp_path, "triploid_uncalled", [
        "7 117530914 . G T . PASS . GT:PS 1|1|0:100",
        "7 117530915 . T A . PASS . GT:PS 1|1|0:100",
        "7 117531100 . T A . PASS . GT:PS .|1|0:100",
    ])
    r_uncalled = VCFPhaseResolver(vc_uncalled, "S")
    assert [tuple(v.start for v in g) for g in r_uncalled.cis_groups(list(vc_uncalled))] == [
        (117530914, 117530915, 117531100),
    ]

    # 4) Mixed ploidies within the same PS do not claim cis or merge across ploidies.
    vc_mixed = _load_synthetic_phased_vcf(tmp_path, "mixed_ploidy", [
        "7 117530914 . G T . PASS . GT:PS 1|0:100",
        "7 117530915 . T A . PASS . GT:PS 1|0|0:100",
    ])
    r_mixed = VCFPhaseResolver(vc_mixed, "S")
    assert r_mixed.in_cis(vc_mixed[0], vc_mixed[1]) is None
    assert r_mixed.cis_groups(list(vc_mixed)) == ()

    # 5) Diploid 1|0 + two 1/1 sites emits both Copy 0 (A+H1+H2) and Copy 1 (H1+H2).
    vc_dip_hom = _load_synthetic_phased_vcf(tmp_path, "diploid_two_hom", [
        "7 117530914 . G T . PASS . GT:PS 1|0:100",
        "7 117531100 . T A . PASS . GT 1/1",
        "7 117531114 . G T . PASS . GT 1/1",
    ])
    r_dip_hom = VCFPhaseResolver(vc_dip_hom, "S")
    assert [tuple(v.start for v in g) for g in r_dip_hom.cis_groups(list(vc_dip_hom))] == [
        (117530914, 117531100, 117531114),
        (117531100, 117531114),
    ]


@pytest.mark.parametrize("annotator", ["dna"])
def test_mixed_germline_somatic_triploid_recovers_both_somatic_copies(tmp_path, annotator):
    """Germline background A (1|1|0) + B (0|1|1) with somatic C (1|0|1) matches independent AC and BC copies (#853)."""
    from varcode import GermlineContext, VariantCollection
    from varcode.effects import Substitution

    vc = _load_synthetic_phased_vcf(tmp_path, "mixed_triploid", [
        "7 117530914 . G T . PASS . GT:PS 1|1|0:100",
        "7 117530915 . T A . PASS . GT:PS 0|1|1:100",
        "7 117531100 . T A . PASS . GT:PS 1|0|1:100",
    ])
    a, b, c = vc
    resolver = VCFPhaseResolver(vc, "S")

    def _cftr_effect(germline_members, phase_resolver_obj=resolver):
        effects = VariantCollection([c]).effects(
            annotator=annotator,
            germline=GermlineContext.from_variants(germline_members),
            phase_resolver=phase_resolver_obj,
        )
        return next(e for e in effects if e.transcript_id == "ENST00000003084")

    combined = _cftr_effect([a, b])
    # Annotating each somatic-bearing chromosome copy independently (Copy 0: A+C, Copy 2: B+C).
    vc_copy0 = _load_synthetic_phased_vcf(tmp_path, "copy0", [
        "7 117530914 . G T . PASS . GT:PS 1|0:100",
        "7 117531100 . T A . PASS . GT:PS 1|0:100",
    ])
    vc_copy2 = _load_synthetic_phased_vcf(tmp_path, "copy2", [
        "7 117530915 . T A . PASS . GT:PS 1|0:100",
        "7 117531100 . T A . PASS . GT:PS 1|0:100",
    ])
    copy_a = _cftr_effect([vc_copy0[0]], VCFPhaseResolver(vc_copy0, "S"))
    copy_b = _cftr_effect([vc_copy2[0]], VCFPhaseResolver(vc_copy2, "S"))

    assert isinstance(combined, Substitution)
    assert combined.germline_phase_state == "phased"
    assert len(combined.candidates) == 2

    def _signature(effect):
        baseline_seq = (
            effect.baseline_transcript.mutant_protein_sequence
            if effect.baseline_transcript is not None
            else effect.original_protein_sequence
        )
        return (type(effect).__name__, baseline_seq, effect.mutant_protein_sequence)

    combined_sigs = {_signature(cand.effect) for cand in combined.candidates}
    expected_sigs = {_signature(copy_a), _signature(copy_b)}
    assert combined_sigs == expected_sigs
    assert all(len(mut) == 1480 and len(base) == 1480 for _, base, mut in combined_sigs)

    # With only [a] supplied alongside the triploid resolver, Copy 0 has A+C and Copy 2 has WT+C.
    only_a = _cftr_effect([a])
    wt_copy = _cftr_effect([], None)
    assert {_signature(cand.effect) for cand in only_a.candidates} == {
        _signature(copy_a),
        _signature(wt_copy),
    }


def test_mixed_germline_somatic_copy_phasing_edge_cases(tmp_path):
    """Diploid hom-somatic + compound-het germline, singleton WT copy, and mixed trans/unphased germline (#853)."""
    from varcode import GermlineContext, VariantCollection
    from varcode.effects import Substitution
    from varcode.germline_phasing import partition_germline_by_phase

    # 1) Diploid homozygous somatic (1|1) + compound-het germline (1|0, 0|1) reproduces AC and BC.
    vc_dip = _load_synthetic_phased_vcf(tmp_path, "mixed_dip_hom_som", [
        "7 117530914 . G T . PASS . GT:PS 1|0:100",
        "7 117530915 . T A . PASS . GT:PS 0|1:100",
        "7 117531100 . T A . PASS . GT:PS 1|1:100",
    ])
    a, b, c = vc_dip
    r_dip = VCFPhaseResolver(vc_dip, "S")
    combined = next(
        e for e in VariantCollection([c]).effects(
            germline=GermlineContext.from_variants([a, b]), phase_resolver=r_dip)
        if e.transcript_id == "ENST00000003084"
    )
    assert isinstance(combined, Substitution)
    assert len(combined.candidates) == 2
    assert all(len(cand.effect.mutant_protein_sequence) == 1480 for cand in combined.candidates)

    # 2) Triploid somatic on 2 copies where Copy 0 carries germline A and Copy 1 is WT at A.
    vc_wt = _load_synthetic_phased_vcf(tmp_path, "mixed_triploid_wt_copy", [
        "7 117530914 . G T . PASS . GT:PS 1|0|0:100",
        "7 117531100 . T A . PASS . GT:PS 1|1|0:100",
    ])
    g_a, som_c = vc_wt
    phase_wt = partition_germline_by_phase(som_c, [g_a], VCFPhaseResolver(vc_wt, "S"))
    assert set(phase_wt.cis_copies) == {(g_a,), ()}
    assert {(h.cis, h.phase_state) for h in phase_wt.hypotheses()} == {
        ((g_a,), "phased"),
        ((), "phased"),
    }

    # 3) Triploid somatic + two copy-phased germline + one trans germline + one unphased germline.
    vc_ext = _load_synthetic_phased_vcf(tmp_path, "mixed_triploid_ext", [
        "7 117530914 . G T . PASS . GT:PS 1|1|0:100",
        "7 117530915 . T A . PASS . GT:PS 0|1|1:100",
        "7 117531100 . T A . PASS . GT:PS 1|0|1:100",
        "7 117531114 . G T . PASS . GT:PS 0|1|0:100",
        "7 117531120 . G A . PASS . GT 0/1",
    ])
    ga, gb, sc, g_trans, g_unphased = vc_ext
    phase_ext = partition_germline_by_phase(
        sc, [ga, gb, g_trans, g_unphased], VCFPhaseResolver(vc_ext, "S"))
    assert phase_ext.cis_copies == ((ga,), (gb,))
    assert phase_ext.trans == (g_trans,)
    assert phase_ext.unphased == (g_unphased,)
    assert {h.cis for h in phase_ext.hypotheses()} == {
        (ga,),
        (ga, g_unphased),
        (gb,),
        (gb, g_unphased),
    }
    assert all(h.phase_state == "unknown" for h in phase_ext.hypotheses())


def phase_subset(tmp_path, name, rows, implicit=False):
    lines = VCF_BODY.splitlines()
    calls = [lines[5 + row] for row in rows]
    if implicit:
        calls = [line.replace("GT:PS", "GT").split(":")[0] for line in calls]
    path = tmp_path / (name + ".vcf")
    path.write_text("\n".join(lines[:5] + calls) + "\n")
    return load_vcf(str(path), genome=93)


@pytest.mark.parametrize("implicit", [False, True])
@pytest.mark.parametrize("row", [1, 2])
def test_phase_is_local_to_source_unless_joint_evidence(tmp_path, implicit, row):
    left = phase_subset(tmp_path, "left", [0, 5], implicit)
    right = phase_subset(tmp_path, "right", [row], implicit)
    a, hom = left
    b, = right
    phase = VCFPhaseResolver(left.union(right), "tumor")
    assert phase.in_cis(a, b) is None
    assert phase.cis_groups([a, b]) == ()
    assert phase.in_cis(hom, b) is True
    assert phase.cis_groups([hom, b]) == ((hom, b),)

    joint = phase_subset(tmp_path, "joint", [0, row], implicit)
    evidence = VCFPhaseResolver(joint, "tumor")
    assert evidence.in_cis(a, b) is (row == 1)
    assert evidence.cis_groups([a, b]) == (((a, b),) if row == 1 else ())


def test_shared_call_does_not_bridge_independent_vcfs(tmp_path):
    left = phase_subset(tmp_path, "left", [0, 1], implicit=True)
    right = phase_subset(tmp_path, "right", [1, 3], implicit=True)
    phase = VCFPhaseResolver(left.union(right), "tumor")
    a, b = left
    _, c = right
    assert phase.in_cis(a, c) is None
    assert phase.cis_groups([a, b, c]) == ((a, b), (b, c))


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("depth", [10, 20])
def test_depth_does_not_change_matched_normal_dna(tmp_path, reverse, depth):
    """#915. The two SNVs together match the compound tumor allele."""
    from varcode import GermlineContext, Zygosity, compare_variant_sequences

    header = (
        "##fileformat=VCFv4.3\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tT\n")
    joint, repeat = tmp_path / "joint.vcf", tmp_path / "repeat.vcf"
    a = "1\t2\ta\tC\tT\t.\tPASS\t.\tGT:PS:DP\t0|1:2:"
    b = "1\t3\tb\tG\tA\t.\tPASS\t.\tGT:PS:DP\t0|1:2:10\n"
    joint.write_text(header + a + "10\n" + b)
    repeat.write_text(header + a + str(depth) + "\n")
    files = [str(joint), str(repeat)]
    vc = GermlineContext.from_germline_vcf(
        files[::-1] if reverse else files, genome="GRCh37", distinct=False).variants
    for calls in (vc, VariantCollection.from_json(vc.to_json())):
        first, second = calls
        by_source = calls.genotype_calls(first, "T")
        assert by_source[str(joint)][0].total_depth == 10
        assert by_source[str(repeat)][0].total_depth == depth
        gt = calls.genotype(first, "T")
        assert gt.raw_gt == "0|1" and gt.phase_set == 2
        assert gt.total_depth == (10 if depth == 10 else None)
        assert calls.zygosity(first, "T") is Zygosity.HETEROZYGOUS
        assert list(calls.for_sample("T")) == list(calls)
        resolver = VCFPhaseResolver(calls, "T")
        assert resolver.in_cis(first, second) is True
        copies = resolver.cis_groups(list(calls), min_group_size=1)
        assert copies == ((first,), (first, second))
        tumor = Variant("1", 2, "CG", "TA", genome="GRCh37")
        assert compare_variant_sequences(
            tumor, copies[1], sequence_provider=lambda c, a, b: "ACGT"[a-1:b]).status == "equivalent"


@pytest.mark.parametrize("gt", ["0|1:200", "1|0:100", "1|0:200", "0/1:100"])
def test_independent_copy_order_and_phase_sets_do_not_erase_joint_evidence(tmp_path, gt):
    left = _load_synthetic_phased_vcf(tmp_path, "left", [
        "1 100 . A C . PASS . GT:PS 0|1:100",
        "1 110 . G T . PASS . GT:PS 0|1:100"])
    right = _load_synthetic_phased_vcf(tmp_path, "right", [
        f"1 100 . A C . PASS . GT:PS {gt}",
        f"1 120 . G T . PASS . GT:PS {gt}"])
    a, b = left
    _, c = right
    for vc in (left.union(right), right.union(left)):
        summary = vc.genotype(a, "S")
        assert summary.raw_gt == "0/1" and not summary.phased and summary.phase_set is None
        resolver = VCFPhaseResolver(vc, "S")
        assert resolver.in_cis(a, b) is True
        assert resolver.in_cis(a, c) is (None if "/" in gt else True)
        assert resolver.in_cis(b, c) is None
        assert resolver.cis_groups([a, b, c]) == (((a, b),) if "/" in gt else ((a, b), (a, c)))


@pytest.mark.parametrize("other_gt", ["0|0", "1|1", "1|0|0", ".|1"])
def test_discordant_genotypes_raise_instead_of_omitting_sites(tmp_path, other_gt):
    from varcode import GenotypeConflictError
    from varcode.phasing import query_cis_groups, query_in_cis

    left = _load_synthetic_phased_vcf(tmp_path, "left", [
        "1 100 . A C . PASS . GT 0|1", "1 110 . G T . PASS . GT 0|1"])
    right = _load_synthetic_phased_vcf(tmp_path, "right", [
        f"1 100 . A C . PASS . GT {other_gt}"])
    a, b = left
    for vc in (left.union(right), right.union(left)):
        resolver = VCFPhaseResolver(vc, "S")
        assert {gt.raw_gt for gt, idx in vc.genotype_calls(a, "S").values()} == {other_gt, "0|1"}
        with pytest.raises(GenotypeConflictError, match="Conflicting genotypes"):
            vc.genotype(a, "S")
        with pytest.raises(GenotypeConflictError):
            vc.for_sample("S")
        with pytest.raises(GenotypeConflictError):
            query_in_cis(resolver, a, b)
        with pytest.raises(GenotypeConflictError):
            query_cis_groups(resolver, [a, b])


@pytest.mark.parametrize("other_gt", ["0|1", "1|0"])
def test_relative_phase_conflict_requires_two_joint_calls(tmp_path, other_gt):
    from varcode import GenotypeConflictError

    left = _load_synthetic_phased_vcf(tmp_path, "left", [
        "1 100 . A C . PASS . GT 0|1", "1 110 . G T . PASS . GT 0|1"])
    right = _load_synthetic_phased_vcf(tmp_path, "right", [
        "1 100 . A C . PASS . GT 1|0", f"1 110 . G T . PASS . GT {other_gt}"])
    resolver = VCFPhaseResolver(left.union(right), "S")
    a, b = left
    if other_gt == "1|0":
        assert resolver.in_cis(a, b) is True
        assert resolver.cis_groups([a, b]) == ((a, b),)
    else:
        with pytest.raises(GenotypeConflictError, match="relative phase"):
            resolver.in_cis(a, b)
        with pytest.raises(GenotypeConflictError, match="relative phase"):
            resolver.cis_groups([a, b])


def test_allele_depth_quality_and_other_measurements_stay_source_specific(tmp_path):
    from varcode import Zygosity

    calls = []
    for name, ad, gq, score in [("left", "3,1,6", 42, 2), ("right", "7,2,1", 18, 5)]:
        path = tmp_path / (name + ".vcf")
        path.write_text(
            "##fileformat=VCFv4.3\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Depth by allele">\n'
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n'
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n'
            '##FORMAT=<ID=X,Number=1,Type=Integer,Description="Caller measurement">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            f"1\t2\ta\tC\tG,T\t.\tPASS\t.\tGT:AD:DP:GQ:X\t0|2:{ad}:10:{gq}:{score}\n")
        calls.append(load_vcf(str(path), genome=81))
    vc = calls[0].union(calls[1])
    target, = vc.for_sample("S")
    gt = vc.genotype(target, "S")
    assert target.alt == "T" and vc.zygosity(target, "S") is Zygosity.HETEROZYGOUS
    assert gt.raw_gt == "0|2" and gt.total_depth == 10
    assert gt.genotype_quality is None and gt.allele_depths is None
    assert {(index, call.depth_for_alt(index), call.genotype_quality)
            for call, index in vc.genotype_calls(target, "S").values()} == {(2, 6, 42), (2, 1, 18)}
