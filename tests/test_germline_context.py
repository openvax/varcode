# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Tests for :class:`varcode.germline.GermlineContext`: constructors,
validation, completeness flag, window-based lookup. Effect-side logic
is tested in ``test_germline_effects.py``.
"""
from __future__ import annotations

import os
import tempfile
import warnings

import pytest

from varcode import (
    GenomeBuildMismatchError,
    GermlineContext,
    SampleNotFoundError,
    Completeness,
    Variant,
    load_vcf,
)
from varcode.variant_collection import VariantCollection


# --------------------------------------------------------------------
# Completeness enum
# --------------------------------------------------------------------


class TestCompleteness:
    """The completeness flag is the load-bearing piece for correctness:
    a downstream caller deciding whether absence-of-a-call means
    ref/ref needs to read it, so its values must be stable and
    comparable."""

    def test_distinct_values(self):
        # All four states distinguishable.
        assert len({Completeness.COMPLETE, Completeness.SPARSE,
                    Completeness.HOTSPOTS_ONLY, Completeness.EMPTY}) == 4

    def test_round_trip_via_value(self):
        # Stable string identifiers — important for serialization
        # to CSVs / JSON evidence dicts in later slices.
        for s in Completeness:
            assert Completeness(s.value) is s


# --------------------------------------------------------------------
# Empty context
# --------------------------------------------------------------------


class TestEmptyContext:
    def test_empty_is_falsy(self):
        ctx = GermlineContext.empty()
        assert not ctx
        assert len(ctx) == 0
        assert ctx.completeness is Completeness.EMPTY

    def test_empty_has_no_reference(self):
        # No claim about reference build for an empty context — we
        # don't want to falsely block a cross-VCF validation just
        # because a default crept in.
        assert GermlineContext.empty().reference_name is None

    def test_empty_lookup_returns_empty_tuple(self):
        ctx = GermlineContext.empty()
        # Window lookup on an empty context is well-defined — no
        # exceptions, just empty tuple. Lets callers treat the empty
        # case the same as the no-overlap case in their loops.
        assert ctx.variants_in_window("1", 1, 1_000_000) == ()


# --------------------------------------------------------------------
# from_variants — direct construction
# --------------------------------------------------------------------


class TestFromVariants:
    def _v(self, **kwargs):
        defaults = dict(contig="1", start=100, ref="A", alt="T",
                        genome="GRCh38")
        defaults.update(kwargs)
        return Variant(**defaults)

    def test_accepts_iterable(self):
        ctx = GermlineContext.from_variants(
            [self._v()], reference_name="GRCh38")
        assert len(ctx) == 1

    def test_accepts_existing_collection(self):
        vc = VariantCollection([self._v()])
        ctx = GermlineContext.from_variants(vc, reference_name="GRCh38")
        # Reusing the same collection — no copy.
        assert ctx.variants is vc

    def test_default_completeness_is_complete(self):
        ctx = GermlineContext.from_variants(
            [self._v()], reference_name="GRCh38")
        assert ctx.completeness is Completeness.COMPLETE

    def test_completeness_override(self):
        ctx = GermlineContext.from_variants(
            [self._v()],
            completeness=Completeness.SPARSE,
            reference_name="GRCh38")
        assert ctx.completeness is Completeness.SPARSE

    def test_metadata_passes_through(self):
        ctx = GermlineContext.from_variants(
            [self._v()],
            metadata={"caller": "DeepVariant", "version": "1.6"},
            reference_name="GRCh38")
        assert ctx.metadata["caller"] == "DeepVariant"

    def test_reference_inferred_from_variants_when_consistent(self):
        ctx = GermlineContext.from_variants([self._v()])
        # Variants all carry GRCh38 genome → context picks it up.
        assert ctx.reference_name == "GRCh38"


# --------------------------------------------------------------------
# Window lookup
# --------------------------------------------------------------------


class TestWindowLookup:
    """Germline-aware effect prediction calls the window lookup once
    per (somatic, transcript) pair — pin the boundary cases."""

    def _ctx(self, variants):
        return GermlineContext.from_variants(
            variants, reference_name="GRCh38")

    def _v(self, contig, start, ref="A", alt="T"):
        return Variant(contig=contig, start=start, ref=ref, alt=alt,
                       genome="GRCh38")

    def test_overlap_returns_variant(self):
        v = self._v("1", 100)
        ctx = self._ctx([v])
        assert v in ctx.variants_in_window("1", 50, 150)

    def test_inclusive_lower_bound(self):
        v = self._v("1", 100)
        ctx = self._ctx([v])
        # Window starts exactly at the variant.
        assert ctx.variants_in_window("1", 100, 200) == (v,)

    def test_inclusive_upper_bound(self):
        v = self._v("1", 100)
        ctx = self._ctx([v])
        # Window ends exactly at the variant.
        assert ctx.variants_in_window("1", 50, 100) == (v,)

    def test_outside_window_excluded(self):
        v = self._v("1", 100)
        ctx = self._ctx([v])
        assert ctx.variants_in_window("1", 200, 300) == ()
        assert ctx.variants_in_window("1", 1, 50) == ()

    def test_other_contig_excluded(self):
        ctx = self._ctx([self._v("1", 100)])
        assert ctx.variants_in_window("2", 50, 150) == ()
        assert ctx.variants_in_window("X", 50, 150) == ()

    def test_multiple_variants_in_window(self):
        vs = [self._v("1", 100), self._v("1", 110), self._v("1", 105)]
        ctx = self._ctx(vs)
        result = ctx.variants_in_window("1", 95, 115)
        assert len(result) == 3

    def test_index_is_cached(self):
        v = self._v("1", 100)
        ctx = self._ctx([v])
        # First call builds the index; cache attribute appears.
        ctx.variants_in_window("1", 50, 150)
        cached = ctx._index_cache
        # Second call returns the same index dict (no rebuild).
        ctx.variants_in_window("1", 50, 150)
        assert ctx._index_cache is cached

    def test_returned_value_is_tuple(self):
        # Tuple → callers can safely cache/share without worrying
        # about downstream mutation.
        v = self._v("1", 100)
        ctx = self._ctx([v])
        result = ctx.variants_in_window("1", 50, 150)
        assert isinstance(result, tuple)

    def test_deletion_spanning_window_lower_bound(self):
        # Multi-base deletion (11 bp ref -> 1 bp alt trims anchor to [91, 100]):
        # overlaps [100, 110] at its inclusive upper end, does not overlap [101, 110].
        deletion = self._v("1", 90, ref="A" * 11, alt="A")
        assert deletion.start == 91
        assert deletion.end == 100
        ctx = self._ctx([deletion])
        assert ctx.variants_in_window("1", 95, 110) == (deletion,)
        assert ctx.variants_in_window("1", 100, 110) == (deletion,)
        assert ctx.variants_in_window("1", 101, 110) == ()

    def test_insertion_and_mnv_overlap(self):
        ins = self._v("1", 100, ref="A", alt="ACGTT")
        pure_ins = self._v("1", 120, ref="", alt="GT")
        mnv = self._v("1", 150, ref="ACGT", alt="TGCA")
        ctx = self._ctx([mnv, pure_ins, ins])
        assert ctx.variants_in_window("1", 100, 100) == (ins,)
        assert ctx.variants_in_window("1", 120, 120) == (pure_ins,)
        assert ctx.variants_in_window("1", 153, 160) == (mnv,)
        assert ctx.variants_in_window("1", 154, 160) == ()

    def test_inverted_window_returns_empty(self):
        ctx = self._ctx([self._v("1", 100)])
        assert ctx.variants_in_window("1", 150, 50) == ()

    def test_mixed_spans_and_upstream_large_deletion_match_brute_force(self):
        class _SpanStub:
            def __init__(self, contig, start, end):
                self.contig = contig
                self.start = start
                self.end = end

        variants = [
            _SpanStub("1", 100, 10_000_000),      # 10 Mb upstream deletion
            _SpanStub("1", 500, 500),             # SNV nested inside deletion
            _SpanStub("1", 10_000_000, None),     # missing end -> falls back to start
            _SpanStub("1", 20_000_000, 20_000_050),
            _SpanStub("1", 20_000_010, 20_000_010),
            _SpanStub("1", 20_000_020, 20_000_500),
            _SpanStub("1", 20_000_100, 20_000_100),
            _SpanStub("1", 20_001_000, 20_001_000),
        ]
        ctx = GermlineContext(
            variants=variants,
            completeness=Completeness.COMPLETE,
            reference_name="GRCh38",
        )
        windows = [
            (1, 50),
            (50, 100),
            (400, 600),
            (9_999_999, 10_000_005),
            (10_000_001, 19_999_999),
            (20_000_030, 20_000_040),
            (20_000_050, 20_000_050),
            (20_000_051, 20_000_120),
            (20_000_600, 20_001_500),
        ]
        for start, end in windows:
            expected = tuple(
                v for v in sorted(variants, key=lambda x: x.start)
                if v.start <= end and (v.end or v.start) >= start
            )
            assert ctx.variants_in_window("1", start, end) == expected

    def test_window_lookup_skips_preceding_variants_in_log_time(self):
        # Regression test for #812: querying near the end of a large contig
        # must not scan from index 0, even when a multi-megabase deletion
        # sits upstream on the same chromosome.
        class _SpanStub:
            __slots__ = ("contig", "start", "end")

            def __init__(self, contig, start, end):
                self.contig = contig
                self.start = start
                self.end = end

        class _CountingList(list):
            def __init__(self, items):
                super().__init__(items)
                self.getitem_count = 0

            def __getitem__(self, idx):
                self.getitem_count += 1
                return super().__getitem__(idx)

        variants = [_SpanStub("15", 100, 10_000_000)]
        variants.extend(
            _SpanStub("15", 20_000_000 + i * 10, 20_000_000 + i * 10)
            for i in range(50_000)
        )
        ctx = GermlineContext(
            variants=variants,
            completeness=Completeness.COMPLETE,
            reference_name="GRCh38",
        )
        # Prime the index, then wrap the indexed ends list to verify O(k) scan.
        ctx.variants_in_window("15", 20_499_900, 20_499_950)
        starts, ends, prefix_max_ends, ordered = ctx._index_cache["15"]
        counted_ends = _CountingList(ends)
        ctx._index_cache["15"] = (starts, counted_ends, prefix_max_ends, ordered)

        hits = ctx.variants_in_window("15", 20_499_900, 20_499_950)
        assert [v.start for v in hits] == [
            20_499_900, 20_499_910, 20_499_920,
            20_499_930, 20_499_940, 20_499_950,
        ]
        # Only the 6 overlapping candidates should be inspected, not all 50,001.
        assert counted_ends.getitem_count == 6

        # Querying in a gap past the 10 Mb upstream deletion inspects zero entries.
        counted_ends.getitem_count = 0
        assert ctx.variants_in_window("15", 15_000_000, 15_000_100) == ()
        assert counted_ends.getitem_count == 0

    def test_chr_prefix_mismatch_normalizes_in_lookup_and_effects(self):
        # Regression test for #815: Variant("chr15", ..., genome=ensembl_grch38)
        # retains contig="chr15" while transcripts and Ensembl variants use "15".
        from pyensembl import cached_release
        from varcode import detect_germline_overlap

        grch38 = cached_release(81)
        v_som = Variant("7", 117_531_100, "T", "A", genome=grch38)
        v_germ_chr = Variant("chr7", 117_531_101, "T", "C", genome=grch38)
        assert v_germ_chr.contig == "chr7"
        assert v_som.contig == "7"

        ctx = GermlineContext.from_variants([v_germ_chr], reference_name="GRCh38")
        assert ctx.variants_in_window("7", 117_531_095, 117_531_110) == (v_germ_chr,)
        assert ctx.variants_in_window("chr7", 117_531_095, 117_531_110) == (v_germ_chr,)

        # Identical allele across chr-prefix mismatch is recognized as overlap.
        v_som_chr = Variant("chr7", 117_531_100, "T", "A", genome=grch38)
        assert detect_germline_overlap(v_som, [v_som_chr]) is True

        # End-to-end effect prediction sees the chr-prefixed germline variant.
        tx = grch38.transcript_by_id("ENST00000003084")
        eff = v_som.effect_on_transcript(tx, germline=ctx)
        assert len(eff.candidates) == 2

    def test_mitochondrial_contig_normalization_respects_grch37_vs_grch38(self):
        # GRCh38: chrM and MT are both rCRS -> align.
        g_38 = Variant("chrM", 100, "A", "G", genome="GRCh38", convert_ucsc_contig_names=False)
        ctx_38 = GermlineContext.from_variants([g_38], reference_name="GRCh38")
        assert ctx_38.variants_in_window("MT", 90, 110) == (g_38,)
        assert ctx_38.variants_in_window("chrM", 90, 110) == (g_38,)

        # GRCh37: non-rCRS chrM (NC_001807) must NOT match rCRS MT.
        g_37 = Variant("chrM", 100, "A", "G", genome="GRCh37", convert_ucsc_contig_names=False)
        ctx_37 = GermlineContext.from_variants([g_37], reference_name="GRCh37")
        assert ctx_37.variants_in_window("MT", 90, 110) == ()
        assert ctx_37.variants_in_window("chrM", 90, 110) == (g_37,)

        # GRCh37 with chrm_is_rcrs=True DOES align with MT.
        g_37_rcrs = Variant(
            "chrM", 100, "A", "G", genome="GRCh37",
            convert_ucsc_contig_names=False, chrm_is_rcrs=True)
        ctx_37_rcrs = GermlineContext.from_variants([g_37_rcrs], reference_name="GRCh37")
        assert ctx_37_rcrs.variants_in_window("MT", 90, 110) == (g_37_rcrs,)


# --------------------------------------------------------------------
# Cross-VCF validation
# --------------------------------------------------------------------


class TestValidateAgainst:
    def _v(self, genome):
        return Variant(contig="1", start=100, ref="A", alt="T",
                       genome=genome)

    def test_matching_reference_passes(self):
        germ = GermlineContext.from_variants(
            [self._v("GRCh38")], reference_name="GRCh38")
        somatic = VariantCollection([self._v("GRCh38")])
        # No exception → pass.
        germ.validate_against(somatic)

    def test_mismatched_reference_raises(self):
        germ = GermlineContext.from_variants(
            [self._v("GRCh38")], reference_name="GRCh38")
        somatic = VariantCollection([self._v("GRCh37")])
        with pytest.raises(GenomeBuildMismatchError) as exc_info:
            germ.validate_against(somatic)
        # Error carries both names so the user can see what mismatched.
        assert exc_info.value.somatic_reference == "GRCh37"
        assert exc_info.value.germline_reference == "GRCh38"

    def test_mismatch_opt_out_via_validate_reference_false(self):
        """For users who've explicitly lifted over one VCF into the
        other's build and know they're in sync. The hard error is the
        default; the opt-out is one kwarg."""
        germ = GermlineContext.from_variants(
            [self._v("GRCh38")], reference_name="GRCh38")
        somatic = VariantCollection([self._v("GRCh37")])
        # No exception even with a clear mismatch.
        germ.validate_against(somatic, validate_reference=False)

    def test_unknown_reference_skips_check(self):
        """If we couldn't determine either reference, we can't validate.
        Don't raise on uncertainty — just no-op."""
        germ = GermlineContext.from_variants([self._v("GRCh38")])
        # Manually wipe the reference (simulates a context built from
        # variants with no genome attribute).
        object.__setattr__(germ, "reference_name", None)
        somatic = VariantCollection([self._v("GRCh37")])
        # No raise — we don't know enough to claim mismatch.
        germ.validate_against(somatic)

    def test_warns_on_empty_context_with_non_empty_completeness(self):
        """A COMPLETE-flagged context with zero variants is almost
        always a wrong-file or filter-too-aggressive bug. We don't
        want this to silently pass — warn so the user investigates."""
        germ = GermlineContext.from_variants(
            [], completeness=Completeness.COMPLETE,
            reference_name="GRCh38")
        somatic = VariantCollection([self._v("GRCh38")])
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter("always")
            germ.validate_against(somatic)
        assert any(
            "zero variants" in str(w.message)
            for w in captured), (
                "Expected zero-variants warning, got %s" % [
                    str(w.message) for w in captured])

    def test_no_warning_on_genuinely_empty_context(self):
        """An EMPTY-flagged context is the explicit fallback shape;
        the user has opted into reference-relative annotation.
        Warning here would be noise."""
        germ = GermlineContext.empty()
        somatic = VariantCollection([self._v("GRCh38")])
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter("always")
            germ.validate_against(somatic)
        assert not any(
            "zero variants" in str(w.message) for w in captured)

    def test_no_warning_when_chr_prefix_normalizes_to_somatic_contig(self):
        germ = GermlineContext.from_variants(
            [Variant("chr1", 100, "A", "T", genome="GRCh38",
                     convert_ucsc_contig_names=False)],
            reference_name="GRCh38",
        )
        somatic = VariantCollection([self._v("GRCh38")])
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter("always")
            germ.validate_against(somatic)
        assert not captured

    def test_warns_on_grch37_non_rcrs_chrm_vs_mt_mismatch(self):
        germ = GermlineContext.from_variants(
            [Variant("chrM", 100, "A", "G", genome="GRCh37",
                     convert_ucsc_contig_names=False)],
            reference_name="GRCh37",
        )
        somatic = VariantCollection([
            Variant("MT", 100, "A", "G", genome="GRCh37")
        ])
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter("always")
            germ.validate_against(somatic)
        assert any("disjoint contig naming" in str(w.message) for w in captured)

    def test_warns_on_unrecognized_accession_vs_ensembl_contig(self):
        germ = GermlineContext.from_variants(
            [Variant("NC_000015.10", 100, "A", "G", genome="GRCh38",
                     convert_ucsc_contig_names=False)],
            reference_name="GRCh38",
        )
        somatic = VariantCollection([
            Variant("15", 100, "A", "G", genome="GRCh38")
        ])
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter("always")
            germ.validate_against(somatic)
        assert any("disjoint contig naming" in str(w.message) for w in captured)

    def test_no_warning_on_same_style_different_chromosomes(self):
        germ = GermlineContext.from_variants(
            [Variant("1", 100, "A", "G", genome="GRCh38")],
            reference_name="GRCh38",
        )
        somatic = VariantCollection([
            Variant("7", 100, "A", "G", genome="GRCh38")
        ])
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter("always")
            germ.validate_against(somatic)
        assert not captured


# --------------------------------------------------------------------
# from_germline_vcf — load path
# --------------------------------------------------------------------


def _write_vcf(body):
    fd, path = tempfile.mkstemp(suffix=".vcf")
    with os.fdopen(fd, "w") as f:
        f.write(body)
    return path


class TestFromGermlineVCF:
    def test_loads_full_call_set(self):
        body = (
            "##fileformat=VCFv4.2\n"
            "##reference=GRCh38\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "1\t100\t.\tA\tT\t100\tPASS\t.\n"
            "1\t200\t.\tC\tG\t100\tPASS\t.\n"
        )
        path = _write_vcf(body)
        try:
            ctx = GermlineContext.from_germline_vcf(
                path, genome="GRCh38")
        finally:
            os.unlink(path)
        assert len(ctx) == 2
        assert ctx.completeness is Completeness.COMPLETE
        assert ctx.reference_name == "GRCh38"

    def test_warns_on_zero_variant_load(self):
        """The most common 'wrong file' symptom — a VCF with no
        records. Catching this at load time saves debugging cycles
        downstream when every somatic variant comes back
        reference-relative."""
        body = (
            "##fileformat=VCFv4.2\n"
            "##reference=GRCh38\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        )
        path = _write_vcf(body)
        try:
            with warnings.catch_warnings(record=True) as captured:
                warnings.simplefilter("always")
                ctx = GermlineContext.from_germline_vcf(
                    path, genome="GRCh38")
        finally:
            os.unlink(path)
        assert len(ctx) == 0
        assert any("zero variants" in str(w.message) for w in captured)


# --------------------------------------------------------------------
# from_multi_sample_vcf
# --------------------------------------------------------------------


class TestFromMultiSampleVCF:
    def _multi_sample_body(self):
        return (
            "##fileformat=VCFv4.2\n"
            "##reference=GRCh38\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"genotype\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOR\n"
            "1\t100\t.\tA\tT\t100\tPASS\t.\tGT\t0/1\t0/1\n"
            "1\t200\t.\tC\tG\t100\tPASS\t.\tGT\t0/0\t0/1\n"
            "1\t300\t.\tG\tA\t100\tPASS\t.\tGT\t0/1\t1/1\n"
        )

    def test_extracts_calls_for_named_sample(self):
        """The NORMAL column has calls at positions 100 and 300 (GT
        non-ref) but not 200 (GT 0/0). Extracting NORMAL should give
        us those two."""
        path = _write_vcf(self._multi_sample_body())
        try:
            ctx = GermlineContext.from_multi_sample_vcf(
                path, sample="NORMAL",
                completeness=Completeness.SPARSE,
                genome="GRCh38")
        finally:
            os.unlink(path)
        assert len(ctx) == 2
        starts = {v.start for v in ctx}
        assert starts == {100, 300}

    def test_completeness_is_required(self):
        """Multi-sample VCFs from somatic callers are sparse; pure-
        germline multi-sample VCFs are complete. Forcing the caller
        to declare prevents a class of correctness bugs."""
        path = _write_vcf(self._multi_sample_body())
        try:
            with pytest.raises(TypeError):
                # Missing required keyword-only arg: completeness=
                GermlineContext.from_multi_sample_vcf(
                    path, sample="NORMAL", genome="GRCh38")
        finally:
            os.unlink(path)

    def test_unknown_sample_raises(self):
        path = _write_vcf(self._multi_sample_body())
        try:
            with pytest.raises(SampleNotFoundError) as exc_info:
                GermlineContext.from_multi_sample_vcf(
                    path, sample="DOES_NOT_EXIST",
                    completeness=Completeness.COMPLETE,
                    genome="GRCh38")
            # Error message lists available samples so the user sees
            # what they could have asked for.
            assert "NORMAL" in str(exc_info.value)
            assert "TUMOR" in str(exc_info.value)
        finally:
            os.unlink(path)

    def test_metadata_records_source_and_sample(self):
        path = _write_vcf(self._multi_sample_body())
        try:
            ctx = GermlineContext.from_multi_sample_vcf(
                path, sample="NORMAL",
                completeness=Completeness.SPARSE,
                genome="GRCh38")
        finally:
            os.unlink(path)
        assert ctx.metadata["sample"] == "NORMAL"
        assert ctx.metadata["source_path"] == path


# --------------------------------------------------------------------
# Iteration / __bool__ / __len__ contracts
# --------------------------------------------------------------------


class TestDunders:
    """The dunder protocol matters for ergonomic use: ``if germline:``
    has to read intuitively, and iteration / len have to behave like
    a VariantCollection so callers can drop a context wherever a
    collection used to flow."""

    def test_bool_true_when_non_empty(self):
        ctx = GermlineContext.from_variants(
            [Variant(contig="1", start=1, ref="A", alt="T",
                     genome="GRCh38")],
            reference_name="GRCh38")
        assert bool(ctx) is True

    def test_bool_false_for_empty_complete(self):
        """A COMPLETE context with zero variants is falsy too — there's
        no germline data to apply, even though the caller intended
        completeness. The completeness flag stays for the
        rare-call-set case where downstream code wants to know
        'they meant complete but couldn't load any.'"""
        ctx = GermlineContext.from_variants(
            [], completeness=Completeness.COMPLETE,
            reference_name="GRCh38")
        assert bool(ctx) is False

    def test_bool_false_for_empty_sparse(self):
        ctx = GermlineContext.from_variants(
            [], completeness=Completeness.SPARSE,
            reference_name="GRCh38")
        assert bool(ctx) is False

    def test_iteration_yields_variants(self):
        v = Variant(contig="1", start=100, ref="A", alt="T",
                    genome="GRCh38")
        ctx = GermlineContext.from_variants([v], reference_name="GRCh38")
        assert list(ctx) == [v]

    def test_frozen_dataclass_immutable(self):
        """Frozen so callers can hash/share contexts safely. Mutation
        attempts should fail loudly so the immutability contract
        isn't accidentally relied on."""
        ctx = GermlineContext.empty()
        with pytest.raises(Exception):  # FrozenInstanceError or AttributeError
            ctx.completeness = Completeness.COMPLETE
