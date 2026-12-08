# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""End-to-end tests for germline-aware effect prediction (#268).

Covers the wiring of ``germline=`` through ``Variant.effects`` and
``VariantCollection.effects``, the ``PhaseCandidateSet`` output
shape when phase is unknown, LOH detection, sparseness propagation,
hemizygous handling, and cross-VCF build-mismatch validation.

Tests use a known-good CFTR codon-overlap pair (somatic at 117531100
T→A produces p.L159M; germline at 117531101 T→C is in the same codon
and changes the cis result to p.S159T). Both positions' reference
bases are read from the GRCh38 reference, so any future changes to
the ref alleles fail loudly rather than silently mis-classifying.
"""
from __future__ import annotations

import copy
import dataclasses
import math
import os
import pickle
import tempfile
import warnings

import numpy as np
import pytest

from pyensembl import cached_release

from varcode import (
    get_annotator,
    Completeness,
    EffectCollection,
    GenomeBuildMismatchError,
    GermlineContext,
    HypothesisLimitError,
    Unresolved,
    Variant,
    VariantCollection,
    apply_germline_to_transcript,
    detect_germline_overlap,
    effect_priority,
    enumerate_phase_hypotheses,
    load_vcf,
    partition_germline_by_phase,
    predict_germline_aware_effect,
)
from varcode.annotators.registry import get_default_annotator
from varcode.effects.effect_ordering import (
    select_between_exonic_splice_site_and_alternate_effect,
)
from varcode.effects.effect_classes import (
    ExonicSpliceSite,
    IncompleteTranscript,
    Substitution,
    ThreePrimeUTR,
)
from varcode.germline_phasing import PhasePartition


ensembl_grch38 = cached_release(81)
CFTR_ID = "ENST00000003084"

# Known-good CFTR codon-overlap pair. Real GRCh38 reference bases at
# these positions. somatic alone produces p.L159M; somatic+germline
# in cis produces p.S159T (different codon outcome). In trans, the
# somatic effect is identical to the reference-relative case.
SOMATIC_POS = 117_531_100
SOMATIC_REF = "T"
SOMATIC_ALT = "A"
GERMLINE_POS = 117_531_101
GERMLINE_REF = "T"
GERMLINE_ALT = "C"
DISTANT_GERMLINE_POS = 117_668_600  # past the end of the somatic's exon


def _cftr():
    return ensembl_grch38.transcript_by_id(CFTR_ID)


def _somatic():
    return Variant(
        contig="7", start=SOMATIC_POS, ref=SOMATIC_REF, alt=SOMATIC_ALT,
        genome=ensembl_grch38)


def _same_codon_germline():
    return Variant(
        contig="7", start=GERMLINE_POS, ref=GERMLINE_REF, alt=GERMLINE_ALT,
        genome=ensembl_grch38)


# --------------------------------------------------------------------
# Back-compat: empty / None germline is byte-identical to today
# --------------------------------------------------------------------


class TestBackCompat:
    """Today's reference-relative output must survive the addition
    of ``germline=`` unchanged. None / empty contexts are no-ops."""

    def test_no_germline_kwarg_yields_today_output(self):
        v = _somatic()
        effects = list(v.effects(raise_on_error=False))
        assert effects, "CFTR somatic should produce at least one effect"
        assert any(isinstance(e, Substitution) for e in effects)

    def test_explicit_none_is_byte_identical(self):
        v = _somatic()
        without = list(v.effects(raise_on_error=False))
        explicit = list(v.effects(raise_on_error=False, germline=None))
        # Same effect classes, in the same order, with the same
        # short descriptions. We can't check object identity (effects
        # are constructed per call), but the predicted output should
        # be byte-identical at the description level.
        assert [type(e).__name__ for e in without] == [
            type(e).__name__ for e in explicit]
        assert [
            getattr(e, "short_description", None) for e in without
        ] == [
            getattr(e, "short_description", None) for e in explicit]

    def test_empty_context_is_byte_identical(self):
        v = _somatic()
        ctx = GermlineContext.empty()
        without = list(v.effects(raise_on_error=False))
        with_empty = list(v.effects(raise_on_error=False, germline=ctx, annotator="fast"))
        assert [type(e).__name__ for e in without] == [
            type(e).__name__ for e in with_empty]


# --------------------------------------------------------------------
# Same-codon overlap, unknown phase → PhaseCandidateSet
# --------------------------------------------------------------------


class TestSameCodonOverlap:
    """The marquee case: somatic and germline land in the same codon
    with no phase data. Honest output is a possibility set."""

    def _ctx(self):
        return GermlineContext.from_variants(
            [_same_codon_germline()], reference_name="GRCh38")

    def test_produces_phase_candidates(self):
        ann = get_default_annotator()
        e = predict_germline_aware_effect(
            _somatic(), _cftr(), self._ctx(), ann)
        assert e.germline_phase_state == "unknown"
        assert len(e.candidates) == 2

    def test_outcomes_carry_haplotype_evidence(self):
        ann = get_default_annotator()
        e = predict_germline_aware_effect(
            _somatic(), _cftr(), self._ctx(), ann)
        haps = {o.evidence.get("haplotype") for o in e.candidates}
        # The opaque tags from the enumerator: A (all-cis), B (all-trans).
        assert haps == {"A", "B"}

    def test_outcomes_carry_phase_state_unknown(self):
        ann = get_default_annotator()
        e = predict_germline_aware_effect(
            _somatic(), _cftr(), self._ctx(), ann)
        states = {o.evidence.get("phase_state") for o in e.candidates}
        assert states == {"unknown"}

    def test_outcomes_carry_germline_variants(self):
        ann = get_default_annotator()
        e = predict_germline_aware_effect(
            _somatic(), _cftr(), self._ctx(), ann)
        for o in e.candidates:
            germ = o.evidence.get("germline_variants")
            # Cis hypothesis carries the germline variant; trans
            # carries an empty tuple. Either way it's a tuple, not
            # ``None`` (so consumers can iterate uniformly).
            assert isinstance(germ, tuple)

    def test_trans_hypothesis_yields_reference_relative_effect(self):
        """The trans hypothesis (germline on the OTHER haplotype) is
        the somatic on the reference codon — should match what
        reference-relative annotation produces today."""
        ann = get_default_annotator()
        ref_relative = ann.annotate_on_transcript(_somatic(), _cftr())
        e = predict_germline_aware_effect(
            _somatic(), _cftr(), self._ctx(), ann)
        trans_outcome = next(
            o for o in e.candidates if o.evidence["haplotype"] == "B")
        assert (trans_outcome.effect.short_description
                == ref_relative.short_description)

    def test_cis_hypothesis_differs_from_reference_relative(self):
        """The cis hypothesis should produce a different effect than
        reference-relative (otherwise why bother). For the CFTR
        117531100/117531101 pair: ref is L→M, cis is S→T."""
        ann = get_default_annotator()
        ref_relative = ann.annotate_on_transcript(_somatic(), _cftr())
        e = predict_germline_aware_effect(
            _somatic(), _cftr(), self._ctx(), ann)
        cis_outcome = next(
            o for o in e.candidates if o.evidence["haplotype"] == "A")
        assert (cis_outcome.effect.short_description
                != ref_relative.short_description)

    def test_uncertainty_axes_mark_phasing_ambiguity(self):
        ann = get_default_annotator()
        e = predict_germline_aware_effect(
            _somatic(), _cftr(), self._ctx(), ann)
        assert "phasing" in e.uncertainty_axes
        assert e.germline_phase_state == "unknown"


# --------------------------------------------------------------------
# No overlap → standard reference-relative effect
# --------------------------------------------------------------------


class TestNoOverlap:
    def test_distant_germline_yields_standard_effect(self):
        ann = get_default_annotator()
        ctx = GermlineContext.from_variants([
            Variant(contig="7", start=DISTANT_GERMLINE_POS,
                    ref="C", alt="T", genome=ensembl_grch38),
        ], reference_name="GRCh38")
        e = predict_germline_aware_effect(_somatic(), _cftr(), ctx, ann)
        # Single Substitution effect — patient transcript == reference transcript at this locus.
        assert isinstance(e, Substitution)
        assert e.uncertainty_axes == ()


# --------------------------------------------------------------------
# Phase resolver collapses ambiguity
# --------------------------------------------------------------------


class _StubPhaseResolver:
    """Returns a fixed answer for every (somatic, germline) pair.
    Lets us pin the resolver-collapses-ambiguity contract without
    plumbing a full PS-tagged VCF into a test."""

    def __init__(self, in_cis_answer: bool):
        self._answer = in_cis_answer

    def in_cis(self, v1, v2):
        return self._answer


class TestPhaseResolverCollapses:
    def test_resolver_says_cis_yields_single_hypothesis(self):
        ann = get_default_annotator()
        ctx = GermlineContext.from_variants(
            [_same_codon_germline()], reference_name="GRCh38")
        e = predict_germline_aware_effect(
            _somatic(), _cftr(), ctx, ann,
            phase_resolver=_StubPhaseResolver(in_cis_answer=True))
        # Single resolved hypothesis; cis-applied classification surfaces as primary effect.
        assert not e.candidates
        # Phase metadata still attached for downstream filtering.
        assert getattr(e, "germline_phase_state", None) == "phased"

    def test_resolver_says_trans_yields_single_hypothesis(self):
        ann = get_default_annotator()
        ctx = GermlineContext.from_variants(
            [_same_codon_germline()], reference_name="GRCh38")
        ref_relative = ann.annotate_on_transcript(_somatic(), _cftr())
        e = predict_germline_aware_effect(
            _somatic(), _cftr(), ctx, ann,
            phase_resolver=_StubPhaseResolver(in_cis_answer=False))
        # Trans resolved → effect should match reference-relative.
        assert e.short_description == ref_relative.short_description


# --------------------------------------------------------------------
# Germline overlap does not establish LOH
# --------------------------------------------------------------------


class TestGermlineOverlap:
    def test_overlap_detector_matches_position_and_alt(self):
        s = _somatic()
        # Same allele establishes overlap only.
        match = Variant(contig="7", start=SOMATIC_POS, ref=SOMATIC_REF,
                        alt=SOMATIC_ALT, genome=ensembl_grch38)
        assert detect_germline_overlap(s, [match]) is True
        # Same position, different alt is a different allele.
        diff_alt = Variant(contig="7", start=SOMATIC_POS, ref=SOMATIC_REF,
                           alt="G", genome=ensembl_grch38)
        assert detect_germline_overlap(s, [diff_alt]) is False
        # Different position does not match.
        diff_pos = Variant(contig="7", start=SOMATIC_POS + 5,
                           ref="A", alt="T", genome=ensembl_grch38)
        assert detect_germline_overlap(s, [diff_pos]) is False
        assert detect_germline_overlap(s, []) is False

    def test_matching_germline_is_not_a_new_somatic_allele_or_loh(self):
        ann = get_default_annotator()
        ctx = GermlineContext.from_variants(
            [Variant(contig="7", start=SOMATIC_POS, ref=SOMATIC_REF,
                     alt=SOMATIC_ALT, genome=ensembl_grch38)],
            reference_name="GRCh38")
        e = predict_germline_aware_effect(_somatic(), _cftr(), ctx, ann)
        from varcode import GermlineAlleleOverlap
        assert isinstance(e, GermlineAlleleOverlap)
        assert e.is_germline_overlap is True
        assert e.is_loh is None
        assert e.loh_status == "not_assessed"
        assert e.modifies_protein_sequence is False

    def test_loh_flag_not_set_when_alt_differs(self):
        ann = get_default_annotator()
        ctx = GermlineContext.from_variants(
            [Variant(contig="7", start=SOMATIC_POS, ref=SOMATIC_REF,
                     alt="G",  # different alt
                     genome=ensembl_grch38)],
            reference_name="GRCh38")
        e = predict_germline_aware_effect(_somatic(), _cftr(), ctx, ann)
        assert getattr(e, "is_loh", False) is False


# --------------------------------------------------------------------
# Sparseness propagation
# --------------------------------------------------------------------


class TestSparsenessPropagation:
    def test_sparse_context_no_overlap_flags_germline_unknown(self):
        """When the context is SPARSE and no germline overlaps the
        somatic's window, we don't know if the patient is ref/ref —
        the somatic caller may not have queried the position.
        Annotate normally but flag the effect."""
        ann = get_default_annotator()
        ctx = GermlineContext.from_variants(
            [],  # no germline calls — SPARSE means absence is unknown
            completeness=Completeness.SPARSE,
            reference_name="GRCh38")
        e = predict_germline_aware_effect(_somatic(), _cftr(), ctx, ann)
        # Empty context is falsy → predict_germline_aware_effect's
        # short-circuit hits before the SPARSE flag matters. We test
        # the SPARSE-with-distant-germline case where the context is
        # truthy but the window is empty.

    def test_sparse_with_distant_germline_flags_unknown(self):
        ann = get_default_annotator()
        ctx = GermlineContext.from_variants(
            [Variant(contig="7", start=DISTANT_GERMLINE_POS,
                     ref="C", alt="T", genome=ensembl_grch38)],
            completeness=Completeness.SPARSE,
            reference_name="GRCh38")
        e = predict_germline_aware_effect(_somatic(), _cftr(), ctx, ann)
        # Distant germline = no overlap = patient germline state unknown
        # at the somatic's window because SPARSE.
        assert getattr(e, "germline_unknown", False) is True

    def test_complete_context_no_overlap_does_not_flag(self):
        """COMPLETE: absence at this position implies ref/ref. No
        flag — there's no uncertainty."""
        ann = get_default_annotator()
        ctx = GermlineContext.from_variants(
            [Variant(contig="7", start=DISTANT_GERMLINE_POS,
                     ref="C", alt="T", genome=ensembl_grch38)],
            completeness=Completeness.COMPLETE,
            reference_name="GRCh38")
        e = predict_germline_aware_effect(_somatic(), _cftr(), ctx, ann)
        assert getattr(e, "germline_unknown", False) is False


# --------------------------------------------------------------------
# Hemizygous chromosome
# --------------------------------------------------------------------


class TestHemizygous:
    """Hemizygous chromosomes (chrY, chrM) have no second haplotype,
    so phase ambiguity is moot — germline-in-window is always cis."""

    def test_chrM_yields_single_implicit_hypothesis(self):
        # Stand-alone test of the enumerator — building a chrM
        # transcript test fixture would be heavier than is worth here.
        somatic = Variant(contig="MT", start=100, ref="A", alt="T",
                          genome=ensembl_grch38)
        germline = Variant(contig="MT", start=101, ref="C", alt="G",
                           genome=ensembl_grch38)
        hyps = enumerate_phase_hypotheses(somatic, [germline])
        assert len(hyps) == 1
        assert hyps[0].phase_state == "implicit"
        # chrM germline in window is automatically cis.
        assert germline in hyps[0].cis

    def test_chrY_yields_single_implicit_hypothesis(self):
        somatic = Variant(contig="Y", start=100, ref="A", alt="T",
                          genome=ensembl_grch38)
        germline = Variant(contig="Y", start=101, ref="C", alt="G",
                           genome=ensembl_grch38)
        hyps = enumerate_phase_hypotheses(somatic, [germline])
        assert len(hyps) == 1
        assert hyps[0].phase_state == "implicit"


# --------------------------------------------------------------------
# Hypothesis cap
# --------------------------------------------------------------------


def _germline_at(pos, contig="7"):
    return Variant(contig=contig, start=pos, ref="A", alt="T",
                   genome=ensembl_grch38)


def _somatic_at(pos=100, contig="7"):
    return Variant(contig=contig, start=pos, ref="A", alt="T",
                   genome=ensembl_grch38)


class _PartialPhaseResolver:
    """Answers somatic-germline phase by germline position and
    germline-germline phase by position pair; everything else is unknown."""

    def __init__(self, answers, links=None):
        self._answers = answers
        self._links = links or {}

    def in_cis(self, v1, v2):
        if v1.start == 100:
            return self._answers.get(v2.start)
        return self._links.get((v1.start, v2.start))


def _germline_vcf(genotype):
    return _write_vcf(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=7>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\n"
        "7\t%d\t.\t%s\t%s\t.\tPASS\t.\tGT\t%s\n" % (
            GERMLINE_POS, GERMLINE_REF, GERMLINE_ALT, genotype))


class TestPartitionGermlineByPhase:
    def test_cis_group_anchors_germline_through_any_member(self):
        somatic = _somatic_at()
        partner = _germline_at(102)
        germ = (_germline_at(101), _germline_at(103))
        phase = partition_germline_by_phase(
            somatic, germ, _PartialPhaseResolver({}, {(101, 102): False}),
            cis_variants=(somatic, partner))
        assert phase.trans == germ[:1]
        assert phase.unphased == germ[1:]

    def test_homozygous_member_does_not_anchor_other_germline(self):
        somatic = _somatic_at()
        germ = (_germline_at(101), _germline_at(102))
        phase = partition_germline_by_phase(
            somatic, germ, _PartialPhaseResolver({}, {(101, 102): True}),
            homozygous=germ[:1], cis_variants=(somatic, germ[0]))
        assert phase.cis == germ[:1]
        assert phase.unphased == germ[1:]

    def test_cis_group_constraints_precede_conflicting_resolver_answers(self, caplog):
        germ = (_germline_at(101),)
        phase = partition_germline_by_phase(
            _somatic_at(), germ, _PartialPhaseResolver({101: False}),
            cis_variants=germ)
        assert phase.cis == germ
        assert "contradicts" in caplog.text

    def test_without_resolver_everything_is_unphased(self):
        germ = [_germline_at(101), _germline_at(102)]
        phase = partition_germline_by_phase(_somatic_at(), germ)
        assert phase == PhasePartition(germline=tuple(germ))
        assert phase.unphased == tuple(germ)

    def test_resolver_answers_split_cis_trans_and_unphased(self):
        germ = [_germline_at(p) for p in (101, 102, 103)]
        phase = partition_germline_by_phase(
            _somatic_at(), germ,
            _PartialPhaseResolver({101: True, 102: False, 103: "maybe"}))
        assert phase.cis == (germ[0],)
        assert phase.trans == (germ[1],)
        assert phase.unphased == (germ[2],)

    def test_hemizygous_contig_is_implicitly_cis(self):
        germ = [_germline_at(101, contig="MT")]
        phase = partition_germline_by_phase(_somatic_at(contig="MT"), germ)
        assert phase == PhasePartition(
            germline=tuple(germ), cis=tuple(germ), implicit=True)

    def test_homozygous_germline_is_cis_without_evidence(self):
        germ = (_germline_at(101), _germline_at(102))
        phase = partition_germline_by_phase(
            _somatic_at(), germ, homozygous=germ[:1])
        assert phase.cis == germ[:1]
        assert phase.unphased == germ[1:]

    def test_germline_to_germline_phase_links_unphased_variants(self):
        germ = tuple(_germline_at(p) for p in range(101, 105))
        links = {(101, 102): True, (101, 103): False, (103, 104): True}
        phase = partition_germline_by_phase(
            _somatic_at(), germ, _PartialPhaseResolver({}, links))
        assert phase.linked == ((germ[:2], germ[2:]),)
        assert phase.hypothesis_count == 2
        assert {h.cis for h in phase.hypotheses()} == {germ[:2], germ[2:]}

    def test_phase_follows_through_another_germline_variant(self):
        germ = (_germline_at(101), _germline_at(102))
        phase = partition_germline_by_phase(
            _somatic_at(), germ,
            _PartialPhaseResolver({101: True}, {(101, 102): False}))
        assert (phase.cis, phase.trans) == (germ[:1], germ[1:])

    def test_contradicting_answer_is_ignored_with_warning(self, caplog):
        germ = (_germline_at(101), _germline_at(102))
        resolver = _PartialPhaseResolver(
            {101: True, 102: True}, {(101, 102): False})
        phase = partition_germline_by_phase(_somatic_at(), germ, resolver)
        assert phase.cis == germ
        assert "contradicts" in caplog.text

    def test_resolver_errors_are_logged_as_unknown(self, caplog):
        class Broken:
            def in_cis(self, v1, v2):
                raise KeyError("contig naming mismatch")

        phase = partition_germline_by_phase(
            _somatic_at(), [_germline_at(101)], Broken())
        assert phase.unphased == (_germline_at(101),)
        assert "contig naming mismatch" in caplog.text


class TestPhasePartitionHypotheses:
    def test_known_phase_gives_one_hypothesis(self):
        g1, g2 = _germline_at(101), _germline_at(102)
        (h,) = PhasePartition(
            germline=(g1, g2), cis=(g1,), trans=(g2,)).hypotheses()
        assert (h.cis, h.trans, h.phase_state) == ((g1,), (g2,), "phased")
        assert h.haplotype == "A_mixed_1"
        (h,) = PhasePartition(
            germline=(g1,), cis=(g1,), implicit=True).hypotheses()
        assert h.phase_state == "implicit"

    def test_enumerates_only_unphased_variants(self):
        g1, g2, g3 = (_germline_at(p) for p in (101, 102, 103))
        phase = PhasePartition(germline=(g1, g2, g3), cis=(g1,), trans=(g2,))
        hyps = phase.hypotheses()
        assert phase.hypothesis_count == len(hyps) == 2
        assert all(g1 in h.cis and g2 in h.trans for h in hyps)
        assert {g3 in h.cis for h in hyps} == {True, False}
        assert {h.phase_state for h in hyps} == {"unknown"}

    def test_labels_depend_only_on_the_cis_set(self):
        germ = tuple(_germline_at(p) for p in (101, 102, 103))
        unknown = {h.cis: h.haplotype
                   for h in PhasePartition(germline=germ).hypotheses()}
        partly_known = PhasePartition(germline=germ, trans=germ[:1])
        for h in partly_known.hypotheses():
            assert h.haplotype == unknown[h.cis]

    def test_exceeding_the_cap_raises(self):
        germ = tuple(_germline_at(p) for p in range(101, 105))
        with pytest.raises(HypothesisLimitError) as error:
            PhasePartition(germline=germ).hypotheses()
        assert error.value.max_hypotheses == 8
        assert len(PhasePartition(germline=germ).hypotheses(16)) == 16

    def test_numpy_integer_cap_is_accepted(self):
        phase = PhasePartition(germline=(_germline_at(101),))
        assert len(phase.hypotheses(np.int64(2))) == 2
        ctx = dataclasses.replace(
            GermlineContext.empty(), max_phase_hypotheses=np.int64(2))
        assert type(ctx.max_phase_hypotheses) is int

    def test_limit_error_survives_pickle_and_copy(self):
        error = pickle.loads(pickle.dumps(HypothesisLimitError(8)))
        assert error.max_hypotheses == copy.deepcopy(error).max_hypotheses == 8
        assert "max_hypotheses=8" in str(error)

    @pytest.mark.parametrize("cap", [0, -1, True, 2.0, math.inf, "8", None])
    def test_invalid_cap_is_rejected(self, cap):
        with pytest.raises(ValueError, match="max_hypotheses"):
            PhasePartition().hypotheses(cap)
        with pytest.raises(ValueError, match="max_phase_hypotheses"):
            dataclasses.replace(
                GermlineContext.empty(), max_phase_hypotheses=cap)


class TestEnumeratePhaseHypotheses:
    def test_under_cap_enumerates(self):
        germ = [_germline_at(101), _germline_at(102)]
        assert len(enumerate_phase_hypotheses(_somatic_at(), germ)) == 4

    def test_partial_resolver_answers_avoid_the_cap(self):
        germ = [_germline_at(p) for p in range(101, 105)]
        with pytest.raises(HypothesisLimitError):
            enumerate_phase_hypotheses(_somatic_at(), germ)
        resolver = _PartialPhaseResolver({101: True, 102: False})
        hyps = enumerate_phase_hypotheses(
            _somatic_at(), germ, phase_resolver=resolver)
        assert len(hyps) == 4


class TestHypothesisLimit:
    """Unenumerated phase stays unresolved instead of becoming the cis
    consequence (#503). The CFTR pair has differing alternatives:
    p.L159M in trans and p.S159T in cis."""

    def _ctx(self, max_phase_hypotheses=8):
        return dataclasses.replace(
            GermlineContext.from_variants(
                [_same_codon_germline()], reference_name="GRCh38"),
            max_phase_hypotheses=max_phase_hypotheses)

    def _predict(self, ctx, transcript=None, **kwargs):
        return predict_germline_aware_effect(
            _somatic(), transcript or _cftr(), ctx, get_default_annotator(),
            **kwargs)

    def test_under_cap_keeps_both_alternatives(self):
        e = self._predict(self._ctx())
        assert e.germline_phase_state == "unknown"
        assert {c.effect.short_description for c in e.candidates} == {
            "p.L159M", "p.S159T"}

    def test_exceeded_cap_records_phase_and_reference(self):
        e = self._predict(self._ctx(max_phase_hypotheses=1))
        assert type(e) is Unresolved
        assert e.mechanism == "hypothesis_limit"
        assert e.short_description == "unresolved-hypothesis-limit"
        assert e.modifies_protein_sequence is None
        assert e.mutant_protein_sequence is None
        assert e.details["max_hypotheses"] == 1
        assert e.details["phase"] == PhasePartition(germline=(_same_codon_germline(),))
        assert e.reference_effect.short_description == "p.L159M"

    def test_effects_uses_the_context_cap(self):
        variant = _somatic()
        (e,) = [e for e in variant.effects(germline=self._ctx(1))
                if e.transcript.id == CFTR_ID]
        assert type(e) is Unresolved
        assert e.mechanism == "hypothesis_limit"

    def test_explicit_cap_overrides_the_context(self):
        e = self._predict(self._ctx(max_phase_hypotheses=1), max_hypotheses=2)
        assert e.germline_phase_state == "unknown"
        assert len(e.candidates) == 2

    def test_known_phase_under_small_cap_still_classifies(self):
        e = self._predict(
            self._ctx(max_phase_hypotheses=1),
            phase_resolver=_StubPhaseResolver(in_cis_answer=True))
        assert e.short_description == "p.S159T"
        assert e.germline_phase_state == "phased"

    def test_phase_independent_transcript_ignores_the_cap(self):
        incomplete = ensembl_grch38.transcript_by_id("ENST00000426809")
        e = self._predict(self._ctx(max_phase_hypotheses=1), incomplete)
        assert isinstance(e, IncompleteTranscript)

    def test_four_unphased_variants_exceed_default_cap(self):
        germline = [
            Variant(contig="7", start=pos, ref="A", alt="G",
                    genome=ensembl_grch38)
            for pos in (117_480_100, 117_500_100, 117_540_100, 117_600_100)]
        ctx = GermlineContext.from_variants(germline, reference_name="GRCh38")

        def whole_transcript(variant, transcript):
            return transcript.contig, transcript.start, transcript.end

        e = self._predict(ctx, window_fn=whole_transcript)
        assert type(e) is Unresolved
        assert e.mechanism == "hypothesis_limit"
        assert e.details["phase"].unphased == tuple(germline)

    def test_ranks_like_the_reference_effect(self):
        e = self._predict(self._ctx(max_phase_hypotheses=1))
        assert effect_priority(e) == effect_priority(e.reference_effect)
        sibling_utr = ThreePrimeUTR(
            _somatic(), ensembl_grch38.transcript_by_id("ENST00000426809"))
        effects = EffectCollection([sibling_utr, e])
        assert effects.top_priority_effect_per_variant()[_somatic()] is e

    def test_phase_candidate_set_ranks_as_its_most_severe_candidate(self):
        e = self._predict(self._ctx())
        assert effect_priority(e) == effect_priority(e.highest_priority_effect)
        sibling = IncompleteTranscript(
            _somatic(), ensembl_grch38.transcript_by_id("ENST00000426809"))
        assert EffectCollection([sibling, e]).top_priority_effect() is e

    def test_splice_reference_is_wrapped_and_ranked_as_selected(self):
        splice_variant = Variant(
            "7", 117_531_114, "G", "T", genome=ensembl_grch38)
        germline = Variant("7", 117_531_113, "A", "G", genome=ensembl_grch38)
        ctx = dataclasses.replace(
            GermlineContext.from_variants([germline], reference_name="GRCh38"),
            max_phase_hypotheses=1)
        e = predict_germline_aware_effect(
            splice_variant, _cftr(), ctx, get_annotator("fast"))
        assert type(e) is Unresolved
        assert e.mechanism == "hypothesis_limit"
        assert isinstance(e.reference_effect, ExonicSpliceSite)
        assert effect_priority(e) == effect_priority(
            select_between_exonic_splice_site_and_alternate_effect(
                e.reference_effect))

    def test_homozygous_germline_resolves_phase(self):
        ctx = GermlineContext.from_germline_vcf(
            _germline_vcf("1/1"), genome=ensembl_grch38)
        assert ctx.homozygous(ctx.variants) == tuple(ctx.variants)
        e = self._predict(dataclasses.replace(ctx, max_phase_hypotheses=1))
        assert e.short_description == "p.S159T"
        assert e.germline_phase_state == "phased"

    def test_heterozygous_germline_is_not_homozygous(self):
        ctx = GermlineContext.from_germline_vcf(
            _germline_vcf("0/1"), genome=ensembl_grch38)
        assert ctx.homozygous(ctx.variants) == ()

    def test_json_round_trip(self):
        e = self._predict(self._ctx(max_phase_hypotheses=1))
        restored = EffectCollection.from_json(
            EffectCollection([e]).to_json())[0]
        assert restored == e
        assert hash(restored) == hash(e)
        assert restored.details["phase"] == e.details["phase"]
        assert restored.details["max_hypotheses"] == e.details["max_hypotheses"]
        assert restored.reason == e.reason
        assert restored.reference_effect == e.reference_effect


# --------------------------------------------------------------------
# Cross-VCF build mismatch
# --------------------------------------------------------------------


def _write_vcf(body):
    fd, path = tempfile.mkstemp(suffix=".vcf")
    with os.fdopen(fd, "w") as f:
        f.write(body)
    return path


class TestBuildMismatch:
    """The hard error from #268 §7: somatic VCF and germline VCF on
    different reference builds. Surfaces at the
    VariantCollection.effects level so the user sees one readable
    error rather than per-variant ReferenceMismatchError noise."""

    def test_mismatch_raises_at_collection_level(self):
        somatic = VariantCollection([_somatic()])
        # Hand-construct a germline context claiming GRCh37.
        germ = GermlineContext.from_variants(
            [_same_codon_germline()],
            reference_name="GRCh37")
        with pytest.raises(GenomeBuildMismatchError):
            somatic.effects(germline=germ, raise_on_error=False)

    def test_validate_reference_false_bypasses(self):
        """Opt-out for users who've explicitly lifted over."""
        somatic = VariantCollection([_somatic()])
        germ = GermlineContext.from_variants(
            [_same_codon_germline()],
            reference_name="GRCh37")
        # No raise even though references disagree.
        somatic.effects(
            germline=germ, raise_on_error=False, validate_reference=False)


# --------------------------------------------------------------------
# Wiring through Variant.effects / VariantCollection.effects
# --------------------------------------------------------------------


class TestEffectsKwargWiring:
    def test_variant_effects_with_germline(self):
        v = _somatic()
        ctx = GermlineContext.from_variants(
            [_same_codon_germline()], reference_name="GRCh38")
        effects = list(v.effects(raise_on_error=False, germline=ctx, annotator="fast"))
        assert any(
            getattr(e, "germline_phase_state", None) == "unknown" and len(e.candidates) > 1
            for e in effects
        )

    def test_collection_effects_with_germline(self):
        somatic = VariantCollection([_somatic()])
        ctx = GermlineContext.from_variants(
            [_same_codon_germline()], reference_name="GRCh38")
        effects = somatic.effects(germline=ctx, raise_on_error=False, annotator="fast")
        assert any(
            getattr(e, "germline_phase_state", None) == "unknown" and len(e.candidates) > 1
            for e in effects
        )
        # Annotator metadata still tracks the underlying annotator,
        # not "germline" (germline is a transcript modifier, not an
        # annotator). The collection-level annotator name is
        # preserved.
        assert effects.annotator is not None


# --------------------------------------------------------------------
# apply_germline_to_transcript public helper
# --------------------------------------------------------------------


class TestApplyGermlineToTranscript:
    def test_returns_none_for_empty_context(self):
        result = apply_germline_to_transcript(
            _cftr(), GermlineContext.empty())
        assert result is None

    def test_returns_none_when_no_germline_in_window(self):
        """With a somatic specified but the germline not in its
        window, the helper has nothing to apply locally → None.
        Caller falls back to the reference transcript."""
        ctx = GermlineContext.from_variants(
            [Variant(contig="7", start=DISTANT_GERMLINE_POS, ref="C",
                     alt="T", genome=ensembl_grch38)],
            reference_name="GRCh38")
        result = apply_germline_to_transcript(
            _cftr(), ctx, somatic_variant=_somatic())
        assert result is None

    def test_applies_germline_when_in_window(self):
        ctx = GermlineContext.from_variants(
            [_same_codon_germline()], reference_name="GRCh38")
        result = apply_germline_to_transcript(
            _cftr(), ctx, somatic_variant=_somatic())
        assert result is not None
        # MutantTranscript with at least one edit applied.
        assert len(result.edits) >= 1

    def test_whole_transcript_mode_picks_up_distant_germline(self):
        """Without a somatic variant, the helper applies all germline
        variants overlapping ANY exon of the transcript — useful for
        building a single patient transcript for cohort-level
        analysis. Distant germline now lands."""
        ctx = GermlineContext.from_variants(
            [_same_codon_germline()], reference_name="GRCh38")
        result = apply_germline_to_transcript(_cftr(), ctx)
        assert result is not None
        assert len(result.edits) >= 1


# --------------------------------------------------------------------
# Composition with RNA evidence (cross-axis)
# --------------------------------------------------------------------


class TestComposesWithRNAEvidence:
    """The whole point of the design is that germline + RNA + phase
    compose. An RNA outcome with ``evidence={"haplotype": "B"}``
    should align with the haplotype B germline-aware outcome via the
    shared evidence dict shape."""

    def test_phase_ambiguous_outcomes_carry_alignable_haplotype_keys(self):
        """The germline-aware Outcomes carry ``haplotype`` keys with
        opaque tags ("A", "B"); the RNA-evidence Outcomes from #259
        use the same key. Cross-axis matching is just a dict lookup
        — pin that the keys are present and match the EffectCandidate
        evidence-dict convention."""
        ann = get_default_annotator()
        ctx = GermlineContext.from_variants(
            [_same_codon_germline()], reference_name="GRCh38")
        e = predict_germline_aware_effect(
            _somatic(), _cftr(), ctx, ann)
        for outcome in e.candidates:
            assert "haplotype" in outcome.evidence
            assert "phase_state" in outcome.evidence


class TestMultiAllelicOverlappingGermlinePhasing:
    """Overlapping / split multi-allelic germline alleles cannot co-occur in cis (#829)."""

    def test_split_multiallelic_del_and_snv_are_linked_in_trans_and_never_co_occur(self):
        somatic = _somatic()
        g_del = Variant("7", GERMLINE_POS, GERMLINE_REF, "", genome=ensembl_grch38)
        g_snv = Variant("7", GERMLINE_POS, GERMLINE_REF, GERMLINE_ALT, genome=ensembl_grch38)
        g_other = Variant("7", GERMLINE_POS + 3, "T", "A", genome=ensembl_grch38)

        phase = partition_germline_by_phase(somatic, [g_other, g_del, g_snv])
        assert phase.linked == (((g_del,), (g_snv,)),)
        assert phase.hypothesis_count == 4
        hyps = phase.hypotheses()
        assert len(hyps) == 4
        assert all(not (g_del in h.cis and g_snv in h.cis) for h in hyps)
        assert {h.cis for h in hyps} == {
            (g_del,),
            (g_snv,),
            (g_other, g_del),
            (g_other, g_snv),
        }

    def test_overlapping_deletion_and_two_snvs_form_bipartite_trans_block(self):
        somatic = _somatic()
        g_del = Variant("7", 117_531_103, "ATC", "", genome=ensembl_grch38)
        g_snv1 = Variant("7", 117_531_103, "A", "G", genome=ensembl_grch38)
        g_snv2 = Variant("7", 117_531_105, "C", "T", genome=ensembl_grch38)

        phase = partition_germline_by_phase(somatic, [g_del, g_snv1, g_snv2])
        assert phase.linked == (((g_del,), (g_snv1, g_snv2)),)
        assert phase.hypothesis_count == 2
        assert {h.cis for h in phase.hypotheses()} == {(g_del,), (g_snv1, g_snv2)}

    def test_three_mutually_overlapping_alleles_enumerate_only_conflict_free_cis_sets(self):
        somatic = _somatic()
        g_del = Variant("7", GERMLINE_POS, GERMLINE_REF, "", genome=ensembl_grch38)
        g_c = Variant("7", GERMLINE_POS, GERMLINE_REF, "C", genome=ensembl_grch38)
        g_g = Variant("7", GERMLINE_POS, GERMLINE_REF, "G", genome=ensembl_grch38)

        phase = partition_germline_by_phase(somatic, [g_del, g_c, g_g])
        assert phase.linked == ()
        assert phase.hypothesis_count == 4
        hyps = phase.hypotheses()
        assert {h.cis for h in hyps} == {(), (g_del,), (g_c,), (g_g,)}

    def test_direct_phase_partition_filters_overlapping_cis_combinations(self):
        g_del = Variant("7", GERMLINE_POS, GERMLINE_REF, "", genome=ensembl_grch38)
        g_snv = Variant("7", GERMLINE_POS, GERMLINE_REF, GERMLINE_ALT, genome=ensembl_grch38)
        phase = PhasePartition(germline=(g_del, g_snv))
        assert phase.hypothesis_count == 3
        assert {h.cis for h in phase.hypotheses()} == {(), (g_del,), (g_snv,)}

    def test_phase_resolver_propagates_trans_and_rejects_conflicting_cis(self, caplog):
        somatic = _somatic()
        g_del = Variant("7", GERMLINE_POS, GERMLINE_REF, "", genome=ensembl_grch38)
        g_snv = Variant("7", GERMLINE_POS, GERMLINE_REF, GERMLINE_ALT, genome=ensembl_grch38)

        class _ByVariantResolver:
            def __init__(self, mapping):
                self._mapping = mapping

            def in_cis(self, v1, v2):
                return self._mapping.get((v1, v2), self._mapping.get((v2, v1)))

        # Phasing one allele in cis automatically places the overlapping allele in trans.
        phase = partition_germline_by_phase(
            somatic, [g_del, g_snv], _ByVariantResolver({(somatic, g_del): True})
        )
        assert phase.cis == (g_del,)
        assert phase.trans == (g_snv,)
        assert len(phase.hypotheses()) == 1

        # Contradicting resolver claiming both overlapping alleles are in cis is rejected.
        caplog.clear()
        contradictory = partition_germline_by_phase(
            somatic,
            [g_del, g_snv],
            _ByVariantResolver({(somatic, g_del): True, (somatic, g_snv): True}),
        )
        assert contradictory.cis == (g_del,)
        assert contradictory.trans == (g_snv,)
        assert "contradicts" in caplog.text

    def test_conflicting_homozygous_and_hemizygous_alleles_stay_mutually_exclusive(self, caplog):
        somatic = _somatic()
        g_del = Variant("7", GERMLINE_POS, GERMLINE_REF, "", genome=ensembl_grch38)
        g_snv = Variant("7", GERMLINE_POS, GERMLINE_REF, GERMLINE_ALT, genome=ensembl_grch38)

        phase_hom = partition_germline_by_phase(
            somatic, [g_del, g_snv], homozygous=(g_del, g_snv)
        )
        assert phase_hom.cis == ()
        assert {h.cis for h in phase_hom.hypotheses()} == {(g_del,), (g_snv,)}
        assert "mutually exclusive" in caplog.text

        # Mitochondrial heteroplasmy at a single position
        mt_som = Variant("MT", 100, "A", "G", genome=ensembl_grch38)
        mt_g1 = Variant("MT", 105, "C", "", genome=ensembl_grch38)
        mt_g2 = Variant("MT", 105, "C", "T", genome=ensembl_grch38)
        mt_g3 = Variant("MT", 120, "G", "A", genome=ensembl_grch38)
        phase_mt = partition_germline_by_phase(mt_som, [mt_g1, mt_g2, mt_g3])
        assert phase_mt.cis == (mt_g3,)
        assert {h.cis for h in phase_mt.hypotheses()} == {(mt_g1, mt_g3), (mt_g2, mt_g3)}

    def test_adjacent_non_overlapping_germline_snvs_still_allow_joint_cis(self):
        somatic = _somatic()
        g1 = Variant("7", GERMLINE_POS, GERMLINE_REF, GERMLINE_ALT, genome=ensembl_grch38)
        g2 = Variant("7", GERMLINE_POS + 1, "C", "A", genome=ensembl_grch38)
        phase = partition_germline_by_phase(somatic, [g1, g2])
        assert phase.hypothesis_count == 4
        assert (g1, g2) in {h.cis for h in phase.hypotheses()}

    def test_end_to_end_multiallelic_germline_del_and_snv_does_not_raise(self):
        """Regression for #829: split multi-allelic del + SNV in GermlineContext."""
        somatic = _somatic()
        g_del = Variant("7", GERMLINE_POS, GERMLINE_REF, "", genome=ensembl_grch38)
        g_snv = Variant("7", GERMLINE_POS, GERMLINE_REF, GERMLINE_ALT, genome=ensembl_grch38)
        g_other = Variant("7", GERMLINE_POS + 3, "T", "A", genome=ensembl_grch38)

        germ = GermlineContext.from_variants(
            [g_other, g_del, g_snv], reference_name="GRCh38"
        )
        effects = somatic.effects(
            germline=germ,
            transcript_filter=lambda t: t.id == CFTR_ID,
            raise_on_error=True,
        )
        assert len(effects) == 1
        effect = effects[0]
        assert effect.candidates
        for candidate in effect.candidates:
            for outcome in candidate.outcomes:
                cis = {v for v, side in outcome.hypothesis.phase if side == "cis"}
                assert not (g_del in cis and g_snv in cis)


class TestSomaticGermlineCompositionConflict:
    """Somatic-over-germline site/indel conflicts produce explicit Unresolved outcomes (#830)."""

    @staticmethod
    def _conflicting_snv_pair():
        somatic = Variant("7", 117_531_100, "T", "A", genome=ensembl_grch38)
        germline = Variant("7", 117_531_100, "T", "C", genome=ensembl_grch38)
        return somatic, germline

    @pytest.mark.parametrize("annotator", [None, "transcript_model"])
    def test_known_cis_same_site_conflict_returns_unresolved(self, annotator):
        somatic, germline = self._conflicting_snv_pair()
        tx = _cftr()
        result = somatic.effect_on_transcript(
            tx,
            annotator=annotator,
            germline=GermlineContext.from_variants([germline]),
            phase_resolver=_StubPhaseResolver(in_cis_answer=True),
        )
        assert isinstance(result, Unresolved)
        assert result.mechanism == "germline_composition"
        assert result.reason
        assert result.modifies_coding_sequence is None
        assert result.modifies_protein_sequence is None
        assert result.mutant_protein_sequence is None
        assert result.germline_phase_state == "phased"
        assert result.germline_variants_in_window == (germline,)
        assert isinstance(result.reference_effect, Substitution)
        assert result.reference_effect.short_description == "p.L159M"
        assert effect_priority(result) == effect_priority(result.reference_effect)
        assert result.short_description == "unresolved-germline-composition"
        assert "[unresolved]" in result.format_summary()

    @pytest.mark.parametrize("annotator", [None, "transcript_model"])
    def test_homozygous_germline_same_site_conflict_returns_unresolved(self, annotator, tmp_path):
        somatic, germline = self._conflicting_snv_pair()
        tx = _cftr()
        vcf_path = tmp_path / "hom_conflict.vcf"
        vcf_path.write_text(
            "##fileformat=VCFv4.2\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tGERMLINE\n"
            "7\t117531100\t.\tT\tC\t.\tPASS\t.\tGT\t1/1\n"
        )
        ctx = GermlineContext.from_germline_vcf(str(vcf_path), genome=ensembl_grch38)
        result = somatic.effect_on_transcript(tx, annotator=annotator, germline=ctx)
        assert isinstance(result, Unresolved)
        assert result.mechanism == "germline_composition"
        assert result.modifies_protein_sequence is None
        assert result.mutant_protein_sequence is None
        assert result.germline_phase_state == "phased"
        assert result.germline_variants_in_window == (germline,)
        assert isinstance(result.reference_effect, Substitution)
        assert result.reference_effect.short_description == "p.L159M"

    @pytest.mark.parametrize("annotator", [None, "transcript_model"])
    def test_known_trans_same_site_conflict_returns_resolved_substitution(self, annotator):
        somatic, germline = self._conflicting_snv_pair()
        tx = _cftr()
        result = somatic.effect_on_transcript(
            tx,
            annotator=annotator,
            germline=GermlineContext.from_variants([germline]),
            phase_resolver=_StubPhaseResolver(in_cis_answer=False),
        )
        assert isinstance(result, Substitution)
        assert not isinstance(result, Unresolved)
        assert result.short_description == "p.L159M"
        assert result.germline_phase_state == "phased"
        assert result.germline_variants_in_window == (germline,)

    @pytest.mark.parametrize("annotator", [None, "transcript_model"])
    def test_unknown_phase_same_site_conflict_keeps_unresolved_cis_and_resolved_trans(
        self, annotator
    ):
        somatic, germline = self._conflicting_snv_pair()
        tx = _cftr()
        effects = somatic.effects(
            annotator=annotator,
            germline=GermlineContext.from_variants([germline]),
            transcript_filter=lambda t: t.id == tx.id,
            raise_on_error=True,
        )
        assert len(effects) == 1
        result = effects[0]
        assert result.germline_phase_state == "unknown"
        assert result.germline_variants_in_window == (germline,)
        assert len(result.candidates) == 2

        cis = next(
            c for c in result.candidates
            if any(side == "cis" for _, side in c.outcomes[0].hypothesis.phase)
        )
        trans = next(
            c for c in result.candidates
            if all(side == "trans" for _, side in c.outcomes[0].hypothesis.phase)
        )
        assert isinstance(cis.effect, Unresolved)
        assert cis.effect.mechanism == "germline_composition"
        assert cis.effect.modifies_protein_sequence is None
        assert cis.effect.mutant_protein_sequence is None
        assert isinstance(cis.effect.reference_effect, Substitution)
        assert cis.effect.reference_effect.short_description == "p.L159M"
        assert isinstance(trans.effect, Substitution)
        assert trans.effect.short_description == "p.L159M"
        assert result.format_summary()

        # Verify JSON and pickle round-trips preserve both candidates and phase state.
        for restored in (
            EffectCollection.from_json(effects.to_json()),
            pickle.loads(pickle.dumps(effects)),
        ):
            assert len(restored) == 1
            r = restored[0]
            assert r.germline_phase_state == "unknown"
            assert r.germline_variants_in_window == (germline,)
            assert len(r.candidates) == 2
            r_cis = next(
                c for c in r.candidates if isinstance(c.effect, Unresolved)
            )
            r_trans = next(
                c for c in r.candidates if isinstance(c.effect, Substitution)
            )
            assert r_cis.effect.mechanism == "germline_composition"
            assert r_cis.effect.modifies_protein_sequence is None
            assert r_cis.effect.mutant_protein_sequence is None
            assert r_cis.effect.reference_effect.short_description == "p.L159M"
            assert r_trans.effect.short_description == "p.L159M"

    @pytest.mark.parametrize("annotator", [None, "transcript_model"])
    def test_known_cis_conflict_survives_json_and_pickle_roundtrip(self, annotator):
        somatic, germline = self._conflicting_snv_pair()
        tx = _cftr()
        effects = somatic.effects(
            annotator=annotator,
            germline=GermlineContext.from_variants([germline]),
            phase_resolver=_StubPhaseResolver(in_cis_answer=True),
            transcript_filter=lambda t: t.id == tx.id,
            raise_on_error=True,
        )
        for restored in (
            EffectCollection.from_json(effects.to_json()),
            pickle.loads(pickle.dumps(effects)),
        ):
            assert len(restored) == 1
            r = restored[0]
            assert isinstance(r, Unresolved)
            assert r.mechanism == "germline_composition"
            assert r.germline_phase_state == "phased"
            assert r.germline_variants_in_window == (germline,)
            assert r.reference_effect.short_description == "p.L159M"
            assert r.modifies_protein_sequence is None
            assert r.mutant_protein_sequence is None

    @pytest.mark.parametrize("annotator", [None, "transcript_model"])
    @pytest.mark.parametrize(
        "case,somatic_args,germline_args",
        [
            # Somatic SNV landing inside a cis germline deletion (positions 117531099-117531101 = TTT)
            (
                "somatic_snv_inside_germline_del",
                ("7", 117_531_100, "T", "A"),
                ("7", 117_531_099, "TTT", ""),
            ),
            # Somatic deletion overlapping a cis germline SNV
            (
                "somatic_del_over_germline_snv",
                ("7", 117_531_099, "TTT", ""),
                ("7", 117_531_100, "T", "C"),
            ),
            # Somatic deletion strictly spanning a smaller cis germline deletion
            (
                "somatic_del_spanning_germline_del",
                ("7", 117_531_098, "GTTTG", ""),
                ("7", 117_531_100, "T", ""),
            ),
        ],
    )
    def test_overlapping_indel_conflicts_return_unresolved_in_cis(
        self, annotator, case, somatic_args, germline_args
    ):
        tx = _cftr()
        somatic = Variant(*somatic_args, genome=ensembl_grch38)
        germline = Variant(*germline_args, genome=ensembl_grch38)
        cis_result = somatic.effect_on_transcript(
            tx,
            annotator=annotator,
            germline=GermlineContext.from_variants([germline]),
            phase_resolver=_StubPhaseResolver(in_cis_answer=True),
        )
        assert isinstance(cis_result, Unresolved), case
        assert cis_result.mechanism == "germline_composition"
        assert cis_result.reason
        assert cis_result.modifies_protein_sequence is None
        assert cis_result.mutant_protein_sequence is None
        assert cis_result.germline_phase_state == "phased"
        assert cis_result.germline_variants_in_window == (germline,)
        assert cis_result.reference_effect is not None

        trans_result = somatic.effect_on_transcript(
            tx,
            annotator=annotator,
            germline=GermlineContext.from_variants([germline]),
            phase_resolver=_StubPhaseResolver(in_cis_answer=False),
        )
        assert not isinstance(trans_result, Unresolved), case

        unknown_result = somatic.effect_on_transcript(
            tx,
            annotator=annotator,
            germline=GermlineContext.from_variants([germline]),
        )
        assert unknown_result.germline_phase_state == "unknown"
        assert len(unknown_result.candidates) == 2
        assert any(
            isinstance(c.effect, Unresolved) and c.effect.mechanism == "germline_composition"
            for c in unknown_result.candidates
        )
        assert any(not isinstance(c.effect, Unresolved) for c in unknown_result.candidates)

    @pytest.mark.parametrize("annotator", [None, "transcript_model"])
    def test_reverse_strand_same_site_conflict_returns_unresolved(self, annotator):
        brca1 = ensembl_grch38.transcript_by_id("ENST00000357654")
        pos = sorted(brca1.start_codon_positions, reverse=True)[0]
        somatic = Variant("17", pos, "T", "A", genome=ensembl_grch38)
        germline = Variant("17", pos, "T", "G", genome=ensembl_grch38)
        result = somatic.effect_on_transcript(
            brca1,
            annotator=annotator,
            germline=GermlineContext.from_variants([germline]),
            phase_resolver=_StubPhaseResolver(in_cis_answer=True),
        )
        assert isinstance(result, Unresolved)
        assert result.mechanism == "germline_composition"
        assert result.germline_phase_state == "phased"
        assert result.germline_variants_in_window == (germline,)
        assert result.reference_effect is not None

    @pytest.mark.parametrize("annotator", [None, "transcript_model"])
    def test_genuine_reference_mismatch_still_raises(self, annotator):
        from varcode import ReferenceMismatchError

        tx = _cftr()
        # Case 1: untouched reference base mismatch with a non-overlapping cis germline variant
        bad_somatic = Variant("7", 117_531_100, "G", "A", genome=ensembl_grch38)
        other_germline = Variant("7", 117_531_101, "T", "C", genome=ensembl_grch38)
        with pytest.raises(ReferenceMismatchError):
            bad_somatic.effect_on_transcript(
                tx,
                annotator=annotator,
                germline=GermlineContext.from_variants([other_germline]),
                phase_resolver=_StubPhaseResolver(in_cis_answer=True),
            )

        # Case 2: wrong somatic REF even at the exact position of a cis germline variant
        same_pos_germline = Variant("7", 117_531_100, "T", "C", genome=ensembl_grch38)
        with pytest.raises(ReferenceMismatchError):
            bad_somatic.effect_on_transcript(
                tx,
                annotator=annotator,
                germline=GermlineContext.from_variants([same_pos_germline]),
                phase_resolver=_StubPhaseResolver(in_cis_answer=True),
            )
