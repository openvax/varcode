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

"""Shared transcript model: hypotheses → products → classification."""

from __future__ import annotations

from collections.abc import Callable, Iterable
from functools import lru_cache
from types import NotImplementedType
from typing import TYPE_CHECKING, Any, Optional

from .effect_hypotheses import (
    ClassifiedOutcome,
    EffectHypothesis,
    RealizedTranscriptProduct,
    merge_classified_outcomes,
    order_realized_candidates,
)
from .effects.codon_tables import codon_table_for_transcript
from .effects.effect_classes import (
    GermlineAlleleOverlap,
    IncompleteTranscript,
    NoncodingTranscript,
    Unresolved,
)
from .effects.transcript_helpers import has_complete_coding_sequence, is_coding_eligible
from .effects.effect_ordering import classification_priority
from .errors import HypothesisLimitError, ReferenceMismatchError
from .genome_sequence import plus_strand_slice, reference_range
from .circular_origin import TranscriptFrame
from .genomic_layout import (
    GenomicLayout,
    NonlocalStructuralEdit,
    SequenceUnavailable,
    UnsupportedLayoutEdit,
)
from .germline import (
    check_max_hypotheses, detect_germline_overlap, partition_germline_by_phase)
from .effects.hypothesis_limit import unresolved_hypothesis_limit
from .nucleotides import reverse_complement
from .splice_graph import (
    disrupted_splice_sites,
    enumerate_paired_splice_plans,
    variant_has_ml_splice_info,
)
from .transcript_layout import (
    DEFAULT_CRYPTIC_SPLICE_POLICY,
    CrypticSplicePolicy,
    build_exon_runs,
    classify_products,
    realize_splice_plan,
)
from .version import __version__ as _varcode_version

if TYPE_CHECKING:
    from .effects.base import MutationEffect
    from .germline import GermlineContext
    from .protocols import TranscriptLike
    from .structural_variant import StructuralVariant
    from .variant import Variant

DEFAULT_LOCAL_GERMLINE_AA_FLANK = 50


def provider_for_genome(genome, transcript):
    """Build a memoized ``(contig, start, end) -> str`` sequence provider.

    Parameters
    ----------
    genome : Genome-like
        Reference genome (prefers attached ``genome.fasta`` when present).
    transcript : Transcript-like
        Selected reference transcript for cDNA exon-slice reuse when chromosome
        FASTA is absent.

    Returns
    -------
    callable
        1-based inclusive sequence lookup raising ``SequenceUnavailable`` when
        no source covers the requested span.
    """
    has_dna = getattr(genome, "fasta", None) is not None

    @lru_cache(maxsize=1024)
    def provider(contig, start, end):
        sequence = ("" if has_dna or contig != transcript.contig else
                    plus_strand_slice(transcript, start, end))
        if not sequence:
            sequence = reference_range(genome, contig, start, end)
        if not sequence:
            from .genomic_layout import SequenceUnavailable
            raise SequenceUnavailable(
                "No reference sequence for %s:%d-%d" % (
                    contig, start, end))
        return sequence
    return provider


def _phase_probability(phase_hypotheses, hypothesis):
    if len(phase_hypotheses) > 1:
        return 1.0 / len(phase_hypotheses)
    return 1.0


def _phase_items(hypothesis):
    result = []
    result.extend((variant, "cis") for variant in hypothesis.cis)
    result.extend((variant, "trans") for variant in hypothesis.trans)
    return tuple(result)


def _status_map(transcript, layout, variants=(), cryptic_policy=None):
    runs = build_exon_runs(transcript, layout)
    statuses = disrupted_splice_sites(
        transcript, layout, runs,
        variants=variants, cryptic_policy=cryptic_policy,
    )
    return runs, {status.key: status for status in statuses}


def _change_cdna_offset(variant, transcript):
    start = (
        variant.affected_start
        if getattr(variant, "is_structural", False)
        else variant.trimmed_base1_start)
    try:
        return transcript.spliced_offset(start)
    except (KeyError, ValueError):
        return None


def attach_candidate_set(ordered):
    """Attach an ordered candidate tuple onto its top-ranked :class:`MutationEffect`."""
    top = ordered[0]
    top_effect = top.effect
    top_effect.candidates = ordered
    top_effect.realized_candidates = ordered
    top_effect.probability = top.probability
    top_effect.mechanism_rank = top.ordinal_key
    top_effect.hypotheses = top.hypotheses
    return top_effect


def _unique_alleles(variants):
    """Keep the first occurrence of each normalized allele, in input order."""
    unique = []
    for variant in variants:
        if not detect_germline_overlap(variant, unique):
            unique.append(variant)
    return tuple(unique)


def refine_transcript_model_effect(effect, observed):
    """Reconcile RNA products into an existing transcript-model effect's outcomes.

    Delegates to :func:`varcode.refine_effect` (the canonical refinement entry
    point exposed as ``effect.refine(...)``) when ``effect`` carries paired
    transcript-model or ``"dna"`` outcomes.

    Parameters
    ----------
    effect : MutationEffect
        Effect carrying paired ``realized_candidates`` or ``"dna"`` candidates.
    observed : iterable of EffectCandidate
        RNA-observed outcome candidates.

    Returns
    -------
    MutationEffect
        Updated effect when ``observed`` adds support or unmatched RNA models;
        otherwise ``effect`` unchanged.

    Notes
    -----
    Exact full-product and splice-junction matches support every compatible
    hypothesis, including distinct baselines that produce the same RNA. Partial
    fragments without matching junctions and reference-completed models remain
    explicit observed products with an unresolved comparison; their missing
    reference/phase mapping is never supplied by a DNA prediction.
    """
    from .prediction_refinement import effect_uses_paired_model, refine_effect

    observed_tuple = tuple(observed)
    if not observed_tuple or not effect_uses_paired_model(effect):
        return effect
    return refine_effect(effect, rna_resolver=observed_tuple)


def predict_transcript_model_effect(
        variants, transcript, germline_variants=(), phase_resolver=None,
        sequence_provider=None, max_hypotheses=64, max_phase_hypotheses=None,
        homozygous_germline=(), cryptic_policy=None,
        annotate_noncanonical_coding=False):
    """Predict one ordinary top effect with alternatives in ``.candidates``.

    Canonical and exon-skip paths resolve from transcript annotation alone.
    Intron retention and cryptic sites are also realized when genomic
    sequence is available, and remain explicit :class:`Unresolved`
    candidates at sequence-free tier 0. Rule order is never mislabeled as
    probability.

    More than ``max_phase_hypotheses`` phase hypotheses (default
    ``max_hypotheses``), or more than ``max_hypotheses`` combined
    phase/splice outcomes, gives an :class:`~varcode.Unresolved` effect
    with ``mechanism="hypothesis_limit"`` instead of a partial candidate
    set. ``homozygous_germline`` lists
    germline variants on both haplotypes, which are always cis.

    ``cryptic_policy`` accepts a :class:`~varcode.CrypticSplicePolicy`
    controlling the scan flank, score threshold, and per-junction cap for
    heuristic DNA cryptic splice-boundary candidates (default: 50 bp flank,
    at most 1 boundary per disrupted site).

    ``variants`` is a known-cis group. Members also present in the germline
    anchor the patient baseline; only novel alleles are applied to that
    baseline to obtain the mutant. Repeated normalized alleles are edited
    once. Other germline alleles retain their phase uncertainty.
    """
    max_hypotheses = check_max_hypotheses(max_hypotheses)
    max_phase_hypotheses = max_hypotheses if max_phase_hypotheses is None else (
        check_max_hypotheses(max_phase_hypotheses, "max_phase_hypotheses"))
    if cryptic_policy is None:
        cryptic_policy = DEFAULT_CRYPTIC_SPLICE_POLICY
    elif not isinstance(cryptic_policy, CrypticSplicePolicy):
        raise TypeError(
            "cryptic_policy must be a CrypticSplicePolicy or None, got %s"
            % type(cryptic_policy).__name__
        )
    variants = tuple(variants)
    if not variants:
        raise ValueError("predict_transcript_model_effect requires a somatic variant")
    germline_variants = _unique_alleles(germline_variants)
    somatic_variants = tuple(
        v for v in _unique_alleles(variants)
        if not detect_germline_overlap(v, germline_variants))
    if not somatic_variants:
        result = GermlineAlleleOverlap(variants[0], transcript)
        result.variants = variants
        return result
    primary = somatic_variants[0]

    def _is_nonlocal_or_junction_sv(v):
        v_sv_type = getattr(v, "sv_type", None)
        if v_sv_type is None:
            return False
        v_assembled = v_sv_type in ("DEL", "DUP", "INV") and v.alt_assembly
        v_nonlocal = v_sv_type in ("DEL", "DUP", "INV") and not TranscriptFrame(
            transcript).contains(v.affected_start, v.affected_end)
        v_junction = any(bracket in getattr(v, "symbolic_alt", "") for bracket in "[]")
        return v_sv_type in ("BND", "CNV", "INV") or v_assembled or v_nonlocal or v_junction

    structural_somatic = tuple(
        v for v in somatic_variants if getattr(v, "is_structural", False))
    point_somatic = tuple(
        v for v in somatic_variants if not getattr(v, "is_structural", False))
    if any(_is_nonlocal_or_junction_sv(v) for v in structural_somatic):
        if len(variants) == 1 and not germline_variants:
            # One established builder owns fusion partners, junction inserts and
            # supplied transcript assemblies. A finite single-transcript layout
            # must not replace those products with a clipped local span.
            from .effects.structural import predict_structural_variant_effect
            return predict_structural_variant_effect(
                primary, transcript,
                annotate_noncanonical_coding=annotate_noncanonical_coding)
        # Try realizing phased 2-partner or ordered multi-segment fusion paths
        # with cis/unphased germline and somatic point variants via GenomicLayout.
        can_fuse = (
            is_coding_eligible(transcript, annotate_noncanonical_coding)
            and structural_somatic
            and all(
                getattr(v, "sv_type", None) != "CNV"
                and not getattr(v, "alt_assembly", None)
                and bool(getattr(v, "junctions", ()))
                for v in structural_somatic
            )
        )
        if can_fuse:
            from .effects.structural_fusions import build_phased_fusion_effect
            try:
                fusion_result = build_phased_fusion_effect(
                    variants,
                    structural_somatic,
                    point_somatic,
                    transcript,
                    germline_variants=germline_variants,
                    phase_resolver=phase_resolver,
                    homozygous_germline=homozygous_germline,
                    max_phase_hypotheses=max_phase_hypotheses,
                    sequence_provider=sequence_provider,
                    annotate_noncanonical_coding=annotate_noncanonical_coding,
                )
            except HypothesisLimitError:
                return Unresolved(
                    primary, transcript, mechanism="hypothesis_limit",
                    reason="Phased fusion exceeds max_phase_hypotheses=%d"
                    % max_phase_hypotheses)
            if fusion_result is not None:
                return fusion_result
        return Unresolved(
            primary, transcript, mechanism="structural_haplotype",
            reason=("Composition across a supplied assembly or nonlocal junction "
                    "requires mapped patient-baseline coordinates"))
    if not is_coding_eligible(transcript, annotate_noncanonical_coding):
        return NoncodingTranscript(primary, transcript)
    if not has_complete_coding_sequence(transcript):
        return IncompleteTranscript(primary, transcript)
    if sequence_provider is None:
        sequence_provider = provider_for_genome(primary.genome, transcript)

    phase = partition_germline_by_phase(
        primary, germline_variants, phase_resolver,
        homozygous=homozygous_germline, cis_variants=variants)
    try:
        phase_hypotheses = phase.hypotheses(max_phase_hypotheses)
        outcomes = _realize_outcomes(
            variants, somatic_variants, transcript,
            phase_hypotheses,
            sequence_provider, max_hypotheses,
            phase_source=getattr(phase_resolver, "phase_source", None),
            cryptic_policy=cryptic_policy)
    except ReferenceMismatchError as error:
        expected, observed = error.genomic_expected_ref, error.genomic_observed_ref
        if transcript.on_backward_strand:
            expected, observed = reverse_complement(expected), reverse_complement(observed)
        try:
            offset = transcript.spliced_offset(error.genome_start)
        except (KeyError, ValueError):
            offset = None
        raise ReferenceMismatchError(
            error.variant, transcript, expected, observed,
            transcript_offset=offset, genome_start=error.genome_start,
            genome_end=error.genome_end) from error
    except NonlocalStructuralEdit as error:
        return Unresolved(
            primary, transcript, mechanism="nonlocal_structural_variant",
            reason=str(error))
    except HypothesisLimitError as error:
        result = unresolved_hypothesis_limit(
            primary, transcript, error.max_hypotheses, phase,
            _reference_effect(variants, transcript, germline_variants,
                              sequence_provider, max_hypotheses,
                              cryptic_policy=cryptic_policy,
                              annotate_noncanonical_coding=annotate_noncanonical_coding))
        result.variants = variants
        return result
    candidates = merge_classified_outcomes(outcomes)
    ordered = order_realized_candidates(candidates, classification_priority)
    result = attach_candidate_set(ordered)
    if germline_variants:
        phase_states = {h.phase_state for h in phase_hypotheses}
        result.germline_phase_state = (
            next(iter(phase_states)) if len(phase_states) == 1 else "unknown"
        )
        result.germline_variants_in_window = germline_variants
    if not getattr(transcript, "is_protein_coding", False):
        biotype = getattr(transcript, "biotype", None)
        if biotype:
            _attach_noncanonical_biotype_provenance(result, biotype)
    return result


def _realize_outcomes(
        variants, somatic_variants, transcript, phase_hypotheses,
        sequence_provider, max_hypotheses, phase_source=None,
        cryptic_policy=DEFAULT_CRYPTIC_SPLICE_POLICY):
    """Classify every phase hypothesis × splice plan.

    Raises :class:`~varcode.HypothesisLimitError` past ``max_hypotheses``
    outcomes and ``NonlocalStructuralEdit`` for edits the layout cannot hold.
    """
    primary = somatic_variants[0]
    outcomes = []
    enumeration_index = 0
    reference_effect_sentinel = object()
    cached_reference_effect = reference_effect_sentinel

    def get_reference_effect(cis_germline):
        nonlocal cached_reference_effect
        if cached_reference_effect is reference_effect_sentinel:
            cached_reference_effect = _reference_effect(
                somatic_variants,
                transcript,
                germline_variants=cis_germline,
                sequence_provider=sequence_provider,
                max_hypotheses=max_hypotheses,
                cryptic_policy=cryptic_policy,
            )
        return cached_reference_effect

    # Complete nucleotide alleles may cross a transcript boundary by more
    # than the splice scan flank. Keep their full genomic span before exon
    # projection; extending the layout does not extend the transcript.
    flank = max(50, cryptic_policy.scan_flank + 6)
    frame = TranscriptFrame(transcript)
    for variant in (*somatic_variants, *(v for h in phase_hypotheses for v in h.cis)):
        if not getattr(variant, "is_structural", False):
            for start, end in frame.images(
                    variant.trimmed_base1_start, variant.trimmed_base1_end):
                flank = max(flank, frame.start - start + 50, end - frame.end + 50)
    reference = GenomicLayout.from_transcript(
        transcript, flank=flank, sequence_provider=sequence_provider)
    for phase_hypothesis in phase_hypotheses:
        baseline_layout = reference.apply_variants(phase_hypothesis.cis)
        try:
            mutant_layout = baseline_layout.apply_variants(somatic_variants)
        except (
            ReferenceMismatchError,
            UnsupportedLayoutEdit,
            SequenceUnavailable,
            HypothesisLimitError,
        ):
            raise
        except (ValueError, KeyError) as error:
            if not phase_hypothesis.cis:
                raise
            # Verify somatic variants are valid on the untouched reference so
            # genuine reference mismatches and conflicting somatic edits still raise.
            reference.apply_variants(somatic_variants)
            if isinstance(error, KeyError):
                coord = error.args[0] if error.args else error
                reason = (
                    "Somatic variant cannot be applied onto cis germline baseline: "
                    "reference coordinate %s was removed by cis germline edits"
                    % (coord,)
                )
            else:
                reason = str(error)
            unavailable = RealizedTranscriptProduct(
                transcript,
                None,
                None,
                evidence={
                    "sequence_status": "unavailable",
                    "unresolved_mechanisms": ("germline_composition",),
                    "unresolved_reason": reason,
                },
            )
            hypothesis = EffectHypothesis(
                phase=_phase_items(phase_hypothesis),
                splice_plan=None,
                baseline_splice_plan=None,
                phase_probability=_phase_probability(
                    phase_hypotheses, phase_hypothesis),
                evidence={
                    "phase_state": phase_hypothesis.phase_state,
                    "phase_source": phase_source,
                    "somatic_variants": somatic_variants,
                    "shared_splice_sites": (),
                    "germline_composition_conflict": reason,
                },
                enumeration_index=enumeration_index)
            result = Unresolved(
                primary,
                transcript,
                mechanism="germline_composition",
                reason=reason,
                reference_effect=get_reference_effect(phase_hypothesis.cis),
            )
            result.variants = variants
            outcome = ClassifiedOutcome(
                hypothesis=hypothesis,
                effect=result,
                baseline=unavailable,
                mutant=unavailable,
                change_aa_offset=None,
                change_cdna_offset=_change_cdna_offset(primary, transcript))
            outcomes.append(outcome)
            enumeration_index += 1
            if len(outcomes) > max_hypotheses:
                raise HypothesisLimitError(max_hypotheses)
            continue
        baseline_runs, baseline_statuses = _status_map(
            transcript, baseline_layout,
            variants=phase_hypothesis.cis, cryptic_policy=cryptic_policy)
        mutant_runs, mutant_statuses = _status_map(
            transcript, mutant_layout,
            variants=(*phase_hypothesis.cis, *somatic_variants),
            cryptic_policy=cryptic_policy)
        shared_keys = frozenset(
            key for key in baseline_statuses.keys() & mutant_statuses.keys()
            if baseline_statuses[key] == mutant_statuses[key])
        try:
            plans = enumerate_paired_splice_plans(
                transcript, baseline_statuses.values(), mutant_statuses.values(),
                tuple(run.key for run in baseline_runs),
                tuple(run.key for run in mutant_runs), shared_keys,
                max_plans=max_hypotheses - len(outcomes),
                baseline_layout=baseline_layout,
                mutant_layout=mutant_layout,
                baseline_runs=baseline_runs,
                mutant_runs=mutant_runs,
                cryptic_policy=cryptic_policy)
        except HypothesisLimitError as error:
            raise HypothesisLimitError(max_hypotheses) from error

        baseline_status_tuple = tuple(baseline_statuses.values())
        mutant_status_tuple = tuple(mutant_statuses.values())
        baseline_products_by_plan = {}
        mutant_products_by_plan = {}
        for baseline_plan, plan in plans:
            baseline_key = id(baseline_plan)
            baseline_product = baseline_products_by_plan.get(baseline_key)
            if baseline_product is None:
                baseline_product, _ = realize_splice_plan(
                    transcript, baseline_layout, baseline_plan,
                    baseline_status_tuple,
                    cryptic_policy=cryptic_policy,
                    runs=baseline_runs)
                baseline_products_by_plan[baseline_key] = baseline_product
            mutant_key = id(plan)
            mutant_product = mutant_products_by_plan.get(mutant_key)
            if mutant_product is None:
                mutant_product, _ = realize_splice_plan(
                    transcript, mutant_layout, plan,
                    mutant_status_tuple,
                    cryptic_policy=cryptic_policy,
                    runs=mutant_runs)
                mutant_products_by_plan[mutant_key] = mutant_product
            hypothesis = EffectHypothesis(
                phase=_phase_items(phase_hypothesis),
                splice_plan=plan,
                baseline_splice_plan=baseline_plan,
                phase_probability=_phase_probability(
                    phase_hypotheses, phase_hypothesis),
                evidence={
                    "phase_state": phase_hypothesis.phase_state,
                    "phase_source": phase_source,
                    "somatic_variants": somatic_variants,
                    "shared_splice_sites": tuple(sorted(shared_keys)),
                },
                enumeration_index=enumeration_index)
            result = classify_products(
                primary, transcript, baseline_product, mutant_product)
            result.variants = variants
            result.splice_signal = tuple(sorted(mutant_statuses)) or None
            outcome = ClassifiedOutcome(
                hypothesis=hypothesis,
                effect=result,
                baseline=baseline_product,
                mutant=mutant_product,
                change_aa_offset=getattr(
                    result, "aa_mutation_start_offset", None),
                change_cdna_offset=_change_cdna_offset(primary, transcript))
            outcomes.append(outcome)
            enumeration_index += 1
            if len(outcomes) > max_hypotheses:
                raise HypothesisLimitError(max_hypotheses)
    return outcomes


def _attach_noncanonical_biotype_provenance(effect, biotype):
    """Record noncanonical transcript biotype onto realized MutantTranscript evidence."""
    from dataclasses import replace as _replace

    seen = set()
    targets = [effect]
    for cand in getattr(effect, "realized_candidates", ()) or ():
        targets.append(cand.effect)
    for eff in targets:
        if id(eff) in seen:
            continue
        seen.add(id(eff))
        mt = getattr(eff, "mutant_transcript", None)
        if mt is not None:
            ev = {**dict(mt.evidence or {}), "transcript_biotype": biotype}
            eff.mutant_transcript = _replace(mt, evidence=ev)


def _reference_effect(
        variants, transcript, germline_variants, sequence_provider,
        max_hypotheses, cryptic_policy=DEFAULT_CRYPTIC_SPLICE_POLICY,
        annotate_noncanonical_coding=False):
    """The prediction without germline context, as ``effects()`` returns it,
    or ``None`` when that prediction is itself over the limit."""
    from .splice_outcomes import enumerate_splice_outcomes
    if not germline_variants:
        return None
    reference = predict_transcript_model_effect(
        variants, transcript, sequence_provider=sequence_provider,
        max_hypotheses=max_hypotheses, cryptic_policy=cryptic_policy,
        annotate_noncanonical_coding=annotate_noncanonical_coding)
    if isinstance(reference, Unresolved) and reference.mechanism == "hypothesis_limit":
        return None
    return enumerate_splice_outcomes(reference)


def _variant_genomic_span(variant):
    """Return 1-based inclusive ``(start, end)`` genomic span for ``variant``."""
    if getattr(variant, "is_structural", False):
        start = int(variant.affected_start)
        end = int(variant.affected_end)
        return (min(start, end), max(start, end))
    start = getattr(variant, "trimmed_base1_start", None)
    if start is None:
        start = variant.start
    start = int(start)
    end = getattr(variant, "trimmed_base1_end", None)
    if end is None:
        end = getattr(variant, "end", None) or start
    end = int(end)
    return (start, max(start, end))


def _intervals_overlap(a_start, a_end, b_start, b_end):
    return a_start <= b_end and b_start <= a_end


def _variant_touches_interval(frame, variant, iv_start, iv_end):
    v_start, v_end = _variant_genomic_span(variant)
    return any(
        _intervals_overlap(s, e, iv_start, iv_end)
        for s, e in frame.images(v_start, v_end))


def _clipped_exon_cdna_info(transcript, frame, variant):
    """Map ``variant`` onto overlapping exon cDNA intervals, even across terminal boundaries."""
    if getattr(variant, "is_structural", False):
        return (), False, False, False
    exons = frame.exon_intervals
    if not exons:
        return (), False, False, False
    v_start, v_end = _variant_genomic_span(variant)
    images = frame.images(v_start, v_end)
    if not images:
        return (), False, False, False
    strictly_single = all(
        any(ex_s <= s and e <= ex_e for ex_s, ex_e in exons)
        for s, e in images)
    first_ex_s, first_ex_e = exons[0]
    last_ex_s, last_ex_e = exons[-1]
    crosses_5p = False
    crosses_3p = False
    spans = []
    for im_s, im_e in images:
        if frame.backward:
            if _intervals_overlap(im_s, im_e, first_ex_s, first_ex_e) and im_e > first_ex_e:
                crosses_5p = True
            if _intervals_overlap(im_s, im_e, last_ex_s, last_ex_e) and im_s < last_ex_s:
                crosses_3p = True
        else:
            if _intervals_overlap(im_s, im_e, first_ex_s, first_ex_e) and im_s < first_ex_s:
                crosses_5p = True
            if _intervals_overlap(im_s, im_e, last_ex_s, last_ex_e) and im_e > last_ex_e:
                crosses_3p = True
        for ex_s, ex_e in exons:
            if not _intervals_overlap(im_s, im_e, ex_s, ex_e):
                continue
            ov_s = max(im_s, ex_s)
            ov_e = min(im_e, ex_e)
            try:
                o1 = int(transcript.spliced_offset(frame.genomic(ov_s)))
                o2 = int(transcript.spliced_offset(frame.genomic(ov_e)))
            except (AttributeError, KeyError, ValueError):
                continue
            spans.append((min(o1, o2), max(o1, o2)))
    return tuple(spans), strictly_single, crosses_5p, crosses_3p


def _variant_cdna_span(transcript, frame, variant):
    """Return 0-based inclusive cDNA ``(lo, hi)`` when strictly within one exon."""
    spans, strictly_single, _, _ = _clipped_exon_cdna_info(transcript, frame, variant)
    if not strictly_single or len(spans) != 1:
        return None
    return spans[0]


def _transcript_intron_geometry(frame):
    """Return ``(introns, splice_windows)`` in ``TranscriptFrame`` coordinates.

    Each intron entry is ``(intron_idx, intron_span, donor_win, acceptor_win,
    donor_canon, acceptor_canon, donor_cross, acceptor_cross, left_exon_idx,
    right_exon_idx)``. Donor and acceptor windows match
    :func:`varcode.splice_graph.donor_status` (3 exonic + 6 intronic) and
    :func:`varcode.splice_graph.acceptor_status` (3 intronic + 1 exonic).
    """
    exons = frame.exon_intervals
    backward = frame.backward
    before_origin = frame.exon_number_before_origin
    introns = []
    splice_windows = []
    for idx in range(len(exons) - 1):
        if before_origin is not None and (idx + 1) == before_origin:
            continue
        e1_s, e1_e = exons[idx]
        e2_s, e2_e = exons[idx + 1]
        if backward:
            intron_span = (e2_e + 1, e1_s - 1)
            donor_win = (e1_s - 6, e1_s + 2)
            acceptor_win = (e2_e, e2_e + 3)
            donor_canon = (e1_s - 2, e1_s - 1)
            acceptor_canon = (e2_e + 1, e2_e + 2)
            donor_cross = (e1_s - 1, e1_s)
            acceptor_cross = (e2_e, e2_e + 1)
        else:
            intron_span = (e1_e + 1, e2_s - 1)
            donor_win = (e1_e - 2, e1_e + 6)
            acceptor_win = (e2_s - 3, e2_s)
            donor_canon = (e1_e + 1, e1_e + 2)
            acceptor_canon = (e2_s - 2, e2_s - 1)
            donor_cross = (e1_e, e1_e + 1)
            acceptor_cross = (e2_s - 1, e2_s)
        splice_windows.append(donor_win)
        splice_windows.append(acceptor_win)
        if intron_span[0] <= intron_span[1]:
            introns.append((
                idx, intron_span, donor_win, acceptor_win,
                donor_canon, acceptor_canon, donor_cross, acceptor_cross,
                idx, idx + 1))
    return introns, splice_windows


def _variant_touches_canonical_splice(frame, variant, entry):
    _, _, _, _, donor_canon, acceptor_canon, donor_cross, acceptor_cross, _, _ = entry
    v_start, v_end = _variant_genomic_span(variant)
    for s, e in frame.images(v_start, v_end):
        if (_intervals_overlap(s, e, *donor_canon)
                or _intervals_overlap(s, e, *acceptor_canon)
                or (s <= donor_cross[0] and e >= donor_cross[1])
                or (s <= acceptor_cross[0] and e >= acceptor_cross[1])):
            return True
    return False


def _query_frame_interval(germline_ctx, frame, start, end, seen, collected):
    if frame.join is None:
        start = max(1, start)
    if start > end:
        return
    for g_start, g_end in frame.genomic_intervals(start, end):
        for variant in germline_ctx.variants_in_window(frame.contig, g_start, g_end):
            if variant not in seen:
                seen.add(variant)
                collected.append(variant)


def _compute_frameshift_stop_cdna_offset(
        transcript, frame, somatic_variants, germline_cdna,
        cds_start, cdna_seq):
    """Return 0-based inclusive reference cDNA end offset of the first intact stop
    codon reached by a single interior-exon somatic frameshift, or ``None``.

    Returns ``None`` (conservative unbounded fallback) if multiple somatic variants
    are present, the edit is not strictly within one exon, no in-frame stop is
    reached before the end of the transcript, any germline variant overlaps the
    new stop codon, or any germline indel sits upstream of that stop codon.
    """
    if len(somatic_variants) != 1:
        return None
    sv = somatic_variants[0]
    if getattr(sv, "is_structural", False):
        return None
    cdna_span = _variant_cdna_span(transcript, frame, sv)
    if cdna_span is None:
        return None
    s_lo, s_hi = cdna_span
    ref = getattr(sv, "trimmed_ref", "") or ""
    alt = getattr(sv, "trimmed_alt", "") or ""
    delta = len(alt) - len(ref)
    if delta % 3 == 0:
        return None

    seq = str(cdna_seq).upper()
    alt_tx = reverse_complement(alt).upper() if transcript.on_backward_strand else alt.upper()
    if ref:
        mut_cdna = seq[:s_lo] + alt_tx + seq[s_hi + 1:]
    else:
        # Pure insertion: insert after anchor on + strand, before on - strand.
        insert_at = s_lo if transcript.on_backward_strand else s_lo + 1
        mut_cdna = seq[:insert_at] + alt_tx + seq[insert_at:]

    codon_table = codon_table_for_transcript(transcript)
    stop_codons = codon_table.stop_codons
    mut_stop_end = None
    for pos in range(cds_start, len(mut_cdna) - 2, 3):
        if mut_cdna[pos:pos + 3] in stop_codons:
            mut_stop_end = pos + 2
            break
    if mut_stop_end is None:
        return None
    ref_stop_end = mut_stop_end - delta
    if ref_stop_end < s_lo:
        return None
    ref_stop_start = max(cds_start, ref_stop_end - 2)

    # Conservative check: if any germline variant overlaps the new stop codon
    # or introduces an indel upstream of it, the stop codon is not guaranteed intact.
    for g, g_span in germline_cdna.items():
        if g_span is None:
            continue
        g_lo, g_hi = g_span
        if _intervals_overlap(g_lo, g_hi, ref_stop_start, ref_stop_end):
            return None
        g_delta = len(getattr(g, "trimmed_alt", "") or "") - len(getattr(g, "trimmed_ref", "") or "")
        if g_delta != 0 and cds_start <= g_hi and g_lo <= ref_stop_end:
            return None
    return ref_stop_end


def _compute_intron_retention_bound(
        transcript, frame, entry, germline_in_intron,
        cds_start, cds_stop_end, cdna_seq, sequence_provider):
    """Return ``(start, end)`` in ``TranscriptFrame`` coords from donor through the
    first intact in-frame intronic stop codon, or ``None`` if unbounded."""
    _, intron_span, _, _, _, _, _, _, left_idx, _ = entry
    in_s, in_e = intron_span
    intron_len = in_e - in_s + 1
    if intron_len <= 0:
        return None
    e1_s, e1_e = frame.exon_intervals[left_idx]
    donor_exon_pos = e1_s if frame.backward else e1_e
    try:
        left_end_cdna = int(transcript.spliced_offset(frame.genomic(donor_exon_pos)))
    except (AttributeError, KeyError, ValueError):
        return None
    # Conservative for 5'-UTR introns; 3'-UTR introns don't translate unless readthrough.
    if left_end_cdna < cds_start or left_end_cdna >= cds_stop_end:
        return None

    provider = sequence_provider
    if provider is None:
        genome = getattr(transcript, "genome", None)
        if genome is None:
            return None
        provider = provider_for_genome(genome, transcript)

    scan_len = min(intron_len, 2000)
    if frame.backward:
        q_s, q_e = in_e - scan_len + 1, in_e
    else:
        q_s, q_e = in_s, in_s + scan_len - 1
    try:
        pieces = [
            provider(frame.contig, g_s, g_e)
            for g_s, g_e in frame.genomic_intervals(q_s, q_e)]
    except Exception:
        return None
    intron_dna = "".join(pieces).upper()
    if len(intron_dna) != scan_len:
        return None
    if frame.backward:
        intron_dna = reverse_complement(intron_dna)

    rem = (left_end_cdna - cds_start + 1) % 3
    prefix = str(cdna_seq[left_end_cdna - rem + 1:left_end_cdna + 1]).upper() if rem else ""
    seq = prefix + intron_dna
    stop_codons = codon_table_for_transcript(transcript).stop_codons
    intron_stop_end_offset = None
    for pos in range(0, len(seq) - 2, 3):
        if seq[pos:pos + 3] in stop_codons:
            off = pos + 2 - rem
            if off >= 0:
                intron_stop_end_offset = off
                break
    if intron_stop_end_offset is None:
        return None

    if frame.backward:
        ret_bound = (in_e - intron_stop_end_offset, in_e)
        stop_span = (in_e - intron_stop_end_offset, in_e - max(0, intron_stop_end_offset - 2))
    else:
        ret_bound = (in_s, in_s + intron_stop_end_offset)
        stop_span = (in_s + max(0, intron_stop_end_offset - 2), in_s + intron_stop_end_offset)

    # Conservative check: if any germline variant overlaps the intronic stop
    # codon or is an indel before it, the stop codon is not guaranteed intact.
    for g in germline_in_intron:
        if _variant_touches_interval(frame, g, *stop_span):
            return None
        g_delta = len(getattr(g, "trimmed_alt", "") or "") - len(getattr(g, "trimmed_ref", "") or "")
        if g_delta != 0 and _variant_touches_interval(frame, g, *ret_bound):
            return None
    return ret_bound


def _is_synonymous_coding_snv(transcript, variant, g_offset, cds_start, cdna_seq):
    """Return True only when ``variant`` is provably a synonymous SNV in frame 0."""
    ref = getattr(variant, "trimmed_ref", "")
    alt = getattr(variant, "trimmed_alt", "")
    if len(ref) != 1 or len(alt) != 1:
        return False
    codon_idx = (g_offset - cds_start) // 3
    codon_offset = cds_start + codon_idx * 3
    if codon_offset < 0 or codon_offset + 3 > len(cdna_seq):
        return False
    ref_codon = str(cdna_seq[codon_offset:codon_offset + 3]).upper()
    if len(ref_codon) != 3:
        return False
    pos_in_codon = g_offset - codon_offset
    expected_ref = reverse_complement(ref).upper() if transcript.on_backward_strand else ref.upper()
    # Never drop a variant whose REF disagrees with transcript sequence: let
    # the layout raise ReferenceMismatchError honestly.
    if ref_codon[pos_in_codon] != expected_ref:
        return False
    alt_base = reverse_complement(alt).upper() if transcript.on_backward_strand else alt.upper()
    mut_codon = ref_codon[:pos_in_codon] + alt_base + ref_codon[pos_in_codon + 1:]
    # Keep TGA codons conservatively for selenocysteine recoding.
    if ref_codon == "TGA" or mut_codon == "TGA":
        return False
    codon_table = codon_table_for_transcript(transcript)
    ref_aa = codon_table.forward_table.get(ref_codon)
    mut_aa = codon_table.forward_table.get(mut_codon)
    return ref_aa is not None and ref_aa == mut_aa


def _select_context_germline(
        variants, transcript, germline_ctx, phase_resolver,
        max_phase_hypotheses, cryptic_policy, local_aa_flank,
        sequence_provider=None, annotate_noncanonical_coding=False):
    """Select germline variants relevant to ``variants`` on ``transcript``.

    Returns ``(selected_germline, homozygous_germline, open_distant_blocks)``:

    1. **Genomic collection**: query exons (with donor ``+6`` / acceptor ``-3``
       splice-signal flanks), somatic variant spans (for allele overlap), and
       the full span of any intron disrupted by a somatic variant or a
       canonical essential germline splice-site edit (donor ``+1/+2``, acceptor
       ``-2/-1``, or boundary deletion). Deep-intronic SNPs in unperturbed
       introns and introns next to distant weak germline flanks are skipped.
    2. **Protein-invariance pruning**: for complete protein-coding transcripts,
       drop heterozygous non-splice germline variants that provably cannot
       change splicing, baseline protein, or mutant protein (3'-UTR past the
       effective stop codon, 5'-UTR when somatic does not touch 5'-UTR/start,
       isolated synonymous coding SNVs in an unperturbed reading frame outside
       any somatic codon, and deep-intronic SNPs past the first intact in-frame
       intronic stop and outside cryptic splice windows).
    3. **Local-window fallback**: only if remaining unphased heterozygous
       variants still exceed ``max_phase_hypotheses`` and ``local_aa_flank`` is
       not ``None``, delegate to :func:`varcode.prediction_refinement.partition_local_phase_blocks`
       with ``local_aa_flank`` so distant non-truncating blocks are placed in
       ``open_phase_blocks`` (preserving upstream ``StartLoss`` / ``PrematureStop``
       and exact ``certified_local`` invariants).
    """
    from .prediction_refinement import partition_local_phase_blocks

    frame = TranscriptFrame(transcript)
    introns, splice_windows = _transcript_intron_geometry(frame)

    # Stage 1: collect exonic (+ splice-signal flank) and somatic-overlapping variants.
    seen: set = set()
    collected: list = []
    n_exons = len(frame.exon_intervals)
    before_origin = frame.exon_number_before_origin
    for idx, (ex_s, ex_e) in enumerate(frame.exon_intervals):
        has_donor = (idx + 1) < n_exons and (idx + 1) != before_origin
        has_acceptor = idx > 0 and idx != before_origin
        if frame.backward:
            q_s = ex_s - (6 if has_donor else 0)
            q_e = ex_e + (3 if has_acceptor else 0)
        else:
            q_s = ex_s - (3 if has_acceptor else 0)
            q_e = ex_e + (6 if has_donor else 0)
        _query_frame_interval(germline_ctx, frame, q_s, q_e, seen, collected)
    for sv in variants:
        s_start, s_end = _variant_genomic_span(sv)
        for im_s, im_e in frame.images(s_start, s_end):
            _query_frame_interval(germline_ctx, frame, im_s, im_e, seen, collected)

    # Expand into an intron only when touched by a somatic variant, a
    # canonical essential germline splice loss (donor +1/+2, acceptor -2/-1,
    # or boundary deletion), or an ML splice prediction/scorer — never for
    # distant weak germline flank SNPs.
    has_ml_splice = (
        getattr(cryptic_policy, "splice_scorer", None) is not None
        or any(variant_has_ml_splice_info(sv) for sv in variants)
    )
    somatic_disrupted_introns: dict[int, tuple] = {}
    expanded_introns: dict[int, tuple] = {}
    stage1_germline = tuple(collected)
    for entry in introns:
        idx, intron_span, donor_win, acceptor_win = entry[:4]
        somatic_hit = any(
            _variant_touches_interval(frame, sv, *donor_win)
            or _variant_touches_interval(frame, sv, *acceptor_win)
            for sv in variants)
        if not somatic_hit and has_ml_splice:
            somatic_hit = any(
                _variant_touches_interval(frame, sv, *intron_span)
                or _variant_touches_interval(frame, sv, *frame.exon_intervals[entry[8]])
                or _variant_touches_interval(frame, sv, *frame.exon_intervals[entry[9]])
                for sv in variants)
        germline_canon_hit = any(
            _variant_touches_canonical_splice(frame, g, entry)
            for g in stage1_germline)
        if somatic_hit:
            somatic_disrupted_introns[idx] = entry
        if somatic_hit or germline_canon_hit:
            expanded_introns[idx] = entry
            _query_frame_interval(
                germline_ctx, frame, intron_span[0], intron_span[1], seen, collected)

    collected_tuple = _unique_alleles(collected)
    if not collected_tuple:
        return (), (), ()

    homozygous_all = tuple(germline_ctx.homozygous(collected_tuple))
    homozygous_set = set(homozygous_all)

    if (not is_coding_eligible(transcript, annotate_noncanonical_coding)
            or not has_complete_coding_sequence(transcript)):
        return collected_tuple, homozygous_all, ()

    # Extract CDS geometry; fall back conservatively if stub transcript lacks offsets.
    try:
        start_offsets = tuple(transcript.start_codon_spliced_offsets)
        stop_offsets = tuple(transcript.stop_codon_spliced_offsets)
        cdna_seq = transcript.sequence
    except (AttributeError, KeyError, ValueError):
        return collected_tuple, homozygous_all, ()
    if not start_offsets or not stop_offsets or not cdna_seq:
        return collected_tuple, homozygous_all, ()

    cds_start = min(start_offsets)
    cds_stop_start = min(stop_offsets)
    cds_stop_end = max(stop_offsets)

    somatic_has_splice_disruption = bool(somatic_disrupted_introns)
    has_structural = any(getattr(v, "is_structural", False) for v in variants)
    somatic_codons: set[int] = set()
    somatic_touches_5utr = False
    somatic_touches_stop_or_3utr = False
    earliest_somatic_fs: Optional[int] = None
    earliest_germline_fs: Optional[int] = None

    for sv in variants:
        if getattr(sv, "is_structural", False):
            continue
        sv_spans, sv_single, sv_5p, sv_3p = _clipped_exon_cdna_info(transcript, frame, sv)
        if sv_5p:
            somatic_touches_5utr = True
            earliest_somatic_fs = (
                cds_start if earliest_somatic_fs is None else min(earliest_somatic_fs, cds_start))
        if sv_3p:
            somatic_touches_stop_or_3utr = True
        delta = len(getattr(sv, "trimmed_alt", "") or "") - len(getattr(sv, "trimmed_ref", "") or "")
        for s_lo, s_hi in sv_spans:
            if s_lo < cds_start + 3:
                somatic_touches_5utr = True
            if s_hi >= cds_stop_start:
                somatic_touches_stop_or_3utr = True
            if (delta % 3 != 0 or not sv_single) and s_hi >= cds_start and s_lo <= cds_stop_end:
                earliest_somatic_fs = (
                    s_lo if earliest_somatic_fs is None else min(earliest_somatic_fs, s_lo))
            if s_hi >= cds_start and s_lo <= cds_stop_end:
                c_lo = max(cds_start, s_lo)
                c_hi = min(cds_stop_end, s_hi)
                for pos in range(c_lo, c_hi + 1):
                    somatic_codons.add((pos - cds_start) // 3)

    # Pre-scan germline variants for splice windows, germline frameshifts,
    # stop touches, and multi-germline codon collisions.
    germline_cdna: dict[Any, Optional[tuple[int, int]]] = {}
    germline_in_splice_window: dict[Any, bool] = {}
    germline_codon_counts: dict[int, int] = {}
    germline_touches_stop = False
    germline_canon_splice_disruption = False

    for g in collected_tuple:
        germline_in_splice_window[g] = any(
            _variant_touches_interval(frame, g, *w) for w in splice_windows)
        if any(_variant_touches_canonical_splice(frame, g, entry) for entry in introns):
            germline_canon_splice_disruption = True
        g_span = _variant_cdna_span(transcript, frame, g)
        germline_cdna[g] = g_span
        if g_span is None:
            continue
        g_lo, g_hi = g_span
        if g_lo <= cds_stop_end and g_hi >= cds_stop_start:
            germline_touches_stop = True
        delta = len(getattr(g, "trimmed_alt", "") or "") - len(getattr(g, "trimmed_ref", "") or "")
        if delta % 3 != 0 and g_hi >= cds_start and g_lo <= cds_stop_end:
            earliest_germline_fs = (
                g_lo if earliest_germline_fs is None else min(earliest_germline_fs, g_lo))
        if g_hi >= cds_start and g_lo <= cds_stop_end:
            c_lo = max(cds_start, g_lo)
            c_hi = min(cds_stop_end, g_hi)
            for codon_idx in range((c_lo - cds_start) // 3, (c_hi - cds_start) // 3 + 1):
                germline_codon_counts[codon_idx] = germline_codon_counts.get(codon_idx, 0) + 1

    # Compute exact frameshift stop bound when somatic causes a single-exon frameshift.
    global_splice_perturbation = somatic_has_splice_disruption or germline_canon_splice_disruption
    frameshift_stop_cdna_offset: Optional[int] = None
    if (earliest_somatic_fs is not None
            and earliest_germline_fs is None
            and not global_splice_perturbation
            and not has_structural):
        frameshift_stop_cdna_offset = _compute_frameshift_stop_cdna_offset(
            transcript, frame, variants, germline_cdna, cds_start, cdna_seq)

    earliest_frameshift = (
        earliest_somatic_fs if earliest_germline_fs is None
        else earliest_germline_fs if earliest_somatic_fs is None
        else min(earliest_somatic_fs, earliest_germline_fs))

    reads_past_stop = (
        global_splice_perturbation
        or has_structural
        or somatic_touches_stop_or_3utr
        or germline_touches_stop
        or (earliest_germline_fs is not None)
        or (earliest_somatic_fs is not None and (
            frameshift_stop_cdna_offset is None
            or frameshift_stop_cdna_offset > cds_stop_end)))

    # Compute pre-stop retention bounds for expanded introns so deep-intronic
    # het SNPs past the first intact intronic stop and outside cryptic windows
    # are pruned in Stage 2 (and excluded from local blocks in Stage 3).
    intron_retention_bounds: dict[int, Optional[tuple[int, int]]] = {}
    cryptic_pad = cryptic_policy.scan_flank + 6
    for idx, entry in expanded_introns.items():
        in_s, in_e = entry[1]
        in_germline = [
            g for g in collected_tuple
            if germline_cdna[g] is None and _variant_touches_interval(frame, g, in_s, in_e)]
        intron_retention_bounds[idx] = _compute_intron_retention_bound(
            transcript, frame, entry, in_germline,
            cds_start, cds_stop_end, cdna_seq, sequence_provider)

    # Stage 2: drop provably protein-invariant heterozygous non-splice variants.
    stage2: list = []
    for g in collected_tuple:
        if (g in homozygous_set
                or getattr(g, "is_structural", False)
                or germline_in_splice_window[g]
                or any(detect_germline_overlap(sv, (g,)) for sv in variants)):
            stage2.append(g)
            continue
        g_span = germline_cdna[g]
        if g_span is None:
            # Purely intronic variant inside an expanded disrupted intron:
            # keep only if inside cryptic scan windows or pre-stop retention region.
            keep_intronic = False
            for idx, entry in expanded_introns.items():
                in_s, in_e = entry[1]
                if not _variant_touches_interval(frame, g, in_s, in_e):
                    continue
                if (_variant_touches_interval(frame, g, in_s, min(in_e, in_s + cryptic_pad))
                        or _variant_touches_interval(frame, g, max(in_s, in_e - cryptic_pad), in_e)):
                    keep_intronic = True
                    break
                ret_bound = intron_retention_bounds.get(idx)
                if ret_bound is None or _variant_touches_interval(frame, g, *ret_bound):
                    keep_intronic = True
                    break
            else:
                # Non-single-exon variant crossing a terminal/exon boundary (not purely intronic).
                if _clipped_exon_cdna_info(transcript, frame, g)[0]:
                    keep_intronic = True
            if keep_intronic:
                stage2.append(g)
            continue
        g_lo, g_hi = g_span
        # 3'-UTR strictly after effective stop codon.
        if g_lo > cds_stop_end:
            if not reads_past_stop:
                continue
            if frameshift_stop_cdna_offset is not None and g_lo > frameshift_stop_cdna_offset:
                continue
        # 5'-UTR strictly before start codon when somatic doesn't touch 5'-UTR/start.
        if (g_hi < cds_start
                and not global_splice_perturbation
                and not has_structural
                and not somatic_touches_5utr):
            continue
        # Isolated synonymous coding SNV in an unperturbed reading frame
        # (including strictly after an intact premature frameshift stop codon).
        in_unperturbed_frame = (
            earliest_frameshift is None
            or g_lo < earliest_frameshift
            or (frameshift_stop_cdna_offset is not None and g_lo > frameshift_stop_cdna_offset))
        if (g_lo == g_hi
                and cds_start + 3 <= g_lo < cds_stop_start
                and not global_splice_perturbation
                and not has_structural
                and in_unperturbed_frame):
            codon_idx = (g_lo - cds_start) // 3
            if (codon_idx not in somatic_codons
                    and germline_codon_counts.get(codon_idx, 0) == 1
                    and _is_synonymous_coding_snv(transcript, g, g_lo, cds_start, cdna_seq)):
                continue
        stage2.append(g)

    stage2_tuple = tuple(stage2)
    homozygous_stage2 = tuple(g for g in stage2_tuple if g in homozygous_set)
    if not stage2_tuple or local_aa_flank is None:
        return stage2_tuple, homozygous_stage2, ()

    # Stage 3: only if unphased relevant variants still exceed max_phase_hypotheses,
    # delegate to the shared partition_local_phase_blocks helper parameterized by
    # local_aa_flank so distant non-truncating blocks go into open_phase_blocks.
    somatic_novel = tuple(
        v for v in _unique_alleles(variants)
        if not detect_germline_overlap(v, stage2_tuple))
    if not somatic_novel:
        return stage2_tuple, homozygous_stage2, ()

    phase = partition_germline_by_phase(
        somatic_novel[0], stage2_tuple, phase_resolver,
        homozygous=homozygous_stage2, cis_variants=variants)
    if phase.hypothesis_count <= max_phase_hypotheses:
        return stage2_tuple, homozygous_stage2, ()

    local_phase, distant_blocks = partition_local_phase_blocks(
        somatic_novel,
        transcript,
        phase,
        local_aa_flank=local_aa_flank,
        disrupted_introns={idx: entry[1] for idx, entry in somatic_disrupted_introns.items()},
        intron_retention_bounds=intron_retention_bounds,
        cryptic_scan_flank=cryptic_policy.scan_flank,
        frameshift_stop_cdna_offset=frameshift_stop_cdna_offset,
        reads_past_stop=reads_past_stop,
    )

    # If even the local blocks exceed max_phase_hypotheses, keep the full
    # stage-2 partition intact so Unresolved(hypothesis_limit) preserves all
    # open distant blocks for downstream PhaseSummary / query_outcomes() / refine().
    if not distant_blocks or local_phase.hypothesis_count > max_phase_hypotheses:
        return stage2_tuple, homozygous_stage2, ()

    distant_variants = {
        g for block in distant_blocks for side in block for g in side}
    local_tuple = tuple(g for g in stage2_tuple if g not in distant_variants)
    return (
        local_tuple,
        tuple(g for g in local_tuple if g in homozygous_set),
        tuple(distant_blocks),
    )


def annotate_transcript_with_context(
        variants: Variant | StructuralVariant | Iterable[Variant | StructuralVariant],
        transcript: TranscriptLike,
        germline_ctx: GermlineContext,
        phase_resolver: Any = None,
        *,
        sequence_provider: Optional[Callable[[str, int, int], str]] = None,
        max_hypotheses: int = 64,
        max_phase_hypotheses: Optional[int] = None,
        cryptic_policy: Optional[CrypticSplicePolicy] = None,
        local_aa_flank: Optional[int] = DEFAULT_LOCAL_GERMLINE_AA_FLANK,
        annotate_noncanonical_coding: bool = False,
) -> MutationEffect | NotImplementedType:
    """Predict the effect of somatic variant(s) on ``transcript`` in a patient's germline context.

    Selects germline variants from ``germline_ctx`` that can affect splicing,
    the patient baseline protein, or the mutant protein, then runs the shared
    transcript model (:func:`predict_transcript_model_effect`).

    Parameters
    ----------
    variants : Variant, StructuralVariant, or iterable of Variant
        One somatic variant or a non-empty iterable of known-cis somatic
        variants on ``transcript``.
    transcript : TranscriptLike
        Reference transcript to annotate against.
    germline_ctx : GermlineContext
        Patient germline context providing variants, homozygosity metadata,
        completeness level, and default ``max_phase_hypotheses``.
    phase_resolver : object, optional
        Optional phase resolver (e.g. :class:`~varcode.VCFPhaseResolver` or
        :class:`~varcode.ReadPhaseResolver`) supplying pairwise cis/trans
        relationships.
    sequence_provider : callable, optional
        1-based inclusive ``(contig, start, end) -> str`` reference DNA lookup.
        Defaults to :func:`provider_for_genome`.
    max_hypotheses : int, default 64
        Upper bound on total enumerated phase × splice hypotheses.
    max_phase_hypotheses : int, optional
        Upper bound on enumerated phase hypotheses. Defaults to
        ``germline_ctx.max_phase_hypotheses``.
    cryptic_policy : CrypticSplicePolicy, optional
        Bounded heuristic scan policy for cryptic splice boundaries when a
        canonical splice site is disrupted.
    local_aa_flank : int or None, default 50
        Fallback amino-acid radius around the somatic change used *only* when
        relevant unphased heterozygous germline variants across the full
        transcript still exceed ``max_phase_hypotheses``. When the local
        variants within this flank fit within ``max_phase_hypotheses``, distant
        unphased heterozygous blocks outside the flank are recorded on
        ``result.open_phase_blocks`` (with ``result.search_status =
        "certified_local"``) rather than collapsing the somatic prediction to
        ``Unresolved(mechanism="hypothesis_limit")``. Pass ``None`` to enforce
        strict full-transcript phasing without local fallback.

    Returns
    -------
    MutationEffect or NotImplemented
        Classified somatic effect (carrying ``.candidates`` when multiple
        outcomes exist), :class:`~varcode.Unresolved` when reference sequence
        is unavailable or local phase/splice hypotheses exceed the cap, or
        ``NotImplemented`` when the transcript layout does not support an edit
        (matching the :class:`~varcode.EffectAnnotator` contract).

    Raises
    ------
    ValueError
        If ``variants`` is empty, ``local_aa_flank`` is negative or non-integer,
        or ``max_hypotheses`` / ``max_phase_hypotheses`` is not a positive
        integer.
    TypeError
        If ``cryptic_policy`` is neither a :class:`~varcode.CrypticSplicePolicy`
        nor ``None``.

    Notes
    -----
    Germline selection proceeds in three stages so whole-genome germline VCFs
    do not exhaust ``max_phase_hypotheses`` on irrelevant background SNPs:

    1. **Genomic windowing**: queries exons (with donor ``+6`` / acceptor ``-3``
       splice-signal flanks), somatic spans (preserving
       :class:`~varcode.GermlineAlleleOverlap`), and full introns only where a
       bounding splice site is disrupted. Deep-intronic SNPs in unperturbed
       introns are excluded.
    2. **Protein-invariance filtering**: drops heterozygous non-splice germline
       variants that provably cannot alter splicing or protein sequence (3'-UTR
       when nothing reads past the stop codon, 5'-UTR when somatic edits do not
       touch the 5'-UTR or start codon, and isolated synonymous coding SNVs in
       an unperturbed reading frame outside any somatic codon).
    3. **Local-window fallback**: triggered only if protein-altering unphased
       heterozygous germline variants across distant exons still exceed
       ``max_phase_hypotheses`` and ``local_aa_flank`` is not ``None``.

    When ``germline_ctx.completeness`` is ``Completeness.SPARSE`` or
    ``Completeness.HOTSPOTS_ONLY``, the returned effect is marked with
    ``effect.germline_unknown = True``.
    """
    from .germline import Completeness

    if isinstance(variants, Iterable) and not isinstance(variants, (str, bytes)):
        variant_tuple = tuple(variants)
    else:
        variant_tuple = (variants,)
    if not variant_tuple:
        raise ValueError(
            "annotate_transcript_with_context requires at least one somatic variant")

    if local_aa_flank is not None:
        if (isinstance(local_aa_flank, bool)
                or not isinstance(local_aa_flank, int)
                or local_aa_flank < 0):
            raise ValueError(
                "local_aa_flank must be a non-negative integer or None, got %r"
                % (local_aa_flank,))

    effective_max_phase = (
        germline_ctx.max_phase_hypotheses
        if max_phase_hypotheses is None
        else check_max_hypotheses(max_phase_hypotheses, "max_phase_hypotheses"))
    effective_cryptic = (
        DEFAULT_CRYPTIC_SPLICE_POLICY if cryptic_policy is None else cryptic_policy)
    if not isinstance(effective_cryptic, CrypticSplicePolicy):
        raise TypeError(
            "cryptic_policy must be a CrypticSplicePolicy or None, got %s"
            % type(effective_cryptic).__name__)

    germline, homozygous_germline, open_distant_blocks = _select_context_germline(
        variant_tuple, transcript, germline_ctx, phase_resolver,
        effective_max_phase, effective_cryptic, local_aa_flank,
        sequence_provider=sequence_provider,
        annotate_noncanonical_coding=annotate_noncanonical_coding)

    # For fusion-capable structural variants, also include germline variants
    # overlapping partner transcripts in any reachable 2- or multi-gene chain.
    structural_with_junctions = tuple(
        v for v in variant_tuple
        if getattr(v, "is_structural", False) and getattr(v, "junctions", ())
    )
    if structural_with_junctions:
        from .effects.structural_fusions import trace_fusion_chains
        chains = trace_fusion_chains(
            structural_with_junctions,
            transcript,
            annotate_noncanonical_coding=annotate_noncanonical_coding,
        )
        if chains:
            partner_txs = {}
            for specs, _ in chains:
                for partner_tx, _, _, _, _ in specs:
                    if partner_tx.id != transcript.id:
                        partner_txs[partner_tx.id] = partner_tx
            if partner_txs:
                extra = list(germline)
                seen_g = set(germline)
                for ptx in partner_txs.values():
                    for g in germline_ctx.variants_in_window(
                        ptx.contig, ptx.start, ptx.end
                    ):
                        if g not in seen_g:
                            seen_g.add(g)
                            extra.append(g)
                germline = _unique_alleles(extra)
                homozygous_germline = tuple(germline_ctx.homozygous(germline))

    result = TranscriptModelEffectAnnotator._predict_variants(
        variant_tuple, transcript,
        germline_variants=germline,
        phase_resolver=phase_resolver,
        sequence_provider=sequence_provider,
        max_hypotheses=max_hypotheses,
        max_phase_hypotheses=effective_max_phase,
        homozygous_germline=homozygous_germline,
        cryptic_policy=effective_cryptic,
        annotate_noncanonical_coding=annotate_noncanonical_coding)
    if result is NotImplemented:
        return result
    if open_distant_blocks:
        result.open_phase_blocks = open_distant_blocks
        result.search_status = "certified_local"
    if germline_ctx.completeness in (
            Completeness.SPARSE, Completeness.HOTSPOTS_ONLY):
        result.germline_unknown = True
    return result


class TranscriptModelEffectAnnotator:
    """Annotator backed by the shared coordinate-aware transcript model.

    Parameters
    ----------
    cryptic_policy : CrypticSplicePolicy, optional
        Policy controlling heuristic DNA cryptic motif scans and ML splice
        prediction thresholds / pluggable ``splice_scorer`` hooks.
    annotate_noncanonical_coding : bool, default False
        When True, annotate non-``protein_coding`` transcripts that carry a
        complete annotated start-to-stop CDS (such as Ensembl
        ``nonsense_mediated_decay``, ``IG_*_gene``, ``TR_*_gene``, and
        ``polymorphic_pseudogene`` transcripts) through the coding pipeline
        while preserving ``transcript.biotype`` provenance.
    """

    name = "transcript_model"
    version = _varcode_version

    def __init__(
        self,
        *,
        cryptic_policy: Optional[CrypticSplicePolicy] = None,
        annotate_noncanonical_coding: bool = False,
    ) -> None:
        if cryptic_policy is not None and not isinstance(cryptic_policy, CrypticSplicePolicy):
            raise TypeError(
                "cryptic_policy must be a CrypticSplicePolicy or None, got %s"
                % type(cryptic_policy).__name__
            )
        self.cryptic_policy = cryptic_policy
        self.annotate_noncanonical_coding = bool(annotate_noncanonical_coding)

    def annotate_on_transcript(self, variant, transcript):
        return self._predict(
            variant,
            transcript,
            cryptic_policy=self.cryptic_policy,
            annotate_noncanonical_coding=self.annotate_noncanonical_coding,
        )

    @staticmethod
    def _predict(variant, transcript, **kwargs):
        return TranscriptModelEffectAnnotator._predict_variants(
            (variant,), transcript, **kwargs)

    @staticmethod
    def _predict_variants(variants, transcript, **kwargs):
        from .genomic_layout import SequenceUnavailable, UnsupportedLayoutEdit
        try:
            return predict_transcript_model_effect(variants, transcript, **kwargs)
        except UnsupportedLayoutEdit:
            return NotImplemented
        except SequenceUnavailable as error:
            return Unresolved(
                variants[0], transcript, mechanism="sequence_unavailable",
                reason=str(error))

    def annotate_with_context(
            self,
            variant: Variant | StructuralVariant,
            transcript: TranscriptLike,
            germline_ctx: GermlineContext,
            phase_resolver: Any = None,
    ) -> MutationEffect | NotImplementedType:
        """Annotate ``variant`` on ``transcript`` with patient germline edits.

        Delegates to :func:`annotate_transcript_with_context`.
        """
        return annotate_transcript_with_context(
            (variant,), transcript, germline_ctx, phase_resolver=phase_resolver,
            cryptic_policy=self.cryptic_policy,
            annotate_noncanonical_coding=self.annotate_noncanonical_coding)

    def annotate_haplotype(
            self, variants, transcript, germline_ctx=None, phase_resolver=None):
        """Realize the whole cis group with phase/splice alternatives.

        Reconcile supplied RNA models with the same phase/splice products;
        a per-variant observation need not cover every edit in the group.
        """
        variant_tuple = tuple(variants)
        if germline_ctx:
            result = annotate_transcript_with_context(
                variant_tuple, transcript, germline_ctx, phase_resolver=phase_resolver,
                cryptic_policy=self.cryptic_policy,
                annotate_noncanonical_coding=self.annotate_noncanonical_coding)
        else:
            result = self._predict_variants(
                variant_tuple, transcript,
                cryptic_policy=self.cryptic_policy,
                annotate_noncanonical_coding=self.annotate_noncanonical_coding)
        if result is not NotImplemented:
            if not getattr(result, "variants", None):
                result.variants = variant_tuple
            from .phasing import apply_phase_resolver_to_effects
            result = apply_phase_resolver_to_effects([result], phase_resolver)[0]
        return result
