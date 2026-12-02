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
from dataclasses import replace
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
from .effects.transcript_helpers import has_complete_coding_sequence
from .effects.effect_ordering import classification_priority
from .errors import HypothesisLimitError, ReferenceMismatchError
from .genome_sequence import plus_strand_slice, reference_range
from .circular_origin import TranscriptFrame
from .genomic_layout import GenomicLayout, NonlocalStructuralEdit
from .germline import (
    check_max_hypotheses, detect_germline_overlap, partition_germline_by_phase)
from .effects.hypothesis_limit import unresolved_hypothesis_limit
from .nucleotides import reverse_complement
from .splice_graph import disrupted_splice_sites, enumerate_paired_splice_plans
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
    if hypothesis.phase_state == "unknown":
        return 1.0 / len(phase_hypotheses)
    return 1.0


def _phase_items(hypothesis):
    result = []
    result.extend((variant, "cis") for variant in hypothesis.cis)
    result.extend((variant, "trans") for variant in hypothesis.trans)
    return tuple(result)


def _status_map(transcript, layout):
    runs = build_exon_runs(transcript, layout)
    statuses = disrupted_splice_sites(transcript, layout, runs)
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


def _attach_candidate_set(ordered):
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

    Parameters
    ----------
    effect : MutationEffect
        Effect carrying ``realized_candidates``.
    observed : iterable of EffectCandidate
        RNA-observed outcome candidates.

    Returns
    -------
    MutationEffect
        Updated effect when ``observed`` adds support or unmatched RNA models;
        otherwise ``effect`` unchanged.

    Notes
    -----
    Exact full-product matches support every compatible hypothesis, including
    distinct baselines that produce the same RNA. Partial or unmatched models
    remain explicit observed products with an unresolved comparison; their
    missing reference/phase mapping is never supplied by a DNA prediction.
    RNA support changes ordering, not probabilities or translation evidence.
    """
    from .dna_annotator import finalize_dna_effect
    from .effect_candidates import EffectCandidate
    from .mutant_transcript import MutantTranscript
    from .rna_evidence import rna_observation_record

    observed = tuple(observed)
    if not observed:
        return effect
    realized = getattr(effect, "realized_candidates", None)
    dna_cands = tuple(
        c for c in (effect.__dict__.get("candidates") or ())
        if isinstance(c, EffectCandidate) and c.outcomes
    )
    if realized:
        outcomes = [outcome for candidate in realized for outcome in candidate.outcomes]
        was_dna = False
    elif dna_cands:
        outcomes = [
            outcome
            for candidate in dna_cands
            for outcome in candidate.outcomes
        ]
        was_dna = True
    elif any(
        isinstance(c, EffectCandidate) and c.source == "varcode.dna"
        for c in (effect.__dict__.get("candidates") or ())
    ):
        variant = getattr(effect, "variant", None)
        transcript = getattr(effect, "transcript", None)
        if variant is None or transcript is None or getattr(variant, "is_structural", False):
            return effect
        base_effect = predict_transcript_model_effect(
            getattr(effect, "variants", (variant,)), transcript
        )
        base_realized = getattr(base_effect, "realized_candidates", None)
        if not base_realized:
            return effect
        outcomes = [
            outcome
            for candidate in base_realized
            for outcome in candidate.outcomes
        ]
        was_dna = True
    else:
        return effect
    if not outcomes:
        return effect
    changed = False
    for observation in observed:
        model = observation.effect.mutant_transcript
        model_evidence = model.evidence or {} if model is not None else {}
        record = rna_observation_record(observation)
        record["variant"] = observation.effect.variant
        partial = any(status in ("junction_fragment", "retained_reference_fragment")
                      or isinstance(status, str) and status.startswith("partial")
                      for status in (model_evidence.get("sequence_status"),
                                     observation.evidence.get("sequence_status")))
        completed = ("reference_completion" in model_evidence or "reference_completion" in record
                     or observation.source == "varcode_reference_completion")
        matches = [i for i, outcome in enumerate(outcomes)
                   if model is not None and model.cdna_sequence and not partial and not completed
                   and not outcome.hypothesis.evidence.get("rna_observation")
                   and model.cdna_sequence == outcome.mutant.cdna_sequence]
        if matches:
            for i in matches:
                outcome = outcomes[i]
                support = tuple(outcome.mutant.evidence.get("rna_support", ()))
                if record not in support:
                    mutant = replace(outcome.mutant, evidence={
                        **outcome.mutant.evidence, "rna_support": support + (record,)})
                    outcomes[i] = replace(outcome, mutant=mutant)
                    changed = True
            continue
        if any(outcome.hypothesis.evidence.get("rna_observation") == record
               and outcome.mutant.cdna_sequence == (model.cdna_sequence if model else None)
               for outcome in outcomes):
            continue
        if model is None:
            model = MutantTranscript(reference_transcript=effect.transcript,
                                     reference_segments=(), annotator_name=observation.source)
        mutant = RealizedTranscriptProduct(
            effect.transcript, model.cdna_sequence, model.mutant_protein_sequence,
            evidence={**(model.evidence or {}), "rna_observation": record,
                      "unresolved_mechanisms": ("rna_transcript_comparison",),
                      "unresolved_reason": "Supplied RNA model is not mapped to a supported phase/splice comparison"})
        outcomes.append(ClassifiedOutcome(
            EffectHypothesis(phase_probability=None, evidence={
                "phase_state": "unknown", "rna_observation": record},
                enumeration_index=len(outcomes)), observation.effect,
            RealizedTranscriptProduct(effect.transcript, None, None), mutant))
        changed = True

    if not changed:
        return effect

    # Reclassify through the same path as DNA products. Fresh effects also
    # keep refinement from mutating the original candidate graph.
    refined = []
    for outcome in outcomes:
        result = classify_products(
            effect.variant, effect.transcript, outcome.baseline, outcome.mutant)
        result.variants = getattr(outcome.effect, "variants", getattr(effect, "variants", (effect.variant,)))
        result.splice_signal = getattr(outcome.effect, "splice_signal", None)
        if outcome.hypothesis.evidence.get("rna_observation"):
            # Preserve the producer's partial structure and completeness as-is.
            if outcome.effect.mutant_transcript is not None:
                result.mutant_transcript = outcome.effect.mutant_transcript
        refined.append(replace(outcome, effect=result))
    result = _attach_candidate_set(order_realized_candidates(
        merge_classified_outcomes(refined), classification_priority))
    for name in ("germline_unknown", "phase_source", "annotator", "annotator_version"):
        if name in effect.__dict__:
            setattr(result, name, getattr(effect, name))
    if was_dna:
        result = finalize_dna_effect(result, effect.variant, effect.transcript)
    return result


def predict_transcript_model_effect(
        variants, transcript, germline_variants=(), phase_resolver=None,
        sequence_provider=None, max_hypotheses=64, max_phase_hypotheses=None,
        homozygous_germline=(), cryptic_policy=None):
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
    sv_type = getattr(primary, "sv_type", None)
    assembled = sv_type in ("DEL", "DUP", "INV") and primary.alt_assembly
    nonlocal_span = sv_type in ("DEL", "DUP", "INV") and not TranscriptFrame(
        transcript).contains(primary.affected_start, primary.affected_end)
    junction_record = sv_type is not None and any(
        bracket in getattr(primary, "symbolic_alt", "") for bracket in "[]")
    if sv_type in ("BND", "CNV", "INV") or assembled or nonlocal_span or junction_record:
        if len(variants) != 1 or germline_variants:
            return Unresolved(
                primary, transcript, mechanism="structural_haplotype",
                reason=("Composition across a supplied assembly or nonlocal junction "
                        "requires mapped patient-baseline coordinates"))
        # One established builder owns fusion partners, junction inserts and
        # supplied transcript assemblies. A finite single-transcript layout
        # must not replace those products with a clipped local span.
        from .effects.structural import predict_structural_variant_effect
        return predict_structural_variant_effect(primary, transcript)
    if not transcript.is_protein_coding:
        return NoncodingTranscript(primary, transcript)
    if not has_complete_coding_sequence(transcript):
        return IncompleteTranscript(primary, transcript)
    if sequence_provider is None:
        sequence_provider = provider_for_genome(primary.genome, transcript)

    phase = partition_germline_by_phase(
        primary, germline_variants, phase_resolver,
        homozygous=homozygous_germline, cis_variants=variants)
    try:
        outcomes = _realize_outcomes(
            variants, somatic_variants, transcript,
            phase.hypotheses(max_phase_hypotheses),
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
                              sequence_provider, max_hypotheses))
        result.variants = variants
        return result
    candidates = merge_classified_outcomes(outcomes)
    ordered = order_realized_candidates(candidates, classification_priority)
    return _attach_candidate_set(ordered)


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
        mutant_layout = baseline_layout.apply_variants(somatic_variants)
        baseline_runs, baseline_statuses = _status_map(
            transcript, baseline_layout)
        mutant_runs, mutant_statuses = _status_map(transcript, mutant_layout)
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

        for baseline_plan, plan in plans:
            baseline_product, _ = realize_splice_plan(
                transcript, baseline_layout, baseline_plan,
                tuple(baseline_statuses.values()),
                cryptic_policy=cryptic_policy)
            mutant_product, _ = realize_splice_plan(
                transcript, mutant_layout, plan,
                tuple(mutant_statuses.values()),
                cryptic_policy=cryptic_policy)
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


def _reference_effect(
        variants, transcript, germline_variants, sequence_provider,
        max_hypotheses):
    """The prediction without germline context, as ``effects()`` returns it,
    or ``None`` when that prediction is itself over the limit."""
    from .splice_outcomes import enumerate_splice_outcomes
    if not germline_variants:
        return None
    reference = predict_transcript_model_effect(
        variants, transcript, sequence_provider=sequence_provider,
        max_hypotheses=max_hypotheses)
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


def _is_within_single_exon(frame, variant):
    if getattr(variant, "is_structural", False):
        return False
    v_start, v_end = _variant_genomic_span(variant)
    images = frame.images(v_start, v_end)
    if not images:
        return False
    return all(
        any(ex_s <= s and e <= ex_e for ex_s, ex_e in frame.exon_intervals)
        for s, e in images)


def _variant_cdna_span(transcript, frame, variant):
    """Return 0-based inclusive cDNA ``(lo, hi)`` when strictly within one exon."""
    if not _is_within_single_exon(frame, variant):
        return None
    v_start, v_end = _variant_genomic_span(variant)
    try:
        o1 = transcript.spliced_offset(v_start)
        o2 = transcript.spliced_offset(v_end)
    except (AttributeError, KeyError, ValueError):
        return None
    return (min(o1, o2), max(o1, o2))


def _transcript_intron_geometry(frame):
    """Return ``(introns, splice_windows)`` in ``TranscriptFrame`` coordinates.

    Each intron entry is ``(intron_idx, intron_span, donor_win, acceptor_win,
    left_exon_idx, right_exon_idx)``. Donor and acceptor windows match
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
        else:
            intron_span = (e1_e + 1, e2_s - 1)
            donor_win = (e1_e - 2, e1_e + 6)
            acceptor_win = (e2_s - 3, e2_s)
        splice_windows.append(donor_win)
        splice_windows.append(acceptor_win)
        if intron_span[0] <= intron_span[1]:
            introns.append((idx, intron_span, donor_win, acceptor_win, idx, idx + 1))
    return introns, splice_windows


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
        max_phase_hypotheses, local_aa_flank):
    """Select germline variants relevant to ``variants`` on ``transcript``.

    Returns ``(selected_germline, homozygous_germline, omitted_distant_germline)``:

    1. **Genomic collection**: query exons (with donor ``+6`` / acceptor ``-3``
       splice-signal flanks), somatic variant spans (for allele overlap), and
       the full span of any intron whose bounding donor or acceptor is touched
       by a somatic or splice-flank germline variant. Deep-intronic germline
       variants in unperturbed introns are skipped.
    2. **Protein-invariance pruning**: for complete protein-coding transcripts,
       drop heterozygous non-splice germline variants that provably cannot
       change splicing, baseline protein, or mutant protein (3'-UTR when
       nothing reads past the stop codon, 5'-UTR when somatic does not touch
       5'-UTR/start, and isolated synonymous coding SNVs in an unperturbed
       reading frame outside any somatic codon).
    3. **Local-window fallback**: only if remaining unphased heterozygous
       variants still exceed ``max_phase_hypotheses`` and ``local_aa_flank`` is
       not ``None``, omit distant unphased heterozygous variants beyond
       ``local_aa_flank`` amino acids of the somatic change and return them in
       ``omitted_distant_germline`` for explicit provenance.
    """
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

    # Expand into any intron whose donor or acceptor is touched by somatic or
    # splice-flank germline variants (needed for intron retention & cryptic sites;
    # the bounding exons were already queried above, so querying ``intron_span``
    # covers both retention and cryptic boundaries without spilling into
    # unrelated neighboring introns).
    disrupted_introns: dict[int, tuple] = {}
    probe_variants = tuple(variants) + tuple(collected)
    for entry in introns:
        idx, intron_span, donor_win, acceptor_win, _, _ = entry
        if any(
            _variant_touches_interval(frame, v, *donor_win)
            or _variant_touches_interval(frame, v, *acceptor_win)
            for v in probe_variants
        ):
            disrupted_introns[idx] = entry
            _query_frame_interval(
                germline_ctx, frame, intron_span[0], intron_span[1], seen, collected)

    collected_tuple = _unique_alleles(collected)
    if not collected_tuple:
        return (), (), ()

    homozygous_all = tuple(germline_ctx.homozygous(collected_tuple))
    homozygous_set = set(homozygous_all)

    if (not getattr(transcript, "is_protein_coding", False)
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

    has_splice_disruption = bool(disrupted_introns)
    has_structural = any(getattr(v, "is_structural", False) for v in variants)
    somatic_codons: set[int] = set()
    somatic_cdna_spans: list[tuple[int, int]] = []
    somatic_touches_5utr = False
    somatic_touches_stop_or_3utr = False
    earliest_frameshift: Optional[int] = None

    for sv in variants:
        if getattr(sv, "is_structural", False):
            continue
        cdna_span = _variant_cdna_span(transcript, frame, sv)
        if cdna_span is None:
            continue
        s_lo, s_hi = cdna_span
        somatic_cdna_spans.append(cdna_span)
        if s_lo < cds_start + 3:
            somatic_touches_5utr = True
        if s_hi >= cds_stop_start:
            somatic_touches_stop_or_3utr = True
        delta = len(getattr(sv, "trimmed_alt", "")) - len(getattr(sv, "trimmed_ref", ""))
        if delta % 3 != 0 and s_hi >= cds_start and s_lo <= cds_stop_end:
            earliest_frameshift = (
                s_lo if earliest_frameshift is None else min(earliest_frameshift, s_lo))
        if s_hi >= cds_start and s_lo <= cds_stop_end:
            c_lo = max(cds_start, s_lo)
            c_hi = min(cds_stop_end, s_hi)
            for pos in range(c_lo, c_hi + 1):
                somatic_codons.add((pos - cds_start) // 3)

    # Pre-scan germline variants for germline frameshifts, stop touches, and
    # multi-germline codon collisions.
    germline_cdna: dict[Any, Optional[tuple[int, int]]] = {}
    germline_touches_splice: dict[Any, bool] = {}
    germline_codon_counts: dict[int, int] = {}
    germline_touches_stop = False

    for g in collected_tuple:
        touches_splice = (
            any(_variant_touches_interval(frame, g, *w) for w in splice_windows)
            or any(_variant_touches_interval(frame, g, *entry[1])
                   for entry in disrupted_introns.values()))
        germline_touches_splice[g] = touches_splice
        g_span = _variant_cdna_span(transcript, frame, g)
        germline_cdna[g] = g_span
        if g_span is None:
            continue
        g_lo, g_hi = g_span
        if g_lo <= cds_stop_end and g_hi >= cds_stop_start:
            germline_touches_stop = True
        delta = len(getattr(g, "trimmed_alt", "")) - len(getattr(g, "trimmed_ref", ""))
        if delta % 3 != 0 and g_hi >= cds_start and g_lo <= cds_stop_end:
            earliest_frameshift = (
                g_lo if earliest_frameshift is None else min(earliest_frameshift, g_lo))
        if g_hi >= cds_start and g_lo <= cds_stop_end:
            c_lo = max(cds_start, g_lo)
            c_hi = min(cds_stop_end, g_hi)
            for codon_idx in range((c_lo - cds_start) // 3, (c_hi - cds_start) // 3 + 1):
                germline_codon_counts[codon_idx] = germline_codon_counts.get(codon_idx, 0) + 1

    reads_past_stop = (
        has_splice_disruption
        or has_structural
        or (earliest_frameshift is not None)
        or somatic_touches_stop_or_3utr
        or germline_touches_stop)

    # Stage 2: drop provably protein-invariant heterozygous non-splice variants.
    stage2: list = []
    for g in collected_tuple:
        if (g in homozygous_set
                or getattr(g, "is_structural", False)
                or germline_touches_splice[g]
                or any(detect_germline_overlap(sv, (g,)) for sv in variants)):
            stage2.append(g)
            continue
        g_span = germline_cdna[g]
        if g_span is None:
            stage2.append(g)
            continue
        g_lo, g_hi = g_span
        # 3'-UTR strictly after stop codon when nothing reads past stop.
        if g_lo > cds_stop_end and not reads_past_stop:
            continue
        # 5'-UTR strictly before start codon when somatic doesn't touch 5'-UTR/start.
        if (g_hi < cds_start
                and not has_splice_disruption
                and not has_structural
                and not somatic_touches_5utr):
            continue
        # Isolated synonymous coding SNV in an unperturbed reading frame.
        if (g_lo == g_hi
                and cds_start + 3 <= g_lo < cds_stop_start
                and not has_splice_disruption
                and not has_structural
                and (earliest_frameshift is None or g_lo < earliest_frameshift)):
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
    # prune distant unphased het coding variants beyond local_aa_flank of the somatic site.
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

    # Build somatic anchor cDNA intervals (coding/exonic somatic spans plus
    # exons bounding any disrupted splice site).
    anchor_spans = list(somatic_cdna_spans)
    for _, _, _, _, left_idx, right_idx in disrupted_introns.values():
        for ex_idx in (left_idx, right_idx):
            ex_s, ex_e = frame.exon_intervals[ex_idx]
            try:
                o1 = transcript.spliced_offset(frame.genomic(ex_s))
                o2 = transcript.spliced_offset(frame.genomic(ex_e))
                anchor_spans.append((min(o1, o2), max(o1, o2)))
            except (AttributeError, KeyError, ValueError):
                pass

    local_nt_flank = local_aa_flank * 3
    phased_set = set(phase.cis) | set(phase.trans)

    def _is_local_variant(g):
        if (g in phased_set
                or g in homozygous_set
                or getattr(g, "is_structural", False)
                or germline_touches_splice[g]
                or any(detect_germline_overlap(sv, (g,)) for sv in variants)):
            return True
        g_span = germline_cdna[g]
        if g_span is None:
            return True
        g_lo, g_hi = g_span
        if earliest_frameshift is not None and g_hi >= earliest_frameshift:
            return True
        if reads_past_stop and g_hi >= cds_stop_start:
            return True
        return any(
            _intervals_overlap(
                g_lo, g_hi, a_lo - local_nt_flank, a_hi + local_nt_flank)
            for a_lo, a_hi in anchor_spans)

    local_blocks = []
    distant_blocks = []
    for block in phase.blocks:
        one, other = block
        members = tuple(one) + tuple(other)
        if any(_is_local_variant(g) for g in members):
            local_blocks.append((tuple(one), tuple(other)))
        else:
            distant_blocks.append((tuple(one), tuple(other)))

    # If even the local blocks exceed max_phase_hypotheses, keep the full
    # stage-2 partition intact so Unresolved(hypothesis_limit) preserves all
    # open distant blocks for downstream PhaseSummary / query_outcomes() / refine().
    if not distant_blocks or (2 ** len(local_blocks)) > max_phase_hypotheses:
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
        effective_max_phase, local_aa_flank)

    result = TranscriptModelEffectAnnotator._predict_variants(
        variant_tuple, transcript,
        germline_variants=germline,
        phase_resolver=phase_resolver,
        sequence_provider=sequence_provider,
        max_hypotheses=max_hypotheses,
        max_phase_hypotheses=effective_max_phase,
        homozygous_germline=homozygous_germline,
        cryptic_policy=effective_cryptic)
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
    """Default annotator backed by the shared transcript model."""

    name = "transcript_model"
    version = _varcode_version

    def annotate_on_transcript(self, variant, transcript):
        return self._predict(variant, transcript)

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
            (variant,), transcript, germline_ctx, phase_resolver=phase_resolver)

    def annotate_haplotype(
            self, variants, transcript, germline_ctx=None, phase_resolver=None):
        """Realize the whole cis group with phase/splice alternatives.

        Reconcile supplied RNA models with the same phase/splice products;
        a per-variant observation need not cover every edit in the group.
        """
        if germline_ctx:
            result = annotate_transcript_with_context(
                variants, transcript, germline_ctx, phase_resolver=phase_resolver)
        else:
            result = self._predict_variants(variants, transcript)
        if result is not NotImplemented:
            from .phasing import apply_phase_resolver_to_effects
            result = apply_phase_resolver_to_effects([result], phase_resolver)[0]
        return result
