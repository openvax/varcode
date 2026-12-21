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

"""Projection and translation of coordinate-aware genomic layouts."""

from collections.abc import Iterator
from dataclasses import dataclass, field
from functools import lru_cache, partial
from itertools import islice
from typing import Any, Callable, Optional

from serializable import DataclassSerializable

from .protein_completeness import ProteinCompleteness, translated_completeness
from .effect_hypotheses import RealizedTranscriptProduct
from .cryptic_exons import (
    ACCEPTOR_WINDOW,
    DONOR_WINDOW,
    score_acceptor,
    score_donor,
)
from .circular_origin import TranscriptFrame
from .genomic_layout import GenomicLayout, LayoutSegment, SequenceUnavailable
from .product_coordinates import (
    PositionCache, PositionRun, append_position_run, first_shifted_codon, position_tuple)
from .effects.classify import attach_transcript_models, classify_from_protein_diff
from .effects.codon_tables import (
    codon_table_for_transcript,
    translate_sequence,
)
from .effects.selenocysteine import layout_selenocysteine
from .effects.transcript_helpers import (
    poly_a_completion, polyadenylation_completes_stop, three_prime_utr_offset)
from .effects.effect_classes import (
    AlternateStartCodon,
    FivePrimeUTR,
    Intronic,
    Silent,
    StartLoss,
    ThreePrimeUTR,
    Unresolved,
)


@dataclass(frozen=True)
class ExonRun:
    """One occurrence of a sense-strand reference exon in a layout."""

    key: tuple
    exon_number: int
    occurrence: int
    layout_start: int
    layout_end: int
    reference_start: int
    reference_end: int
    first_genomic_position: int
    last_genomic_position: int

    @property
    def length(self):
        return self.layout_end - self.layout_start


@dataclass(frozen=True)
class _ExonFragment:
    exon_number: int
    layout_start: int
    layout_end: int
    reference_start: int
    reference_end: int
    first_genomic_position: int
    last_genomic_position: int


def _continuous_exon_gap(layout, start, end):
    if start == end:
        return True
    gap = layout.slice(start, end)
    return bool(gap.segments) and all(
        segment.contig is None or segment.origin_kind == "inverted"
        for segment in gap.segments)


def build_exon_runs(transcript, layout):
    """Project sense-strand exon occurrences onto a genomic layout.

    Point edits, internal deletions, and contiguous intra-exonic tandem
    duplications (with no intervening intron) remain part of one exon run.
    Duplicated exons separated by an intron are distinct occurrences, while
    whole inverted exons are excluded. An inversion flanked by two sense
    fragments of the same exon stays inside that exon in molecule order.
    """
    # Exons in the transcript's frame, as from_transcript lays it out.
    exons = TranscriptFrame(transcript).exon_intervals
    transcript_strand = "-" if transcript.on_backward_strand else "+"
    fragments = []
    layout_offset = 0
    for segment in layout.segments:
        if (segment.contig == transcript.contig
                and segment.strand == transcript_strand
                and segment.origin_kind != "inverted"):
            for exon_number, (exon_start, exon_end) in enumerate(exons, 1):
                overlap_start = max(segment.start, exon_start)
                overlap_end = min(segment.end, exon_end)
                if overlap_start > overlap_end:
                    continue
                if segment.strand == "+":
                    within_start = overlap_start - segment.start
                    within_end = overlap_end - segment.start + 1
                    first_position = overlap_start
                    last_position = overlap_end
                else:
                    within_start = segment.end - overlap_end
                    within_end = segment.end - overlap_start + 1
                    first_position = overlap_end
                    last_position = overlap_start
                fragments.append(_ExonFragment(
                    exon_number=exon_number,
                    layout_start=layout_offset + within_start,
                    layout_end=layout_offset + within_end,
                    reference_start=exon_start,
                    reference_end=exon_end,
                    first_genomic_position=first_position,
                    last_genomic_position=last_position))
        layout_offset += segment.length

    fragments.sort(key=lambda fragment: fragment.layout_start)
    merged = []
    for fragment in fragments:
        if merged:
            previous = merged[-1]
            if (previous.exon_number == fragment.exon_number
                    and _continuous_exon_gap(
                        layout, previous.layout_end, fragment.layout_start)):
                merged[-1] = _ExonFragment(
                    exon_number=previous.exon_number,
                    layout_start=previous.layout_start,
                    layout_end=fragment.layout_end,
                    reference_start=previous.reference_start,
                    reference_end=previous.reference_end,
                    first_genomic_position=previous.first_genomic_position,
                    last_genomic_position=fragment.last_genomic_position)
                continue
        merged.append(fragment)

    occurrences = {}
    runs = []
    for fragment in merged:
        occurrence = occurrences.get(fragment.exon_number, 0) + 1
        occurrences[fragment.exon_number] = occurrence
        runs.append(ExonRun(
            key=(fragment.exon_number, occurrence),
            exon_number=fragment.exon_number,
            occurrence=occurrence,
            layout_start=fragment.layout_start,
            layout_end=fragment.layout_end,
            reference_start=fragment.reference_start,
            reference_end=fragment.reference_end,
            first_genomic_position=fragment.first_genomic_position,
            last_genomic_position=fragment.last_genomic_position))
    return tuple(runs)


def _is_canonical_junction(transcript, left, right):
    if left.occurrence != 1 or right.occurrence != 1:
        return False
    if right.exon_number != left.exon_number + 1:
        return False
    if transcript.on_backward_strand:
        return (
            left.last_genomic_position == left.reference_start
            and right.first_genomic_position == right.reference_end)
    return (
        left.last_genomic_position == left.reference_end
        and right.first_genomic_position == right.reference_start)


def junction_signature(transcript, runs):
    """Return non-reference exon joins in transcript order."""
    genomic = TranscriptFrame(transcript).genomic
    signature = []
    for left, right in zip(runs, runs[1:]):
        if _is_canonical_junction(transcript, left, right):
            continue
        signature.append((
            transcript.contig,
            genomic(left.last_genomic_position),
            transcript.contig,
            genomic(right.first_genomic_position),
        ))
    return tuple(signature)


def _start_codon_first_position(transcript):
    # A bound ORF can supply its own start on a host without an annotated
    # start. Consult the host annotation only if the position lookup fails.
    try:
        positions = tuple(transcript.start_codon_positions)
    except ValueError:
        if getattr(transcript, "start_codon_complete", None) is False:
            return None
        raise
    if not positions:
        return None
    return max(positions) if transcript.on_backward_strand else min(positions)


class ProductCache(PositionCache):
    """Bounded immutable sequence reuse for one transcript prediction.

    Layout segments include sequence overrides and orientation. The provider
    and transcript (including its genetic code) are fixed for the prediction.
    Junctions, evidence, products and effect objects always remain separate.
    """

    def __init__(self, transcript, provider):
        super().__init__()
        self.transcript = transcript
        self.provider = provider
        self.bases = lru_cache(maxsize=256)(
            partial(LayoutSegment.materialize, sequence_provider=provider))
        self.join = lru_cache(maxsize=32)("".join)
        self.translate = lru_cache(maxsize=32)(partial(_translate_from_start, transcript))


def _translate_from_start(transcript, cdna, start, sec_offsets):
    """Return protein, start presence and codon at the mapped CDS start."""
    if start is None:
        return "", False, None, ProteinCompleteness.UNKNOWN
    coding = cdna[start:]
    start_codon = coding[:3].upper()
    codon_table = codon_table_for_transcript(transcript)
    if start_codon not in codon_table.start_codons:
        return "", False, start_codon, ProteinCompleteness.UNKNOWN
    # Polyadenylation finishes a partial last codon, as it does in the
    # reference (MT-ND1's stop codon is TA + A).
    coding += poly_a_completion(transcript, coding)
    coding = coding[:len(coding) // 3 * 3]
    protein = translate_sequence(
        coding,
        codon_table=codon_table,
        to_stop=True,
        selenocysteine={pos - start for pos in sec_offsets})
    # Recognized and source-declared initiators encode Met at this start,
    # even when their internal translation is another residue (e.g. CTG/GTG).
    protein = "M" + protein[1:]
    return protein, True, start_codon, translated_completeness(coding, protein, codon_table)


def segment_position_runs(
        segment: LayoutSegment, layout: GenomicLayout) -> Iterator[PositionRun]:
    """Yield (first position, step, count) runs, splitting at circular origins."""
    remaining = segment.length
    if segment.start is None or segment.end is None:
        yield None, 0, remaining
        return
    step = 1 if segment.strand == "+" else -1
    first = segment.start if step == 1 else segment.end
    length = layout.circular_contigs.get(segment.contig) if segment.contig is not None else None
    if length is None:
        yield first, step, remaining
        return
    if length <= 0:
        raise ValueError("Circular contig length must be positive")
    first = layout.genomic(segment.contig, first)
    while remaining:
        count = min(remaining, length - first + 1 if step == 1 else first)
        yield first, step, count
        remaining -= count
        first = 1 if step == 1 else length


def _assemble_product(transcript, layout, intervals, junctions, evidence, position_cache=None):
    """Assemble and translate one selected path without losing base origins."""
    pieces = tuple(layout.slice(start, end) for start, end in intervals)
    segments = (s for piece in pieces for s in piece.segments)
    cache = position_cache if isinstance(position_cache, ProductCache) else None
    if cache is not None:
        if cache.transcript is not transcript or cache.provider is not layout.sequence_provider:
            raise ValueError("Product cache belongs to a different transcript or provider")
        cdna = cache.join(tuple(map(cache.bases, segments)))
    else:
        cdna = "".join(s.materialize(layout.sequence_provider) for s in segments)
    target = _start_codon_first_position(transcript)
    start = None
    positions: list[PositionRun] = []
    inserted: list[PositionRun] = []
    inverted = []
    junction_offsets = []
    offset = 0
    for piece in pieces:
        if offset and piece.length:
            junction_offsets.append(offset)
        for segment in piece.segments:
            if segment.origin_kind == "inverted":
                inverted.append((offset, offset + segment.length))
            if segment.origin_kind == "inserted":
                append_position_run(inserted, offset, 1, segment.length)
            for first, step, count in segment_position_runs(segment, layout):
                # Start eligibility depends on the segment, even when two
                # products ultimately share the same coordinate tuple.
                if (start is None and target is not None and first is not None
                        and segment.contig == transcript.contig
                        and segment.origin_kind != "inverted"):
                    index = (target - first) * step
                    if 0 <= index < count:
                        start = offset + index
                append_position_run(positions, first, step, count)
                offset += count
    # Identical bases can map an annotated Sec codon differently.
    sec = frozenset(layout_selenocysteine(transcript, pieces)) if start is not None else frozenset()
    protein, start_present, start_codon, completeness = (
        cache.translate(cdna, start, sec) if cache is not None
        else _translate_from_start(transcript, cdna, start, sec))
    expand = position_tuple if position_cache is None else position_cache.position_tuple
    return RealizedTranscriptProduct(
        transcript=transcript,
        cdna_sequence=cdna,
        protein_sequence=protein,
        junction_signature=junctions,
        start_codon_present=start_present,
        evidence={
            **evidence,
            "protein_completeness": completeness.value,
            "start_codon": start_codon,
            "start_codon_offset": start,
            "genomic_positions": expand(tuple(positions)),
            "junction_offsets": tuple(junction_offsets),
            **({"inverted_intervals": tuple(inverted)} if inverted else {}),
            # None alone cannot distinguish a known insertion from unmapped
            # external RNA. Discovery consumes this explicit distinction.
            "inserted_base_offsets": expand(tuple(inserted)),
        })


def realize_exon_path(transcript, layout, kept_run_keys=None):
    """Splice selected exon runs and translate through the shared assembler."""
    runs = build_exon_runs(transcript, layout)
    kept = set(kept_run_keys) if kept_run_keys is not None else None
    selected = runs if kept is None else tuple(
        run for run in runs if run.key in kept)
    return _assemble_product(
        transcript, layout,
        tuple((run.layout_start, run.layout_end) for run in selected),
        junction_signature(transcript, selected),
        {"exon_runs": tuple(run.key for run in selected)})


@dataclass(frozen=True)
class CrypticSplicePolicy(DataclassSerializable):
    """Bounded search policy for DNA motif and ML-predicted splice candidates.

    Parameters
    ----------
    scan_flank : int, default 50
        Maximum distance in bases on either side of the canonical splice
        boundary to search for alternative motif-scored splice boundaries.
    max_sites_per_junction : int, default 1
        Maximum number of distinct cryptic splice boundaries retained per
        disrupted splice site (ranked by descending motif score, then proximity
        to the canonical boundary, then transcript offset).
    min_score : float, default 0.0
        Strict lower bound on the donor/acceptor motif score. Candidate sites
        must have ``score > min_score`` to be included.
    min_splice_delta : float, default 0.2
        Minimum delta score in ``(0.0, 1.0]`` for ML splice predictions (from
        VCF ``INFO/SpliceAI`` metadata or ``splice_scorer``) to trigger
        non-canonical donor/acceptor loss or cryptic donor/acceptor gain
        hypotheses on the phased genomic layout.
    splice_scorer : callable, optional
        Optional pluggable ML splice scorer called as
        ``splice_scorer(variant, transcript, layout)`` returning an iterable of
        mappings with keys ``side`` (``"donor"`` or ``"acceptor"``), ``kind``
        (``"loss"`` or ``"gain"``), ``genomic_position`` (1-based genomic
        coordinate of the last exonic donor base or first exonic acceptor
        base), ``delta_score`` (float in ``[0.0, 1.0]``), and optional
        ``source`` (str).

    Notes
    -----
    Heuristic DNA motif sites are never experimentally observed splicing
    products; ML-predicted splice sites carry
    ``discovery_status="ml_splice_prediction"`` and their ``splice_source`` /
    ``splice_delta_score`` in candidate evidence. Increasing
    ``max_sites_per_junction`` or supplying external splice predictions expands
    the splice-plan search space subject to ``max_hypotheses``.
    """

    scan_flank: int = 50
    max_sites_per_junction: int = 1
    min_score: float = 0.0
    min_splice_delta: float = 0.2
    splice_scorer: Optional[Callable[..., Any]] = field(
        default=None, compare=False, repr=False
    )

    def __post_init__(self):
        if isinstance(self.scan_flank, bool) or not isinstance(self.scan_flank, int) or self.scan_flank < 1:
            raise ValueError(
                "scan_flank must be a positive integer, got %r" % (self.scan_flank,)
            )
        if (isinstance(self.max_sites_per_junction, bool)
                or not isinstance(self.max_sites_per_junction, int)
                or self.max_sites_per_junction < 1):
            raise ValueError(
                "max_sites_per_junction must be a positive integer, got %r"
                % (self.max_sites_per_junction,)
            )
        if isinstance(self.min_score, bool) or not isinstance(self.min_score, (int, float)):
            raise ValueError(
                "min_score must be a number in [0.0, 1.0), got %r" % (self.min_score,)
            )
        if not 0.0 <= float(self.min_score) < 1.0:
            raise ValueError(
                "min_score must be in [0.0, 1.0), got %r" % (self.min_score,)
            )
        if isinstance(self.min_splice_delta, bool) or not isinstance(self.min_splice_delta, (int, float)):
            raise ValueError(
                "min_splice_delta must be a number in (0.0, 1.0], got %r"
                % (self.min_splice_delta,)
            )
        if not 0.0 < float(self.min_splice_delta) <= 1.0:
            raise ValueError(
                "min_splice_delta must be in (0.0, 1.0], got %r"
                % (self.min_splice_delta,)
            )
        if self.splice_scorer is not None and not callable(self.splice_scorer):
            raise TypeError(
                "splice_scorer must be callable or None, got %s"
                % type(self.splice_scorer).__name__
            )

    def to_dict(self):
        """Return JSON-serializable policy fields (omitting non-serializable callables)."""
        data = {
            "scan_flank": self.scan_flank,
            "max_sites_per_junction": self.max_sites_per_junction,
            "min_score": float(self.min_score),
        }
        if float(self.min_splice_delta) != 0.2:
            data["min_splice_delta"] = float(self.min_splice_delta)
        return data

    def as_evidence(self):
        """Return plain JSON-compatible policy metadata for candidate evidence."""
        data = self.to_dict()
        if self.splice_scorer is not None:
            data["has_splice_scorer"] = True
        return data


DEFAULT_CRYPTIC_SPLICE_POLICY = CrypticSplicePolicy()


def enumerate_cryptic_boundaries(
        layout, canonical_offset, side, valid_interval,
        policy=DEFAULT_CRYPTIC_SPLICE_POLICY):
    """Return bounded, ranked non-canonical interbase boundaries and motif scores.

    Parameters
    ----------
    layout : GenomicLayout
        Realized transcript-order genomic layout containing the edited allele.
    canonical_offset : int
        Interbase offset of the disrupted canonical boundary in ``layout``.
    side : {"donor", "acceptor"}
        Splice boundary side to scan.
    valid_interval : tuple of (int, int)
        Inclusive ``(low, high)`` interbase range of graph-valid boundaries.
    policy : CrypticSplicePolicy, optional
        Search flank, candidate cap, and score threshold.

    Returns
    -------
    tuple of (int, float)
        Distinct ``(boundary_offset, motif_score)`` pairs sorted by descending
        motif score, then proximity to ``canonical_offset``, then offset,
        truncated to ``policy.max_sites_per_junction``.
    """
    if not isinstance(policy, CrypticSplicePolicy):
        raise TypeError(
            "Expected a CrypticSplicePolicy, got %s" % type(policy).__name__
        )
    scorer = score_donor if side == "donor" else score_acceptor
    window = DONOR_WINDOW if side == "donor" else ACCEPTOR_WINDOW
    # Donor window is 3 exonic + 6 intronic; acceptor window is 3 intronic + 1 exonic.
    # Both place the interbase splice junction at window_start + 3.
    left_pad = 3
    right_pad = window - left_pad
    scan_start = max(0, canonical_offset - policy.scan_flank - left_pad)
    scan_end = min(layout.length, canonical_offset + policy.scan_flank + right_pad)
    if scan_end - scan_start < window:
        return ()
    sequence = layout.slice(scan_start, scan_end).materialize()
    candidates = []
    for index in range(len(sequence) - window + 1):
        score = scorer(sequence[index:index + window])
        if score <= policy.min_score:
            continue
        boundary = scan_start + index + left_pad
        if boundary == canonical_offset:
            continue
        if abs(boundary - canonical_offset) > policy.scan_flank:
            continue
        if not valid_interval[0] <= boundary <= valid_interval[1]:
            continue
        candidates.append((boundary, float(score)))
    candidates.sort(
        key=lambda item: (-item[1], abs(item[0] - canonical_offset), item[0])
    )
    return tuple(candidates[:policy.max_sites_per_junction])


def _coalesce_intervals(intervals):
    result = []
    for start, end in sorted(intervals):
        if result and start <= result[-1][1]:
            result[-1] = (result[-1][0], max(result[-1][1], end))
        else:
            result.append((start, end))
    return tuple(result)


def _junctions_for_bounds(transcript, layout, selected, bounds):
    signature = []
    for left, right in zip(selected, selected[1:]):
        left_end = bounds[left.key][1]
        right_start = bounds[right.key][0]
        if left_end >= right_start:
            continue
        left_contig, left_position, _ = layout.origin(left_end - 1)
        right_contig, right_position, _ = layout.origin(right_start)
        left_position = layout.genomic(left_contig, left_position)
        right_position = layout.genomic(right_contig, right_position)
        canonical = (
            left_end == left.layout_end
            and right_start == right.layout_start
            and _is_canonical_junction(transcript, left, right))
        if not canonical:
            signature.append((
                left_contig, left_position, right_contig, right_position))
    return tuple(signature)


def realize_splice_plan(
        transcript, layout, plan, statuses, scan_flank=50, cryptic_policy=None,
        runs=None, *, position_cache: PositionCache | None = None):
    """Realize exon-skip, retention and cryptic choices on one layout.

    Returns ``(product, unresolved_mechanisms)``. Sequence-free tier 0 can
    still realize canonical and exon-skip paths. Sequence-dependent choices
    remain explicit. Share a position cache only within one prediction.
    """
    policy = (
        cryptic_policy
        if cryptic_policy is not None
        else CrypticSplicePolicy(scan_flank=scan_flank)
    )
    if runs is None:
        runs = build_exon_runs(transcript, layout)
    run_by_key = {run.key: run for run in runs}
    selected = [run_by_key[key] for key in plan.kept_runs if key in run_by_key]
    bounds = {run.key: [run.layout_start, run.layout_end] for run in selected}
    status_by_key = {status.key: status for status in statuses}
    unresolved = []
    resolved_choices = []
    has_cryptic_choice = False

    for key, option in plan.choices:
        if option.mechanism in ("normal", "exon_skip"):
            continue
        status = status_by_key.get(key)
        run = run_by_key.get(status.run_key) if status is not None else None
        if run is None or run.key not in bounds:
            unresolved.append(option.mechanism)
            continue
        index = selected.index(run)
        if option.mechanism == "intron_retention":
            if key.side == "donor" and index + 1 < len(selected):
                bounds[run.key][1] = selected[index + 1].layout_start
            elif key.side == "acceptor" and index > 0:
                bounds[run.key][0] = selected[index - 1].layout_end
            else:
                unresolved.append(option.mechanism)
            continue
        if option.mechanism == "cryptic":
            has_cryptic_choice = True
            if (key.side == "donor" and index + 1 == len(selected)
                    or key.side == "acceptor" and index == 0):
                unresolved.append(option.mechanism)
                continue
            valid_interval = (
                (bounds[run.key][0] + 1, bounds[selected[index + 1].key][0] - 1)
                if key.side == "donor" else
                (bounds[selected[index - 1].key][1] + 1, bounds[run.key][1] - 1))
            canonical = (
                run.layout_end if key.side == "donor" else run.layout_start)
            pinned_boundary = option.evidence.get("cryptic_boundary_offset")
            pinned_score = option.evidence.get("cryptic_motif_score")
            if isinstance(pinned_boundary, int) and isinstance(pinned_score, (int, float)):
                cryptic = (
                    (pinned_boundary, float(pinned_score))
                    if valid_interval[0] <= pinned_boundary <= valid_interval[1]
                    else None
                )
            else:
                try:
                    candidates = enumerate_cryptic_boundaries(
                        layout, canonical, key.side, valid_interval, policy=policy
                    )
                    cryptic = candidates[0] if candidates else None
                except (SequenceUnavailable, KeyError, ValueError):
                    cryptic = None
            if cryptic is None:
                unresolved.append(option.mechanism)
                continue
            boundary, score = cryptic
            if key.side == "donor":
                bounds[run.key][1] = boundary
            else:
                bounds[run.key][0] = boundary
            contig, position, _ = layout.origin(
                boundary - 1 if key.side == "donor" else boundary)
            position = layout.genomic(contig, position)
            resolved_choices.append((key, option.mechanism, position, score))
            continue
        unresolved.append(option.mechanism)

    evidence = {
        "exon_runs": tuple(run.key for run in selected),
        "splice_choices": tuple(
            (key, option.mechanism) for key, option in plan.choices),
        "resolved_splice_choices": tuple(resolved_choices),
    }
    if has_cryptic_choice:
        evidence["cryptic_search_policy"] = policy.as_evidence()
        if resolved_choices:
            ml_choices = [
                opt for _, opt in plan.choices
                if opt.mechanism == "cryptic"
                and opt.evidence.get("discovery_status") == "ml_splice_prediction"
            ]
            if ml_choices:
                evidence["discovery_status"] = "ml_splice_prediction"
                sources = tuple(dict.fromkeys(
                    opt.evidence.get("splice_source", "splice_scorer")
                    for opt in ml_choices
                ))
                evidence["splice_source"] = sources[0] if len(sources) == 1 else sources
                deltas = [
                    float(opt.evidence["splice_delta_score"])
                    for opt in ml_choices
                    if isinstance(opt.evidence.get("splice_delta_score"), (int, float))
                ]
                if deltas:
                    evidence["splice_delta_score"] = max(deltas)
            else:
                evidence["discovery_status"] = "heuristic_dna_motif"

    def unavailable(mechanisms):
        mechanisms = tuple(mechanisms)
        return RealizedTranscriptProduct(
            transcript, None, None,
            evidence={**evidence, "sequence_status": "unavailable",
                      "unresolved_mechanisms": mechanisms}), mechanisms

    if unresolved:
        return unavailable(unresolved)
    intervals = _coalesce_intervals(tuple(
        tuple(bounds[run.key]) for run in selected))
    try:
        product = _assemble_product(
            transcript, layout, intervals,
            _junctions_for_bounds(transcript, layout, selected, bounds), evidence,
            position_cache=position_cache)
    except SequenceUnavailable:
        sequence_dependent = tuple(
            option.mechanism for _, option in plan.choices
            if option.mechanism in ("intron_retention", "cryptic"))
        if not sequence_dependent:
            raise
        return unavailable(sequence_dependent)
    return product, ()


def _variant_interval(variant):
    if getattr(variant, "is_structural", False):
        return variant.affected_start, variant.affected_end
    return variant.trimmed_base1_start, variant.trimmed_base1_end


def _unchanged_product_effect(variant, transcript, mutant):
    """Classify by genomic location when the translated protein is unchanged."""
    start, end = _variant_interval(variant)
    raw_intervals = getattr(transcript, "exon_intervals", None)
    exon_bounds = (
        raw_intervals
        if isinstance(raw_intervals, (list, tuple))
        else tuple((exon.start, exon.end) for exon in transcript.exons)
    )
    overlapping_positions = []
    for exon_start, exon_end in exon_bounds:
        overlap_start = max(start, exon_start)
        overlap_end = min(end, exon_end)
        if overlap_start <= overlap_end:
            overlapping_positions.extend((overlap_start, overlap_end))
    if not overlapping_positions:
        return Intronic(variant, transcript, nearest_exon=None,
                        distance_to_exon=0)

    offsets = []
    for position in overlapping_positions:
        try:
            offsets.append(transcript.spliced_offset(position))
        except (KeyError, ValueError):
            pass
    if not offsets:
        return Intronic(variant, transcript, nearest_exon=None,
                        distance_to_exon=0)
    first_offset = min(offsets)
    last_offset = max(offsets)
    cds_start = min(transcript.start_codon_spliced_offsets)
    if polyadenylation_completes_stop(transcript):
        cds_end = three_prime_utr_offset(transcript)
    else:
        stop_offsets = tuple(transcript.stop_codon_spliced_offsets)
        cds_end = max(stop_offsets) + 1 if stop_offsets else (
            cds_start + 3 * len(str(transcript.protein_sequence)))
    mutant_origins = mutant.evidence.get("genomic_positions", ())
    mapped_offsets = [i for i, position in enumerate(mutant_origins)
                      if position is not None and start <= position <= end]
    protein = str(transcript.protein_sequence)
    if mapped_offsets and mutant.evidence.get("start_codon_offset") is not None:
        first_offset = min(mapped_offsets)
        last_offset = max(mapped_offsets)
        cds_start = mutant.evidence["start_codon_offset"]
        protein = mutant.protein_sequence
        cds_end = cds_start + 3 * (len(protein) + 1)
    # On the reverse strand, inserted bases precede their genomic anchor.
    # Anchoring on the retained first CDS base leaves the insertion in the UTR.
    if (first_offset < cds_start
            or (getattr(variant, "is_insertion", False)
                and transcript.on_backward_strand and first_offset == cds_start)):
        return FivePrimeUTR(variant, transcript)
    if first_offset >= cds_end:
        return ThreePrimeUTR(variant, transcript)
    aa_pos = (first_offset - cds_start) // 3
    aa_end = (min(last_offset, cds_end - 1) - cds_start) // 3 + 1
    aa_ref = protein[aa_pos:aa_end] if 0 <= aa_pos < len(protein) else ""
    effect = Silent(variant, transcript, aa_pos=aa_pos, aa_ref=aa_ref)
    if mutant_origins:
        effect.excluded_from_mrna = not any(
            start <= position <= end for position in mutant_origins
            if position is not None)
    return effect


def _unknown_codons(product):
    """Mapped ambiguous codons; equal X strings alone cannot prove equality."""
    start = product.evidence.get("start_codon_offset")
    if start is None or product.cdna_sequence is None:
        return ()
    origins = product.evidence.get("genomic_positions", ())
    return tuple((origins[start + 3 * i:start + 3 * i + 3],
                  product.cdna_sequence[start + 3 * i:start + 3 * i + 3])
                 for i, residue in enumerate(product.protein_sequence or "")
                 if residue == "X")


def classify_products(
        variant, transcript, baseline, mutant, *, position_cache: PositionCache | None = None):
    """Classify a mutant product against the patient's baseline product."""
    baseline_model = baseline.to_mutant_transcript()
    mutant_model = mutant.to_mutant_transcript()

    def finish(effect):
        return attach_transcript_models(
            effect, mutant_model, baseline_model,
            baseline_model.mutant_protein_sequence)

    if (baseline.protein_sequence is None or mutant.protein_sequence is None
            or baseline.start_codon_present is False):
        unresolved = tuple(mutant.evidence.get("unresolved_mechanisms", ())) + tuple(
            baseline.evidence.get("unresolved_mechanisms", ()))
        return finish(Unresolved(
            variant, transcript, mechanism=unresolved[0] if unresolved else "transcript_comparison",
            reason=mutant.evidence.get("unresolved_reason") or
            "A translated baseline and mutant product are required for comparison"))
    if baseline.start_codon_present and not mutant.start_codon_present:
        return finish(StartLoss(variant, transcript, mutant_transcript=mutant_model,
                         ref_codon=baseline.evidence.get("start_codon"),
                         ref_codon_offset=baseline.evidence.get("start_codon_offset")))
    if "X" in baseline.protein_sequence or "X" in mutant.protein_sequence:
        before, after = baseline.protein_sequence, mutant.protein_sequence
        offset = next((i for i, (a, b) in enumerate(zip(before, after)) if a != b),
                      min(len(before), len(after)))
        ambiguous = (before[offset:offset + 1] == "X" or after[offset:offset + 1] == "X"
                     or before == after and _unknown_codons(baseline) != _unknown_codons(mutant))
        if ambiguous:
            return finish(Unresolved(
                variant, transcript, mechanism="ambiguous_coding_sequence",
                reason="Ambiguous codons do not establish the first protein change"))
    if baseline.protein_sequence == mutant.protein_sequence:
        ref_codon = baseline.evidence.get("start_codon")
        alt_codon = mutant.evidence.get("start_codon")
        if (baseline.start_codon_present and mutant.start_codon_present
                and ref_codon and alt_codon and ref_codon != alt_codon):
            return finish(AlternateStartCodon(
                variant, transcript, ref_codon=ref_codon, alt_codon=alt_codon))
        return finish(_unchanged_product_effect(variant, transcript, mutant))

    target = _start_codon_first_position(transcript)
    before = baseline.evidence.get("genomic_positions", ())
    after = mutant.evidence.get("genomic_positions", ())
    ref_start = before.index(target) if target in before else 0
    mut_start = after.index(target) if target in after else 0
    ref_cdna = baseline.cdna_sequence or ""
    mut_cdna = mutant.cdna_sequence or ""
    ref_length = max(0, len(ref_cdna) - ref_start)
    mut_length = max(0, len(mut_cdna) - mut_start)
    length_delta = mut_length - ref_length
    frame_change = None
    # Only the frameshift classifier consumes this offset. Cache the
    # coordinate comparison, never the sequence-dependent fallback.
    if length_delta % 3:
        shifted = (first_shifted_codon if position_cache is None
                   else position_cache.first_shifted_codon)
        frame_change = shifted(before, after, ref_start, mut_start)
        if frame_change is None:
            paired = zip(islice(ref_cdna, ref_start, None), islice(mut_cdna, mut_start, None))
            first_changed = next((i for i, (a, b) in enumerate(paired) if a != b),
                                 min(ref_length, mut_length))
            frame_change = first_changed // 3
    return classify_from_protein_diff(
        variant=variant,
        transcript=transcript,
        ref_protein=baseline.protein_sequence or "",
        mut_protein=mutant.protein_sequence or "",
        length_delta=length_delta,
        frame_change_aa_offset=frame_change,
        mutant_transcript=mutant_model,
        baseline_transcript=baseline_model,
        coding_start=mutant.evidence.get("start_codon_offset"))
