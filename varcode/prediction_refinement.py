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

"""Bounded local phase/splice queries and iterative DNA/RNA refinement (#794, Wave 3).

This module moves computational budgets to concrete product queries and allows
predictions to be refined iteratively with phased DNA and RNA observations while
preserving unresolved phase blocks across JSON serialization:

* :func:`partition_local_phase_blocks` separates locally interacting germline
  phase blocks (same codon, splice window, frame/stop/start-altering, or
  structural) from independent distant blocks so 50 irrelevant blocks never
  prevent answering a local query.
* :func:`query_effect_outcomes` (exposed as ``effect.query_outcomes(...)``)
  returns bounded ranked outcomes with an explicit ``search_status``
  (``"exhaustive"``, ``"certified_local"``, ``"best_so_far"``, or ``"capped"``)
  and residual ``open_phase_blocks``.
* :func:`refine_effect` (exposed as ``effect.refine(...)``) applies additional
  :class:`~varcode.PhaseResolver` and :class:`~varcode.RNAEvidenceResolver`
  observations without mutating the original effect, distinguishing unphased
  sample RNA junctions from allele-linked RNA support, preserving co-expressed
  isoforms and conflicts, deduplicating shared molecules, and retaining open
  distant blocks through ``to_json()`` / ``from_json()``.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Any, Literal

from .effect_summary import (
    EffectSummary,
    EquivalenceUnit,
    InvariantSummary,
    OutcomeSummary,
    ReferenceAnchor,
    SearchStatus,
    summarize_effect,
)

from .rna_evidence import rna_observation_record, is_mutant_allele_linked_record

if TYPE_CHECKING:
    from .effect_candidates import EffectCandidate
    from .effects.base import MutationEffect
    from .germline_phasing import PhasePartition

PhaseBlock = tuple[tuple[Any, ...], tuple[Any, ...]]


# ---------------------------------------------------------------------------
# Local-relevance phase partitioning
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class PhaseSummary:
    """Structured summary of resolved and unresolved germline phase around a variant."""

    cis_variants: tuple[Any, ...] = ()
    trans_variants: tuple[Any, ...] = ()
    unphased_local_variants: tuple[Any, ...] = ()
    open_distant_blocks: tuple[PhaseBlock, ...] = ()
    phase_state: Literal["resolved", "uncertain", "capped"] = "resolved"
    hgvs_phase_notation: str | None = None

    @property
    def n_open_distant_blocks(self) -> int:
        return len(self.open_distant_blocks)

    @property
    def has_unresolved_phase(self) -> bool:
        return bool(self.unphased_local_variants or self.open_distant_blocks)

    def format(self) -> str:
        parts: list[str] = ["phase=%s" % self.phase_state]
        if self.cis_variants:
            parts.append("cis=%d" % len(self.cis_variants))
        if self.trans_variants:
            parts.append("trans=%d" % len(self.trans_variants))
        if self.unphased_local_variants:
            parts.append("local_unphased=%d" % len(self.unphased_local_variants))
        if self.open_distant_blocks:
            parts.append("open_distant_blocks=%d" % len(self.open_distant_blocks))
        if self.hgvs_phase_notation:
            parts.append(self.hgvs_phase_notation)
        return " · ".join(parts)

    def __str__(self) -> str:
        return self.format()

    def to_dict(self) -> dict[str, Any]:
        return {
            "phase_state": self.phase_state,
            "cis_variants": [getattr(v, "short_description", str(v)) for v in self.cis_variants],
            "trans_variants": [getattr(v, "short_description", str(v)) for v in self.trans_variants],
            "unphased_local_variants": [
                getattr(v, "short_description", str(v)) for v in self.unphased_local_variants
            ],
            "n_open_distant_blocks": self.n_open_distant_blocks,
            "hgvs_phase_notation": self.hgvs_phase_notation,
        }


@dataclass(frozen=True)
class OutcomeQueryResult:
    """Result of a bounded outcome query on a :class:`~varcode.MutationEffect`."""

    summary: EffectSummary
    outcomes: tuple[OutcomeSummary, ...]
    reference: ReferenceAnchor | None
    invariant: InvariantSummary | None
    search_status: SearchStatus
    work_explored: int
    max_work: int
    open_phase_blocks: tuple[PhaseBlock, ...]
    residual_effect: "MutationEffect"

    @property
    def n_open_phase_blocks(self) -> int:
        return len(self.open_phase_blocks)

    def format(self, style: Literal["compact", "oneline", "detailed"] = "detailed") -> str:
        return self.summary.format(style)

    def __str__(self) -> str:
        return self.summary.format("detailed")

    def _repr_html_(self) -> str:
        return self.summary._repr_html_()

    def to_dict(self) -> dict[str, Any]:
        return {
            "search_status": self.search_status,
            "work_explored": self.work_explored,
            "max_work": self.max_work,
            "n_open_phase_blocks": self.n_open_phase_blocks,
            "summary": self.summary.to_dict(),
        }


def _cds_bounds(transcript: Any) -> tuple[int, int] | None:
    if not getattr(transcript, "is_protein_coding", False):
        return None
    try:
        cds_start = min(transcript.start_codon_spliced_offsets)
    except (AttributeError, ValueError):
        return None
    try:
        cds_end = max(transcript.stop_codon_spliced_offsets)
    except (AttributeError, ValueError):
        coding_seq = getattr(transcript, "coding_sequence", None)
        if not coding_seq:
            return None
        cds_end = cds_start + len(coding_seq) - 1
    return int(cds_start), int(cds_end)


def _variant_genomic_span(variant: Any) -> tuple[int, int]:
    """Return 1-based inclusive ``(start, end)`` genomic span for ``variant``."""
    if getattr(variant, "is_structural", False):
        start = int(variant.affected_start)
        end = int(variant.affected_end)
        return (min(start, end), max(start, end))
    raw_start = getattr(variant, "trimmed_base1_start", None)
    if raw_start is None:
        raw_start = getattr(variant, "start", 0)
    start = int(0 if raw_start is None else raw_start)
    raw_end = getattr(variant, "trimmed_base1_end", None)
    if raw_end is None:
        raw_end = getattr(variant, "end", None)
    end = int(start if raw_end is None else raw_end)
    return (start, max(start, end))


def _intervals_overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> bool:
    return a_start <= b_end and b_start <= a_end


def _clipped_exon_cdna_info(
    variant: Any, transcript: Any
) -> tuple[tuple[tuple[int, int], ...], bool, bool, bool]:
    """Map ``variant`` onto overlapping exon cDNA intervals, even when terminal boundaries are crossed.

    Returns ``(cdna_spans, strictly_single_exon, crosses_five_prime_start, crosses_three_prime_end)``.
    """
    from .circular_origin import TranscriptFrame

    if getattr(variant, "is_structural", False):
        return (), False, False, False
    frame = TranscriptFrame(transcript)
    exons = frame.exon_intervals
    if not exons:
        return (), False, False, False
    v_start, v_end = _variant_genomic_span(variant)
    images = frame.images(v_start, v_end)
    if not images:
        return (), False, False, False

    strictly_single = all(
        any(ex_s <= im_s and im_e <= ex_e for ex_s, ex_e in exons)
        for im_s, im_e in images
    )
    first_ex_s, first_ex_e = exons[0]
    last_ex_s, last_ex_e = exons[-1]
    crosses_5p = False
    crosses_3p = False
    spans: list[tuple[int, int]] = []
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


def _splice_window_contact(variant: Any, transcript: Any) -> tuple[bool, bool, tuple[int, ...]]:
    """Classify splice-site contact for ``variant`` on ``transcript``.

    Returns ``(touches_canonical_essential, touches_weak_flank, touched_intron_indices)``.
    Canonical essential sites are donor ``+1/+2``, acceptor ``-2/-1``, or an edit
    spanning across an exon-intron boundary. Weak flanks are donor ``-3..0`` /
    ``+3..+6`` and acceptor ``-3`` / ``+1``.
    """
    from .circular_origin import TranscriptFrame

    if getattr(variant, "is_structural", False):
        return True, False, ()
    frame = TranscriptFrame(transcript)
    exons = frame.exon_intervals
    if len(exons) < 2:
        return False, False, ()
    v_start, v_end = _variant_genomic_span(variant)
    images = frame.images(v_start, v_end)
    if not images:
        return False, False, ()

    before_origin = frame.exon_number_before_origin
    canonical = False
    weak = False
    touched: list[int] = []
    for idx in range(len(exons) - 1):
        if before_origin is not None and (idx + 1) == before_origin:
            continue
        e1_s, e1_e = exons[idx]
        e2_s, e2_e = exons[idx + 1]
        if frame.backward:
            donor_canon = (e1_s - 2, e1_s - 1)
            donor_full = (e1_s - 6, e1_s + 2)
            acc_canon = (e2_e + 1, e2_e + 2)
            acc_full = (e2_e, e2_e + 3)
            donor_cross = (e1_s - 1, e1_s)
            acc_cross = (e2_e, e2_e + 1)
        else:
            donor_canon = (e1_e + 1, e1_e + 2)
            donor_full = (e1_e - 2, e1_e + 6)
            acc_canon = (e2_s - 2, e2_s - 1)
            acc_full = (e2_s - 3, e2_s)
            donor_cross = (e1_e, e1_e + 1)
            acc_cross = (e2_s - 1, e2_s)

        hit_intron = False
        for im_s, im_e in images:
            if (
                _intervals_overlap(im_s, im_e, *donor_canon)
                or _intervals_overlap(im_s, im_e, *acc_canon)
                or (im_s <= donor_cross[0] and im_e >= donor_cross[1])
                or (im_s <= acc_cross[0] and im_e >= acc_cross[1])
            ):
                canonical = True
                hit_intron = True
            elif (
                _intervals_overlap(im_s, im_e, *donor_full)
                or _intervals_overlap(im_s, im_e, *acc_full)
            ):
                weak = True
                hit_intron = True
        if hit_intron:
            touched.append(idx)
    return canonical, weak, tuple(touched)


def _in_splice_window(variant: Any, transcript: Any) -> bool:
    """True when ``variant`` touches an exon-intron splice window on ``transcript``."""
    canonical, weak, _ = _splice_window_contact(variant, transcript)
    return canonical or weak


def _snv_creates_stop(variant: Any, transcript: Any, cds_start: int, cds_offset: int) -> bool:
    """Conservative check whether a germline SNV could create a premature stop codon."""
    from .effects.codon_tables import codon_table_for_transcript
    from .nucleotides import reverse_complement

    ref = getattr(variant, "trimmed_ref", "") or ""
    alt = getattr(variant, "trimmed_alt", "") or ""
    if len(ref) != 1 or len(alt) != 1:
        return True
    seq = str(getattr(transcript, "sequence", ""))
    codon_idx = cds_offset // 3
    codon_base = cds_start + codon_idx * 3
    if codon_base < 0 or codon_base + 3 > len(seq):
        return True
    codon = list(seq[codon_base : codon_base + 3].upper())
    alt_tx = reverse_complement(alt).upper() if getattr(transcript, "on_backward_strand", False) else alt.upper()
    codon[cds_offset % 3] = alt_tx
    table = codon_table_for_transcript(transcript)
    return "".join(codon) in table.stop_codons


def _variant_interacts_locally(
    germline_variant: Any,
    somatic_variants: Sequence[Any],
    transcript: Any,
    *,
    local_aa_flank: int = 0,
    disrupted_introns: Mapping[int, tuple[int, int]] | None = None,
    intron_retention_bounds: Mapping[int, tuple[int, int] | None] | None = None,
    cryptic_scan_flank: int = 50,
    frameshift_stop_cdna_offset: int | None = None,
    reads_past_stop: bool | None = None,
) -> bool:
    """Conservative check whether ``germline_variant`` can alter the local somatic effect.

    Shared by :func:`partition_local_phase_blocks` (default ``local_aa_flank=0``)
    and :func:`~varcode.annotate_transcript_with_context` (default
    ``local_aa_flank=50``).

    Returns ``False`` only when ``germline_variant`` is provably outside the
    local somatic neighborhood (``local_aa_flank`` amino acids), outside
    frameshift/stop-readthrough targets, not disrupting the start or stop codon,
    not creating an upstream premature stop or frameshift, and not disrupting a
    relevant splice site or somatic-disrupted intron retention/cryptic region.
    """
    from .circular_origin import TranscriptFrame
    from .germline import detect_germline_overlap

    if getattr(germline_variant, "is_structural", False):
        return True
    if any(getattr(sv, "is_structural", False) for sv in somatic_variants):
        return True
    if any(detect_germline_overlap(sv, (germline_variant,)) for sv in somatic_variants):
        return True

    bounds = _cds_bounds(transcript)
    if bounds is None:
        return True
    cds_start, cds_end = bounds
    cds_len = cds_end - cds_start + 1
    cds_stop_start = cds_end - 2

    frame = TranscriptFrame(transcript)
    somatic_spans: list[tuple[int, int]] = []
    somatic_codons: set[int] = set()
    min_somatic_cdna: int | None = None
    min_somatic_codon: int | None = None
    earliest_somatic_fs: int | None = None
    somatic_crosses_5p = False
    somatic_crosses_3p = False
    somatic_touches_stop_or_3utr = False
    somatic_touched_introns: set[int] = set(disrupted_introns.keys()) if disrupted_introns else set()

    for sv in somatic_variants:
        sv_canon, sv_weak, sv_introns = _splice_window_contact(sv, transcript)
        if sv_canon or sv_weak:
            somatic_touched_introns.update(sv_introns)
        sv_spans, sv_single, sv_5p, sv_3p = _clipped_exon_cdna_info(sv, transcript)
        somatic_crosses_5p = somatic_crosses_5p or sv_5p
        somatic_crosses_3p = somatic_crosses_3p or sv_3p
        somatic_spans.extend(sv_spans)
        sv_ref = getattr(sv, "trimmed_ref", "") or ""
        sv_alt = getattr(sv, "trimmed_alt", "") or ""
        sv_delta = len(sv_alt) - len(sv_ref)
        for s_lo, s_hi in sv_spans:
            if min_somatic_cdna is None or s_lo < min_somatic_cdna:
                min_somatic_cdna = s_lo
            if s_hi >= cds_stop_start:
                somatic_touches_stop_or_3utr = True
            if (sv_delta % 3 != 0 or not sv_single) and s_hi >= cds_start and s_lo <= cds_end:
                earliest_somatic_fs = (
                    s_lo if earliest_somatic_fs is None else min(earliest_somatic_fs, s_lo)
                )
            if s_hi >= cds_start and s_lo <= cds_end:
                c_lo = max(cds_start, s_lo)
                c_hi = min(cds_end, s_hi)
                for pos in range(c_lo, c_hi + 1):
                    c_idx = (pos - cds_start) // 3
                    somatic_codons.add(c_idx)
                    if min_somatic_codon is None or c_idx < min_somatic_codon:
                        min_somatic_codon = c_idx
        if sv_5p:
            min_somatic_cdna = 0
            earliest_somatic_fs = 0
        if sv_3p:
            somatic_touches_stop_or_3utr = True

    # Add bounding exons of somatic-disrupted introns as local anchor spans.
    anchor_spans = list(somatic_spans)
    for intron_idx in somatic_touched_introns:
        for ex_idx in (intron_idx, intron_idx + 1):
            if 0 <= ex_idx < len(frame.exon_intervals):
                ex_s, ex_e = frame.exon_intervals[ex_idx]
                try:
                    o1 = int(transcript.spliced_offset(frame.genomic(ex_s)))
                    o2 = int(transcript.spliced_offset(frame.genomic(ex_e)))
                    anchor_spans.append((min(o1, o2), max(o1, o2)))
                except (AttributeError, KeyError, ValueError):
                    pass

    g_ref = getattr(germline_variant, "trimmed_ref", "") or ""
    g_alt = getattr(germline_variant, "trimmed_alt", "") or ""
    g_delta = len(g_alt) - len(g_ref)
    g_start, g_end = _variant_genomic_span(germline_variant)
    g_images = frame.images(g_start, g_end)
    g_canon_splice, g_weak_splice, g_splice_introns = _splice_window_contact(
        germline_variant, transcript
    )
    g_spans, g_single_exon, g_5p, g_3p = _clipped_exon_cdna_info(germline_variant, transcript)
    local_nt_flank = local_aa_flank * 3

    # Check intronic / splice-site germline variants first.
    if g_canon_splice:
        # Canonical essential donor +1/+2, acceptor -2/-1, or exon-boundary deletion.
        if local_aa_flank == 0:
            return True
        if any(idx in somatic_touched_introns for idx in g_splice_introns):
            return True
        # An upstream canonical splice loss can exon-skip/frameshift/truncate before somatic.
        if g_spans:
            if min_somatic_cdna is None or min(lo for lo, _ in g_spans) <= min_somatic_cdna + local_nt_flank:
                return True
        else:
            # Pure canonical intronic site: check exon immediately preceding the intron.
            for idx in g_splice_introns:
                if 0 <= idx < len(frame.exon_intervals):
                    ex_s, ex_e = frame.exon_intervals[idx]
                    try:
                        ex_lo = min(
                            int(transcript.spliced_offset(frame.genomic(ex_s))),
                            int(transcript.spliced_offset(frame.genomic(ex_e))),
                        )
                    except (AttributeError, KeyError, ValueError):
                        return True
                    if min_somatic_cdna is None or ex_lo <= min_somatic_cdna + local_nt_flank:
                        return True
            if not g_splice_introns:
                return True

    if g_weak_splice:
        if local_aa_flank == 0:
            return True
        if any(idx in somatic_touched_introns for idx in g_splice_introns):
            return True
        # Weak flank (donor -3..0/+3..+6, acceptor -3/+1) is local only near a somatic anchor.
        for idx in g_splice_introns:
            for ex_idx in (idx, idx + 1):
                if 0 <= ex_idx < len(frame.exon_intervals):
                    ex_s, ex_e = frame.exon_intervals[ex_idx]
                    try:
                        o1 = int(transcript.spliced_offset(frame.genomic(ex_s)))
                        o2 = int(transcript.spliced_offset(frame.genomic(ex_e)))
                    except (AttributeError, KeyError, ValueError):
                        continue
                    b_lo, b_hi = min(o1, o2), max(o1, o2)
                    if any(
                        _intervals_overlap(b_lo, b_hi, a_lo - local_nt_flank, a_hi + local_nt_flank)
                        for a_lo, a_hi in anchor_spans
                    ):
                        return True

    if not g_spans:
        # Purely intronic germline variant outside canonical splice sites: local only
        # if inside the cryptic-scan or pre-stop retention region of a somatic-disrupted intron.
        if disrupted_introns:
            cryptic_pad = cryptic_scan_flank + 6
            for idx, (in_s, in_e) in disrupted_introns.items():
                if not any(_intervals_overlap(im_s, im_e, in_s, in_e) for im_s, im_e in g_images):
                    continue
                # Cryptic windows around both ends of the disrupted intron.
                if any(
                    _intervals_overlap(im_s, im_e, in_s, min(in_e, in_s + cryptic_pad))
                    or _intervals_overlap(im_s, im_e, max(in_s, in_e - cryptic_pad), in_e)
                    for im_s, im_e in g_images
                ):
                    return True
                # Pre-stop retention region (or full intron when unbounded).
                if intron_retention_bounds is None or idx not in intron_retention_bounds:
                    return True
                ret_bound = intron_retention_bounds[idx]
                if ret_bound is None:
                    return True
                if any(_intervals_overlap(im_s, im_e, ret_bound[0], ret_bound[1]) for im_s, im_e in g_images):
                    return True
        return False

    # Exonic (or terminal-crossing) germline variant.
    g_lo = min(lo for lo, _ in g_spans)
    g_hi = max(hi for _, hi in g_spans)

    # Terminal exon crossings or frameshift germline indels upstream of somatic.
    if g_5p or g_3p or not g_single_exon:
        return True
    if local_aa_flank == 0 and (len(g_ref) != 1 or len(g_alt) != 1):
        return True
    if g_delta % 3 != 0 and (min_somatic_cdna is None or g_lo <= min_somatic_cdna):
        return True
    if len(g_ref) != len(g_alt) and min_somatic_cdna is not None and g_lo <= min_somatic_cdna + local_nt_flank:
        return True

    # Start codon (StartLoss) or stop codon (StopLoss) always stay interacting
    # so certified_local never omits a start-abolishing or stop-abolishing allele.
    if g_lo < cds_start + 3 and g_hi >= cds_start:
        return True
    if g_lo <= cds_end and g_hi >= cds_stop_start:
        return True

    # Direct genomic proximity (±3 bp) or cDNA flank (±local_aa_flank aa).
    for sv in somatic_variants:
        s_start, s_end = _variant_genomic_span(sv)
        if _intervals_overlap(g_start, g_end, s_start - 3, s_end + 3):
            return True
    if any(
        _intervals_overlap(g_lo, g_hi, a_lo - local_nt_flank, a_hi + local_nt_flank)
        for a_lo, a_hi in anchor_spans
    ):
        return True

    # Somatic frameshift / stop-readthrough downstream reach (bounded by new stop!).
    effective_reads_past_stop = (
        reads_past_stop
        if reads_past_stop is not None
        else (somatic_touches_stop_or_3utr or (earliest_somatic_fs is not None and frameshift_stop_cdna_offset is None))
    )
    if earliest_somatic_fs is not None:
        if frameshift_stop_cdna_offset is None:
            if g_hi >= earliest_somatic_fs:
                return True
        elif g_hi >= earliest_somatic_fs and g_lo <= frameshift_stop_cdna_offset:
            return True

    if g_lo > cds_end:
        # 3'-UTR germline variant: only relevant if translation reads into 3'-UTR up to g.
        if not effective_reads_past_stop:
            return False
        if frameshift_stop_cdna_offset is not None:
            return g_lo <= frameshift_stop_cdna_offset
        return True

    if g_hi < cds_start:
        # 5'-UTR germline variant outside anchor flank: only relevant if somatic crosses 5' end.
        return somatic_crosses_5p

    # Coding interior germline variant.
    g_cds_lo = max(0, g_lo - cds_start)
    g_cds_hi = min(cds_len - 1, g_hi - cds_start)
    g_codon_lo = g_cds_lo // 3
    g_codon_hi = g_cds_hi // 3
    if any(c in somatic_codons for c in range(g_codon_lo, g_codon_hi + 1)):
        return True

    # Upstream germline SNV creating a premature stop codon masks/truncates the somatic site.
    if min_somatic_codon is not None and g_codon_hi < min_somatic_codon:
        if g_lo == g_hi and _snv_creates_stop(germline_variant, transcript, cds_start, g_cds_lo):
            return True

    return False


def partition_local_phase_blocks(
    somatic_variants: Sequence[Any],
    transcript: Any,
    phase: "PhasePartition",
    *,
    local_aa_flank: int = 0,
    disrupted_introns: Mapping[int, tuple[int, int]] | None = None,
    intron_retention_bounds: Mapping[int, tuple[int, int] | None] | None = None,
    cryptic_scan_flank: int = 50,
    frameshift_stop_cdna_offset: int | None = None,
    reads_past_stop: bool | None = None,
) -> tuple["PhasePartition", tuple[PhaseBlock, ...]]:
    """Split ``phase.blocks`` into a locally interacting partition and distant open blocks.

    Parameters
    ----------
    somatic_variants : sequence of Variant
        Somatic variant(s) on ``transcript``.
    transcript : TranscriptLike
        Target reference transcript.
    phase : PhasePartition
        Full germline phase partition for ``transcript``.
    local_aa_flank : int, default 0
        Amino-acid radius around somatic anchors treated as locally interacting.
        ``0`` keeps only direct codon/splice/truncation interactions; larger
        values (such as ``50`` in :func:`~varcode.annotate_transcript_with_context`)
        also retain germline variants within the local peptide window.
    disrupted_introns : mapping of int to (int, int), optional
        Somatic-disrupted intron spans in ``TranscriptFrame`` coordinates.
    intron_retention_bounds : mapping of int to (int, int) or None, optional
        Pre-stop retention regions for disrupted introns (``None`` value means
        no in-frame intronic stop was found, keeping the full intron).
    cryptic_scan_flank : int, default 50
        Cryptic splice boundary scan radius around disrupted splice sites.
    frameshift_stop_cdna_offset : int or None, optional
        0-based inclusive reference cDNA end offset of the first intact stop
        codon reached by a somatic frameshift, bounding downstream relevance.
    reads_past_stop : bool or None, optional
        Whether translation may read past the canonical stop codon into 3'-UTR.
    """
    from .germline_phasing import PhasePartition

    def _is_local(variant: Any) -> bool:
        return _variant_interacts_locally(
            variant,
            somatic_variants,
            transcript,
            local_aa_flank=local_aa_flank,
            disrupted_introns=disrupted_introns,
            intron_retention_bounds=intron_retention_bounds,
            cryptic_scan_flank=cryptic_scan_flank,
            frameshift_stop_cdna_offset=frameshift_stop_cdna_offset,
            reads_past_stop=reads_past_stop,
        )

    interacting_blocks: list[PhaseBlock] = []
    open_blocks: list[PhaseBlock] = []

    for block in phase.blocks:
        one, other = block
        members = tuple(one) + tuple(other)
        if any(_is_local(v) for v in members):
            interacting_blocks.append((tuple(one), tuple(other)))
        else:
            open_blocks.append((tuple(one), tuple(other)))

    interacting_copies: tuple[tuple[Any, ...], ...] = ()
    if phase.cis_copies:
        seen_copies: list[tuple[Any, ...]] = []
        for copy in phase.cis_copies:
            local_copy = tuple(v for v in copy if _is_local(v))
            if local_copy not in seen_copies:
                seen_copies.append(local_copy)
        if len(seen_copies) > 1:
            interacting_copies = tuple(seen_copies)
            interacting_cis = tuple(
                v for v in phase.germline if all(v in c for c in interacting_copies)
            )
        elif len(seen_copies) == 1:
            interacting_cis = seen_copies[0]
        else:
            interacting_cis = ()
    else:
        interacting_cis = tuple(v for v in phase.cis if _is_local(v))
    interacting_trans = tuple(v for v in phase.trans if _is_local(v))
    interacting_unphased = tuple(
        v for block in interacting_blocks for side in block for v in side
    )
    copy_members = tuple(v for c in interacting_copies for v in c)
    interacting_germline = tuple(
        v
        for v in phase.germline
        if v in interacting_cis
        or v in interacting_trans
        or v in interacting_unphased
        or v in copy_members
    )
    linked_set = set(phase.linked)
    interacting_linked = tuple(b for b in interacting_blocks if b in linked_set)

    interacting_phase = PhasePartition(
        germline=interacting_germline,
        cis=interacting_cis,
        trans=interacting_trans,
        linked=interacting_linked,
        implicit=phase.implicit,
        cis_copies=interacting_copies,
    )
    return interacting_phase, tuple(open_blocks)


# ---------------------------------------------------------------------------
# Phase summary inspection
# ---------------------------------------------------------------------------


def _short_g_label(variant: Any) -> str:
    pos = getattr(variant, "start", None)
    ref = getattr(variant, "ref", None)
    alt = getattr(variant, "alt", None)
    if pos is not None and ref is not None and alt is not None:
        return "g.%s%s>%s" % (pos, ref or "-", alt or "-")
    return getattr(variant, "short_description", str(variant))


def summarize_phase(effect: "MutationEffect") -> PhaseSummary:
    """Build a structured :class:`PhaseSummary` for any :class:`~varcode.MutationEffect`."""
    from .effects.base import Unresolved

    open_blocks: tuple[PhaseBlock, ...] = tuple(getattr(effect, "open_phase_blocks", ()) or ())
    cis_list: list[Any] = []
    trans_list: list[Any] = []
    unphased_local: list[Any] = []

    if isinstance(effect, Unresolved) and getattr(effect, "mechanism", None) == "hypothesis_limit":
        phase_part = (getattr(effect, "details", None) or {}).get("phase")
        if phase_part is not None and effect.reference_transcript is not None:
            somatic_vs = getattr(effect, "variants", None) or (effect.variant,)
            interacting_phase, distant_blocks = partition_local_phase_blocks(
                somatic_vs, effect.reference_transcript, phase_part
            )
            cis_list.extend(interacting_phase.cis)
            trans_list.extend(interacting_phase.trans)
            unphased_local.extend(interacting_phase.unphased)
            if not open_blocks:
                open_blocks = distant_blocks
            hgvs = None
            if unphased_local:
                hgvs = "%s(;)%s" % (
                    _short_g_label(effect.variant),
                    "(;)".join(_short_g_label(v) for v in unphased_local[:2]),
                )
            return PhaseSummary(
                cis_variants=tuple(cis_list),
                trans_variants=tuple(trans_list),
                unphased_local_variants=tuple(unphased_local),
                open_distant_blocks=open_blocks,
                phase_state="capped" if not unphased_local else "uncertain",
                hgvs_phase_notation=hgvs,
            )

    # Inspect candidates' phase assignments
    states_by_variant: dict[Any, set[str]] = {}
    variant_order: list[Any] = []
    for cand in effect.candidates:
        for pv, st in getattr(cand, "phase", ()) or ():
            if pv not in states_by_variant:
                states_by_variant[pv] = set()
                variant_order.append(pv)
            states_by_variant[pv].add(str(st))

    for pv in variant_order:
        sts = states_by_variant[pv]
        if sts == {"cis"}:
            cis_list.append(pv)
        elif sts == {"trans"}:
            trans_list.append(pv)
        else:
            unphased_local.append(pv)

    hgvs_not: str | None = None
    if unphased_local:
        hgvs_not = "%s(;)%s" % (
            _short_g_label(effect.variant),
            "(;)".join(_short_g_label(v) for v in unphased_local[:2]),
        )
    elif cis_list and not trans_list:
        hgvs_not = "[%s;%s]" % (
            _short_g_label(effect.variant),
            ";".join(_short_g_label(v) for v in cis_list[:2]),
        )
    elif trans_list and not cis_list:
        hgvs_not = "[%s];[%s]" % (
            _short_g_label(effect.variant),
            ";".join(_short_g_label(v) for v in trans_list[:2]),
        )

    state: Literal["resolved", "uncertain", "capped"] = (
        "uncertain" if (unphased_local or open_blocks) else "resolved"
    )
    return PhaseSummary(
        cis_variants=tuple(cis_list),
        trans_variants=tuple(trans_list),
        unphased_local_variants=tuple(unphased_local),
        open_distant_blocks=open_blocks,
        phase_state=state,
        hgvs_phase_notation=hgvs_not,
    )


# ---------------------------------------------------------------------------
# Bounded local outcome queries
# ---------------------------------------------------------------------------


def _realize_bounded_local_effect(
    effect: "MutationEffect",
    *,
    phase_resolver: Any = None,
    max_work: int = 64,
) -> tuple["MutationEffect", SearchStatus, int, tuple[PhaseBlock, ...]]:
    """Resolve a capped ``hypothesis_limit`` effect locally without enumerating distant blocks."""
    from .dna_annotator import finalize_dna_effect
    from .effect_hypotheses import merge_classified_outcomes, order_realized_candidates
    from .effects.base import Unresolved
    from .effects.effect_ordering import classification_priority
    from .germline_phasing import partition_germline_by_phase
    from .transcript_model import (
        predict_transcript_model_effect,
        provider_for_genome,
    )

    if not (
        isinstance(effect, Unresolved)
        and getattr(effect, "mechanism", None) == "hypothesis_limit"
    ):
        open_blocks = tuple(getattr(effect, "open_phase_blocks", ()) or ())
        status: SearchStatus = (
            "certified_local" if open_blocks else getattr(effect, "search_status", "exhaustive")
        )
        return effect, status, max(1, len(effect.candidates)), open_blocks

    transcript = effect.reference_transcript
    phase_part = (getattr(effect, "details", None) or {}).get("phase")
    if transcript is None or phase_part is None:
        return effect, "capped", 0, ()

    somatic_vs = tuple(getattr(effect, "variants", None) or (effect.variant,))
    # Re-partition if a new phase_resolver was supplied
    if phase_resolver is not None:
        phase_part = partition_germline_by_phase(
            effect.variant,
            phase_part.germline,
            phase_resolver=phase_resolver,
            cis_variants=somatic_vs,
        )

    local_phase, open_blocks = partition_local_phase_blocks(somatic_vs, transcript, phase_part)
    local_count = local_phase.hypothesis_count

    if local_count <= max_work:
        # Certified local query: resolve all interacting blocks without enumerating distant ones!
        local_germline = local_phase.germline
        resolved = predict_transcript_model_effect(
            somatic_vs,
            transcript,
            germline_variants=local_germline,
            phase_resolver=phase_resolver,
            max_hypotheses=max(max_work, 16),
            max_phase_hypotheses=max(max_work, 16),
        )
        resolved = finalize_dna_effect(resolved, effect.variant, transcript)
        search_status: SearchStatus = "certified_local" if open_blocks else "exhaustive"
        if open_blocks:
            resolved.open_phase_blocks = open_blocks
        resolved.search_status = search_status
        return resolved, search_status, local_count, open_blocks

    # Even interacting blocks exceed max_work: explore strictly up to max_work hypotheses
    # and report best_so_far without claiming exhaustiveness or certainty!
    blocks = local_phase.blocks
    hyps = []
    for mask in range(min(max_work, 1 << min(len(blocks), 20))):
        cis_vars = list(local_phase.cis)
        for i, (one, other) in enumerate(blocks):
            chosen = one if (mask >> i) & 1 else other
            cis_vars.extend(chosen)
        cis_set = set(cis_vars)
        trans_vars = tuple(v for v in local_phase.germline if v not in cis_set)
        from .germline_phasing import PhaseHypothesis

        hyps.append(
            PhaseHypothesis(
                cis=tuple(cis_vars),
                trans=trans_vars,
                haplotype="A_bounded_%d" % mask,
                phase_state="unknown",
            )
        )

    seq_provider = provider_for_genome(effect.variant.genome, transcript)
    from .transcript_model import predict_transcript_model_effect as _unused  # noqa: F401
    # Evaluate each bounded hypothesis individually so we never blow up or raise HypothesisLimitError
    all_outcomes = []
    for h in hyps:
        sub = predict_transcript_model_effect(
            somatic_vs,
            transcript,
            germline_variants=h.cis,
            homozygous_germline=h.cis,
            sequence_provider=seq_provider,
            max_hypotheses=max(max_work, 16),
        )
        for rc in getattr(sub, "realized_candidates", ()) or ():
            for out in rc.outcomes:
                phase_items = tuple((v, "cis") for v in h.cis) + tuple(
                    (v, "trans") for v in h.trans
                )
                new_hyp = replace(
                    out.hypothesis,
                    phase=phase_items,
                    phase_probability=None,  # truncated search never claims exact probabilities
                    evidence={**dict(out.hypothesis.evidence), "truncated_search": True},
                )
                all_outcomes.append(replace(out, hypothesis=new_hyp))

    if not all_outcomes:
        return effect, "capped", 0, tuple(blocks) + open_blocks

    merged = merge_classified_outcomes(all_outcomes)
    ordered = order_realized_candidates(merged, classification_priority)
    top = ordered[0].effect
    top.candidates = ordered
    top.realized_candidates = ordered
    top.probability = None
    top = finalize_dna_effect(top, effect.variant, transcript)
    residual_open = tuple(blocks) + open_blocks
    top.open_phase_blocks = residual_open
    top.search_status = "best_so_far"
    return top, "best_so_far", len(hyps), residual_open


def query_effect_outcomes(
    effect: "MutationEffect",
    *,
    max_outcomes: int = 3,
    max_work: int = 64,
    equivalence: EquivalenceUnit = "effect",
) -> OutcomeQueryResult:
    """Query bounded ranked outcomes for ``effect`` without exhaustive enumeration of distant blocks.

    Parameters
    ----------
    effect : MutationEffect
        Any Varcode effect, including a capped ``Unresolved(mechanism="hypothesis_limit")``.
    max_outcomes : int, default 3
        Maximum number of distinct ranked outcomes returned.
    max_work : int, default 64
        Maximum number of local phase/splice hypotheses explored when resolving
        a capped effect.
    equivalence : {"effect", "protein", "transcript"}, default "effect"
        Unit of outcome deduplication.

    Returns
    -------
    OutcomeQueryResult
    """
    if isinstance(max_work, bool) or not isinstance(max_work, int) or max_work < 1:
        raise ValueError("max_work must be a positive integer, got %r" % (max_work,))

    resolved, search_status, work_explored, open_blocks = _realize_bounded_local_effect(
        effect, max_work=max_work
    )
    summary = summarize_effect(
        resolved, max_outcomes=max_outcomes, equivalence=equivalence
    )
    if summary.search_status != search_status:
        summary = replace(summary, search_status=search_status)
    return OutcomeQueryResult(
        summary=summary,
        outcomes=summary.outcomes,
        reference=summary.reference,
        invariant=summary.invariant,
        search_status=search_status,
        work_explored=work_explored,
        max_work=max_work,
        open_phase_blocks=open_blocks,
        residual_effect=resolved,
    )


# ---------------------------------------------------------------------------
# Iterative DNA / RNA refinement (with allele-linkage, co-expression, dedup & conflicts)
# ---------------------------------------------------------------------------


def effect_uses_paired_model(effect: "MutationEffect") -> bool:
    """True when ``effect`` carries paired transcript-model outcomes or ``varcode.dna`` candidates."""
    from .effect_candidates import EffectCandidate

    if getattr(effect, "realized_candidates", None):
        return True
    is_structural = getattr(getattr(effect, "variant", None), "is_structural", False)
    for cand in effect.__dict__.get("candidates") or ():
        if isinstance(cand, EffectCandidate) and (
            bool(cand.outcomes) or (not is_structural and cand.source == "varcode.dna")
        ):
            return True
    return False


class _PreservingPhaseResolver:
    """Overlay a newly supplied phase resolver onto prior resolved cis/trans states."""

    def __init__(
        self,
        primary: Any,
        somatic_variants: Sequence[Any],
        prior_states: Mapping[Any, bool],
        prior_phase_source: str | None = None,
    ) -> None:
        self._primary = primary
        self._somatic = tuple(somatic_variants)
        self._prior = dict(prior_states)
        self.phase_source = getattr(primary, "phase_source", None) or prior_phase_source

    def in_cis(self, v1: Any, v2: Any, transcript: Any = None) -> bool | None:
        from .phasing import query_in_cis

        if self._primary is not None:
            answer = query_in_cis(self._primary, v1, v2, transcript=transcript)
            if answer is not None:
                return answer
        if v1 in self._somatic and v2 in self._prior:
            return self._prior[v2]
        if v2 in self._somatic and v1 in self._prior:
            return self._prior[v1]
        return None


def _unique_in_order(*groups: Iterable[Any]) -> tuple[Any, ...]:
    out: list[Any] = []
    for group in groups:
        for item in group:
            if item not in out:
                out.append(item)
    return tuple(out)


def _extract_existing_phase_info(
    effect: "MutationEffect",
) -> tuple[list[Any], dict[Any, bool]]:
    """Collect existing germline partners and unambiguous prior cis/trans states."""
    existing: list[Any] = []
    states_by_variant: dict[Any, set[str]] = {}
    for cand in effect.candidates:
        pairs: list[tuple[Any, str]] = list(getattr(cand, "phase", ()) or ())
        if not pairs:
            for outcome in getattr(cand, "outcomes", ()) or ():
                pairs.extend(getattr(outcome.hypothesis, "phase", ()) or ())
        for pv, st in pairs:
            if pv not in existing:
                existing.append(pv)
            if st in ("cis", "trans"):
                states_by_variant.setdefault(pv, set()).add(st)
    prior_states = {
        pv: (next(iter(sts)) == "cis")
        for pv, sts in states_by_variant.items()
        if len(sts) == 1
    }
    return existing, prior_states


def _molecule_key(record: Mapping[str, Any]) -> tuple[Any, ...] | None:
    """Identity key preventing double-counting of shared molecules/reads."""
    sample = record.get("sample_id") or record.get("sample")
    for key in ("molecule_id", "umi", "read_id", "qname"):
        val = record.get(key)
        if val is not None:
            return (sample, key, str(val))
    return None


def _junctions(evidence: Mapping[str, Any]) -> set[tuple[str, int, int, str]]:
    out: set[tuple[str, int, int, str]] = set()
    for key in ("novel_junctions", "junctions", "observed_junctions"):
        for item in evidence.get(key) or ():
            if isinstance(item, (tuple, list)) and len(item) == 4:
                out.add((str(item[0]), int(item[1]), int(item[2]), str(item[3])))
    return out


def _is_partial_or_completed(
    obs: "EffectCandidate",
    record: Mapping[str, Any],
) -> tuple[bool, bool]:
    model = getattr(obs.effect, "mutant_transcript", None)
    model_ev = (model.evidence or {}) if model is not None else {}
    obs_ev = getattr(obs, "evidence", None) or {}
    partial = any(
        status in ("junction_fragment", "retained_reference_fragment")
        or (isinstance(status, str) and status.startswith("partial"))
        for status in (model_ev.get("sequence_status"), obs_ev.get("sequence_status"))
    )
    completed = (
        "reference_completion" in model_ev
        or "reference_completion" in record
        or obs.source == "varcode_reference_completion"
    )
    return partial, completed


def _outcome_mechanisms(outcome: Any) -> tuple[str, ...]:
    plan = getattr(outcome.hypothesis, "splice_plan", None)
    if plan is not None and plan.choices:
        mechs: list[str] = []
        for _, opt in plan.choices:
            if opt.mechanism not in mechs:
                mechs.append(opt.mechanism)
        if mechs:
            return tuple(mechs)
    return ("normal",)


def _matches_paired_outcome(
    outcome: Any,
    obs: "EffectCandidate",
    transcript: Any,
    observed_junctions: set[tuple[str, int, int, str]],
    partial: bool,
    completed: bool,
) -> bool:
    if completed or outcome.hypothesis.evidence.get("rna_observation"):
        return False
    obs_mt = getattr(obs.effect, "mutant_transcript", None)
    obs_cdna = obs_mt.cdna_sequence if obs_mt is not None else None
    out_cdna = outcome.mutant.cdna_sequence

    # 1. Exact full-length cDNA match (never for partial fragments)
    if not partial and obs_cdna and out_cdna and obs_cdna == out_cdna:
        return True

    # 2. Observed splice junction matches outcome's predicted novel junctions
    #    (valid even for partial short-read junction fragments)
    if observed_junctions:
        from .dna_annotator import novel_junctions_for_signature

        predicted = _junctions(outcome.mutant.evidence)
        if outcome.mutant.junction_signature:
            predicted.update(
                novel_junctions_for_signature(outcome.mutant.junction_signature, transcript)
            )
        if observed_junctions.intersection(predicted):
            return True

    # Never fall back to protein/mechanism match for partial fragments or when full cDNA disagrees
    if partial or (obs_cdna and out_cdna and obs_cdna != out_cdna):
        return False

    # 3. Exact protein sequence + compatible mechanism
    obs_prot = obs.effect.mutant_protein_sequence
    out_prot = outcome.mutant.protein_sequence
    obs_mechs = tuple(getattr(obs, "mechanisms", ()) or ())
    out_mechs = _outcome_mechanisms(outcome)
    if obs_prot is not None and out_prot is not None and obs_prot == out_prot:
        if not obs_mechs or not out_mechs or obs_mechs == out_mechs:
            return True

    # 4. Preserved normal splicing with matching effect description
    if obs_mechs == ("normal",) and out_mechs == ("normal",):
        if obs.effect.short_description == outcome.effect.short_description:
            return True

    return False


def _matches_rna_observation(
    dna_cand: "EffectCandidate",
    obs_cand: "EffectCandidate",
    observed_junctions: set[tuple[str, int, int, str]],
    partial: bool = False,
    completed: bool = False,
) -> bool:
    """True when an RNA observation matches ``dna_cand`` by cDNA, protein, junction, or phase."""
    if completed or (dna_cand.evidence or {}).get("rna_observation"):
        return False
    obs_mt = getattr(obs_cand.effect, "mutant_transcript", None)
    dna_mt = getattr(dna_cand.effect, "mutant_transcript", None)
    obs_cdna = obs_mt.cdna_sequence if obs_mt is not None else None
    dna_cdna = dna_mt.cdna_sequence if dna_mt is not None else None

    # 1. Exact cDNA sequence match
    if not partial and obs_cdna and dna_cdna and obs_cdna == dna_cdna:
        return True

    # 2. Observed junction matches candidate's predicted novel junction
    if observed_junctions:
        predicted = _junctions(dna_cand.evidence)
        if dna_mt is not None:
            predicted.update(_junctions(dna_mt.evidence or {}))
        if observed_junctions.intersection(predicted):
            return True

    if partial or (obs_cdna and dna_cdna and obs_cdna != dna_cdna):
        return False

    # 3. Exact protein sequence + mechanism match (e.g. allele-linked RNA assembly matching p.S159T in cis)
    obs_prot = obs_cand.effect.mutant_protein_sequence
    dna_prot = dna_cand.effect.mutant_protein_sequence
    obs_mechs = tuple(getattr(obs_cand, "mechanisms", ()) or ())
    dna_mechs = tuple(getattr(dna_cand, "mechanisms", ()) or ())
    if obs_prot is not None and dna_prot is not None and obs_prot == dna_prot:
        if not obs_mechs or not dna_mechs or obs_mechs == dna_mechs:
            return True

    # 4. Matching mechanism + effect description (e.g. preserved normal splicing observed in RNA)
    if obs_mechs and obs_mechs == dna_mechs and obs_mechs == ("normal",):
        if obs_cand.effect.short_description == dna_cand.effect.short_description:
            return True

    return False


def _merge_rna_support(
    existing: Sequence[Mapping[str, Any]],
    incoming: Mapping[str, Any],
) -> tuple[tuple[Mapping[str, Any], ...], bool]:
    """Append ``incoming`` unless it duplicates an existing record or shared molecule."""
    inc_mol = _molecule_key(incoming)
    for rec in existing:
        if rec == incoming:
            return tuple(existing), False
        if inc_mol is not None and _molecule_key(rec) == inc_mol:
            return tuple(existing), False
    return tuple(existing) + (incoming,), True


def _record_allele_linked_conflicts_from_candidates(
    candidates: Sequence[Any],
    source: str,
    conflicts: list[dict[str, Any]],
) -> None:
    """Detect contradictory allele-linked cis/trans support across distinct candidates."""
    by_partner: dict[str, set[str]] = {}
    for cand in candidates:
        cand_outcomes = getattr(cand, "outcomes", ()) or ()
        if cand_outcomes:
            linked_outcomes = [
                o for o in cand_outcomes
                if any(
                    is_mutant_allele_linked_record(r)
                    for r in (o.mutant.evidence.get("rna_support") or ())
                )
            ]
            if not linked_outcomes:
                continue
            cand_partner_states: dict[str, set[str]] = {}
            for o in linked_outcomes:
                for pv, st in getattr(o.hypothesis, "phase", ()) or ():
                    if st in ("cis", "trans"):
                        cand_partner_states.setdefault(str(pv), set()).add(st)
            for pstr, sts in cand_partner_states.items():
                if len(sts) == 1:
                    by_partner.setdefault(pstr, set()).update(sts)
        else:
            sup = tuple((getattr(cand, "evidence", None) or {}).get("rna_support") or ())
            if any(is_mutant_allele_linked_record(r) for r in sup):
                cand_partner_states = {}
                for pv, st in getattr(cand, "phase", ()) or ():
                    if st in ("cis", "trans"):
                        cand_partner_states.setdefault(str(pv), set()).add(st)
                for pstr, sts in cand_partner_states.items():
                    if len(sts) == 1:
                        by_partner.setdefault(pstr, set()).update(sts)
    for pstr, sts in by_partner.items():
        if len(sts) > 1:
            conflict_rec: dict[str, Any] = {
                "kind": "conflicting_allele_linked_phase",
                "partner": pstr,
                "states": tuple(sorted(sts)),
                "source": source,
            }
            if conflict_rec not in conflicts:
                conflicts.append(conflict_rec)


def _reconcile_paired_rna_observations(
    effect: "MutationEffect",
    observations: Sequence["EffectCandidate"],
) -> "MutationEffect":
    """Reconcile RNA observations onto paired ``transcript_model`` / ``dna`` outcomes."""
    from .dna_annotator import finalize_dna_effect
    from .effect_candidates import EffectCandidate
    from .effect_hypotheses import (
        ClassifiedOutcome,
        EffectHypothesis,
        RealizedTranscriptProduct,
        merge_classified_outcomes,
        order_realized_candidates,
    )
    from .effects.effect_ordering import classification_priority
    from .mutant_transcript import MutantTranscript
    from .transcript_layout import classify_products
    from .transcript_model import attach_candidate_set, predict_transcript_model_effect

    transcript = effect.reference_transcript
    if transcript is None:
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
        outcomes = [outcome for candidate in dna_cands for outcome in candidate.outcomes]
        was_dna = True
    elif any(
        isinstance(c, EffectCandidate) and c.source == "varcode.dna"
        for c in (effect.__dict__.get("candidates") or ())
    ):
        variant = getattr(effect, "variant", None)
        if variant is None or getattr(variant, "is_structural", False):
            return effect
        base_effect = predict_transcript_model_effect(
            getattr(effect, "variants", (variant,)), transcript
        )
        base_realized = getattr(base_effect, "realized_candidates", None)
        if not base_realized:
            return effect
        outcomes = [outcome for candidate in base_realized for outcome in candidate.outcomes]
        was_dna = True
    else:
        return effect

    if not outcomes:
        return effect

    conflicts: list[dict[str, Any]] = list(getattr(effect, "refinement_conflicts", ()) or ())
    allele_linked_sources: list[str] = []
    changed = False

    for obs in observations:
        model = getattr(obs.effect, "mutant_transcript", None)
        record = rna_observation_record(obs)
        obs_variant = getattr(obs.effect, "variant", None)
        if obs_variant is not None and "variant" not in record:
            record["variant"] = obs_variant
        observed_junctions = _junctions(record)
        if model is not None:
            observed_junctions.update(_junctions(model.evidence or {}))
        if record.get("read_count") == 0 and not observed_junctions:
            if not (model and model.cdna_sequence) and not obs.effect.mutant_protein_sequence:
                continue
        partial, completed = _is_partial_or_completed(obs, record)
        matches = [
            i for i, outcome in enumerate(outcomes)
            if _matches_paired_outcome(
                outcome, obs, transcript, observed_junctions, partial, completed
            )
        ]
        if matches:
            for idx in matches:
                outcome = outcomes[idx]
                existing_support = tuple(outcome.mutant.evidence.get("rna_support") or ())
                merged_support, added = _merge_rna_support(existing_support, record)
                if added:
                    mutant = replace(
                        outcome.mutant,
                        evidence={**outcome.mutant.evidence, "rna_support": merged_support},
                    )
                    outcomes[idx] = replace(outcome, mutant=mutant)
                    changed = True
            if is_mutant_allele_linked_record(record):
                allele_linked_sources.append(obs.source)
            continue

        # Deduplicate unmatched / partial RNA observations
        obs_cdna = model.cdna_sequence if model is not None else None
        inc_mol = _molecule_key(record)
        if any(
            (
                outcome.hypothesis.evidence.get("rna_observation") == record
                and outcome.mutant.cdna_sequence == obs_cdna
            )
            or (
                inc_mol is not None
                and isinstance(outcome.hypothesis.evidence.get("rna_observation"), Mapping)
                and _molecule_key(outcome.hypothesis.evidence["rna_observation"]) == inc_mol
            )
            for outcome in outcomes
        ):
            continue

        if model is None:
            model = MutantTranscript(
                reference_transcript=transcript,
                reference_segments=(),
                annotator_name=obs.source,
            )
        mutant = RealizedTranscriptProduct(
            transcript,
            model.cdna_sequence,
            model.mutant_protein_sequence,
            evidence={
                **(model.evidence or {}),
                "rna_observation": record,
                "unresolved_mechanisms": ("rna_transcript_comparison",),
                "unresolved_reason": (
                    "Supplied RNA model is not mapped to a supported phase/splice comparison"
                ),
            },
        )
        outcomes.append(
            ClassifiedOutcome(
                EffectHypothesis(
                    phase_probability=None,
                    evidence={"phase_state": "unknown", "rna_observation": record},
                    enumeration_index=len(outcomes),
                ),
                obs.effect,
                RealizedTranscriptProduct(transcript, None, None),
                mutant,
            )
        )
        changed = True

    if not changed:
        return effect

    refined = []
    for outcome in outcomes:
        classified = classify_products(
            effect.variant, transcript, outcome.baseline, outcome.mutant
        )
        classified.variants = getattr(
            outcome.effect, "variants", getattr(effect, "variants", (effect.variant,))
        )
        classified.splice_signal = getattr(outcome.effect, "splice_signal", None)
        if outcome.hypothesis.evidence.get("rna_observation"):
            if outcome.effect.mutant_transcript is not None:
                classified.mutant_transcript = outcome.effect.mutant_transcript
        refined.append(replace(outcome, effect=classified))

    merged = merge_classified_outcomes(refined)
    if allele_linked_sources:
        _record_allele_linked_conflicts_from_candidates(
            merged, allele_linked_sources[-1], conflicts
        )
    ordered = order_realized_candidates(merged, classification_priority)
    result = attach_candidate_set(ordered)
    for name in ("germline_unknown", "phase_source", "annotator", "annotator_version", "variants"):
        if name in effect.__dict__:
            setattr(result, name, getattr(effect, name))
    if hasattr(effect, "open_phase_blocks"):
        open_b = tuple(getattr(effect, "open_phase_blocks") or ())
        if open_b:
            setattr(result, "open_phase_blocks", open_b)
    if hasattr(effect, "search_status"):
        setattr(result, "search_status", getattr(effect, "search_status"))
    if conflicts:
        setattr(result, "refinement_conflicts", tuple(conflicts))
    if was_dna:
        result = finalize_dna_effect(result, effect.variant, transcript)
    return result


def _apply_rna_observations(
    effect: "MutationEffect",
    observations: Sequence["EffectCandidate"],
) -> "MutationEffect":
    """Reconcile RNA observations onto ``effect`` preserving co-expression, provenance, and conflicts."""
    from .effect_candidates import EffectCandidate

    if not observations:
        return effect
    if effect_uses_paired_model(effect):
        return _reconcile_paired_rna_observations(effect, observations)

    current_cands = list(effect.candidates)
    if not current_cands:
        current_cands = [
            EffectCandidate(
                effect=effect,
                source="varcode.dna",
                mechanisms=("normal",),
            )
        ]

    conflicts: list[dict[str, Any]] = list(getattr(effect, "refinement_conflicts", ()) or ())
    updated_cands: list[Any] = list(current_cands)
    changed = False

    for obs in observations:
        record = rna_observation_record(obs)
        obs_variant = getattr(obs.effect, "variant", None)
        if obs_variant is not None and "variant" not in record:
            record["variant"] = obs_variant
        observed_junctions = _junctions(record)
        model = getattr(obs.effect, "mutant_transcript", None)
        if model is not None:
            observed_junctions.update(_junctions(model.evidence or {}))
        if record.get("read_count") == 0 and not observed_junctions:
            if not (model and model.cdna_sequence) and not obs.effect.mutant_protein_sequence:
                continue
        partial, completed = _is_partial_or_completed(obs, record)
        matched_indices = [
            i for i, cand in enumerate(updated_cands)
            if _matches_rna_observation(
                cand, obs, observed_junctions, partial=partial, completed=completed
            )
        ]

        if matched_indices:
            for idx in matched_indices:
                cand = updated_cands[idx]
                ev_dict = dict(cand.evidence or {})
                existing_support = tuple(ev_dict.get("rna_support") or ())
                merged_support, added = _merge_rna_support(existing_support, record)
                if added:
                    ev_dict["rna_support"] = merged_support
                    updated_cands[idx] = replace(cand, evidence=ev_dict)
                    changed = True

            if is_mutant_allele_linked_record(record):
                _record_allele_linked_conflicts_from_candidates(
                    updated_cands, obs.source, conflicts
                )
        else:
            ev_dict = {**(getattr(obs, "evidence", None) or {}), "rna_observation": record}
            new_cand = replace(obs, evidence=ev_dict)
            if not any(
                (c.evidence or {}).get("rna_observation") == record for c in updated_cands
            ):
                updated_cands.append(new_cand)
                changed = True

    if not changed:
        return effect

    # Rank candidates: allele-linked rna_support (0) < unphased rna_support (1) <
    # DNA-only (2) < unmatched rna_observation (3), preserving relative order within each tier.
    def _cand_tier(cand: EffectCandidate) -> int:
        ev = cand.evidence or {}
        sup = ev.get("rna_support")
        support_records = (
            [r for r in sup if isinstance(r, Mapping)]
            if isinstance(sup, (tuple, list))
            else []
        )
        if any(is_mutant_allele_linked_record(r) for r in support_records):
            return 0
        if support_records:
            return 1
        if isinstance(ev.get("rna_observation"), Mapping):
            return 3
        return 2

    ranked = tuple(
        cand for _, cand in sorted(enumerate(updated_cands), key=lambda p: (_cand_tier(p[1]), p[0]))
    )

    top_eff = ranked[0].effect
    fresh = object.__new__(type(top_eff))
    fresh.__dict__.update(top_eff.__dict__)
    fresh.candidates = ranked
    if hasattr(effect, "open_phase_blocks"):
        open_b = tuple(getattr(effect, "open_phase_blocks") or ())
        if open_b:
            setattr(fresh, "open_phase_blocks", open_b)
    if hasattr(effect, "search_status"):
        setattr(fresh, "search_status", getattr(effect, "search_status"))
    if conflicts:
        setattr(fresh, "refinement_conflicts", tuple(conflicts))
    for attr in ("variants", "phase_source", "annotator", "annotator_version", "germline_unknown"):
        if attr in effect.__dict__ and attr not in fresh.__dict__:
            setattr(fresh, attr, getattr(effect, attr))
    return fresh


def _collect_phase_resolver_transcript_observations(
    phase_resolver: Any,
    somatic_variants: Sequence[Any],
    transcript: Any,
) -> tuple["EffectCandidate", ...]:
    """Convert ``phase_resolver.mutant_transcript`` outputs into RNA observation candidates."""
    if phase_resolver is None or transcript is None or not hasattr(phase_resolver, "mutant_transcript"):
        return ()
    from .effects.base import Unresolved
    from .rna_evidence import make_rna_outcome

    observations: list[Any] = []
    for member in somatic_variants:
        model = phase_resolver.mutant_transcript(member, transcript)
        if model is not None:
            observed = Unresolved(member, transcript, "rna_transcript_comparison")
            observed.mutant_transcript = model
            observations.append(
                make_rna_outcome(
                    observed,
                    source=model.annotator_name,
                    extra_evidence=model.evidence,
                )
            )
    return tuple(observations)


def _merge_germline_context(
    germline_ctx: Any,
    transcript: Any,
    extra_variants: Sequence[Any],
) -> Any:
    """Return ``germline_ctx`` augmented with any ``extra_variants`` not already indexed."""
    if not extra_variants:
        return germline_ctx
    from .variant_collection import VariantCollection

    in_span = tuple(
        germline_ctx.variants_in_window(transcript.contig, transcript.start, transcript.end)
    )
    missing = tuple(v for v in extra_variants if v not in in_span)
    if not missing:
        return germline_ctx
    base_variants = tuple(getattr(germline_ctx, "variants", ()) or ())
    combined = _unique_in_order(base_variants, missing)
    return replace(germline_ctx, variants=VariantCollection(list(combined)))


def _finalize_phase_refinement(
    re_eval: "MutationEffect",
    current: "MutationEffect",
    transcript: Any,
    *,
    still_open_blocks: tuple[PhaseBlock, ...] | None,
    phase_resolver: Any,
    was_transcript_model: bool,
    copy_germline_unknown: bool = True,
) -> "MutationEffect":
    """Attach preserved provenance, open-block status, and DNA candidate shape to ``re_eval``."""
    from .dna_annotator import finalize_dna_effect
    from .effects.base import Unresolved

    effective_open = (
        tuple(getattr(re_eval, "open_phase_blocks", ()) or ())
        if still_open_blocks is None
        else still_open_blocks
    )
    if effective_open:
        setattr(re_eval, "open_phase_blocks", effective_open)
        setattr(re_eval, "search_status", "certified_local")
    else:
        re_eval.__dict__.pop("open_phase_blocks", None)
        if not (isinstance(re_eval, Unresolved) and re_eval.mechanism == "hypothesis_limit"):
            setattr(re_eval, "search_status", "exhaustive")

    attrs: tuple[str, ...] = ("variants", "annotator", "annotator_version", "refinement_conflicts")
    if copy_germline_unknown:
        attrs = (*attrs, "germline_unknown")
    for attr in attrs:
        if attr in current.__dict__ and attr not in re_eval.__dict__:
            setattr(re_eval, attr, getattr(current, attr))
    phase_src = (
        getattr(phase_resolver, "phase_source", None)
        or getattr(current, "phase_source", None)
    )
    if phase_src is not None:
        setattr(re_eval, "phase_source", phase_src)
    if not was_transcript_model:
        re_eval = finalize_dna_effect(re_eval, current.variant, transcript)
    return re_eval


def refine_effect(
    effect: "MutationEffect",
    *,
    phase_resolver: Any = None,
    rna_resolver: Any = None,
    germline: Any = None,
    max_work: int = 64,
) -> "MutationEffect":
    """Iteratively refine ``effect`` with additional phase, germline, or RNA evidence.

    This is the canonical refinement entry point (also exposed as
    ``effect.refine(...)``). It returns a fresh, serializable
    :class:`~varcode.MutationEffect` without mutating ``effect``:

    * Resolves capped ``Unresolved(mechanism="hypothesis_limit")`` effects locally
      within ``max_work``.
    * Resolves newly phased distant blocks out of ``open_phase_blocks`` when
      ``phase_resolver`` is supplied (e.g. upgrading DNA-local ``certified_local``
      effects with RNA or long-read phasing), preserving prior resolved phase
      and upgrading ``search_status`` to ``"exhaustive"`` once all open blocks
      are resolved.
    * Routes :class:`~varcode.GermlineContext` inputs through
      :func:`~varcode.annotate_transcript_with_context` so WGS germline contexts
      do not pull irrelevant deep-intronic SNPs into hypothesis enumeration.
    * Reconciles RNA observations from ``rna_resolver`` (and any
      ``mutant_transcript`` reported by ``phase_resolver``) across all members
      of a joint cis haplotype, supporting full cDNA, splice junctions,
      allele-linked vs unphased tiers, co-expressed isoforms, molecule
      deduplication, and conflict tracking.
    """
    from .effects.base import Unresolved
    from .germline_phasing import partition_germline_by_phase
    from .transcript_model import (
        annotate_transcript_with_context,
        predict_transcript_model_effect,
    )

    current = effect
    transcript = current.reference_transcript
    was_transcript_model = bool(getattr(current, "realized_candidates", None))

    # 1. If a capped hypothesis_limit effect is being refined, resolve locally first.
    handled_phase = False
    if isinstance(current, Unresolved) and getattr(current, "mechanism", None) == "hypothesis_limit":
        current, _, _, _ = _realize_bounded_local_effect(
            current, phase_resolver=phase_resolver, max_work=max_work
        )
        handled_phase = germline is None

    # 2. Apply newly supplied phase_resolver / germline context (including open_phase_blocks).
    if not handled_phase and (phase_resolver is not None or germline is not None) and transcript is not None:
        somatic_vs = tuple(getattr(current, "variants", None) or (current.variant,))
        open_blocks = tuple(getattr(current, "open_phase_blocks", ()) or ())
        open_variants = _unique_in_order(
            v for block in open_blocks for side in block for v in side
        )
        existing_germline, prior_states = _extract_existing_phase_info(current)
        effective_phase_resolver: Any = (
            _PreservingPhaseResolver(
                phase_resolver,
                somatic_vs,
                prior_states,
                prior_phase_source=getattr(current, "phase_source", None),
            )
            if prior_states
            else phase_resolver
        )
        cap = max(max_work, 16)

        if germline is not None:
            if hasattr(germline, "variants_in_window") and hasattr(germline, "homozygous"):
                ctx = _merge_germline_context(
                    germline, transcript, _unique_in_order(existing_germline, open_variants)
                )
                re_eval = annotate_transcript_with_context(
                    somatic_vs,
                    transcript,
                    ctx,
                    phase_resolver=effective_phase_resolver,
                    max_hypotheses=cap,
                    max_phase_hypotheses=cap,
                )
                if re_eval is not NotImplemented:
                    current = _finalize_phase_refinement(
                        re_eval,
                        current,
                        transcript,
                        still_open_blocks=None,
                        phase_resolver=phase_resolver,
                        was_transcript_model=was_transcript_model,
                        copy_germline_unknown=False,
                    )
            else:
                supplied_germline = _unique_in_order(
                    existing_germline, open_variants, tuple(germline)
                )
                if supplied_germline:
                    phase_part = partition_germline_by_phase(
                        current.variant,
                        supplied_germline,
                        phase_resolver=effective_phase_resolver,
                        cis_variants=somatic_vs,
                    )
                    if phase_part.hypothesis_count <= cap:
                        selected_germline = phase_part.germline
                        still_open: tuple[PhaseBlock, ...] = ()
                    else:
                        local_part, still_open = partition_local_phase_blocks(
                            somatic_vs, transcript, phase_part
                        )
                        selected_germline = local_part.germline
                    re_eval = predict_transcript_model_effect(
                        somatic_vs,
                        transcript,
                        germline_variants=selected_germline,
                        phase_resolver=effective_phase_resolver,
                        max_hypotheses=cap,
                        max_phase_hypotheses=cap,
                    )
                    current = _finalize_phase_refinement(
                        re_eval,
                        current,
                        transcript,
                        still_open_blocks=still_open,
                        phase_resolver=phase_resolver,
                        was_transcript_model=was_transcript_model,
                    )
        else:
            # phase_resolver supplied without new germline context:
            # resolve newly phased blocks out of open_phase_blocks as well as existing local partners.
            resolved_open: tuple[Any, ...] = ()
            still_open_blocks: tuple[PhaseBlock, ...] = open_blocks
            if open_variants:
                open_part = partition_germline_by_phase(
                    current.variant,
                    open_variants,
                    phase_resolver=phase_resolver,
                    cis_variants=somatic_vs,
                )
                resolved_open = tuple(open_part.cis) + tuple(open_part.trans)
                still_open_blocks = tuple(open_part.blocks)

            combined_germline = _unique_in_order(existing_germline, resolved_open)
            if combined_germline:
                re_eval = predict_transcript_model_effect(
                    somatic_vs,
                    transcript,
                    germline_variants=combined_germline,
                    phase_resolver=effective_phase_resolver,
                    max_hypotheses=cap,
                    max_phase_hypotheses=cap,
                )
                current = _finalize_phase_refinement(
                    re_eval,
                    current,
                    transcript,
                    still_open_blocks=still_open_blocks,
                    phase_resolver=phase_resolver,
                    was_transcript_model=was_transcript_model,
                )
            elif still_open_blocks != open_blocks:
                fresh = object.__new__(type(current))
                fresh.__dict__.update(current.__dict__)
                if still_open_blocks:
                    setattr(fresh, "open_phase_blocks", still_open_blocks)
                    setattr(fresh, "search_status", "certified_local")
                else:
                    fresh.__dict__.pop("open_phase_blocks", None)
                    setattr(fresh, "search_status", "exhaustive")
                current = fresh

    # 3. Apply RNA observations from phase_resolver.mutant_transcript and/or rna_resolver.
    all_observations: list[Any] = []
    somatic_members = tuple(getattr(current, "variants", None) or (current.variant,))
    if phase_resolver is not None and transcript is not None:
        all_observations.extend(
            _collect_phase_resolver_transcript_observations(
                phase_resolver, somatic_members, transcript
            )
        )
    if rna_resolver is not None:
        if hasattr(rna_resolver, "observed_outcomes"):
            if transcript is not None:
                for member in somatic_members:
                    all_observations.extend(
                        rna_resolver.observed_outcomes(member, transcript)
                    )
        elif isinstance(rna_resolver, Iterable) and not isinstance(rna_resolver, (str, bytes)):
            all_observations.extend(rna_resolver)
        else:
            raise TypeError(
                "rna_resolver must implement observed_outcomes(variant, transcript) "
                "or be an iterable of EffectCandidate, got %s"
                % type(rna_resolver).__name__
            )
    if all_observations:
        current = _apply_rna_observations(current, all_observations)

    return current


__all__ = [
    "OutcomeQueryResult",
    "PhaseSummary",
    "effect_uses_paired_model",
    "partition_local_phase_blocks",
    "query_effect_outcomes",
    "refine_effect",
    "summarize_phase",
]
