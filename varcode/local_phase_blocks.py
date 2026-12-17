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

"""Local vs. distant germline phase block partitioning around somatic edits."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING, Any, Tuple

from .germline import detect_germline_overlap

if TYPE_CHECKING:
    from .germline_phasing import PhasePartition

PhaseBlock = Tuple[Tuple[Any, ...], Tuple[Any, ...]]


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
    """Map ``variant`` onto overlapping exon cDNA intervals, even across terminal edges."""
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
    """Classify splice-site contact for ``variant`` on ``transcript``."""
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
    alt_tx = (
        reverse_complement(alt).upper()
        if getattr(transcript, "on_backward_strand", False)
        else alt.upper()
    )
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
    """Conservative check whether ``germline_variant`` can alter the local somatic effect."""
    from .circular_origin import TranscriptFrame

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
    somatic_touched_introns: set[int] = (
        set(disrupted_introns.keys()) if disrupted_introns else set()
    )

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

    if g_canon_splice:
        if local_aa_flank == 0:
            return True
        if any(idx in somatic_touched_introns for idx in g_splice_introns):
            return True
        if g_spans:
            if min_somatic_cdna is None or min(lo for lo, _ in g_spans) <= min_somatic_cdna + local_nt_flank:
                return True
        else:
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
        if disrupted_introns:
            cryptic_pad = cryptic_scan_flank + 6
            for idx, (in_s, in_e) in disrupted_introns.items():
                if not any(_intervals_overlap(im_s, im_e, in_s, in_e) for im_s, im_e in g_images):
                    continue
                if any(
                    _intervals_overlap(im_s, im_e, in_s, min(in_e, in_s + cryptic_pad))
                    or _intervals_overlap(im_s, im_e, max(in_s, in_e - cryptic_pad), in_e)
                    for im_s, im_e in g_images
                ):
                    return True
                if intron_retention_bounds is None or idx not in intron_retention_bounds:
                    return True
                ret_bound = intron_retention_bounds[idx]
                if ret_bound is None:
                    return True
                if any(_intervals_overlap(im_s, im_e, ret_bound[0], ret_bound[1]) for im_s, im_e in g_images):
                    return True
        return False

    g_lo = min(lo for lo, _ in g_spans)
    g_hi = max(hi for _, hi in g_spans)

    if g_5p or g_3p or not g_single_exon:
        return True
    if local_aa_flank == 0 and (len(g_ref) != 1 or len(g_alt) != 1):
        return True
    if g_delta % 3 != 0 and (min_somatic_cdna is None or g_lo <= min_somatic_cdna):
        return True
    if len(g_ref) != len(g_alt) and min_somatic_cdna is not None and g_lo <= min_somatic_cdna + local_nt_flank:
        return True

    if g_lo < cds_start + 3 and g_hi >= cds_start:
        return True
    if g_lo <= cds_end and g_hi >= cds_stop_start:
        return True

    for sv in somatic_variants:
        s_start, s_end = _variant_genomic_span(sv)
        if _intervals_overlap(g_start, g_end, s_start - 3, s_end + 3):
            return True
    if any(
        _intervals_overlap(g_lo, g_hi, a_lo - local_nt_flank, a_hi + local_nt_flank)
        for a_lo, a_hi in anchor_spans
    ):
        return True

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
        if not effective_reads_past_stop:
            return False
        if frameshift_stop_cdna_offset is not None:
            return g_lo <= frameshift_stop_cdna_offset
        return True

    if g_hi < cds_start:
        return somatic_crosses_5p

    g_cds_lo = max(0, g_lo - cds_start)
    g_cds_hi = min(cds_len - 1, g_hi - cds_start)
    g_codon_lo = g_cds_lo // 3
    g_codon_hi = g_cds_hi // 3
    if any(c in somatic_codons for c in range(g_codon_lo, g_codon_hi + 1)):
        return True

    if min_somatic_codon is not None and g_codon_hi < min_somatic_codon:
        if g_lo == g_hi and _snv_creates_stop(germline_variant, transcript, cds_start, g_cds_lo):
            return True

    return False


def partition_local_phase_blocks(
    somatic_variants: Sequence[Any],
    transcript: Any,
    phase: PhasePartition,
    *,
    local_aa_flank: int = 0,
    disrupted_introns: Mapping[int, tuple[int, int]] | None = None,
    intron_retention_bounds: Mapping[int, tuple[int, int] | None] | None = None,
    cryptic_scan_flank: int = 50,
    frameshift_stop_cdna_offset: int | None = None,
    reads_past_stop: bool | None = None,
) -> tuple[PhasePartition, tuple[PhaseBlock, ...]]:
    """Split ``phase.blocks`` into a locally interacting partition and distant open blocks."""
    from .germline_phasing import PhasePartition as _PhasePartition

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

    interacting_phase = _PhasePartition(
        germline=interacting_germline,
        cis=interacting_cis,
        trans=interacting_trans,
        linked=interacting_linked,
        implicit=phase.implicit,
        cis_copies=interacting_copies,
    )
    return interacting_phase, tuple(open_blocks)


__all__ = ["PhaseBlock", "partition_local_phase_blocks"]
