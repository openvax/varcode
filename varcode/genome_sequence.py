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

"""Reference sequence lookup against a pyensembl ``Genome`` or
:class:`varcode.Genome`.

varcode has two possible sources of reference bases at a genomic
position, and falls back between them in this order:

1. **Chromosome FASTA** (when available) — read via ``.fasta`` on either
   native PyEnsembl genomes or :class:`varcode.Genome`. The wrapper
   inherits native DNA unless an explicit ``fasta=`` overrides it, and
   reads each contig by the FASTA's own spelling (``chr22`` for ``22``).
   Covers every base on every contig the FASTA contains. Missing native
   DNA falls through to cDNA; lookups never download reference DNA.
2. **Transcript cDNA** — fall back to pyensembl's transcript
   sequences via ``transcript.spliced_offset()`` for any transcript
   covering the position. Reverse-complements for ``-`` strand
   transcripts so the result is always on the ``+`` strand. Covers
   every exonic base of every transcript varcode loaded (which is
   always available — pyensembl ships transcript FASTAs by default).
3. *Nothing covers it.* Return ``""`` — the caller decides whether
   empty is an error or just "no shift possible / no candidates /
   etc."

Internal API: feature code calls :func:`reference_base` or
:func:`reference_range`. User-facing API: :class:`varcode.Genome`'s
methods (or its construction-time ``fasta=`` kwarg) and the same
module-level functions for ad-hoc use.

Tracked in openvax/varcode#372 and #488.
"""

from bisect import bisect_right
from collections import OrderedDict
import logging
from typing import Any, Optional
import weakref

from .nucleotides import reverse_complement

logger = logging.getLogger(__name__)

# Bounded identity-keyed caches (keyed by id() + weakref so distinct equal
# Genome instances or monkeypatched methods never collide or leak).
_REFERENCE_RANGE_CACHE_MAXSIZE = 4096
_REFERENCE_RANGE_CACHE: dict[int, tuple[Any, Any, OrderedDict]] = {}
_EXON_OFFSET_TABLE_CACHE: weakref.WeakKeyDictionary[Any, Any] = weakref.WeakKeyDictionary()


def _get_genome_range_cache(genome: Any) -> Optional[OrderedDict]:
    """Return a bounded per-genome-instance cache, or ``None`` if uncacheable."""
    lookup_fn = getattr(genome, "transcripts_at_locus", None)
    genome_id = id(genome)
    entry = _REFERENCE_RANGE_CACHE.get(genome_id)
    if entry is not None:
        ref, cached_lookup, cache = entry
        if ref() is genome and cached_lookup == lookup_fn:
            return cache
    try:
        ref = weakref.ref(genome)
    except TypeError:
        return None
    cache: OrderedDict = OrderedDict()
    _REFERENCE_RANGE_CACHE[genome_id] = (ref, lookup_fn, cache)
    weakref.finalize(genome, _evict_genome_range_cache, genome_id, ref)
    return cache


def _evict_genome_range_cache(genome_id: int, ref: Any) -> None:
    entry = _REFERENCE_RANGE_CACHE.get(genome_id)
    if entry is not None and entry[0] is ref:
        _REFERENCE_RANGE_CACHE.pop(genome_id, None)


def _exon_offset_table(transcript: Any):
    """Return ``(sorted_spans, starts)`` for strictly non-abutting monotonic exons."""
    raw = getattr(transcript, "exon_intervals", None)
    if not raw:
        return None
    strand = getattr(transcript, "strand", None)
    if strand not in ("+", "-"):
        return None
    try:
        cached = _EXON_OFFSET_TABLE_CACHE.get(transcript)
    except TypeError:
        cached = None
    if cached is not None and cached[0] is raw and cached[1] == strand:
        return cached[2]

    spans = []
    cdna_offset = 0
    prev_start = None
    prev_end = None
    table = None
    for interval in raw:
        try:
            lo, hi = interval
        except (TypeError, ValueError):
            return None
        if not isinstance(lo, int) or not isinstance(hi, int) or hi < lo:
            return None
        if prev_start is not None and prev_end is not None:
            if strand == "+":
                if lo <= prev_end + 1:
                    break
            elif hi >= prev_start - 1:
                break
        spans.append((lo, hi, cdna_offset))
        cdna_offset += hi - lo + 1
        prev_start = lo
        prev_end = hi
    else:
        if strand == "-":
            spans.reverse()
        sorted_spans = tuple(spans)
        starts = tuple(span[0] for span in sorted_spans)
        table = (sorted_spans, starts)

    try:
        _EXON_OFFSET_TABLE_CACHE[transcript] = (raw, strand, table)
    except TypeError:
        pass
    return table


# --------------------------------------------------------------------
# Public lookup helpers
# --------------------------------------------------------------------


def reference_base(genome: Any, contig: str, position: int) -> str:
    """Return the ``+`` strand reference base at ``(contig, position)``.

    1-based inclusive coordinates matching pyensembl. Returns ``""``
    when no source covers this position.

    Works on any genome shape — :class:`varcode.Genome` (chromosome
    FASTA available via ``.fasta``), bare ``pyensembl.Genome``
    (optional native FASTA plus transcript cDNA), or anything duck-typed for
    ``transcripts_at_locus``.

    See module docstring for the full fallback order.
    """
    fasta = getattr(genome, "fasta", None)
    if fasta is not None:
        from_fasta = fasta_range(fasta, _fasta_contig(genome, contig), position, position)
        if from_fasta:
            return from_fasta
    return _base_from_genome_transcripts(genome, contig, position)


def reference_range(genome: Any, contig: str, start: int, end: int) -> str:
    """Return the ``+`` strand reference sequence over ``[start, end]``.

    1-based inclusive coordinates. Returns ``""`` if **any** position
    in the range is not covered by the chosen source — the lookup is
    all-or-nothing, so callers see a partial range only when they ask
    for one explicitly. (For best-effort partial answers, iterate
    :func:`reference_base`.)

    Transcript-cDNA path first tries a single-transcript range lookup
    (cheap: one locus query, one slice). If no single transcript spans
    the range, assemble slices from their combined exon coverage.
    Adapters without exon intervals retain per-position scanning.

    Complexity:

    * Chromosome FASTA hit: one slice. O(end - start).
    * Single-transcript span: one locus query, one slice. O(1) in
      transcript lookups.
    * Multi-transcript span: one locus query, then at most one slice per
      overlapping exon. An exon-interval union rejects uncovered ranges
      without mapping every base through every transcript.
    * Per-position fallback for adapters without usable exon intervals:
      the transcripts overlapping the range are fetched once, so a range
      read costs one locus query whichever path serves it.

    See module docstring for the full fallback order.
    """
    if end < start:
        raise ValueError(
            "reference_range: end=%d < start=%d on %r"
            % (end, start, contig))

    fasta = getattr(genome, "fasta", None)
    if fasta is not None:
        from_fasta = fasta_range(fasta, _fasta_contig(genome, contig), start, end)
        if from_fasta and len(from_fasta) == end - start + 1:
            return from_fasta

    cache = _get_genome_range_cache(genome)
    cache_key = (contig, start, end)
    if cache is not None and cache_key in cache:
        cache.move_to_end(cache_key)
        return cache[cache_key]

    # One locus query serves both the single-transcript span and the
    # per-position fallback: a transcript covering any position inside
    # the range necessarily overlaps the range itself.
    transcripts = _transcripts_at(genome, contig, start, end)
    span = _range_from_transcripts(transcripts, start, end)
    if span is None:
        span = _range_from_exon_slices(transcripts, contig, start, end)
    if span is None:
        bases = []
        for pos in range(start, end + 1):
            base = _base_from_transcripts(transcripts, contig, pos)
            if not base:
                span = ""
                break
            bases.append(base)
        else:
            span = "".join(bases)

    if cache is not None:
        cache[cache_key] = span
        if len(cache) > _REFERENCE_RANGE_CACHE_MAXSIZE:
            cache.popitem(last=False)
    return span


def _range_from_exon_slices(transcripts, contig, start, end):
    """Assemble genomic bases from exon slices, retaining transcript order.

    ``None`` requests the per-position fallback for adapters without usable
    intervals or with partially readable exons. ``""`` means uncovered.
    """
    try:
        by_transcript = [
            (t, [(max(start, lo), min(end, hi))
                 for lo, hi in t.exon_intervals if lo <= end and hi >= start])
            for t in transcripts]
        intervals = sorted(pair for _, exons in by_transcript for pair in exons)
    except (AttributeError, KeyError, TypeError, ValueError):
        return None
    covered_end = start - 1
    for lo, hi in intervals:
        if lo > covered_end + 1:
            return ""
        covered_end = max(covered_end, hi)
        if covered_end >= end:
            break
    if covered_end < end:
        return ""

    bases = [""] * (end - start + 1)
    disagreements = set()
    for transcript, exons in by_transcript:
        if not exons or transcript.sequence is None:
            continue
        for lo, hi in exons:
            span = plus_strand_slice(transcript, lo, hi)
            if not span:
                # A short sequence can still supply part of an exon. Let
                # the original base reader determine exactly which part.
                return None
            for offset, base in enumerate(span, lo - start):
                answer = bases[offset]
                if not answer:
                    bases[offset] = base
                elif base != answer and offset not in disagreements:
                    logger.debug(
                        "transcripts overlapping %s:%d disagree on the + strand "
                        "base (%r vs %r); using the first answer",
                        contig, start + offset, answer, base)
                    disagreements.add(offset)
    return "".join(bases) if all(bases) else ""


# --------------------------------------------------------------------
# Source readers (also consumed by varcode.Genome construction)
# --------------------------------------------------------------------


def _fasta_contig(genome: Any, contig: str) -> str:
    """``contig`` as ``genome``'s FASTA names it. :class:`varcode.Genome`
    resolves spellings such as ``chr22`` for ``22`` (#721); a bare PyEnsembl
    genome's own DNA uses its annotation's names."""
    spelling = getattr(genome, "_fasta_contig", None)
    return contig if spelling is None else spelling(contig)


def fasta_range(fasta: Any, contig: str, start: int, end: int) -> str:
    """Read an uppercase 1-based inclusive sequence range from ``fasta``.

    Parameters
    ----------
    fasta : Any
        pyfaidx-style ``fasta[contig][start:end]`` reader.
    contig : str
        Contig name in ``fasta``'s own vocabulary.
    start, end : int
        1-based inclusive coordinates.

    Returns
    -------
    str
        Uppercase sequence, or ``""`` for missing contigs, out-of-range slices,
        or adapter errors.
    """
    try:
        slicer = fasta[contig]
    except Exception:
        # Defensive: pyfaidx raises KeyError for missing contigs but
        # custom adapters may raise other types. Treat any failure
        # to resolve the contig as "not covered."
        return ""
    try:
        span = slicer[start - 1:end]   # 1-based inclusive -> 0-based half-open
    except Exception:
        return ""
    raw = getattr(span, "seq", None)
    if raw is None:
        raw = span if isinstance(span, str) else str(span)
    return raw.upper()


def _transcripts_at(genome: Any, contig: str, start: int, end: int) -> list:
    """Transcripts overlapping ``[start, end]``, or ``[]`` when the
    genome can't answer (missing contig, no locus index, ...)."""
    try:
        return list(genome.transcripts_at_locus(contig, start, end))
    except Exception:
        return []


def _base_from_genome_transcripts(
        genome: Any, contig: str, position: int) -> str:
    """Walk the genome's transcripts at ``position`` and return the
    first ``+`` strand base any of them yields."""
    return _base_from_transcripts(
        _transcripts_at(genome, contig, position, position),
        contig, position)


def _base_from_transcripts(
        transcripts: Any, contig: str, position: int) -> str:
    """The first ``+`` strand base at ``position`` that any of
    ``transcripts`` yields.

    Returns ``""`` when none of them covers ``position``. When
    multiple transcripts cover the same position they should agree
    on the ``+`` strand base; a disagreement implies annotation skew,
    an alt-locus position, or a pyensembl bug. We silently take the
    first answer and log the disagreement at debug level — the case
    is rare and not actionable for most users; debug logging keeps
    the diagnostic available without flooding warnings or carrying
    module-level dedup state.
    """
    answer = ""
    for t in transcripts:
        base = read_transcript_base(t, position)
        if not base:
            continue
        if answer and base != answer:
            logger.debug(
                "transcripts overlapping %s:%d disagree on the + strand "
                "base (%r vs %r); using the first answer",
                contig, position, answer, base)
            break
        if not answer:
            answer = base
    return answer


def plus_strand_slice(transcript: Any, start: int, end: int) -> str:
    """Return ``+`` strand bases over 1-based inclusive ``[start, end]`` from ``transcript``.

    Parameters
    ----------
    transcript : Transcript-like
        Transcript exposing ``spliced_offset``, ``sequence``, and ``strand``.
    start, end : int
        1-based inclusive genomic positions.

    Returns
    -------
    str
        Uppercase ``+`` strand sequence (reverse-complemented from cDNA on the
        ``-`` strand), or ``""`` when ``[start, end]`` is not contiguously
        covered by one exon of ``transcript``.
    """
    if end < start:
        return ""
    table = _exon_offset_table(transcript)
    if table is not None:
        sorted_spans, starts = table
        idx = bisect_right(starts, start) - 1
        if idx < 0:
            return ""
        ex_start, ex_end, cdna_offset = sorted_spans[idx]
        if end > ex_end:
            return ""
        strand = transcript.strand
        if strand == "+":
            lo = cdna_offset + (start - ex_start)
            hi = cdna_offset + (end - ex_start)
        else:
            lo = cdna_offset + (ex_end - end)
            hi = cdna_offset + (ex_end - start)
    else:
        try:
            start_offset = transcript.spliced_offset(start)
            end_offset = transcript.spliced_offset(end)
        except (ValueError, KeyError):
            return ""
        lo, hi = sorted((start_offset, end_offset))
        if hi - lo != end - start:
            return ""
    seq = transcript.sequence
    if seq is None:
        return ""
    if hi >= len(seq):
        return ""
    slice_seq = seq[lo:hi + 1].upper()
    if len(slice_seq) != end - start + 1:
        return ""
    if transcript.strand == "-":
        slice_seq = reverse_complement(slice_seq)
    return slice_seq


def read_transcript_base(transcript: Any, position: int) -> str:
    """Return the ``+`` strand base at 1-based ``position`` from ``transcript``.

    Parameters
    ----------
    transcript : Transcript-like
        Transcript exposing ``spliced_offset``, ``sequence``, and ``strand``.
    position : int
        1-based genomic position.

    Returns
    -------
    str
        Single uppercase base, or ``""`` if not covered.
    """
    return plus_strand_slice(transcript, position, position)


def _range_from_transcripts(
        transcripts: Any, start: int, end: int) -> Optional[str]:
    """The ``+`` strand sequence over ``[start, end]`` from the first
    of ``transcripts`` that fully covers it, or ``None``."""
    for t in transcripts:
        span = plus_strand_slice(t, start, end)
        if span:
            return span
    return None
