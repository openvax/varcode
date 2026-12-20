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

"""Place a DNA locus on the annotated exon chain of each transcript."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

from pyensembl import Exon

from .circular_origin import TranscriptFrame
from .protocols import TranscriptLike
from .structural_variant import StructuralVariant, affected_span
from .variant import Variant

LocusKind = Literal["span", "insertion", "breakend", "reported_span"]


@dataclass(frozen=True, slots=True)
class ExonContext:
    """Reference annotation for one locus on one transcript.

    Attributes
    ----------
    transcript : TranscriptLike
        Reference transcript. Its contig and strand apply to all coordinates.
    start, end : int
        One-based inclusive genomic bounds of the locus before clipping. For
        an insertion both name the base immediately before the cut in genomic
        order, including on the reverse strand.
    locus_kind : {"span", "insertion", "breakend", "reported_span"}
        A reference span, interbase cut, breakend anchor or the reported
        interval of a complex variant. The last two locate the call without
        asserting a DNA change to any particular reference base.
    overlapping_exons : tuple of Exon
        All intersected exons in transcript order. For an insertion, the exon
        containing the cut, including both blocks if they meet at a circular
        origin. Empty in introns and at exon-intron boundaries.
    upstream_exon, downstream_exon : Exon or None
        Closest exons wholly before and after the locus in transcription
        order. Missing flanks are None.
    exonic_intervals, intronic_intervals : tuple of (int, int)
        Intersections with exons and the gaps between them in transcript
        order. Each pair uses ascending one-based inclusive coordinates.
        Both are empty for an insertion.
    distance_to_nearest_exon : int
        Minimum genomic base distance to an exon (one at the first intronic
        base). For a cut, the number of intervening bases. Zero within an
        exon or exactly at its edge.
    """

    transcript: TranscriptLike
    start: int
    end: int
    locus_kind: LocusKind
    overlapping_exons: tuple[Exon, ...]
    upstream_exon: Exon | None
    downstream_exon: Exon | None
    exonic_intervals: tuple[tuple[int, int], ...]
    intronic_intervals: tuple[tuple[int, int], ...]
    distance_to_nearest_exon: int

    @property
    def flanking_exons(self) -> tuple[Exon, ...]:
        """Available outside exons in transcript order, omitting missing ends."""
        return tuple(e for e in (self.upstream_exon, self.downstream_exon) if e is not None)

    @property
    def is_exonic(self) -> bool:
        """Whether any reference base or the insertion cut falls within an exon."""
        return bool(self.overlapping_exons)

    @property
    def is_intronic(self) -> bool:
        """Whether any reference base or the insertion cut falls inside an intron."""
        return bool(self.intronic_intervals) or (
            self.locus_kind == "insertion" and self.distance_to_nearest_exon > 0)

    @property
    def is_mixed(self) -> bool:
        """Whether the span includes both exonic and intronic bases."""
        return self.is_exonic and self.is_intronic

    @property
    def is_splice_boundary(self) -> bool:
        """Whether the insertion cut lies exactly between an exon and an intron."""
        return self.locus_kind == "insertion" and not (self.is_exonic or self.is_intronic)


def transcript_exon_context(
    transcript: TranscriptLike, start: int, end: int, kind: LocusKind,
) -> ExonContext | None:
    """Intersect the locus with exon blocks and internal gaps in transcript order.

    Parameters
    ----------
    transcript : TranscriptLike
        Annotated transcript on the locus's contig.
    start, end : int
        One-based inclusive genomic bounds or the base before a cut.
    kind : LocusKind
        How to interpret the coordinates, as in ExonContext.

    Returns
    -------
    ExonContext or None
        None for an outside locus, including a cut beyond the terminal base.
    """
    frame = TranscriptFrame(transcript)
    if not frame.exon_intervals:
        raise ValueError(f"Transcript {transcript.id} has no annotated exons")

    # Probe both sides of a cut. A cut between the two parts of a
    # continuous exon at a circular origin is still inside that exon.
    cut = kind == "insertion"
    if cut:
        spans = [(a, b) for a, b in frame.images(start, start + 1)
                 if frame.start <= a and b <= frame.end]
    else:
        spans = [(a, b) for a, b in frame.images(start, end)
                 if a <= frame.end and b >= frame.start]
    if not spans:
        return None
    low = min(a for a, _ in spans)
    high = max(b for _, b in spans)
    hits = []
    exonic = []
    intronic = []
    upstream = downstream = None
    distance = frame.end - frame.start + 1
    previous = None
    for exon, (a, b) in zip(frame.exons, frame.exon_intervals, strict=True):
        if previous is not None:
            gap = (b + 1, previous[0] - 1) if frame.backward else (previous[1] + 1, a - 1)
            for lo, hi in spans:
                first, last = max(lo, gap[0]), min(hi, gap[1])
                if first <= last:
                    pieces = frame.genomic_intervals(first, last)
                    intronic.extend(reversed(pieces) if frame.backward else pieces)
        previous = a, b
        if b < low or a > high:
            # The last preceding and first following exon are the nearest.
            precedes = a > high if frame.backward else b < low
            if precedes:
                upstream = exon
            elif downstream is None:
                downstream = exon
            distance = min(distance, max(low - b, a - high))
            continue
        for lo, hi in spans:
            if b >= lo and a <= hi:
                hits.append(exon)
                distance = 0
                exonic.extend(frame.genomic_intervals(max(lo, a), min(hi, b)))

    if cut:
        if exonic and intronic:
            # The exon touching a splice boundary is a flank. No exon
            # contains this cut, even when the VCF anchor is exonic.
            anchor_is_exonic = exonic[0][0] == frame.genomic(start)
            if anchor_is_exonic != frame.backward:
                upstream = hits.pop()
            else:
                downstream = hits.pop()
        exonic.clear()
        intronic.clear()
    return ExonContext(
        transcript=transcript, start=start, end=end, locus_kind=kind,
        overlapping_exons=tuple(hits), upstream_exon=upstream, downstream_exon=downstream,
        exonic_intervals=tuple(exonic), intronic_intervals=tuple(intronic),
        distance_to_nearest_exon=distance)


def exon_contexts(variant: Variant) -> tuple[ExonContext, ...]:
    """Resolve the annotated loci for Variant.exon_contexts().

    Parameters
    ----------
    variant : Variant
        Small or structural DNA variant on an annotated genome.

    Returns
    -------
    tuple of ExonContext
        Overlapping transcript contexts in locus order, primary first.
    """
    kind: LocusKind = "span"
    start, end = variant.start, variant.end
    if isinstance(variant, StructuralVariant):
        if variant.sv_type == "BND":
            kind, end = "breakend", start
        elif variant.sv_type == "CPX":
            kind = "reported_span"
        elif variant.sv_type == "INS":
            kind, end = "insertion", start
        else:
            start, end = affected_span(variant)
    elif variant.ref == variant.alt:
        return ()
    elif variant.is_insertion:
        kind = "insertion"

    loci = [(variant.contig, start, end)]
    if (isinstance(variant, StructuralVariant) and variant.includes_mate_locus
            and variant.mate_contig is not None and variant.mate_start is not None):
        loci.append((variant.mate_contig, variant.mate_start, variant.mate_start))
    return tuple(
        context
        for contig, low, high in loci
        for tx in variant.transcripts
        if tx.contig == contig
        if (context := transcript_exon_context(tx, low, high, kind)) is not None)
