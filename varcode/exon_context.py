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
from .sequence_equivalence import LocalEdit, allele_junctions, local_edit
from .structural_variant import Breakend, StructuralVariant, affected_span
from .sv_allele_parser import breakend_local_side
from .variant import Variant

LocusKind = Literal["span", "insertion", "breakend", "reported_span"]


@dataclass(frozen=True, slots=True)
class ExonBoundary:
    """One possible edge of a retained reference exon.

    Attributes
    ----------
    exon : Exon
        Annotated exon, including any part intersected by the locus.
    exon_number : int
        One-based ordinal from the transcript's 5′ end.
    position : int
        One-based genomic base nearest the locus on this retained piece.
        May lie inside a split exon.
    keeps : {"left", "right"}
        Genomic side of the exon retained through this base, inclusive.
        On a reverse transcript, the upstream piece keeps the right side.
    """

    exon: Exon
    exon_number: int
    position: int
    keeps: Literal["left", "right"]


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
    upstream_boundaries, downstream_boundaries : tuple of ExonBoundary
        Candidate 5′ and 3′ pieces, each nearest first. Includes partial
        exons. Empty on a missing or discarded side. Unknown breakend
        orientation allows either side. Candidates imply no connection
        between the two lists and no evidence of expression.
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
    upstream_boundaries: tuple[ExonBoundary, ...] = ()
    downstream_boundaries: tuple[ExonBoundary, ...] = ()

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


@dataclass(frozen=True, slots=True)
class ExonLocus:
    """One genomic query and the inclusive limits of its candidate host pieces."""

    contig: str
    start: int
    end: int
    kind: LocusKind
    left_end: int | None
    right_start: int | None
    partner: Breakend | None = None


def exon_loci(variant: Variant, edit: LocalEdit | None = None) -> tuple[ExonLocus, ...]:
    """Resolve genomic limits once per allele, before visiting its transcripts."""
    if edit is None:
        edit = local_edit(variant)
    contig, start = variant.contig, variant.start
    if edit is not None:
        cut = edit.start0 == edit.end0
        return (ExonLocus(contig, edit.start0 if cut else edit.start0 + 1, edit.end0,
                          "insertion" if cut else "span", edit.start0, edit.end0 + 1),)
    if not isinstance(variant, StructuralVariant):
        return ()
    if variant.sv_type == "BND":
        junctions = allele_junctions(variant)
        if junctions:
            near, far = junctions[0].first, junctions[0].second
        elif variant.junctions:
            # Imprecise positions still carry orientation at the reported sites.
            near, far = variant.junctions[0]
        else:
            near = Breakend(contig, start, breakend_local_side(variant.symbolic_alt))
            far = None
        ends = [(near, far)]
        if far is not None and variant.includes_mate_locus:
            ends.append((far, near))
        return tuple(
            ExonLocus(here.contig, here.position, here.position, "breakend",
                      None if here.keeps == "right" else here.position,
                      None if here.keeps == "left" else here.position, partner)
            for here, partner in ends)
    if variant.sv_type == "INS":
        return (ExonLocus(contig, start, start, "insertion", start, start + 1),)
    if variant.sv_type == "CPX":
        return (ExonLocus(contig, start, variant.end, "reported_span", start - 1, variant.end + 1),)
    start, end = affected_span(variant)
    # A tandem junction exits the first copy and re-enters the second.
    # Copy number alone does not specify where an extra copy was placed.
    if variant.sv_type == "DUP" and (
            variant.symbolic_alt.upper() == "<DUP:TANDEM>" or variant.source_variants):
        return (ExonLocus(contig, start, end, "span", end, start),)
    return (ExonLocus(contig, start, end, "span", start - 1, end + 1),)


def transcript_exon_context(frame: TranscriptFrame, locus: ExonLocus) -> ExonContext | None:
    """Intersect the locus with exon blocks and internal gaps in transcript order.

    Parameters
    ----------
    frame : TranscriptFrame
        Annotated transcript in strand order.
    locus : ExonLocus
        One-based inclusive genomic bounds and limits for retained bases.

    Returns
    -------
    ExonContext or None
        None for an outside locus, including a cut beyond the terminal base.
    """
    transcript = frame.transcript
    if frame.contig != locus.contig:
        return None
    start, end, kind = locus.start, locus.end, locus.kind
    if not frame.exon_intervals:
        raise ValueError(f"Transcript {transcript.id} has no annotated exons")

    # Probe both sides of a cut. A cut between the two parts of a
    # continuous exon at a circular origin is still inside that exon.
    cut = kind == "insertion"
    probe_end = start + 1 if cut else end
    images = frame.images(start, probe_end)
    if cut:
        spans = [(a, b) for a, b in images if frame.start <= a and b <= frame.end]
    else:
        spans = [(a, b) for a, b in images if a <= frame.end and b >= frame.start]
    if not spans:
        return None
    low = min(a for a, _ in spans)
    high = max(b for _, b in spans)
    # Shift the limits along with their respective endpoints at a circular origin.
    left_end = None if locus.left_end is None else low + (locus.left_end - start)
    right_start = None if locus.right_start is None else high + (locus.right_start - probe_end)
    before: list[ExonBoundary] = []
    after: list[ExonBoundary] = []
    left, right = (after, before) if frame.backward else (before, after)
    hits = []
    exonic = []
    intronic = []
    upstream = downstream = None
    distance = frame.end - frame.start + 1
    previous = None
    blocks = zip(frame.exons, frame.exon_intervals, strict=True)
    for number, (exon, (a, b)) in enumerate(blocks, 1):
        if left_end is not None and a <= left_end:
            left.append(ExonBoundary(exon, number, frame.genomic(min(b, left_end)), "left"))
        if right_start is not None and b >= right_start:
            right.append(ExonBoundary(exon, number, frame.genomic(max(a, right_start)), "right"))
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
        distance_to_nearest_exon=distance,
        upstream_boundaries=tuple(reversed(before)), downstream_boundaries=tuple(after))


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
    return tuple(
        context
        for locus in exon_loci(variant)
        for tx in variant.transcripts
        if tx.contig == locus.contig
        if (context := transcript_exon_context(TranscriptFrame(tx), locus)) is not None)
