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

"""Coordinate-aware genomic layouts for realized transcript products.

The existing :class:`~varcode.mutant_transcript.TranscriptEdit` model uses
reference-cDNA offsets.  That is a good compact representation for ordinary
point variants, but it cannot express an exon duplicated twice, an inverted
segment, or a cross-contig adjacency without losing where each base came
from.  This module keeps the rearranged molecule as a short list of lazy
reference intervals.  Sequence is fetched only when a consumer materializes
the layout, so a transcript spanning a very large intron does not allocate
one Python object per genomic base.

Coordinates are one-based and inclusive.  Segment order is molecule order;
``strand`` says how the corresponding reference interval is traversed.

A layout of a transcript joined across a circular origin is written in the
transcript's frame (:mod:`varcode.circular_origin`): coordinates past the
contig's length continue from base 1. ``circular_contigs`` gives each such
contig's length, so genomic positions are located through their images in
the frame.
"""

from bisect import bisect_right
from dataclasses import dataclass, field
from typing import Callable, Mapping, Optional, Tuple

from .circular_origin import TranscriptFrame
from .nucleotides import reverse_complement


class UnsupportedLayoutEdit(ValueError):
    """A layout operation this implementation cannot realize."""


class SequenceUnavailable(ValueError):
    """Raised when a lazy reference segment is materialized without FASTA."""


class NonlocalStructuralEdit(UnsupportedLayoutEdit):
    """An overlapping DUP/INV needs junctions beyond this finite layout."""


@dataclass(frozen=True)
class LayoutSegment:
    """One contiguous piece of a rearranged genomic molecule.

    Reference-derived segments carry ``contig``, ``start`` and ``end``.
    Inserted sequence has all three set to ``None``.  When ``sequence`` is
    present it is already in molecule order; otherwise it is fetched lazily
    and reverse-complemented when ``strand == "-"``.
    """

    contig: Optional[str]
    start: Optional[int]
    end: Optional[int]
    strand: str = "+"
    sequence: Optional[str] = None
    origin_kind: str = "reference"
    source_variant: Optional[object] = field(
        default=None, compare=False, repr=False)
    _length: int = field(init=False, compare=False, repr=False)

    def __post_init__(self):
        has_coordinates = self.contig is not None
        if has_coordinates != (self.start is not None and self.end is not None):
            raise ValueError(
                "contig, start and end must be all set or all None")
        if self.strand not in ("+", "-"):
            raise ValueError("strand must be '+' or '-', got %r" % self.strand)
        if has_coordinates:
            assert self.start is not None and self.end is not None
            if self.start < 1 or self.end < self.start:
                raise ValueError(
                    "invalid one-based interval %r:%r-%r" % (
                        self.contig, self.start, self.end))
            seg_len = self.end - self.start + 1
            if self.sequence is not None and len(self.sequence) != seg_len:
                raise ValueError(
                    "segment sequence has length %d, expected %d" % (
                        len(self.sequence), seg_len))
        elif not self.sequence:
            raise ValueError("inserted segments require non-empty sequence")
        else:
            seg_len = len(self.sequence)
        object.__setattr__(self, "_length", seg_len)

    @property
    def length(self) -> int:
        return self._length

    def genomic_position(self, offset):
        """Reference position of a base offset, or ``None`` if inserted."""
        if offset < 0 or offset >= self._length:
            raise IndexError(offset)
        if self.start is None or self.end is None:
            return None
        if self.strand == "+":
            return self.start + offset
        return self.end - offset

    def slice(self, start, end):
        """Return the half-open molecule-order slice ``[start:end]``."""
        if start < 0 or end < start or end > self._length:
            raise IndexError((start, end))
        if start == end:
            return None
        sequence = self.sequence[start:end] if self.sequence is not None else None
        if self.start is None:
            return LayoutSegment(
                contig=None,
                start=None,
                end=None,
                strand=self.strand,
                sequence=sequence,
                origin_kind=self.origin_kind,
                source_variant=self.source_variant)
        first = self.genomic_position(start)
        last = self.genomic_position(end - 1)
        return LayoutSegment(
            contig=self.contig,
            start=min(first, last),
            end=max(first, last),
            strand=self.strand,
            sequence=sequence,
            origin_kind=self.origin_kind,
            source_variant=self.source_variant)

    def reversed(self):
        """Return this segment traversed in the opposite direction."""
        sequence = (
            reverse_complement(self.sequence)
            if self.sequence is not None else None)
        return LayoutSegment(
            contig=self.contig,
            start=self.start,
            end=self.end,
            strand="-" if self.strand == "+" else "+",
            sequence=sequence,
            origin_kind=self.origin_kind,
            source_variant=self.source_variant)

    def materialize(self, sequence_provider=None):
        """Return bases in molecule order."""
        if self.sequence is not None:
            return self.sequence
        if sequence_provider is None:
            raise SequenceUnavailable(
                "No genomic sequence provider for %s:%d-%d" % (
                    self.contig, self.start, self.end))
        sequence = sequence_provider(
            self.contig, self.start, self.end).upper()
        if len(sequence) != self.length:
            raise ValueError(
                "Sequence provider returned %d bases for %s:%d-%d; "
                "expected %d" % (
                    len(sequence), self.contig, self.start, self.end,
                    self.length))
        return reverse_complement(sequence) if self.strand == "-" else sequence

    def base(self, offset, sequence_provider=None):
        """Return one base without materializing a large lazy segment."""
        if offset < 0 or offset >= self.length:
            raise IndexError(offset)
        if self.sequence is not None:
            return self.sequence[offset]
        if sequence_provider is None:
            raise SequenceUnavailable(
                "No genomic sequence provider for %s:%d" % (
                    self.contig, self.genomic_position(offset)))
        position = self.genomic_position(offset)
        base = sequence_provider(self.contig, position, position).upper()
        if len(base) != 1:
            raise ValueError(
                "Sequence provider returned %d bases for %s:%d; expected 1"
                % (len(base), self.contig, position))
        return reverse_complement(base) if self.strand == "-" else base


def _coalesce(segments):
    """Merge adjacent compatible lazy reference segments."""
    result = []
    for segment in segments:
        if segment is None or segment._length == 0:
            continue
        if result:
            previous = result[-1]
            same_metadata = (
                previous.contig == segment.contig
                and previous.strand == segment.strand
                and previous.origin_kind == segment.origin_kind
                and previous.source_variant is segment.source_variant
                and previous.sequence is None
                and segment.sequence is None)
            contiguous = False
            if same_metadata:
                contiguous = (
                    previous.end + 1 == segment.start
                    if segment.strand == "+"
                    else segment.end + 1 == previous.start)
            if same_metadata and contiguous:
                result[-1] = LayoutSegment(
                    contig=previous.contig,
                    start=min(previous.start, segment.start),
                    end=max(previous.end, segment.end),
                    strand=previous.strand,
                    origin_kind=previous.origin_kind,
                    source_variant=previous.source_variant)
                continue
        result.append(segment)
    return tuple(result)


@dataclass(frozen=True)
class GenomicLayout:
    """A rearranged molecule represented by ordered interval segments."""

    segments: Tuple[LayoutSegment, ...]
    sequence_provider: Optional[Callable] = field(
        default=None, compare=False, repr=False)
    circular_contigs: Mapping[str, int] = field(
        default_factory=dict, compare=False, repr=False)
    _offsets: Tuple[int, ...] = field(init=False, compare=False, repr=False)
    _length: int = field(init=False, compare=False, repr=False)

    def __post_init__(self):
        coalesced = _coalesce(tuple(self.segments))
        object.__setattr__(self, "segments", coalesced)
        offsets = [0]
        total = 0
        for segment in coalesced:
            total += segment._length
            offsets.append(total)
        object.__setattr__(self, "_offsets", tuple(offsets))
        object.__setattr__(self, "_length", total)

    def _derive(self, segments):
        """A layout of ``segments`` sharing this layout's sequence and frame."""
        return GenomicLayout(
            segments, self.sequence_provider, self.circular_contigs)

    @classmethod
    def from_interval(
            cls, contig, start, end, strand="+", sequence_provider=None):
        """Create a lazy reference layout for one genomic interval."""
        return cls(
            segments=(LayoutSegment(contig, start, end, strand=strand),),
            sequence_provider=sequence_provider)

    @classmethod
    def from_transcript(
            cls, transcript, flank=50, sequence_provider=None):
        """Create a transcript-oriented layout around ``transcript``.

        A transcript joined across a circular origin is laid out in its
        frame, as one interval through the origin. Its flanks share the
        stretch between the transcript's ends and never wrap onto it.
        """
        strand = "-" if transcript.on_backward_strand else "+"
        frame = TranscriptFrame(transcript)
        length = frame.contig_length
        if length is None:
            start = max(1, transcript.start - flank)
            end = transcript.end + flank
            return cls.from_interval(
                transcript.contig, start, end, strand, sequence_provider)
        between = max(0, length - (frame.end - frame.start + 1))
        lower = min(flank, between - min(flank, between // 2))
        upper = min(flank, between - lower)
        return cls(
            segments=(LayoutSegment(
                transcript.contig, frame.start - lower, frame.end + upper,
                strand=strand),),
            sequence_provider=_provider_in_frame(sequence_provider, frame),
            circular_contigs={transcript.contig: length})

    @property
    def length(self) -> int:
        return self._length

    def materialize(self):
        """Render the complete molecule in layout order."""
        return "".join(
            segment.materialize(self.sequence_provider)
            for segment in self.segments)

    def origins(self):
        """Return ``(contig, position, origin_kind)`` for every base.

        This intentionally expands only on request.  Core layout editing and
        exon projection operate on intervals and remain proportional to the
        number of segments rather than the genomic span.
        """
        origins = []
        for segment in self.segments:
            if segment.start is None or segment.end is None:
                origins.extend([(None, None, segment.origin_kind)] * segment.length)
            else:
                positions = (range(segment.start, segment.end + 1)
                             if segment.strand == "+" else
                             range(segment.end, segment.start - 1, -1))
                origins.extend((segment.contig, position, segment.origin_kind)
                               for position in positions)
        return tuple(origins)

    def base(self, offset):
        """Return ``(base, contig, position, origin_kind)`` at an offset."""
        if offset < 0 or offset >= self._length:
            raise IndexError(offset)
        segments = self.segments
        if len(segments) == 1:
            segment = segments[0]
            within = offset
        else:
            idx = bisect_right(self._offsets, offset) - 1
            segment = segments[idx]
            within = offset - self._offsets[idx]
        if segment.start is None or segment.end is None:
            position = None
        elif segment.strand == "+":
            position = segment.start + within
        else:
            position = segment.end - within
        return (
            segment.base(within, self.sequence_provider),
            segment.contig,
            position,
            segment.origin_kind,
        )

    def origin(self, offset):
        """Return ``(contig, position, origin_kind)`` without fetching bases."""
        if offset < 0 or offset >= self._length:
            raise IndexError(offset)
        segments = self.segments
        if len(segments) == 1:
            segment = segments[0]
            within = offset
        else:
            idx = bisect_right(self._offsets, offset) - 1
            segment = segments[idx]
            within = offset - self._offsets[idx]
        if segment.start is None or segment.end is None:
            position = None
        elif segment.strand == "+":
            position = segment.start + within
        else:
            position = segment.end - within
        return (segment.contig, position, segment.origin_kind)

    def is_contiguous_reference_window(
            self, start: int, end: int, contig: str, strand: str,
            anchor_offset: int, expected_position: int) -> bool:
        """True when inclusive ``[start, end]`` sits in one unedited reference segment.

        Parameters
        ----------
        start, end : int
            Inclusive 0-based layout offsets defining the window to verify.
        contig : str
            Expected reference contig name.
        strand : {"+", "-"}
            Expected traversal strand.
        anchor_offset : int
            Layout offset within ``[start, end]`` checked against ``expected_position``.
        expected_position : int
            Expected 1-based frame/genomic position at ``anchor_offset``.

        Returns
        -------
        bool
            True if every base in ``[start, end]`` belongs to one contiguous
            ``"reference"`` or ``"duplicated"`` segment on ``(contig, strand)``
            aligned with ``expected_position`` at ``anchor_offset``.
        """
        if start < 0 or end >= self._length or not (start <= anchor_offset <= end):
            return False
        segments = self.segments
        if len(segments) == 1:
            segment = segments[0]
            seg_start = 0
        else:
            offsets = self._offsets
            idx = bisect_right(offsets, start) - 1
            if end >= offsets[idx + 1]:
                return False
            segment = segments[idx]
            seg_start = offsets[idx]
        if (segment.contig != contig
                or segment.strand != strand
                or segment.start is None
                or segment.end is None
                or segment.origin_kind not in ("reference", "duplicated")):
            return False
        within = anchor_offset - seg_start
        actual = segment.start + within if strand == "+" else segment.end - within
        return actual == expected_position

    def reversed(self):
        """Reverse-complement the molecule while preserving base origins."""
        return self._derive(
            tuple(segment.reversed() for segment in reversed(self.segments)))

    def _locate(self, contig, position, allowed_origin_kinds=None):
        """Locate the first matching reference base in molecule order."""
        offsets = self._offsets
        for index, segment in enumerate(self.segments):
            allowed = (
                allowed_origin_kinds is None
                or segment.origin_kind in allowed_origin_kinds)
            if (allowed and segment.contig == contig
                    and segment.start is not None
                    and segment.end is not None
                    and segment.start <= position <= segment.end):
                within = (
                    position - segment.start
                    if segment.strand == "+"
                    else segment.end - position)
                return offsets[index] + within, index, within, segment
        raise KeyError((contig, position))

    def _slice_segments(self, start: int, end: int) -> Tuple[LayoutSegment, ...]:
        """Return segments covering half-open molecule interval ``[start:end]``."""
        if start < 0 or end < start or end > self._length:
            raise IndexError((start, end))
        if start == end:
            return ()
        segments = self.segments
        offsets = self._offsets
        if len(segments) == 1:
            first_idx = 0
            last_idx = 0
        else:
            first_idx = bisect_right(offsets, start) - 1
            last_idx = bisect_right(offsets, end - 1) - 1
        selected: list[LayoutSegment] = []
        for idx in range(first_idx, last_idx + 1):
            seg = segments[idx]
            seg_start = offsets[idx]
            seg_end = offsets[idx + 1]
            cut_start = start - seg_start if start > seg_start else 0
            cut_end = end - seg_start if end < seg_end else seg._length
            if cut_start == 0 and cut_end == seg._length:
                selected.append(seg)
            else:
                sliced = seg.slice(cut_start, cut_end)
                if sliced is not None:
                    selected.append(sliced)
        return tuple(selected)

    def slice(self, start, end):
        """Return the half-open molecule-order interval ``[start:end]``."""
        return self._derive(self._slice_segments(start, end))

    def replace(self, start, end, replacement=()):
        """Replace a half-open molecule interval with segments."""
        if start < 0 or end < start or end > self._length:
            raise IndexError((start, end))
        before = self._slice_segments(0, start)
        after = self._slice_segments(end, self._length)
        return self._derive(before + tuple(replacement) + after)

    def genomic(self, contig, position):
        """The genomic position of a layout coordinate on ``contig``."""
        length = self.circular_contigs.get(contig)
        if length is None or position is None:
            return position
        return (position - 1) % length + 1

    def _images(self, contig, start, end):
        """Images of genomic ``start..end`` in this layout's coordinates.

        One on a linear contig. On a circular contig, each image that meets
        the layout's reference sequence, or the interval itself when none
        does: a transcript's two ends, or both copies of a terminally
        redundant stretch, are each edited.
        """
        length = self.circular_contigs.get(contig)
        if length is None:
            return ((start, end),)
        covered = [
            (segment.start, segment.end)
            for segment in self.segments
            if segment.contig == contig and segment.start is not None and segment.end is not None
        ]
        if not covered:
            return ((start, end),)
        low = min(seg_start for seg_start, _ in covered)
        high = max(seg_end for _, seg_end in covered)
        found = tuple(
            (start + lap * length, end + lap * length) for lap in (-1, 0, 1)
            if start + lap * length <= high and end + lap * length >= low)
        return found or ((start, end),)

    def _span_offsets(self, contig, start, end):
        allowed = frozenset(("reference", "alternate"))
        start_location = self._locate(contig, start, allowed)
        end_location = self._locate(contig, end, allowed)
        start_offset = start_location[0]
        end_offset = end_location[0]
        low = min(start_offset, end_offset)
        high = max(start_offset, end_offset) + 1
        strand = start_location[3].strand
        if end_location[3].strand != strand:
            raise ValueError(
                "Variant span crosses differently oriented segments")
        return low, high, strand

    def _resolve_point_contig(self, variant):
        """Resolve ``variant.contig`` against this layout's contig names."""
        contig = variant.contig
        names = {segment.contig for segment in self.segments if segment.contig is not None}
        if contig not in names:
            from .contigs import resolve_contig_name
            reference_name = getattr(
                getattr(variant, "genome", None), "assembly",
                getattr(variant, "reference_name", None))
            resolution = resolve_contig_name(contig, names, reference_name=reference_name)
            if resolution.status == "ambiguous":
                raise UnsupportedLayoutEdit(resolution.diagnostic)
            if resolution.resolved_name is not None:
                contig = resolution.resolved_name
        return contig

    def apply_point_variant(self, variant, validate_reference=True):
        """Apply one normalized nucleotide allele to its first occurrence."""
        contig = self._resolve_point_contig(variant)
        ref = variant.trimmed_ref.upper()
        alt = variant.trimmed_alt.upper()
        start = variant.trimmed_base1_start
        end = variant.trimmed_base1_end if ref else start
        layout = self
        for image_start, image_end in self._images(contig, start, end):
            layout = layout._apply_point_image(
                variant, contig, image_start, image_end, ref, alt,
                validate_reference)
        return layout

    def _apply_point_image(
            self, variant, contig, start, end, ref, alt, validate_reference):
        """Apply a point allele at one image of its genomic span."""
        if not ref:
            anchor, _, _, segment = self._locate(
                contig, start, frozenset(("reference", "alternate")))
            insert_at = anchor + 1 if segment.strand == "+" else anchor
            sequence = alt if segment.strand == "+" else reverse_complement(alt)
            inserted = LayoutSegment(
                None, None, None, sequence=sequence,
                origin_kind="inserted", source_variant=variant)
            return self.replace(insert_at, insert_at, (inserted,))

        low, high, strand = self._span_offsets(contig, start, end)
        if validate_reference:
            sliced = self.slice(low, high)
            try:
                existing = sliced.materialize()
            except SequenceUnavailable:
                # Tier 0 can still realize the coordinate edit; it simply
                # cannot validate an intronic reference allele without FASTA.
                existing = None
            if existing is None:
                if (
                    high - low != len(ref)
                    or any(segment.origin_kind not in ("reference", "duplicated")
                           for segment in sliced.segments)
                ):
                    raise ValueError(
                        "Reference span %s:%d-%d overlaps an existing layout edit" % (
                            contig,
                            variant.trimmed_base1_start,
                            variant.trimmed_base1_end))
            else:
                expected = (
                    ref if strand == "+" else reverse_complement(ref))
                if existing.upper() != expected:
                    if (
                        len(existing) == len(expected)
                        and all(segment.origin_kind in ("reference", "duplicated")
                                for segment in sliced.segments)
                    ):
                        from .errors import ReferenceMismatchError
                        forward = existing if strand == "+" else reverse_complement(existing)
                        raise ReferenceMismatchError(
                            variant, None, forward, ref,
                            genome_start=variant.trimmed_base1_start,
                            genome_end=variant.trimmed_base1_end)
                    raise ValueError(
                        "Reference allele %r does not match realized layout "
                        "%r at %s:%d-%d" % (
                            expected, existing, contig,
                            variant.trimmed_base1_start,
                            variant.trimmed_base1_end))
        replacement = _point_replacement_segments(
            contig=contig,
            start=start,
            ref=ref,
            alt=alt,
            strand=strand,
            source_variant=variant)
        return self.replace(low, high, replacement)

    def apply_structural_variant(self, variant):
        """Apply a DEL, DUP, INV or sequence-resolved INS.

        ``affected_start`` / ``affected_end`` are authoritative.  They keep
        VCF padding anchors out of the altered span for typed breakend pairs.
        BND is handled by :func:`join_breakends`, since it needs two source
        layouts.
        """
        kind = variant.sv_type
        if kind == "BND":
            raise UnsupportedLayoutEdit("Use join_breakends for BND variants")
        if kind == "CNV":
            raise UnsupportedLayoutEdit("CNV direction is unresolved")
        if getattr(variant, "is_copy_number_only", False):
            raise UnsupportedLayoutEdit(f"Copy-number-only {kind} (SVCLAIM=D) lacks an exact junction")
        if kind == "CPX":
            from .structural_variant import COMPLEX_VARIANT_REASON
            raise UnsupportedLayoutEdit(COMPLEX_VARIANT_REASON)
        if kind == "INS" and not variant.alt_assembly:
            raise SequenceUnavailable(
                "INS requires alt_assembly to realize sequence")
        span = ((variant.start, variant.start) if kind == "INS"
                else (variant.affected_start, variant.affected_end))
        layout = self
        for start, end in self._images(variant.contig, *span):
            layout = layout._apply_structural_image(variant, kind, start, end)
        return layout

    def _apply_structural_image(self, variant, kind, start, end):
        """Apply a DEL, DUP, INV or INS at one image of its genomic span."""
        if kind == "INS":
            sequence = variant.alt_assembly
            anchor, _, _, segment = self._locate(
                variant.contig, start,
                frozenset(("reference", "alternate")))
            insert_at = anchor + 1 if segment.strand == "+" else anchor
            if segment.strand == "-":
                sequence = reverse_complement(sequence)
            inserted = LayoutSegment(
                None, None, None, sequence=sequence,
                origin_kind="inserted", source_variant=variant)
            return self.replace(insert_at, insert_at, (inserted,))

        covered = [
            (segment.start, segment.end)
            for segment in self.segments
            if segment.contig == variant.contig
            and segment.start is not None
            and segment.end is not None
            and segment.origin_kind in ("reference", "alternate")]
        if not covered:
            return self
        layout_start = min(seg_start for seg_start, _ in covered)
        layout_end = max(seg_end for _, seg_end in covered)
        if end < layout_start or start > layout_end:
            return self
        # A DUP or INV needs the whole affected body and its junctions.
        # Clipping changes the allele into a different local rearrangement.
        # A DEL can still remove just the intersecting reference sequence.
        if kind in ("DUP", "INV") and (
                start < layout_start or end > layout_end):
            raise NonlocalStructuralEdit(
                "%s %s:%d-%d extends beyond layout %d-%d; "
                "the complete rearrangement junctions are unavailable" % (
                    kind, variant.contig, variant.affected_start,
                    variant.affected_end, self.genomic(variant.contig, layout_start),
                    self.genomic(variant.contig, layout_end)))
        start = max(start, layout_start)
        end = min(end, layout_end)
        if start > end:
            return self
        low, high, strand = self._span_offsets(variant.contig, start, end)
        affected = self.slice(low, high)
        if kind == "DEL":
            return self.replace(low, high)
        if kind == "INV":
            inverted = tuple(
                LayoutSegment(
                    contig=segment.contig,
                    start=segment.start,
                    end=segment.end,
                    strand="-" if segment.strand == "+" else "+",
                    sequence=(
                        reverse_complement(segment.sequence)
                        if segment.sequence is not None else None),
                    origin_kind="inverted",
                    source_variant=variant)
                for segment in reversed(affected.segments))
            return self.replace(low, high, inverted)
        if kind == "DUP":
            duplicated = tuple(
                LayoutSegment(
                    contig=segment.contig,
                    start=segment.start,
                    end=segment.end,
                    strand=segment.strand,
                    sequence=segment.sequence,
                    origin_kind="duplicated",
                    source_variant=variant)
                for segment in affected.segments)
            insert_at = high if strand == "+" else low
            return self.replace(insert_at, insert_at, duplicated)
        raise UnsupportedLayoutEdit("Unsupported structural variant type %r" % kind)

    def apply_variants(self, variants, validate_reference=True):
        """Apply variants in descending genomic order.

        Point variants at a higher coordinate are applied before an
        overlapping SV.  Thus a later deletion removes them and a later
        duplication copies the realized allele, matching one-molecule
        haplotype semantics.
        """
        def coordinate(variant):
            if getattr(variant, "is_structural", False):
                return variant.affected_start
            return variant.trimmed_base1_start

        reconciled = reconcile_consistent_substitutions(
            variants, contig_resolver=self._resolve_point_contig)
        layout = self
        for variant in sorted(reconciled, key=coordinate, reverse=True):
            if getattr(variant, "is_structural", False):
                layout = layout.apply_structural_variant(variant)
            else:
                layout = layout.apply_point_variant(
                    variant, validate_reference=validate_reference)
        return layout

    def retain_genomic_side(self, contig, position, keeps):
        """Keep a breakend side, including insertions between retained bases."""
        if keeps not in ("left", "right"):
            raise ValueError("breakend keeps must be 'left' or 'right'")
        kept = []
        # An unplaced run belongs to this side only when the bases on
        # both sides of the run survive in molecule order.
        pending = None
        for segment in self.segments:
            if segment.contig is None:
                if pending is not None:
                    pending.append(segment)
                continue
            if segment.contig != contig or segment.start is None or segment.end is None:
                pending = None
                continue
            if keeps == "left":
                overlap_start = segment.start
                overlap_end = min(segment.end, position)
            else:
                overlap_start = max(segment.start, position)
                overlap_end = segment.end
            if overlap_start > overlap_end:
                pending = None
                continue
            if segment.strand == "+":
                first = overlap_start - segment.start
                last = overlap_end - segment.start + 1
            else:
                first = segment.end - overlap_end
                last = segment.end - overlap_start + 1
            if first == 0 and pending:
                kept.extend(pending)
            kept.append(segment.slice(first, last))
            pending = [] if last == segment.length else None
        return self._derive(tuple(kept))

    def endpoint_origin(self, first):
        """Return ``(contig, position)`` for the first or last base."""
        segment = self.segments[0] if first else self.segments[-1]
        offset = 0 if first else segment.length - 1
        return segment.contig, segment.genomic_position(offset)


def _is_equal_length_substitution(variant):
    if getattr(variant, "is_structural", False):
        return False
    ref = getattr(variant, "trimmed_ref", "")
    alt = getattr(variant, "trimmed_alt", "")
    if not ref or len(ref) != len(alt):
        return False
    start = variant.trimmed_base1_start
    end = variant.trimmed_base1_end
    return end - start + 1 == len(ref)


def _point_edit_overlaps_span(variant, span_start, span_end):
    """Return True if a non-substitution point edit overlaps 1-based [span_start, span_end]."""
    ref = getattr(variant, "trimmed_ref", "")
    start = variant.trimmed_base1_start
    if not ref:
        # Pure insertion sits between `start` and `start + 1` on the forward strand.
        return span_start <= start < span_end
    end = variant.trimmed_base1_end
    return start <= span_end and span_start <= end


def _merge_consistent_component(component, by_pos, span_start, span_end):
    """Return one edit covering a consistent overlapping substitution component."""
    for variant in component:
        if (
            variant.trimmed_base1_start == span_start
            and variant.trimmed_base1_end == span_end
        ):
            return variant
    merged_ref = "".join(by_pos[pos][0] for pos in range(span_start, span_end + 1))
    merged_alt = "".join(by_pos[pos][1] for pos in range(span_start, span_end + 1))
    exemplar = component[0]
    from .variant import Variant

    if isinstance(exemplar, Variant):
        return Variant(
            source_variants=tuple(component),
            contig=exemplar.contig,
            start=span_start,
            ref=merged_ref,
            alt=merged_alt,
            genome=exemplar.genome,
            allow_extended_nucleotides=any(
                getattr(v, "allow_extended_nucleotides", False) for v in component
            ),
            normalize_contig_names=False,
            chrm_is_rcrs=any(getattr(v, "chrm_is_rcrs", False) for v in component),
        )
    from types import SimpleNamespace

    return SimpleNamespace(
        contig=exemplar.contig,
        trimmed_base1_start=span_start,
        trimmed_base1_end=span_end,
        trimmed_ref=merged_ref,
        trimmed_alt=merged_alt,
        is_structural=False,
        genome=getattr(exemplar, "genome", None),
        reference_name=getattr(exemplar, "reference_name", None),
    )


def reconcile_consistent_substitutions(variants, contig_resolver=None):
    """Collapse allele-consistent overlapping cis substitutions into one edit per cluster.

    When a cis group contains both a composite MNV and its constituent SNVs
    (e.g. ``CC>TT`` alongside ``C>T`` + ``C>T``), or overlapping MNVs that
    agree on every shared base's ``(ref, alt)`` pair, return a single
    covering edit for that cluster so layout and cDNA realization produce the
    unambiguous haplotype.

    Conflicting overlaps (any shared position disagreeing on ``ref`` or
    ``alt``) and substitution clusters overlapping a length-changing point
    edit (indel/complex) are left untouched so downstream validation fails
    closed.
    """
    variant_list = list(variants)
    if len(variant_list) < 2:
        return tuple(variant_list)

    def _contig_of(variant):
        if contig_resolver is not None:
            return contig_resolver(variant)
        return variant.contig

    subs_by_contig = {}
    other_point_by_contig = {}
    for index, variant in enumerate(variant_list):
        if getattr(variant, "is_structural", False):
            continue
        contig = _contig_of(variant)
        if _is_equal_length_substitution(variant):
            subs_by_contig.setdefault(contig, []).append((index, variant))
        else:
            other_point_by_contig.setdefault(contig, []).append(variant)

    replacements = {}
    dropped = set()

    for contig, indexed_subs in subs_by_contig.items():
        if len(indexed_subs) < 2:
            continue
        ordered = sorted(
            indexed_subs,
            key=lambda item: (
                item[1].trimmed_base1_start,
                item[1].trimmed_base1_end,
                item[0],
            ),
        )
        components = []
        current = [ordered[0]]
        current_end = ordered[0][1].trimmed_base1_end
        for item in ordered[1:]:
            if item[1].trimmed_base1_start <= current_end:
                current.append(item)
                if item[1].trimmed_base1_end > current_end:
                    current_end = item[1].trimmed_base1_end
            else:
                components.append(current)
                current = [item]
                current_end = item[1].trimmed_base1_end
        components.append(current)

        non_subs = other_point_by_contig.get(contig, ())
        for comp in components:
            if len(comp) < 2:
                continue
            comp_variants = [v for _, v in comp]
            span_start = min(v.trimmed_base1_start for v in comp_variants)
            span_end = max(v.trimmed_base1_end for v in comp_variants)
            if any(
                _point_edit_overlaps_span(other, span_start, span_end)
                for other in non_subs
            ):
                continue
            by_pos = {}
            consistent = True
            for variant in comp_variants:
                start = variant.trimmed_base1_start
                ref = variant.trimmed_ref.upper()
                alt = variant.trimmed_alt.upper()
                for offset, (r_base, a_base) in enumerate(zip(ref, alt)):
                    pos = start + offset
                    pair = (r_base, a_base)
                    existing = by_pos.get(pos)
                    if existing is not None and existing != pair:
                        consistent = False
                        break
                    by_pos[pos] = pair
                if not consistent:
                    break
            if not consistent:
                continue
            comp_in_input_order = [
                v for _, v in sorted(comp, key=lambda item: item[0])
            ]
            merged = _merge_consistent_component(
                comp_in_input_order, by_pos, span_start, span_end
            )
            first_index = min(idx for idx, _ in comp)
            replacements[first_index] = merged
            for idx, _ in comp:
                if idx != first_index:
                    dropped.add(idx)

    if not dropped:
        return tuple(variant_list)

    return tuple(
        replacements.get(idx, variant)
        for idx, variant in enumerate(variant_list)
        if idx not in dropped
    )


def _point_replacement_segments(
        contig, start, ref, alt, strand, source_variant):
    """Build small origin-aware segments for a point-variant ALT."""
    aligned = min(len(ref), len(alt))
    bases = []
    for index, base in enumerate(alt):
        origin = start + index if index < aligned else None
        bases.append((base, origin))
    if strand == "-":
        bases = [
            (reverse_complement(base), origin)
            for base, origin in reversed(bases)]

    segments = []
    inserted = []
    for base, origin in bases:
        if origin is None:
            inserted.append(base)
            continue
        if inserted:
            segments.append(LayoutSegment(
                None, None, None, sequence="".join(inserted),
                origin_kind="inserted", source_variant=source_variant))
            inserted = []
        segments.append(LayoutSegment(
            contig, origin, origin, strand=strand, sequence=base,
            origin_kind="alternate", source_variant=source_variant))
    if inserted:
        segments.append(LayoutSegment(
            None, None, None, sequence="".join(inserted),
            origin_kind="inserted", source_variant=source_variant))
    return tuple(segments)


def _provider_in_frame(provider, frame):
    """Read frame coordinates of ``frame``'s contig as genomic sequence."""
    if provider is None:
        return None

    def read(contig, start, end):
        if contig != frame.contig:
            return provider(contig, start, end)
        return "".join(
            provider(contig, low, high)
            for low, high in frame.genomic_intervals(start, end))
    return read


def join_breakends(layout_a, breakend_a, layout_b, breakend_b):
    """Join two retained breakend sides into one oriented layout.

    Each retained side is reversed when necessary so ``breakend_a`` is the
    last base of the left piece and ``breakend_b`` the first base of the
    right piece.  This makes the novel adjacency explicit and works for
    same-contig rearrangements as well as cross-contig gene fusions.
    """
    left = layout_a.retain_genomic_side(
        breakend_a.contig, breakend_a.position, breakend_a.keeps)
    right = layout_b.retain_genomic_side(
        breakend_b.contig, breakend_b.position, breakend_b.keeps)
    if not left.segments or not right.segments:
        raise ValueError("Breakend retained an empty layout")
    if left.endpoint_origin(first=False) != (
            breakend_a.contig, breakend_a.position):
        left = left.reversed()
    if right.endpoint_origin(first=True) != (
            breakend_b.contig, breakend_b.position):
        right = right.reversed()
    if left.endpoint_origin(first=False) != (
            breakend_a.contig, breakend_a.position):
        raise ValueError("First breakend is not at the retained-side boundary")
    if right.endpoint_origin(first=True) != (
            breakend_b.contig, breakend_b.position):
        raise ValueError("Second breakend is not at the retained-side boundary")
    provider = layout_a.sequence_provider or layout_b.sequence_provider
    return GenomicLayout(
        left.segments + right.segments, provider,
        {**layout_b.circular_contigs, **layout_a.circular_contigs})


def project_intervals(layout, intervals):
    """Project reference intervals onto a layout without expanding bases.

    Returns one :class:`GenomicLayout` per maximal matching run, in molecule
    order.  Inverted segments do not match by default because their
    ``origin_kind`` is not sense-strand transcript sequence.
    """
    intervals_by_contig = {}
    for contig, start, end in intervals:
        intervals_by_contig.setdefault(contig, []).append((start, end))
    pieces = []
    for segment in layout.segments:
        if segment.origin_kind == "inverted" or segment.contig is None:
            continue
        for start, end in intervals_by_contig.get(segment.contig, ()):
            overlap_start = max(start, segment.start)
            overlap_end = min(end, segment.end)
            if overlap_start > overlap_end:
                continue
            if segment.strand == "+":
                first = overlap_start - segment.start
                last = overlap_end - segment.start + 1
            else:
                first = segment.end - overlap_end
                last = segment.end - overlap_start + 1
            pieces.append(layout._derive((segment.slice(first, last),)))
    return tuple(pieces)
