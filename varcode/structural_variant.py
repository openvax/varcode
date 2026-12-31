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

"""Structural-variant types (#252 / #257 / #259 / #264 / #305).

varcode's core :class:`~varcode.Variant` models point variants,
MNVs, and simple indels as explicit ref/alt nucleotide strings.
Structural variants — deletions, duplications, inversions, large
insertions, translocations / breakends — don't fit that shape; they
were previously filtered at VCF load time by :func:`_is_symbolic_allele`
(#88, #264).

This module introduces :class:`StructuralVariant`, a :class:`Variant`
subclass that preserves the SV-specific fields (type, end position,
breakend mate, confidence intervals) instead of dropping them. The
class is deliberately minimal — it describes *what the VCF said*, not
*what the biological consequence is*. The default
:class:`~varcode.DNAEffectAnnotator` handles its effects.

Design notes for future integrations
------------------------------------

The ``StructuralVariant`` shape is intentionally open to these
downstream integrations without forcing them into the core class:

* **Full-genome / personalized-genome support** — a caller with a
  patient-specific reference FASTA can pass a different ``genome=``
  to the SV, just like for point variants. varcode's pyensembl
  genome hook is agnostic to whether the reference is GRCh38 or a
  custom assembly.

* **Long-read-assembly resolution** — callers that have resolved the
  rearranged allele (e.g. via Shasta, hifiasm, or a targeted local
  assembly) can attach the assembled sequence as
  :attr:`alt_assembly`. The SV annotator can prefer that over
  inferring the rearranged allele from breakpoint coordinates alone.

* **Short-read RNA evidence** — evidence from RNA-seq (Isovar-style
  junction reads, exon-skipping counts) attaches through the
  :class:`~varcode.effect_candidates.EffectCandidate` ``evidence`` dict rather than
  fields on the variant itself. This keeps variants immutable and
  lets multiple pieces of evidence accumulate per outcome.

* **External SV callers' extra fields** — CIPOS / CIEND / HOMLEN /
  SVMETHOD etc. go into :attr:`info`, an open-ended dict. The named
  fields (:attr:`sv_type`, :attr:`end`, etc.) are the only ones the
  annotator requires; the rest ride along for downstream consumers.
"""

from typing import Any, Mapping, NamedTuple, Optional, Tuple

from . import circular_origin
from .contigs import annotation_contig_name, normalize_contig_name

from .variant import Variant


# Canonical SV-type codes. Matches VCF 4.3 §5.4 plus common extensions.
SV_TYPES = frozenset({
    "DEL",     # deletion
    "DUP",     # duplication
    "INV",     # inversion
    "INS",     # insertion (often mobile element; see INS:ME:* below)
    "CNV",     # copy number variant (unspecified direction)
    "BND",     # breakend (half of a translocation / complex rearrangement)
    "CPX",     # complex call with unresolved allele structure
})


COMPLEX_VARIANT_REASON = "Allele structure unknown"


class Breakend(NamedTuple):
    """One end of a novel adjacency.

    ``contig`` and ``position`` locate the retained base at the breakpoint.
    ``keeps`` describes breakend orientation. ``"left"`` retains bases up to
    and including ``position``. ``"right"`` retains bases from ``position``
    onward. ``None`` means the orientation is unknown.
    """

    contig: str
    position: int
    keeps: Optional[str] = None


def affected_span(variant) -> tuple[int, int]:
    """Return inclusive 1-based reference coordinates changed by ``variant``.

    Parameters
    ----------
    variant : StructuralVariant or span-like event
        Structural variant or local event exposing ``start`` and optional
        ``end`` / ``affected_start`` / ``affected_end``.

    Returns
    -------
    tuple of (int, int)
        Ordered ``(low, high)`` 1-based inclusive reference positions.
    """
    start = getattr(variant, "affected_start", variant.start)
    end = getattr(variant, "affected_end", getattr(variant, "end", variant.start))
    return min(start, end), max(start, end)


def typed_event_details_from_breakends(a, b):
    """Return the DEL / DUP / INV span that two paired breakends describe.

    Parameters
    ----------
    a, b : StructuralVariant
        Paired breakend records with normalized contig names.

    Returns
    -------
    tuple or None
        ``(sv_type, start, end, affected_start, affected_end)`` where the first
        coordinate pair matches an equivalent symbolic ``<DEL>`` / ``<DUP>`` /
        ``<INV>`` record and the second excludes retained anchor bases, or
        ``None`` unless both halves agree on a same-contig label, point at each
        other, and keep compatible sides.
    """
    from .sv_allele_parser import breakend_sides, decode_breakend_info_sides

    def event_label(variant):
        info = variant.info or {}
        value = info.get("svtype")
        if value is None or value == "":
            value = info.get("SVTYPE")
        return str(value or "").upper()

    labels = {event_label(variant) for variant in (a, b)}
    if len(labels) != 1:
        return None
    (sv_type,) = labels
    if sv_type not in ("DEL", "DUP", "INV"):
        return None
    if a.contig != b.contig or a.start == b.start:
        return None
    if (a.mate_contig, a.mate_start) != (b.contig, b.start):
        return None
    if (b.mate_contig, b.mate_start) != (a.contig, a.start):
        return None
    sides = {}
    for variant in (a, b):
        variant_sides = (
            breakend_sides(variant.symbolic_alt)
            or decode_breakend_info_sides(variant.info)
        )
        if variant_sides is None:
            return None
        sides[variant.start] = variant_sides[0]
    low, high = sorted((a.start, b.start))
    return _span_details(sv_type, low, sides[low], high, sides[high])


def _span_details(sv_type, low, low_keeps, high, high_keeps):
    """``(sv_type, start, end, affected_start, affected_end)`` of the
    DEL, DUP or INV whose junction joins positions ``low < high`` on one
    contig, keeping sides ``low_keeps`` and ``high_keeps``, or ``None``
    when the sides don't fit ``sv_type``. A ``sv_type`` of ``None``
    takes whichever event the sides describe."""
    low_keeps_left = low_keeps == "left"
    high_keeps_left = high_keeps == "left"
    if sv_type in (None, "DEL") and low_keeps_left and not high_keeps_left:
        # Adjacent breakpoints delete nothing — that's an insertion
        # point, not a deletion.
        details = (
            "DEL", low, high - 1, low + 1, high - 1
        ) if high - low > 1 else None
    elif sv_type in (None, "DUP") and not low_keeps_left and high_keeps_left:
        details = ("DUP", low - 1, high, low, high)
    elif sv_type in (None, "INV") and low_keeps_left == high_keeps_left:
        details = (
            ("INV", low, high, low + 1, high) if low_keeps_left
            else ("INV", low - 1, high - 1, low, high - 1))
    else:
        details = None
    # The padding base before an event that begins at a contig's first
    # base would be position 0; leave such a pair as breakends.
    if details is None or details[1] < 1:
        return None
    return details


def junction_span_details(junction):
    """The DEL, DUP or INV span a single same-contig junction describes,
    as ``(sv_type, start, end, affected_start, affected_end)`` in the
    coordinates of an equivalent symbolic record, or ``None`` for a
    junction across contigs or with an unknown kept side."""
    near, far = junction
    if (near.contig != far.contig or near.position == far.position
            or near.keeps is None or far.keeps is None):
        return None
    (low, low_keeps), (high, high_keeps) = sorted(
        ((near.position, near.keeps), (far.position, far.keeps)))
    return _span_details(None, low, low_keeps, high, high_keeps)


def typed_event_from_breakends(a, b):
    """The DEL / DUP / INV event described by two breakend records.

    Returns ``(sv_type, start, end)`` using the coordinates of an
    equivalent symbolic VCF record, or ``None`` when the pair cannot be
    typed. Retained VCF padding bases are excluded separately through the
    resulting :class:`StructuralVariant`'s affected-span coordinates.
    """
    details = typed_event_details_from_breakends(a, b)
    return details[:3] if details is not None else None


class StructuralVariant(Variant):
    """A structural variant — deletion, duplication, inversion,
    insertion, CNV, or breakend — too large or too complex to
    represent as a simple ref/alt nucleotide pair.

    Subclasses :class:`Variant` so ``isinstance(v, Variant)`` still
    works; downstream code that handles variant kinds generically
    (effect collections, serialization) sees a :class:`Variant` and
    the shared contract still applies. The SV-specific fields
    (:attr:`sv_type`, :attr:`end`, breakend mate fields) live here
    and are consulted by SV-aware code.

    The SV position model:

    * :attr:`start` — 1-based event/record position (matches VCF POS).
      For parsed symbolic spans this is the retained padding base.
    * :attr:`end` — 1-based *inclusive* end. For a DEL/DUP/INV/CNV
      this is the SV endpoint on the same contig. For an INS it
      equals start (insertions are zero-width in reference coords).
      For a BND, ``end == start`` and the other breakpoint lives in
      :attr:`mate_contig` / :attr:`mate_start`.
    * :attr:`affected_start` / :attr:`affected_end` — inclusive bases
      changed by a span event. These normally equal ``start`` / ``end``;
      parsed symbolic spans and paired breakend events use them to exclude
      retained VCF padding bases from exon and mutant-sequence annotation.

    Parameters
    ----------
    contig : str
        Chromosome of the (first) breakpoint.
    start : int
        1-based start position.
    sv_type : str
        One of :data:`SV_TYPES`.
    end : int, optional
        1-based inclusive end position. Defaults to ``start`` for
        zero-width SVs (INS, BND).
    alt : str, optional
        Original ALT field from the VCF — ``<DEL>``, ``<INS:ME:ALU>``,
        ``G]17:198982]``, etc. Kept so round-trip to VCF is possible.
        Defaults to ``"<{sv_type}>"``. A BND's breakend ALT also
        supplies any of ``mate_contig``, ``mate_start`` and
        ``mate_orientation`` left unset; a set one it contradicts
        raises ``ValueError``.
    ref : str, optional
        Original REF base (usually one nucleotide, the anchor).
        Defaults to ``"N"``.
    mate_contig : str, optional
        For BND: the mate breakpoint's chromosome. Normalized the same
        way as ``contig`` (e.g. "chr4" -> "4" when converting UCSC names).
        Defaults to the contig a breakend ``alt`` names.
    mate_start : int, optional
        For BND: the mate breakpoint's position. Defaults to the
        position a breakend ``alt`` names.
    mate_orientation : str, optional
        For BND: one of ``"[["``, ``"[]"``, ``"][``, ``"]]"``
        encoding the VCF 4.1 breakend strand + direction shorthand
        (first bracket = preceding; second = following). See VCF
        §5.4 for the full grammar. Defaults to the brackets of a
        breakend ``alt``. When ``alt`` isn't a breakend, ``"[["`` /
        ``"]]"`` still tell the annotator which side of the mate is
        kept.
    ci_start : (int, int), optional
        Confidence interval around ``start`` (VCF CIPOS).
    ci_end : (int, int), optional
        Confidence interval around ``end``, or ``mate_start`` for a BND (VCF CIEND).
    source_variants : tuple, optional
        Original breakend records of a paired event, retained during serialization.
    alt_assembly : str, optional
        Caller-supplied assembled sequence of the rearranged allele.
        Hook for long-read / targeted-assembly pipelines. The SV
        annotator can prefer this over inferring from breakpoints.
    info : Mapping[str, Any], optional
        Open-ended bag for extra VCF INFO fields the core class
        doesn't model (HOMLEN, SVMETHOD, MATEID, etc.). Kept as
        a Mapping so callers can pass whatever shape their caller
        produces.
    genome, normalize_contig_names, convert_ucsc_contig_names, chrm_is_rcrs
        Same meaning as :class:`Variant`; they name ``mate_contig`` too.
    affected_start, affected_end : int, optional
        Inclusive affected-region coordinates. Defaults to ``start`` and
        ``end`` respectively. Primarily used for typed breakend pairs whose
        event coordinates include a retained padding base.
    """

    # These flags describe literal small edits, not event classes. Consumers
    # must use is_structural/sv_type instead of interpreting symbolic alleles.
    is_snv = False
    is_indel = False
    is_insertion = False
    is_deletion = False
    is_transition = False
    is_transversion = False

    __slots__ = (
        "sv_type",
        "mate_contig",
        "mate_start",
        "mate_orientation",
        "ci_start",
        "ci_end",
        "ci_len",
        "alt_assembly",
        "info",
        "affected_start",
        "affected_end",
        "_sv_alt",
        "_junctions",
        "_annotation_cache",
    )

    def __init__(
            self,
            contig: str,
            start: int,
            sv_type: str,
            end: Optional[int] = None,
            alt: Optional[str] = None,
            ref: str = "N",
            mate_contig: Optional[str] = None,
            mate_start: Optional[int] = None,
            mate_orientation: Optional[str] = None,
            ci_start: Optional[Tuple[int, int]] = None,
            ci_end: Optional[Tuple[int, int]] = None,
            ci_len: Optional[Tuple[int, int]] = None,
            alt_assembly: Optional[str] = None,
            info: Optional[Mapping[str, Any]] = None,
            genome=None,
            normalize_contig_names: bool = True,
            convert_ucsc_contig_names=None,
            affected_start: Optional[int] = None,
            affected_end: Optional[int] = None,
            *,
            source_variants=(),
            original_reference_name=None,
            original_genome_was_ucsc=None,
            original_genome=None,
            chrm_is_rcrs=False):
        if sv_type not in SV_TYPES:
            raise ValueError(
                "Unknown sv_type %r (expected one of %s)"
                % (sv_type, sorted(SV_TYPES)))
        if end is None:
            end = start

        # Initialize the base Variant with a placeholder ref/alt so the
        # nucleotide-normalization path doesn't reject <DEL>-style
        # symbolic alleles. Restore the actual record fields below; placeholder
        # normalization must not leak into public alleles or exports (#417).
        Variant.__init__(
            self,
            contig=contig,
            start=start,
            ref=ref if ref else "N",
            alt="A",
            genome=genome,
            allow_extended_nucleotides=True,
            normalize_contig_names=normalize_contig_names,
            convert_ucsc_contig_names=convert_ucsc_contig_names,
            source_variants=source_variants,
            original_reference_name=original_reference_name,
            original_genome_was_ucsc=original_genome_was_ucsc,
            original_genome=original_genome,
            chrm_is_rcrs=chrm_is_rcrs)

        # Override end position — base Variant ignores end for SNVs
        # but we need it as an explicit SV endpoint.
        self.end = int(end)
        self.affected_start = int(
            start if affected_start is None else affected_start)
        self.affected_end = int(
            end if affected_end is None else affected_end)

        # SV-specific fields.
        self.sv_type = sv_type
        self.mate_contig = (
            self._normalize_contig_name(mate_contig)
            if mate_contig is not None else None)
        self.mate_start = int(mate_start) if mate_start is not None else None
        self.mate_orientation = mate_orientation
        if sv_type == "BND":
            self._take_mate_from_alt(alt)
        self.ci_start = tuple(ci_start) if ci_start is not None else None
        self.ci_end = tuple(ci_end) if ci_end is not None else None
        self.ci_len = tuple(ci_len) if ci_len is not None else None
        self.alt_assembly = alt_assembly
        self.info = dict(info) if info is not None else {}
        if self.sv_type == "INS" and not self.alt_assembly and self.info:
            from .sv_allele_parser import insertion_evidence
            _, primary, alternate = insertion_evidence(self.info)
            if primary or alternate:
                self.alt_assembly = primary or alternate

        # Preserve the original symbolic ALT string so round-tripping
        # and downstream consumers see what the VCF said.
        self._sv_alt = alt if alt is not None else "<%s>" % sv_type
        self.ref = self.original_ref
        self.alt = self.original_alt = self._sv_alt
        self.start = self.original_start = int(start)

        # Caches, like Variant's overlapping-gene / transcript caches:
        # the junction list derived from the fields above, and results
        # the SV annotator derives from the variant alone (mate-locus
        # transcripts, cryptic-exon candidates), which would otherwise be
        # recomputed for every transcript the variant is annotated on.
        self._junctions: Optional[Tuple[Tuple[Breakend, Breakend], ...]] = None
        self._annotation_cache: dict[str, Any] = {}

    def _take_mate_from_alt(self, alt):
        """Fill the mate fields a breakend ALT names and the caller left
        unset, and reject set ones that contradict it (#553). Contigs
        compare by spelling, since the ALT keeps the caller's spelling while
        :attr:`mate_contig` may be converted. Where two such spellings are
        different sequences, the ALT's wins: JSON from 11.7 stored an hg19
        ``chrM`` mate as ``MT``, which is not hg19's chrM (#707)."""
        # Local import: sv_allele_parser imports this module.
        from .sv_allele_parser import breakend_mate
        named = breakend_mate(alt)
        if named is None:
            return
        contig, start, orientation = named
        assembly = getattr(self.genome, "assembly", self.reference_name)
        if self.mate_contig is None:
            self.mate_contig = self._normalize_contig_name(contig)
        elif normalize_contig_name(self.mate_contig, reference_name=assembly) != (
                normalize_contig_name(contig, reference_name=assembly)):
            raise ValueError(
                "mate_contig=%r contradicts breakend ALT %r"
                % (self.mate_contig, alt))
        elif annotation_contig_name(self.mate_contig, assembly, chrm_is_rcrs=self.chrm_is_rcrs) != (
                annotation_contig_name(contig, assembly, chrm_is_rcrs=self.chrm_is_rcrs)):
            self.mate_contig = annotation_contig_name(contig, assembly, chrm_is_rcrs=self.chrm_is_rcrs)
        for field, value in (
                ("mate_start", start), ("mate_orientation", orientation)):
            given = getattr(self, field)
            if given is None:
                setattr(self, field, value)
            elif given != value:
                raise ValueError(
                    "%s=%r contradicts breakend ALT %r" % (field, given, alt))

    @property
    def is_structural(self) -> bool:
        return True

    @property
    def symbolic_alt(self) -> str:
        """The original symbolic / breakend ALT string from the VCF."""
        return self._sv_alt

    @property
    def junctions(self) -> Tuple[Tuple[Breakend, Breakend], ...]:
        """Novel DNA adjacencies represented as pairs of :class:`Breakend` objects.

        One junction for a breakend record (its own position joined to
        its mate), and one for a deletion or tandem duplication. A
        symbolic inversion has two, since it joins both of its ends; an
        inversion built from one breakend pair has only the junction
        that pair observed. Insertions, copy number variants, single
        breakends and complex variants return an empty tuple. For a
        complex variant, the reported breakpoint locations alone cannot
        establish which ends are adjacent.

        Positions follow the VCF symbolic-allele convention that
        ``start`` is the base before the event, so a deletion joins
        ``start`` (keeping the left side) to ``end + 1`` (keeping the
        right side), and a tandem duplication joins ``end`` to
        ``start + 1``.
        """
        if self._junctions is None:
            self._junctions = self._compute_junctions()
        return self._junctions

    def _compute_junctions(self):
        # Local import: sv_allele_parser imports this module.
        from .sv_allele_parser import breakend_sides, decode_breakend_info_sides
        sides = breakend_sides(self._sv_alt)
        contig, start, end = self.contig, self.start, self.end
        if self.sv_type == "BND":
            if self.mate_contig is None or self.mate_start is None:
                return ()
            if sides:
                this_side, mate_side = sides
            else:
                orient_mate = (
                    {"[[": "right", "]]": "left"}.get(self.mate_orientation)
                    if self.mate_orientation is not None
                    else None
                )
                info_sides = decode_breakend_info_sides(self.info)
                if info_sides is not None:
                    this_side, mate_side = info_sides
                    if orient_mate is not None and mate_side != orient_mate:
                        raise ValueError(
                            "mate_orientation=%r contradicts breakend INFO orientation %r"
                            % (self.mate_orientation, info_sides))
                else:
                    # Without a breakend ALT or INFO orientation this record's
                    # side is unknown, but ``mate_orientation``'s bracket still
                    # gives the mate's: ``[`` keeps right, ``]`` keeps left.
                    this_side = None
                    mate_side = orient_mate
            return ((
                Breakend(contig, start, this_side),
                Breakend(self.mate_contig, self.mate_start, mate_side)),)
        if self.sv_type == "DEL":
            if self.is_copy_number_only:
                return ()
            return ((
                Breakend(contig, start, "left"),
                Breakend(contig, end + 1, "right")),)
        if self.sv_type == "DUP":
            if self.is_copy_number_only:
                return ()
            return ((
                Breakend(contig, start + 1, "right"),
                Breakend(contig, end, "left")),)
        if self.sv_type == "INV":
            keeping_left = (
                Breakend(contig, start, "left"),
                Breakend(contig, end, "left"))
            keeping_right = (
                Breakend(contig, start + 1, "right"),
                Breakend(contig, end + 1, "right"))
            inv_sides = (
                sides if sides is not None
                else decode_breakend_info_sides(self.info)
            )
            if inv_sides == ("left", "left"):
                return (keeping_left,)
            if inv_sides == ("right", "right"):
                return (keeping_right,)
            return (keeping_left, keeping_right)
        return ()

    def junction_inserted_sequence(self, junction):
        """Bases inserted while traversing ``junction[0]`` to ``junction[1]``.

        The sequence is oriented away from the retained first end towards
        the retained second end. Reciprocal records therefore give the same
        answer for the same ordered junction. Paired events use their original
        breakends, whose coordinates can differ from the combined span.
        Conflicting or unreadable alleles return ``None``; ``""`` means no
        insertion. Simple symbolic DEL/DUP/INV alleles have no insertion.
        """
        from .nucleotides import reverse_complement
        from .sv_allele_parser import breakend_inserted_sequence, breakend_sides

        if junction not in self.junctions and junction[::-1] not in self.junctions:
            raise ValueError("Junction does not belong to this variant")
        sequences = set()
        sources = getattr(self, "source_variants", ()) or (self,)
        for source in sources:
            sides = breakend_sides(source.symbolic_alt)
            if sides is None:
                if source.sv_type in {"DEL", "DUP", "INV"}:
                    sequences.add("")
                    continue
                return None
            if (junction not in source.junctions
                    and junction[::-1] not in source.junctions):
                return None
            inserted = breakend_inserted_sequence(source.ref, source.symbolic_alt)
            if inserted is None:
                return None
            local = Breakend(source.contig, source.start, sides[0])
            if (local.keeps == "right") != (local == junction[1]):
                inserted = reverse_complement(inserted)
            sequences.add(inserted)
        return sequences.pop() if len(sequences) == 1 else None

    @property
    def breakpoints(self) -> Tuple[Tuple[str, int], ...]:
        """Distinct breakpoint locations as 1-based ``(contig, position)`` pairs.

        Complex variants report the supplied endpoints without assuming an adjacency.
        Other variants without junctions report their start. For breakend
        orientations and pairings, inspect ``junctions``.
        """
        if self.sv_type == "CPX" and self.start != self.end:
            return ((self.contig, self.start), (self.contig, self.end))
        loci = []
        for junction in self.junctions:
            for breakend in junction:
                locus = (breakend.contig, breakend.position)
                if locus not in loci:
                    loci.append(locus)
        return tuple(loci) or ((self.contig, self.start),)

    @property
    def is_breakend_pair(self) -> bool:
        """Whether two original BND records support this event, including typed pairs."""
        return len(self.source_variants) == 2 and all(
            getattr(row, "sv_type", None) == "BND" for row in self.source_variants)

    @property
    def includes_mate_locus(self) -> bool:
        """Whether this breakend represents a complete two-ended event rather
        than one half-record of an unpaired VCF breakend pair.

        Paired breakends produced by :func:`varcode.transforms.pair_breakends`
        and single-row symbolic translocations (``<BND>``/``<TRA>`` without VCF
        breakend brackets or ``MATEID``/``PARID``) own both endpoints, so
        :attr:`gene_ids`, :attr:`genes`, and :attr:`transcripts` include the
        mate locus alongside the primary locus. Unpaired VCF breakend
        half-records stay anchored to their own record locus.
        """
        if (self.sv_type != "BND"
                or self.mate_contig is None
                or self.mate_start is None):
            return False
        if (str(self.mate_contig) == str(self.contig)
                and self.start <= self.mate_start <= self.end):
            return False
        if len(getattr(self, "source_variants", ())) > 1:
            return True
        if any(bracket in self.symbolic_alt for bracket in "[]"):
            return False
        info_keys = {str(key).lower() for key in (self.info or ())}
        return "mateid" not in info_keys and "parid" not in info_keys

    @property
    def gene_ids(self) -> list[str]:
        """Return IDs of all genes overlapping this structural variant (including
        the mate locus when :attr:`includes_mate_locus` is True)."""
        if self._gene_ids is None:
            self._check_that_genome_has_contig()
            ids = list(circular_origin.gene_ids_at_locus(
                self.genome, self.contig, self.start, self.end))
            if self.includes_mate_locus and self.mate_start is not None:
                mate_contig = str(self.mate_contig)
                try:
                    mate_ids = circular_origin.gene_ids_at_locus(
                        self.genome, mate_contig, self.mate_start, self.mate_start)
                except ValueError:
                    mate_ids = ()
                seen = set(ids)
                for gid in mate_ids:
                    if gid not in seen:
                        ids.append(gid)
                        seen.add(gid)
            self._gene_ids = ids
        return self._gene_ids

    @property
    def gene_names(self) -> list[str]:
        """Gene names at the same loci as the structural variant's gene IDs."""
        if not self.includes_mate_locus:
            return super().gene_names
        if self._gene_names is None:
            self._gene_names = list(dict.fromkeys(gene.name for gene in self.genes))
        return self._gene_names

    @property
    def genes(self) -> list[Any]:
        """Return Gene objects overlapping this structural variant (including
        the mate locus when :attr:`includes_mate_locus` is True)."""
        if self._genes is None:
            self._check_that_genome_has_contig()
            found = list(circular_origin.genes_at_locus(
                self.genome, self.contig, self.start, self.end))
            if self.includes_mate_locus and self.mate_start is not None:
                mate_contig = str(self.mate_contig)
                try:
                    mate_genes = circular_origin.genes_at_locus(
                        self.genome, mate_contig, self.mate_start, self.mate_start)
                except ValueError:
                    mate_genes = ()
                seen = {g.id for g in found}
                for gene in mate_genes:
                    if gene.id not in seen:
                        found.append(gene)
                        seen.add(gene.id)
            self._genes = found
        return self._genes

    @property
    def transcripts(self) -> list[Any]:
        """Return Transcript objects overlapping this structural variant (including
        the mate locus when :attr:`includes_mate_locus` is True)."""
        if self._transcripts is None:
            self._check_that_genome_has_contig()
            found = list(circular_origin.transcripts_at_locus(
                self.genome, self.contig, self.start, self.end))
            if self.includes_mate_locus and self.mate_start is not None:
                mate_contig = str(self.mate_contig)
                try:
                    mate_transcripts = circular_origin.transcripts_at_locus(
                        self.genome, mate_contig, self.mate_start, self.mate_start)
                except ValueError:
                    mate_transcripts = ()
                seen = {t.id for t in found}
                for tx in mate_transcripts:
                    if tx.id not in seen:
                        found.append(tx)
                        seen.add(tx.id)
            self._transcripts = found
        return self._transcripts

    @property
    def length(self) -> Optional[int]:
        """Length of the SV span in reference coordinates, when
        well-defined. Breakends and complex calls have no single
        established reference span and return ``None``."""
        if self.sv_type in ("BND", "CPX"):
            return None
        if self.sv_type == "INS":
            # Pure insertion: the length is the inserted sequence's
            # length, not an interval on the reference. Callers that
            # need the ref-coord span see 0 (INS is zero-width on ref).
            return 0
        return abs(self.affected_end - self.affected_start) + 1

    @property
    def short_description(self) -> str:
        if self.sv_type == "CPX":
            return f"Complex variant at {self.contig}:{self.start}-{self.end}"
        if self.sv_type == "BND":
            if self.mate_contig is None:
                # Single breakend, or a symbolic BND with no mate.
                return "BND(%s:%d)" % (self.contig, self.start)
            mate = "%s:%s" % (self.mate_contig, self.mate_start)
            return "BND(%s:%d -> %s)" % (self.contig, self.start, mate)
        return "%s(%s:%d-%d)" % (
            self.sv_type, self.contig, self.start, self.end)

    def __str__(self) -> str:
        if self.sv_type == "CPX":
            # Keep distinct assemblies and original alternate alleles identifiable.
            alt = "" if self._sv_alt == "<CPX>" else f", ALT={self._sv_alt}"
            return f"{self.short_description} ({self.reference_name}{alt})"
        return self.__repr__()

    def __repr__(self) -> str:
        return (
            "StructuralVariant(contig=%r, start=%d, end=%d, "
            "sv_type=%r, alt=%r, reference_name=%r)"
        ) % (
            self.contig, self.start, self.end,
            self.sv_type, self._sv_alt, self.reference_name)

    @property
    def svclaim(self) -> Optional[str]:
        """VCF 4.5 evidence claim (``'D'``, ``'J'``, or ``'DJ'``), or ``None`` when absent."""
        value = self.info.get("svclaim")
        if value is None:
            value = self.info.get("SVCLAIM")
        return str(value).upper() if value not in (None, "") else None

    @property
    def is_copy_number_only(self) -> bool:
        """True when the record only claims copy-number abundance, without an exact junction (#979)."""
        return self.sv_type == "CNV" or (
            self.sv_type in ("DEL", "DUP") and self.svclaim == "D"
        )

    @property
    def imprecise(self) -> bool:
        """Whether an explicit flag or a breakpoint/length interval indicates uncertainty."""
        if (self.info.get("imprecise") or self.info.get("IMPRECISE")
                or self.ci_start not in (None, (0, 0))
                or self.ci_end not in (None, (0, 0))
                or self.ci_len not in (None, (0, 0))):
            return True
        if any(key in self.info for key in ("CIPOS", "CIEND", "CILEN")):
            from .sv_allele_parser import confidence_interval
            for key in ("CIPOS", "CIEND", "CILEN"):
                if key in self.info and confidence_interval(self.info, key) not in (None, (0, 0)):
                    return True
        return False

    def structural_fields(self) -> tuple[object, ...]:
        """Allele-defining fields beyond the locus, REF, ALT and mate contig.

        Both record equality and cross-format matching use these fields.
        A symbolic breakend or inversion can specify its orientation in INFO.
        """
        from .sv_allele_parser import breakend_sides, decode_breakend_info_sides, insertion_evidence
        sides = None
        if self.sv_type in ("BND", "INV") and not breakend_sides(self.alt):
            sides = decode_breakend_info_sides(self.info)
        return (
            self.sv_type, self.affected_start, self.affected_end,
            self.mate_start, self.mate_orientation, sides, self.alt_assembly,
            self.ci_start, self.ci_end, self.ci_len, self.imprecise, self.svclaim,
            insertion_evidence(self.info) if self.sv_type == "INS" else None,
        )

    def __eq__(self, other) -> bool:
        if self is other:
            return True
        if not isinstance(other, StructuralVariant):
            return False
        return (
            Variant.__eq__(self, other)
            and self.mate_contig == other.mate_contig
            and self.structural_fields() == other.structural_fields())

    def __hash__(self) -> int:
        return Variant.__hash__(self)

    def to_dict(self):
        """Constructor state and input labels, retaining every SV field."""
        state: dict[str, Any] = dict(
            contig=self.original_contig,
            start=self.original_start,
            sv_type=self.sv_type,
            end=self.end,
            affected_start=self.affected_start,
            affected_end=self.affected_end,
            alt=self._sv_alt,
            ref=self.original_ref,
            mate_contig=self.mate_contig,
            mate_start=self.mate_start,
            mate_orientation=self.mate_orientation,
            ci_start=self.ci_start,
            ci_end=self.ci_end,
            ci_len=self.ci_len,
            alt_assembly=self.alt_assembly,
            info=self.info,
            genome=self.genome,
            original_reference_name=self.original_reference_name,
            original_genome_was_ucsc=self.original_genome_was_ucsc,
            original_genome=(self.original_genome if isinstance(self.original_genome, (str, int)) else None),
            normalize_contig_names=self.normalize_contig_names,
            convert_ucsc_contig_names=self.convert_ucsc_contig_names)
        if self.chrm_is_rcrs:
            state["chrm_is_rcrs"] = True
        if self.source_variants:
            # Manual pairs may reuse this record as a half. Serialize that
            # original as an independent, unpaired record to avoid a cycle.
            state["source_variants"] = tuple(
                StructuralVariant(**state) if source is self else source
                for source in self.source_variants)
        return state
