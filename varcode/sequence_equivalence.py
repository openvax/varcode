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

"""Compare the forward DNA spelled by two local haplotypes."""

from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from numbers import Integral
import re
from typing import Literal, NamedTuple

from .contigs import allele_contig
from .genome_sequence import reference_range
from .genomic_layout import GenomicLayout, LayoutSegment, SequenceUnavailable, UnsupportedLayoutEdit
from .structural_variant import Breakend, COMPLEX_VARIANT_REASON, StructuralVariant
from .variant import Variant


@dataclass(frozen=True, slots=True)
class SequenceComparison:
    """Result of comparing DNA across a local interval or an oriented junction.

    Inspect ``status`` explicitly. Truth testing raises TypeError so an
    unresolved result cannot be mistaken for either a match or a difference.

    Attributes
    ----------
    status : {"equivalent", "different", "unresolved"}
        Exact DNA comparison, or unresolved when either allele sequence is unknown.
    reason : str or None
        Diagnostic for an unresolved comparison.
    contig : str or None
        Assembly-specific annotation name for the common contig.
    start, end : int or None
        One-based inclusive reference bounds, including any input padding.
    left_sequence, right_sequence : str or None
        For junctions, DNA in the same traversal direction between shared
        anchors. Single-contig bounds are absent for these comparisons.
        For local edits, forward DNA after editing. An empty string
        is a complete deletion. Unresolved results have no sequences or bounds.
    """

    status: Literal["equivalent", "different", "unresolved"]
    reason: str | None = None
    contig: str | None = None
    start: int | None = None
    end: int | None = None
    left_sequence: str | None = field(default=None, repr=False)
    right_sequence: str | None = field(default=None, repr=False)

    def __bool__(self) -> bool:
        raise TypeError("Check SequenceComparison.status explicitly")


def resolved_insertion_sequence(variant: StructuralVariant) -> str:
    """Return the unambiguous inserted DNA for a precise ``INS`` structural variant."""
    from .sv_allele_parser import insertion_evidence
    length, primary, alternate = insertion_evidence(variant.info)
    assembly = variant.alt_assembly or primary or alternate
    if not assembly:
        raise SequenceUnavailable("INS lacks an assembled sequence")
    if ((length is not None and length != len(assembly))
            or any(seq and seq.upper() != assembly.upper()
                   for seq in (variant.alt_assembly, primary, alternate))):
        raise SequenceUnavailable("Conflicting insertion sequence or length")
    return assembly


def edit_span(variant: Variant) -> tuple[int, int]:
    """Return the inclusive edit span (anchor for INS) or reject an uncertain path."""
    if not isinstance(variant, StructuralVariant):
        return variant.start, variant.end
    kind = variant.sv_type
    if kind == "CPX":
        raise UnsupportedLayoutEdit(COMPLEX_VARIANT_REASON)
    if kind not in ("DEL", "DUP", "INV", "INS"):
        raise UnsupportedLayoutEdit(f"{kind} does not specify a single local path")
    if variant.is_copy_number_only:
        raise UnsupportedLayoutEdit(f"Copy-number-only {kind} (SVCLAIM=D) lacks an exact junction")
    if variant.imprecise:
        raise UnsupportedLayoutEdit(f"Imprecise {kind} breakpoint")
    if variant.is_breakend_pair:
        # Only a direct DEL join specifies a complete local deletion.
        junction = resolved_breakend(variant)
        if kind != "DEL" or junction is None or junction.inserted_sequence != "":
            raise UnsupportedLayoutEdit("Paired breakends do not specify a pure deletion")
    elif variant.mate_contig is not None or variant.mate_start is not None or variant.mate_orientation:
        raise UnsupportedLayoutEdit("Breakend junctions require an explicit local path")
    if kind == "INS":
        if not (variant.start == variant.end == variant.affected_start == variant.affected_end):
            raise UnsupportedLayoutEdit("INS does not specify a single cut")
        resolved_insertion_sequence(variant)
        return variant.start, variant.start
    if variant.alt_assembly:
        raise UnsupportedLayoutEdit(f"{kind} has additional sequence of unknown placement")
    # VCF 4.2 defines DUP as elevated copy number. Only DUP:TANDEM
    # places the copy immediately beside the original.
    if kind == "DUP" and variant.symbolic_alt.upper() != "<DUP:TANDEM>":
        raise UnsupportedLayoutEdit("DUP requires an explicit tandem placement")
    if kind == "INV" and len(variant.junctions) != 2:
        raise UnsupportedLayoutEdit("A single inversion junction leaves the other end unknown")
    return variant.affected_start, variant.affected_end


class LocalEdit(NamedTuple):
    """One forward-strand replacement, independent of the caller's encoding.

    Attributes
    ----------
    reference_name, contig : str
        Reference assembly and normalized chromosome.
    start0, end0 : int
        Zero-based, half-open reference slice. An insertion after one-based
        position P has ``start0 == end0 == P``.
    alt : str or None
        Replacement DNA. An empty string removes the slice. None means the
        inserted bases are unknown or ambiguous, even if the length is known.
    """

    reference_name: str | None
    contig: str
    start0: int
    end0: int
    alt: str | None

    @property
    def retained_flanks(self) -> tuple[Breakend, Breakend] | None:
        """One-based flanks in genomic order, or None without a left anchor.

        The right boundary is a coordinate prediction. The contig length
        and sequence are never fetched. Bases in ``alt`` lie between the two
        flanks, so a direct join requires ``alt == ""``.
        """
        if self.start0 < 1:
            return None
        return (Breakend(self.contig, self.start0, "left"),
                Breakend(self.contig, self.end0 + 1, "right"))


def local_edit(variant: Variant) -> LocalEdit | None:
    """Describe a single reference slice and its replacement without fetching DNA.

    Parameters
    ----------
    variant : Variant or StructuralVariant
        A normalized literal allele or a structural call. Structural deletions
        use the inclusive affected interval, excluding any VCF padding base.

    Returns
    -------
    LocalEdit or None
        With known replacement bases, apply as
        ``dna[:edit.start0] + edit.alt + dna[edit.end0:]``. Return None for
        null alleles, uncertain breakpoints or events that require a choice of path or
        reference sequence to describe. A precise insertion can have a
        known cut and unknown sequence.
    """
    build = getattr(variant, "reference_name", None)
    contig = allele_contig(variant.contig, build, getattr(variant, "chrm_is_rcrs", False))
    if not isinstance(variant, StructuralVariant):
        # Transcript models also accept pre-trimmed nucleotide records
        # without a live genome. Never read symbolic ALT as nucleotides.
        if getattr(variant, "is_structural", False):
            return None
        ref, bases = variant.trimmed_ref, variant.trimmed_alt
        if not ref and not bases:
            return None
        left = variant.trimmed_base1_start - 1 if ref else variant.trimmed_base1_start
        if bases and bases not in ("A", "C", "G", "T") and re.search("[^ACGT]", bases):
            bases = None
        return LocalEdit(build, contig, left, left + len(ref), bases)

    if variant.sv_type not in ("INS", "DEL"):
        return None
    try:
        low, high = edit_span(variant)
    except SequenceUnavailable:
        # A known cut can have missing or contradictory sequence evidence.
        return LocalEdit(build, contig, variant.start, variant.start, None)
    except UnsupportedLayoutEdit:
        return None
    if variant.sv_type == "DEL":
        return LocalEdit(build, contig, low - 1, high, "") if low <= high else None
    bases: str | None = resolved_insertion_sequence(variant)
    if not bases or not re.fullmatch("[ACGTacgt]+", bases):
        bases = None
    elif not bases.isupper():
        bases = bases.upper()
    return LocalEdit(build, contig, low, low, bases)


class AlleleJunction(NamedTuple):
    """Two oriented retained bases and the DNA between them, in traversal order.

    Attributes
    ----------
    first, second : Breakend
        One-based retained bases. Each end names the genomic side kept,
        or None when the record leaves that side unknown.
    inserted_sequence : str or None
        Intervening bases, an empty string for a direct join, or None if unknown.
    """

    first: Breakend
    second: Breakend
    inserted_sequence: str | None

    def reversed(self) -> "AlleleJunction":
        """Traverse from the other end, reverse-complementing known DNA."""
        from .nucleotides import reverse_complement
        bases = self.inserted_sequence
        return AlleleJunction(self.second, self.first, reverse_complement(bases) if bases else bases)


def allele_junctions(variant: Variant) -> tuple[AlleleJunction, ...]:
    """Describe retained DNA ends without fetching the intervening reference.

    Parameters
    ----------
    variant : Variant or StructuralVariant
        Literal or structural allele, including paired breakends.

    Returns
    -------
    tuple of AlleleJunction
        Flanks and replacement bases for a local edit, or the structural
        record's oriented junctions. Empty for an uncertain position, missing
        anchor or absent junction. An unknown insertion remains None.
    """
    if isinstance(variant, StructuralVariant):
        if variant.imprecise:
            return ()
        if variant.sv_type not in ("INS", "DEL") or variant.source_variants:
            return tuple(AlleleJunction(a, b, variant.junction_inserted_sequence((a, b)))
                         for a, b in variant.junctions if min(a.position, b.position) > 0)
    edit = local_edit(variant)
    if edit is None:
        return ()
    flanks = edit.retained_flanks
    return (AlleleJunction(*flanks, edit.alt),) if flanks else ()


def as_literal_variant(variant: Variant, *, max_ref_bases: int) -> Variant | None:
    """Recover a precise local allele within an explicit reference lookup budget.

    Parameters
    ----------
    variant : Variant or StructuralVariant
        A literal allele or a structural insertion or deletion.
    max_ref_bases : int
        Maximum number of deleted reference bases to read, checked before
        any lookup. Zero permits assembled insertions and existing literals.

    Returns
    -------
    Variant or None
        An existing literal is returned unchanged. A converted insertion
        uses the preceding one-based anchor and a deletion uses its first
        removed base. Returns None for unknown or conflicting alleles, an
        excessive interval or incomplete or ambiguous reference sequence.

    Raises
    ------
    ValueError
        The lookup bound is not a nonnegative integer.
    """
    if isinstance(max_ref_bases, bool) or not isinstance(max_ref_bases, Integral) or max_ref_bases < 0:
        raise ValueError("max_ref_bases must be a nonnegative integer")
    edit = local_edit(variant)
    if edit is None or edit.alt is None:
        return None
    if not isinstance(variant, StructuralVariant):
        return variant
    length = edit.end0 - edit.start0
    if length > max_ref_bases or edit.start0 < 0:
        return None
    start = edit.start0
    ref = ""
    if length:
        start += 1
        ref = reference_range(variant.genome, edit.contig, start, edit.end0).upper()
        if len(ref) != length or re.search("[^ACGT]", ref):
            return None
    elif start < 1:
        return None
    return Variant(
        variant.original_contig, start, ref, edit.alt, genome=variant.genome,
        source_variants=(variant,),
        normalize_contig_names=variant.normalize_contig_names,
        convert_ucsc_contig_names=variant.convert_ucsc_contig_names,
        original_reference_name=variant.original_reference_name,
        original_genome_was_ucsc=variant.original_genome_was_ucsc,
        original_genome=variant.original_genome, chrm_is_rcrs=variant.chrm_is_rcrs)


def resolved_breakend(variant: StructuralVariant) -> AlleleJunction | None:
    """Order one precise breakend junction independently of caller IDs."""
    if variant.sv_type != "BND" and not (
            variant.is_breakend_pair and variant.sv_type in ("DEL", "DUP", "INV")):
        return None
    if variant.alt_assembly or any(row.alt_assembly for row in variant.source_variants):
        return None
    joins = allele_junctions(variant)
    if len(joins) != 1:
        return None
    a, b, bases = joins[0]
    if not a.keeps or not b.keeps or bases is None or re.search("[^ACGT]", bases):
        return None
    build = variant.reference_name
    first = a._replace(contig=allele_contig(a.contig, build, variant.chrm_is_rcrs))
    second = b._replace(contig=allele_contig(b.contig, build, variant.chrm_is_rcrs))
    junction = AlleleJunction(first, second, bases)
    # Sort by side before position so a shift cannot flip a local junction.
    return min((junction, junction.reversed()), key=lambda j: (
        j.first.contig, j.first.keeps, j.first.position, j.inserted_sequence))


def allele_key(variant: Variant) -> tuple[object, ...]:
    """Identify a single DNA edit across record formats without loading a FASTA.

    Parameters
    ----------
    variant : Variant or StructuralVariant
        A record on its declared reference assembly. Literal alleles already
        have shared flanks trimmed by :class:`Variant`.

    Returns
    -------
    tuple
        Hashable comparison key scoped to the reference and contig. A resolved
        insertion uses the preceding one-based position and inserted bases.
        A deletion uses the interval removed from that reference.
        A direct paired DEL shares that key. Other fully specified breakend
        pairs use both retained ends and oriented inserted DNA, independent
        of which end is reported first. One INV edge remains a single edge.
        Other literal replacements retain both alleles. Unresolved structural
        calls retain their structural fields, including breakpoint uncertainty.

    Notes
    -----
    Assumes valid REF on the declared assembly. The key is intended for
    in-memory grouping. Matching unresolved calls leave their sequence unknown.
    Use :func:`compare_variant_sequences` for reference validation, shifted
    repeats, or comparisons between different paths through the same locus.
    """
    checksum = getattr(getattr(variant, "genome", None), "sequence_sha256", None)
    edit = local_edit(variant)
    if edit is not None and edit.alt is not None:
        # A symbolic deletion carries only padding in REF. The removed
        # interval identifies it on the declared reference.
        ref = variant.trimmed_ref if edit.start0 != edit.end0 and edit.alt else ""
        return (edit, checksum, ref)

    if not isinstance(variant, Variant):
        # An opaque structural adapter has no portable record identity.
        return (id(variant),)
    build = variant.reference_name
    contig = allele_contig(variant.contig, build, variant.chrm_is_rcrs)
    locus = (build, checksum, contig)
    if not isinstance(variant, StructuralVariant):
        return (*locus, variant.start, variant.end, variant.ref, variant.alt)
    junction = resolved_breakend(variant)
    if junction is not None:
        return (build, checksum, junction)
    alt = variant.alt
    mate = variant.mate_contig
    if mate is not None:
        mate = allele_contig(mate, build, variant.chrm_is_rcrs)
        if variant.sv_type == "BND":
            from .sv_allele_parser import breakend_local_allele
            alt = breakend_local_allele(alt)
    # Unresolved pairs can have identical primary rows but different
    # remote alleles. Preserve both observations in the fallback identity.
    key = (*locus, variant.start, variant.end, variant.ref, alt, mate,
           variant.structural_fields())
    return (*key, variant.source_variants) if variant.is_breakend_pair else key


def overlap_lookup_loci(variant: Variant) -> tuple[tuple[str, int], ...]:
    """Reference ``(contig, pos)`` points guaranteed to intersect any indexed match (#982).

    Uses the same local-edit or breakend-junction identity as :func:`allele_key`
    so matched-normal overlap lookup is symmetric across single breakends and
    paired typed events (INV, DUP, DEL with insertion).
    """
    edit = local_edit(variant)
    if edit is not None and edit.alt is not None:
        pos = edit.start0 + 1 if edit.start0 < edit.end0 else edit.start0
        return ((edit.contig, pos),)
    build = variant.reference_name
    if isinstance(variant, StructuralVariant):
        junction = resolved_breakend(variant)
        if junction is not None:
            first = (junction.first.contig, junction.first.position)
            second = (junction.second.contig, junction.second.position)
            return (first,) if first == second else (first, second)
        if variant.breakpoints:
            return tuple(dict.fromkeys(
                (allele_contig(c, build, variant.chrm_is_rcrs), p)
                for c, p in variant.breakpoints
            ))
    contig = allele_contig(variant.contig, build, variant.chrm_is_rcrs)
    return ((contig, getattr(variant, "affected_start", variant.start)),)


def realize_haplotype(
        edits: list[tuple[int, int, Variant]], reference: str, start: int,
) -> str:
    """Splice independent, non-overlapping layout edits into one forward sequence."""
    parts = []
    cursor = start
    for low, high, variant in sorted(edits, key=lambda edit: edit[0]):
        offset, ref = variant.original_start, variant.original_ref
        if isinstance(variant, StructuralVariant):
            if variant.is_breakend_pair:
                # The combined span may start at the opposite anchor from
                # the record whose REF was kept. Validate the source loci.
                for row in variant.source_variants:
                    if row.ref != "N" and reference[row.start - start] != row.ref.upper():
                        raise UnsupportedLayoutEdit(f"REF mismatch at {row.contig}:{row.start}")
                ref = ""
            offset = variant.info.get("ref_start", offset)
            # N is a placeholder. Sniffles 1 DEL can supply read bases in
            # REF opposite N, while pbsv 2.0.1 supplies the deleted interval.
            if ref == "N" or (variant.sv_type == "DEL" and variant.alt == "N"):
                ref = ""
            elif variant.sv_type == "DEL" and len(ref) > 1 and not variant.alt.startswith("<"):
                offset = low
        if ref and reference[offset - start:offset - start + len(ref)] != ref.upper():
            raise UnsupportedLayoutEdit(f"REF mismatch at {variant.contig}:{offset}")
        if not variant.ref and not variant.alt:
            continue
        if low < cursor:
            raise UnsupportedLayoutEdit(f"Overlapping edits at {variant.contig}:{low}")
        parts.append(reference[cursor - start:low - start])
        # A separate slice per edit accepts aliases without changing any
        # source record and avoids repeatedly splitting a growing layout.
        segment = LayoutSegment(
            variant.contig, low, high, sequence=reference[low - start:high - start + 1])
        layout = GenomicLayout((segment,)).apply_variants((variant,))
        parts.append(layout.materialize().upper())
        cursor = high + 1
    parts.append(reference[cursor - start:])
    sequence = "".join(parts)
    if re.search("[^ACGT]", sequence):
        raise SequenceUnavailable("Realized DNA contains ambiguous bases")
    return sequence


def compare_variant_sequences(
        left: Variant | Iterable[Variant],
        right: Variant | Iterable[Variant],
        *,
        sequence_provider: Callable[[str, int, int], str] | None = None,
) -> SequenceComparison:
    """Compare the forward DNA sequences of two local allele paths.

    Parameters
    ----------
    left, right : Variant or iterable of Variant
        Each side describes one molecule. Supply only edits known or
        hypothesized to be in cis. An empty side denotes the reference.
        Supports small alleles, DEL, DUP:TANDEM, complete INV and assembled
        INS. A plain DUP does not specify where to place the new copy.
    sequence_provider : callable, optional
        Return forward DNA for (contig, start, end), one-based inclusive.
        Use the same assembly as the inputs. Return an empty string for
        missing sequence. Defaults to reference_range on the input genomes.

    Returns
    -------
    SequenceComparison
        Equivalent or different over the union of both input spans, or
        unresolved for missing or ambiguous DNA, conflicting REF, uncertain
        breakpoints, unsupported rearrangements, overlapping edits (including
        insertion anchors), incompatible loci or two empty sides.
        Matching DNA can arise from different allele structures. The comparison
        does not infer phase, genotype, event history or an expressed product.

    Raises
    ------
    TypeError
        An input is not a variant or iterable of variants. Unexpected
        errors from a caller-supplied provider propagate.
    """
    if isinstance(left, (str, bytes)) or isinstance(right, (str, bytes)):
        raise TypeError("Expected a Variant or an iterable of Variant objects")
    sides = tuple((side,) if isinstance(side, Variant) else tuple(side) for side in (left, right))
    variants = sides[0] + sides[1]
    if not variants:
        return SequenceComparison("unresolved", "Two empty haplotypes have no locus")
    if not all(isinstance(v, Variant) for v in variants):
        raise TypeError("Expected a Variant or an iterable of Variant objects")
    assemblies = {getattr(v.genome, "assembly", v.reference_name) for v in variants}
    if len(assemblies) != 1:
        return SequenceComparison("unresolved", "Different reference assemblies")
    assembly = assemblies.pop()
    contigs = {allele_contig(v.contig, assembly, v.chrm_is_rcrs)
               for v in variants}
    if len(contigs) != 1:
        return SequenceComparison("unresolved", "Different contigs")
    contig = contigs.pop()
    try:
        paths = [[(*edit_span(v), v) for v in side] for side in sides]
    except (SequenceUnavailable, UnsupportedLayoutEdit) as exc:
        return SequenceComparison("unresolved", str(exc))
    edits = paths[0] + paths[1]
    start = min(min(low, v.original_start) for low, _, v in edits)
    end = max(max(high, v.info.get("ref_start", high)) if isinstance(v, StructuralVariant)
              else max(high, v.original_start + len(v.original_ref) - 1) for _, high, v in edits)
    for _, _, v in edits:
        if isinstance(v, StructuralVariant) and v.is_breakend_pair:
            end = max(end, *(row.start for row in v.source_variants))
    if start < 1 or any(high < low for low, high, _ in edits):
        return SequenceComparison("unresolved", "Invalid linear reference interval")

    try:
        reference = comparison_reference(variants, contig, start, end, sequence_provider)
        a, b = (realize_haplotype(path, reference, start) for path in paths)
    except (SequenceUnavailable, UnsupportedLayoutEdit) as exc:
        return SequenceComparison("unresolved", str(exc))
    return SequenceComparison(
        "equivalent" if a == b else "different", contig=contig, start=start, end=end,
        left_sequence=a, right_sequence=b)


def comparison_reference(variants, contig, start, end, sequence_provider) -> str:
    """Fetch one complete interval on which the input reference sources agree."""
    if sequence_provider is None:
        genomes = {id(v.genome): v.genome for v in variants}
        sequences = {reference_range(g, contig, start, end).upper() for g in genomes.values()}
        sequences.discard("")
        if len(sequences) > 1:
            raise SequenceUnavailable("Input genomes disagree on reference DNA")
        reference = next(iter(sequences), "")
    else:
        reference = sequence_provider(contig, start, end).upper()
    # An N excised on both paths cannot affect either product. Check for
    # ambiguous bases after editing, but require the full interval up front.
    if len(reference) != end - start + 1:
        raise SequenceUnavailable(f"Missing reference DNA at {contig}:{start}-{end}")
    return reference


def compare_junction_sequences(
        left: StructuralVariant,
        right: StructuralVariant,
        *,
        max_shift_bp: int,
        sequence_provider: Callable[[str, int, int], str] | None = None,
) -> SequenceComparison:
    """Compare two precise DNA junctions across a possible microhomology shift.

    Parameters
    ----------
    left, right : StructuralVariant
        BND records or paired events (including typed DEL, DUP and INV
        junctions) on the same assembly. Both retained
        sides and the intervening DNA must be known.
    max_shift_bp : int
        Maximum difference in one-based retained positions at each end.
        Zero compares only identical placements. Each reference request
        spans at most this many bases plus one anchor.
    sequence_provider : callable, optional
        Forward reference DNA for (contig, start, end), one-based inclusive.
        Defaults to reference_range on the inputs. Return "" for missing DNA.

    Returns
    -------
    SequenceComparison
        Equivalent or different DNA traversing the join between common
        retained anchors. Incompatible ends, excessive shifts, conflicting
        REF, missing coverage and ambiguous calls are unresolved. A match
        establishes neither the rest of a rearrangement nor its RNA product.

    Raises
    ------
    ValueError
        The requested shift bound is not a nonnegative integer.
    TypeError
        Either input is not a structural variant.
    """
    from .nucleotides import reverse_complement

    if isinstance(max_shift_bp, bool) or not isinstance(max_shift_bp, Integral) or max_shift_bp < 0:
        raise ValueError("max_shift_bp must be a nonnegative integer")
    if not isinstance(left, StructuralVariant) or not isinstance(right, StructuralVariant):
        raise TypeError("Expected two StructuralVariant objects")
    if left.reference_name != right.reference_name:
        return SequenceComparison("unresolved", "Different reference assemblies")
    a, b = resolved_breakend(left), resolved_breakend(right)
    if a is None or b is None or a.inserted_sequence is None or b.inserted_sequence is None:
        return SequenceComparison("unresolved", "Expected two fully specified breakend junctions")

    # Both paths start and finish on the same retained reference bases.
    # Only the short interval between placements on each arm is needed.
    paths = [[a.inserted_sequence], [b.inserted_sequence]]
    for index, ends in enumerate(((a.first, b.first), (a.second, b.second))):
        x, y = ends
        if x.contig != y.contig or x.keeps != y.keeps:
            return SequenceComparison("unresolved", "Different contigs or retained sides")
        low, high = sorted((x.position, y.position))
        if high - low > max_shift_bp:
            return SequenceComparison("unresolved", "Junction shift exceeds max_shift_bp")
        try:
            dna = comparison_reference((left, right), x.contig, low, high, sequence_provider)
        except SequenceUnavailable as exc:
            return SequenceComparison("unresolved", str(exc))
        if re.search("[^ACGT]", dna):
            return SequenceComparison("unresolved", "Ambiguous reference DNA at junction")
        for path, end, variant in zip(paths, ends, (left, right)):
            offset = end.position - low
            for row in variant.source_variants or (variant,):
                contig = allele_contig(row.contig, row.reference_name, row.chrm_is_rcrs)
                if (contig == end.contig and row.start == end.position
                        and row.ref.upper() not in ("N", dna[offset])):
                    return SequenceComparison("unresolved", f"REF mismatch at {contig}:{row.start}")
            flank = dna[:offset + 1] if end.keeps == "left" else dna[offset:]
            if (index == 0) != (end.keeps == "left"):
                flank = reverse_complement(flank)
            if index == 0:
                path.insert(0, flank)
            else:
                path.append(flank)
    first, second = ("".join(path) for path in paths)
    return SequenceComparison(
        "equivalent" if first == second else "different", left_sequence=first, right_sequence=second)
