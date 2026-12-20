"""Validated placement of literal alleles on another assembly."""

from __future__ import annotations

from bisect import bisect_left
from dataclasses import dataclass
from typing import Literal

from orfdata.liftover import ChainFile, Liftover
from orfdata.model import normalize_contig

from .contigs import annotation_contig_name
from .genome import Genome
from .nucleotides import reverse_complement
from .variant import Variant
from .variant_collection import RecordMetadataDict, VariantCollection

Placement = tuple[str, str, int, int]
Status = Literal["mapped", "identity", "unmapped", "partial", "ambiguous",
                 "reference_unavailable", "reference_mismatch", "unsupported"]


@dataclass(frozen=True, slots=True)
class LiftoverResult:
    """Outcome for one input allele, including unsuccessful placements.

    Attributes
    ----------
    original : Variant
        Source allele with its original and trimmed spelling.
    target_genome : Genome
        Target reference, even on failure.
    resource : orfdata.liftover.Liftover or None
        Source and target builds, chain name and SHA-256. None for identity.
    status : str
        Only ``mapped`` and ``identity`` have a target allele.
    placements : tuple
        Candidate (contig, strand, start, end) intervals, 1-based inclusive.
        For insertions the interval contains both bases flanking the cut.
    variant : Variant or None
        Validated target allele in forward orientation, or None.
    reason : str
        Explanation on failure, empty on success.
    """

    original: Variant
    target_genome: Genome
    resource: Liftover | None
    status: Status
    placements: tuple[Placement, ...] = ()
    variant: Variant | None = None
    reason: str = ""


@dataclass(frozen=True, slots=True)
class LiftoverBatch:
    """Collection liftover with one result per input allele, in input order.

    Attributes
    ----------
    original : VariantCollection
        Original records, including metadata and spanning-deletion placeholders.
    results : tuple of LiftoverResult
        All successes and failures. Empty for an empty collection.
    mapped : VariantCollection
        Successful alleles with source metadata. Colliding records stay distinct.
        Source-coordinate ``*`` placeholders remain on ``original`` only.
    """

    original: VariantCollection
    results: tuple[LiftoverResult, ...]
    mapped: VariantCollection


def chain_placements(
        chain: ChainFile, contig: str, start: int, end: int,
) -> tuple[tuple[Placement, ...], bool]:
    """Return all full placements and whether a block partially overlaps.

    ORFdata's locate() filters out competing contigs if exactly one
    same-contig hit exists (openvax/orfdata#253). Use its parsed block
    index until the unfiltered public query is available. Chain offsets
    are zero-based, with exclusive ends on both strands.
    """
    source = normalize_contig(contig, chain.liftover.source_build)
    starts, widest, blocks = chain._index.get(source, ((), 0, ()))
    low = start - 1
    hits: set[Placement] = set()
    partial = False
    for i in range(bisect_left(starts, low - widest + 1), bisect_left(starts, end)):
        left, right, target, strand, offset, size = blocks[i]
        if right <= low:
            continue
        if left > low or right < end:
            partial = True
            continue
        a, b = offset + low - left, offset + end - left
        if strand == "-":
            a, b = size - b, size - a
        hits.add((target, strand, a + 1, b))
    return tuple(sorted(hits)), partial


def lift_variant(
        original: Variant, target: Genome, chain: ChainFile | None) -> LiftoverResult:
    """Place the entire trimmed change or both insertion flanks in one block."""
    if not isinstance(target, Genome):
        raise TypeError("target_genome must be a varcode.Genome with genomic DNA")
    source_build = getattr(original.genome, "assembly", None) or original.reference_name
    target_build = getattr(target, "assembly", None) or target.reference_name
    resource = chain.liftover if chain is not None else None
    if source_build == target_build:
        if chain is not None:
            raise ValueError("Do not supply a chain for the same assembly")
    elif resource is None or (resource.source_build, resource.target_build) != (
            source_build, target_build):
        raise ValueError(f"Expected a chain from {source_build} to {target_build}")

    placements: tuple[Placement, ...] = ()

    def failure(status: Status, reason: str) -> LiftoverResult:
        return LiftoverResult(original, target, resource, status, placements, reason=reason)

    if getattr(original, "is_structural", False):
        return failure("unsupported", "Structural events require mapping all adjacencies")
    ref, alt = original.ref, original.alt
    if not (ref or alt) or set(ref + alt) - set("ACGT"):
        return failure("unsupported", "Expected a nonempty change with unambiguous DNA")
    contig = annotation_contig_name(
        original.contig, source_build, chrm_is_rcrs=original.chrm_is_rcrs)
    start, end = original.start, original.end if ref else original.start + 1
    if chain is None:
        placements = ((contig, "+", start, end),)
    else:
        placements, partial = chain_placements(chain, contig, start, end)
        if not placements:
            if partial:
                return failure("partial", "No single alignment block covers the interval")
            return failure("unmapped", "No aligned bases")
        if len(placements) != 1:
            return failure("ambiguous", "Multiple full placements")

    chrom, strand, low, high = placements[0]
    expected = ref
    try:
        source = original.genome
        if not ref:
            # Empty REF gives no way to validate a cut on its own.
            if not isinstance(source, Genome):
                source = Genome(source)
            expected = source.sequence(contig, start, end)
            if len(expected) != 2 or set(expected) - set("ACGT"):
                return failure("reference_unavailable", "Source insertion flanks unavailable")
        if isinstance(source, Genome) and source.fasta is not None and original.original_ref:
            first = original.original_start
            last = first + len(original.original_ref) - 1
            bases = source.sequence(contig, first, last)
            if len(bases) != len(original.original_ref) or set(bases) - set("ACGT"):
                return failure("reference_unavailable", "Source reference unavailable or ambiguous")
            if bases != original.original_ref:
                return failure("reference_mismatch", "Source REF disagrees with source FASTA")
        observed = target.sequence(chrom, low, high)
    except (ValueError, KeyError) as error:
        return failure("reference_unavailable", str(error))
    if len(observed) != len(expected) or set(observed) - set("ACGT"):
        return failure("reference_unavailable", "Target reference unavailable or ambiguous")
    if strand == "-":
        expected = reverse_complement(expected)
        ref, alt = reverse_complement(ref), reverse_complement(alt)
    if observed != expected:
        return failure("reference_mismatch", f"Expected {expected}, found {observed}")
    lifted = Variant(chrom, low, ref, alt, genome=target, normalize_contig_names=False)
    return LiftoverResult(original, target, resource, "mapped" if chain else "identity",
                          placements, lifted)


def lift_collection(
        collection: VariantCollection, target: Genome, chain: ChainFile | None) -> LiftoverBatch:
    """Keep source metadata associated with each record through target collisions."""
    results = tuple(lift_variant(v, target, chain) for v in collection)
    mapped = [r.variant for r in results if r.variant is not None]
    metadata = {}
    for source, records in collection.source_to_metadata_dict.items():
        pairs = [(r.variant, records[r.original]) for r in results
                 if r.variant is not None and r.original in records]
        metadata[source] = RecordMetadataDict.from_records(pairs, distinct=False)
    return LiftoverBatch(collection, results, VariantCollection(
        mapped, distinct=False, sort_key=None, sources=collection.sources,
        source_to_metadata_dict=metadata))
