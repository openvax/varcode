"""Conditional interpretation of one transcript path on one chromosome copy."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass, replace

from pyensembl import Transcript

from .effect_hypotheses import ClassifiedOutcome, RealizedTranscriptProduct
from .effects.codon_tables import codon_table_for_transcript
from .mutant_transcript import MutantTranscript
from .nucleotides import STANDARD_NUCLEOTIDES, reverse_complement
from .product_comparison import (
    ProductComparison, compare_transcript_products, mapped_bases, partial_cdna,
    structural_product, transcript_product,
)
from .reference_metadata import reference_metadata
from .structural_variant import StructuralVariant
from .variant import Variant


@dataclass(frozen=True, slots=True)
class AllelePlacement:
    """A literal ALT and its ancestry at one occurrence on the supplied cDNA."""

    start: int
    end: int
    alt: str
    origins: tuple
    present: bool


def mapped_allele(product: RealizedTranscriptProduct, variant: Variant) -> list[AllelePlacement]:
    """Locate REF or an already realized ALT, in either orientation.

    An indel needs both genomic flanks to identify an existing ALT. Only
    explicitly inserted bases can bridge them. Never search by sequence alone.
    """
    origins = product.base_origins or ()
    sequence = product.cdna_sequence or ""
    inserted = set(product.evidence.get("inserted_base_offsets", ()))
    contig, pos = variant.contig, variant.start
    ref, alt = variant.ref, variant.alt
    hits: list[AllelePlacement] = []
    for strand in ("+", "-"):
        reverse = strand == "-"
        first = pos if ref else pos + 1
        bases = tuple((contig, first + i, strand) for i in range(len(ref)))
        before = (contig, first - 1, strand)
        after = (contig, first + len(ref), strand)
        expected, replacement = ref, alt
        if reverse:
            bases = bases[::-1]
            before, after = after, before
            expected, replacement = reverse_complement(ref), reverse_complement(alt)
        if len(ref) != len(alt):
            aligned = min(len(ref), len(alt))
            alternate = tuple((contig, first + i, strand) for i in range(aligned)) + (None,) * (len(alt) - aligned)
            if reverse:
                alternate = alternate[::-1]
            for i, origin in enumerate(origins):
                if origin != before:
                    continue
                a, b = i + 1, i + 1 + len(alt)
                if (origins[a:b+1] == alternate + (after,)
                        and all(key is not None or j in inserted for j, key in enumerate(alternate, a))):
                    if not set(sequence[a:b]) <= STANDARD_NUCLEOTIDES:
                        continue
                    if sequence[a:b] != replacement:
                        raise ValueError(f"Supplied sequence conflicts with {variant}")
                    hits.append(AllelePlacement(a, b, replacement, alternate, True))
                elif not ref and origins[a:a+1] == (after,):
                    hits.append(AllelePlacement(a, a, replacement, alternate, False))
        else:
            alternate = bases
        if ref:
            for i, origin in enumerate(origins):
                if origin != bases[0] or origins[i:i+len(ref)] != bases:
                    continue
                if any(hit.start <= i < hit.end for hit in hits):
                    continue
                observed = sequence[i:i+len(ref)]
                if not set(observed) <= STANDARD_NUCLEOTIDES:
                    continue
                if observed not in (expected, replacement):
                    raise ValueError(f"Supplied sequence conflicts with {variant}")
                hits.append(AllelePlacement(i, i + len(ref), replacement, alternate, observed == replacement))
    return hits


def edited_path(
    model: MutantTranscript, variants: tuple[Variant, ...], inherited: tuple[Variant, ...],
) -> RealizedTranscriptProduct:
    """Overlay literal alleles on a copy of a mapped, oriented path."""
    product = structural_product(model)
    if model.edits and not model.reference_segments and product.base_origins is None:
        # A reference-relative edit list can establish ancestry without
        # alignment. Require exact agreement with the supplied spelling.
        alleles = tuple(e.source_variant for e in model.edits if isinstance(e.source_variant, Variant))
        if isinstance(model.reference_transcript, Transcript) and len(alleles) == len(model.edits):
            spelled = transcript_product(model.reference_transcript, variants=alleles)
            if spelled.cdna_sequence != product.cdna_sequence:
                raise ValueError("Supplied sequence disagrees with its declared transcript edits")
            product = replace(product, evidence={**spelled.evidence, **product.evidence})
    sequence = product.cdna_sequence or ""
    mapped = mapped_bases(product)
    origins = product.base_origins or mapped
    incomplete = partial_cdna(product) or not mapped or None in mapped
    skipped, unresolved, present = [], [], []
    placements: list[AllelePlacement] = []
    for v in inherited + variants:
        hits = mapped_allele(product, v)
        if not hits:
            end = v.end if v.ref else v.start + 1
            overlaps = any(key and key[0] == v.contig and v.start <= key[1] <= end for key in origins)
            (unresolved if incomplete or overlaps else skipped).append(v)
        if any(hit.present for hit in hits):
            present.append(v)
        placements.extend(hits)

    evidence = dict(product.evidence)
    start = evidence.get("start_codon_offset")
    if start is not None and (type(start) is not int or not 0 <= start <= len(sequence) - 3):
        raise ValueError("Expected a complete start triplet inside the supplied cDNA")
    placements.sort(key=lambda hit: (hit.start, hit.end))
    for left, right in zip(placements, placements[1:]):
        if left.end > right.start or left.start == right.start:
            raise ValueError("Overlapping edits on the supplied path")
    changes = [hit for hit in placements if not hit.present]
    if changes:
        inserted = set(evidence.get("inserted_base_offsets", ()))
        joins = tuple(evidence.get("junction_offsets", ()))
        for hit in reversed(changes):
            a, b, alt, ancestry = hit.start, hit.end, hit.alt, hit.origins
            delta = len(alt) - (b - a)
            sequence = sequence[:a] + alt + sequence[b:]
            origins = origins[:a] + ancestry + origins[b:]
            inserted = {i if i < a else i + delta for i in inserted if not a <= i < b}
            inserted.update(a + i for i, key in enumerate(ancestry) if key is None)
            joins = tuple(i if i <= a else i + delta for i in joins if not a < i < b)
            if start is not None:
                if b <= start:
                    start += delta
                elif a < start + 3 and delta:
                    start = None
        # Coordinate fields of the input describe the original sequence only.
        evidence = dict(partial_sequence=partial_cdna(product),
                        start_codon_offset=start, base_origins=origins, junction_offsets=joins,
                        inserted_base_offsets=tuple(sorted(inserted)), protein_completeness="unknown")
        product = RealizedTranscriptProduct(product.transcript, sequence, None)
    evidence.update(source_path=model, variants=inherited + variants, germline_variants=inherited,
                    skipped_variants=tuple(skipped), unresolved_variants=tuple(unresolved),
                    already_present_variants=tuple(present))
    product = replace(product, evidence=evidence)
    if product.protein_sequence is None and start is not None and sequence:
        if not set(sequence[start:]) <= STANDARD_NUCLEOTIDES:
            return product
        if sequence[start:start+3] in codon_table_for_transcript(product.transcript).start_codons:
            return product.translate_from(start)
        return replace(product, start_codon_present=False)
    return product


def transcript_consequence(
    path: Transcript | MutantTranscript | ClassifiedOutcome, *,
    variants: Iterable[Variant] = (), germline_variants: Iterable[Variant] = (),
    skip_exons: Iterable[int] = (), peptide_lengths: Iterable[int] = (),
) -> ProductComparison:
    """Compare one specified transcript path with its normal products.

    Parameters
    ----------
    path : Transcript, MutantTranscript or ClassifiedOutcome
        An annotated transcript holds the exon path fixed on both copies.
        A supplied mutant path compares with its intact partner transcripts.
        An outcome from iter_transcript_outcomes retains its own hypothesis
        and paired baseline, supplemented by other normal fusion partners.
    variants : iterable of Variant
        Literal alleles on the alternate copy. Supply only phased edits.
    germline_variants : iterable of Variant
        Literal inherited alleles in cis, shared by baseline and alternate.
    skip_exons : iterable of int
        One-based exon numbers omitted from both annotated products.
        Outcomes already specify their paths and alleles.
    peptide_lengths : iterable of int
        Optional lengths for exact sequence comparison with the normal panel.

    Returns
    -------
    ProductComparison
        One path and the exact normal panel. Intervals use zero-based,
        half-open coordinates. Missing ancestry or frame limits comparison.
        No expression, initiation outside the mapped start or phase is inferred.

    Raises
    ------
    ValueError
        Conflicting edits, incompatible references or missing host transcript.
    TypeError
        Unsupported path or nonliteral input allele.
    """
    edits, inherited, skip = tuple(variants), tuple(germline_variants), tuple(skip_exons)
    if isinstance(path, ClassifiedOutcome):
        if edits or inherited or skip:
            raise ValueError("A classified outcome already specifies its path and alleles")
        model = path.effect.mutant_transcript
        inherited = tuple(v for v, state in path.hypothesis.phase if state == "cis")
        host = path.baseline.transcript
        candidate = path
    else:
        if not isinstance(path, (Transcript, MutantTranscript)):
            raise TypeError("Expected a transcript, mutant transcript or classified outcome")
        if any(not isinstance(v, Variant) or isinstance(v, StructuralVariant) for v in edits + inherited):
            raise TypeError("Expected literal variants on one chromosome copy")
        if isinstance(path, Transcript):
            normal = transcript_product(path, variants=inherited, skip_exons=skip)
            alternate = transcript_product(path, variants=inherited + edits, skip_exons=skip)
            skipped = tuple(v for v in inherited + edits for n in skip
                            if path.exons[n - 1].start <= v.start <= path.exons[n - 1].end)
            candidate = replace(alternate, evidence=dict(
                alternate.evidence, germline_variants=inherited, skipped_variants=skipped,
                unresolved_variants=(), already_present_variants=()))
            return compare_transcript_products([candidate], normals=[normal], peptide_lengths=peptide_lengths)
        if skip:
            raise ValueError("Supply skip_exons only with an annotated transcript")
        model = path
        host = model.reference_transcript
        if not isinstance(host, Transcript):
            raise ValueError("A supplied path requires a host transcript")
        if any(reference_metadata(v.genome) != reference_metadata(host.genome) for v in inherited + edits):
            raise ValueError("Alleles must share the path reference")
        candidate = edited_path(model, edits, inherited)

    # An outcome automatically contributes its own baseline to the panel.
    partners: list[Transcript] = []
    if isinstance(path, MutantTranscript) and isinstance(host, Transcript):
        partners.append(host)
    for segment in (model.reference_segments or ()) if model else ():
        tx = segment.source
        if isinstance(tx, Transcript) and tx != host and tx not in partners:
            partners.append(tx)
    normals = []
    for tx in partners:
        cis = tuple(v for v in inherited if v.contig == tx.contig and tx.start <= v.start <= tx.end)
        normals.append(transcript_product(tx, variants=cis))
    return compare_transcript_products([candidate], normals=normals, peptide_lengths=peptide_lengths)
