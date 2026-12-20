"""Compare oriented transcript paths and translated sequences at a single locus."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass, field, replace
from itertools import pairwise
from typing import Literal

from pyensembl import Transcript

from .effect_hypotheses import ClassifiedOutcome, RealizedTranscriptProduct
from .genomic_layout import GenomicLayout
from .reference_metadata import reference_metadata
from .transcript_layout import realize_exon_path
from .transcript_model import provider_for_genome
from .structural_variant import StructuralVariant
from .variant import Variant

Intervals = tuple[tuple[int, int], ...]
Source = RealizedTranscriptProduct | ClassifiedOutcome
AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWYOU")


def transcript_product(
    transcript: Transcript, *, skip_exons: Iterable[int] = (), variants: Iterable[Variant] = (),
) -> RealizedTranscriptProduct:
    """Spell one explicit exon path on one chromosome copy.

    Parameters
    ----------
    transcript : pyensembl.Transcript
        Annotated transcript supplying the exon order and coding start.
    skip_exons : iterable of int
        One-based exon numbers in transcript order. Omit for the annotated path.
    variants : iterable of Variant
        Literal exonic edits on this copy, already phased. For structural or
        splice hypotheses use products from the transcript model directly.

    Returns
    -------
    RealizedTranscriptProduct
        Spliced cDNA, base origins, retained exon numbers and translation from
        the mapped start if present. Skipping an exon is a hypothesis.

    Raises
    ------
    ValueError
        Invalid selection, incompatible edits or unavailable sequence.
    """
    skip = tuple(skip_exons)
    exons = transcript.exons
    if (any(type(n) is not int or not 1 <= n <= len(exons) for n in skip)
            or len(set(skip)) != len(skip) or len(skip) == len(exons)):
        raise ValueError("Skip distinct one-based exon numbers and retain at least one exon")
    edits = tuple(variants)
    for v in edits:
        if (isinstance(v, StructuralVariant) or v.contig != transcript.contig
                or reference_metadata(v.genome) != reference_metadata(transcript.genome)):
            raise ValueError("Expected a literal variant on the transcript reference")
        end = v.end if v.ref else v.start + 1
        if not any(e.start <= v.start and end <= e.end for e in exons):
            raise ValueError("Each edit must be internal to one exon")
    layout = GenomicLayout.from_transcript(
        transcript, flank=0, sequence_provider=provider_for_genome(transcript.genome, transcript))
    kept = [(n, 1) for n in range(1, len(exons) + 1) if n not in skip]
    product = realize_exon_path(transcript, layout.apply_variants(edits), kept)
    return replace(product, protein_sequence=product.protein_sequence if product.start_codon_present else None,
                   evidence={**product.evidence, "variants": edits, "skip_exons": skip})


@dataclass(frozen=True, slots=True)
class PeptideWindow:
    """One changed or uncertain peptide window in protein coordinates.

    The cut offsets in ``junctions`` are cDNA offsets. ``normal_matches``
    indexes all supplied normal proteins containing this exact sequence,
    irrespective of its position or origin. An absent match supports novelty
    only for a sufficiently specified normal panel.
    """

    start: int
    sequence: str
    junctions: tuple[int, ...]
    status: Literal["novel", "shared", "ambiguous"]
    normal_matches: tuple[int, ...]


@dataclass(frozen=True, slots=True)
class ProductDifference:
    """One prediction relative to the union of the supplied normal products.

    Intervals are zero-based and half-open. Base and residue novelty require a
    difference at the same oriented origin or a new origin. Junctions are cDNA
    cuts between consecutive origins. A new codon may encode a familiar amino
    acid. Shifted intervals require shared coding bases in a different frame.
    ``absent_intervals[i]`` locates oriented bases of normal i absent from this
    path, or None when the comparison lacks coverage. This does not imply a DNA
    deletion. Preserve ``source`` to retain evidence and phase assumptions.
    """

    source: Source = field(repr=False)
    novel_bases: Intervals
    ambiguous_bases: Intervals
    novel_junctions: tuple[int, ...]
    ambiguous_junctions: tuple[int, ...]
    absent_intervals: tuple[Intervals | None, ...]
    novel_residues: Intervals
    ambiguous_residues: Intervals
    shifted_residues: Intervals
    peptides: tuple[PeptideWindow, ...]

    @property
    def product(self) -> RealizedTranscriptProduct:
        """Return the candidate product, including the original coordinate evidence."""
        return self.source.mutant if isinstance(self.source, ClassifiedOutcome) else self.source


@dataclass(frozen=True, slots=True)
class ProductComparison:
    """Predictions and the normal panel in input order.

    ``incomplete_normal_proteins`` lists indices of partial or unknown coding
    products that prevent a definitive negative peptide lookup.
    """

    normals: tuple[RealizedTranscriptProduct, ...] = field(repr=False)
    paths: tuple[ProductDifference, ...]
    incomplete_normal_proteins: tuple[int, ...]

    def groups(self, molecule: Literal["cdna", "protein"]) -> tuple[tuple[int, ...], ...]:
        """Group path indices by whole sequence, leaving uncertain products separate."""
        if molecule not in ("cdna", "protein"):
            raise ValueError("Expected cdna or protein")
        groups: dict[str | int, list[int]] = {}
        for i, path in enumerate(self.paths):
            p = path.product
            if molecule == "cdna":
                seq = p.cdna_sequence
                known = seq is not None and set(seq) <= set("ACGT")
            else:
                seq = p.protein_sequence
                known = complete_protein(p)
            key = seq if seq is not None and known and not partial_cdna(p) else i
            groups.setdefault(key, []).append(i)
        return tuple(tuple(indices) for indices in groups.values())


def partial_cdna(p: RealizedTranscriptProduct) -> bool:
    """Explicitly incomplete cDNA cannot establish absence outside its boundaries."""
    return bool(p.evidence.get("partial") or p.evidence.get("partial_sequence"))


def complete_protein(p: RealizedTranscriptProduct) -> bool:
    """Require both coding boundaries and resolved amino acids."""
    return (p.start_codon_present is not False and bool(p.protein_sequence)
            and p.evidence.get("protein_completeness") == "start_to_stop"
            and set(p.protein_sequence or "") <= AMINO_ACIDS)


def intervals(offsets: Iterable[int]) -> Intervals:
    """Compress increasing offsets into zero-based half-open intervals."""
    runs: list[tuple[int, int]] = []
    for i in offsets:
        if runs and runs[-1][1] == i:
            runs[-1] = runs[-1][0], i + 1
        else:
            runs.append((i, i + 1))
    return tuple(runs)


def mapped_bases(p: RealizedTranscriptProduct) -> tuple:
    """Distinguish inserted bases by both flanks, full spelling and within-run offset."""
    seq = p.cdna_sequence or ""
    origins = p.base_origins
    if origins is None:
        origins = (None,) * len(seq)
    if len(origins) != len(seq):
        raise ValueError("Expected one origin per cDNA base")
    inserted = p.evidence.get("inserted_base_offsets", ())
    if any(type(i) is not int or not 0 <= i < len(seq) or origins[i] is not None for i in inserted):
        raise ValueError("Inserted offsets must refer to unmapped cDNA bases")
    if not inserted:
        return origins
    result: list[tuple | None] = list(origins)
    for a, b in intervals(sorted(set(inserted))):
        if not a or b == len(seq) or origins[a-1] is None or origins[b] is None:
            continue
        anchor = (origins[a-1], seq[a:b], origins[b])
        if set(seq[a:b]) <= set("ACGT"):
            for j in range(a, b):
                result[j] = (anchor, j - a)
    return tuple(result)


def coding_start(p: RealizedTranscriptProduct) -> int | None:
    """Validate the declared translation span without inferring a reading frame."""
    start = p.evidence.get("start_codon_offset")
    if start is None or p.start_codon_present is False or not p.protein_sequence:
        return None
    if type(start) is not int or start < 0 or start + 3 * len(p.protein_sequence) > len(p.cdna_sequence or ""):
        raise ValueError("Translated codons extend outside the cDNA")
    return start


class NormalPanel:
    """Index each oriented base, adjacency and translated codon across normal copies."""

    def __init__(self, products: tuple[RealizedTranscriptProduct, ...]):
        self.products = products
        self.maps = tuple(mapped_bases(p) for p in products)
        self.locations = {key for origins in self.maps for key in origins}
        self.bases: set[tuple] = set()
        self.joins: set[tuple] = set()
        self.residues: set[tuple] = set()
        self.frames: set[tuple] = set()
        self.coding: set[tuple] = set()
        self.uncertain_bases: set[tuple] = set()
        self.missing_origins = False
        self.incomplete: list[int] = []
        self.peptides_by_length: dict[int, dict[str, tuple[int, ...]]] = {}
        self.missing_frame = False
        for i, (p, origins) in enumerate(zip(products, self.maps)):
            if partial_cdna(p) or p.cdna_sequence is None or None in origins:
                self.missing_origins = True
            for key, base in zip(origins, p.cdna_sequence or ""):
                if base in "ACGT":
                    self.bases.add((key, base))
                else:
                    self.uncertain_bases.add(key)
            self.joins.update(pairwise(origins))
            if (not p.protein_sequence and p.cdna_sequence is not None
                    and getattr(p.transcript, "contains_start_codon", None) is False
                    and not getattr(p.transcript, "is_protein_coding", False)):
                # An annotated untranslated isoform contributes junctions only.
                continue
            if not complete_protein(p) or partial_cdna(p):
                self.incomplete.append(i)
            start = coding_start(p)
            if start is None:
                self.missing_frame = True
                continue
            for j, aa in enumerate(p.protein_sequence or ""):
                offset = start + 3 * j
                triple = origins[offset:offset+3]
                if aa in AMINO_ACIDS:
                    self.residues.add((triple, aa))
                self.coding.update(triple)
                self.frames.update((key, k) for k, key in enumerate(triple))
        self.missing_protein = bool(self.incomplete) or not self.residues

    def compare(self, source: Source, lengths: tuple[int, ...]) -> ProductDifference:
        """Compare one candidate without joining evidence from separate chromosome copies."""
        p = source.mutant if isinstance(source, ClassifiedOutcome) else source
        origins = mapped_bases(p)
        novel, ambiguous = [], []
        for i, (key, base) in enumerate(zip(origins, p.cdna_sequence or "")):
            if key is None or base not in "ACGT":
                ambiguous.append(i)
            elif (key, base) not in self.bases:
                if self.missing_origins or key in self.uncertain_bases:
                    ambiguous.append(i)
                else:
                    novel.append(i)
        joins, uncertain_joins = [], []
        for cut, (left, right) in enumerate(pairwise(origins), 1):
            if left is None or right is None:
                uncertain_joins.append(cut)
            elif (left, right) not in self.joins:
                # Count the two edges of an inserted or rearranged block,
                # not every internal bond in the new sequence.
                if len(left) == len(right) == 2 and left[0] == right[0]:
                    continue
                if (len(left) == len(right) == 3 and left[0] == right[0]
                        and left[2] == right[2] and right[1] - left[1] == (1 if left[2] == "+" else -1)
                        and (left not in self.locations or right not in self.locations)):
                    continue
                (uncertain_joins if self.missing_origins else joins).append(cut)
        present = set(origins)
        missing = tuple(
            None if (p.cdna_sequence is None or partial_cdna(p) or None in present or None in baseline
                     or normal.cdna_sequence is None)
            else intervals(i for i, key in enumerate(baseline) if key not in present)
            for normal, baseline in zip(self.products, self.maps))
        start = coding_start(p)
        residues, unknown, shifted = [], [], []
        cannot_exclude = self.missing_frame or self.missing_origins or self.missing_protein
        for j, aa in enumerate(p.protein_sequence or ""):
            if start is None or aa not in AMINO_ACIDS:
                unknown.append(j)
                continue
            offset = start + 3 * j
            triple = origins[offset:offset+3]
            if None in triple:
                unknown.append(j)
            elif (triple, aa) not in self.residues:
                if cannot_exclude:
                    unknown.append(j)
                else:
                    residues.append(j)
                # A mapped shift relative to known coding frames can still
                # be seen when an incomplete normal blocks a novelty call.
                if any(key in self.coding and (key, k) not in self.frames
                       for k, key in enumerate(triple)):
                    shifted.append(j)
        windows = () if start is None else tuple(self.peptide_windows(
            p.protein_sequence or "", start, lengths, joins, uncertain_joins, residues, unknown))
        return ProductDifference(source, intervals(novel), intervals(ambiguous), tuple(joins),
                                 tuple(uncertain_joins), missing, intervals(residues),
                                 intervals(unknown), intervals(shifted), windows)

    def peptide_index(self, length: int) -> dict[str, tuple[int, ...]]:
        """Index each normal sequence only once for this comparison."""
        if length not in self.peptides_by_length:
            matches: dict[str, list[int]] = {}
            for i, p in enumerate(self.products):
                if p.protein_sequence and p.start_codon_present is not False:
                    seq = p.protein_sequence
                    for peptide in {seq[k:k+length] for k in range(len(seq)-length+1)}:
                        matches.setdefault(peptide, []).append(i)
            self.peptides_by_length[length] = {k: tuple(v) for k, v in matches.items()}
        return self.peptides_by_length[length]

    def peptide_windows(self, protein, start, lengths, joins, uncertain_joins, residues, unknown):
        """Test whole peptides, including combinations of individually familiar residues."""
        for length in lengths:
            if length > len(protein):
                continue
            normal_peptides = self.peptide_index(length)
            affected = set()
            for j in (*residues, *unknown):
                affected.update(range(max(0, j-length+1), j+1))
            for cut in (*joins, *uncertain_joins):
                # Require bases on both sides, including joins within a codon.
                affected.update(range(max(0, (cut-start)//3-length+1), (cut-start+2)//3))
            for i in range(len(protein) - length + 1):
                peptide = protein[i:i+length]
                if i not in affected and peptide in normal_peptides:
                    continue
                lo = start + 3 * i
                hi = lo + 3 * length
                across = tuple(c for c in joins if lo < c < hi)
                matches = normal_peptides.get(peptide, ())
                if not set(peptide) <= AMINO_ACIDS:
                    status = "ambiguous"
                    matches = ()
                elif matches:
                    status = "shared"
                elif self.missing_protein:
                    status = "ambiguous"
                else:
                    status = "novel"
                yield PeptideWindow(i, peptide, across, status, matches)


def compare_transcript_products(
    products: Iterable[Source], *, normals: Iterable[RealizedTranscriptProduct] = (),
    peptide_lengths: Iterable[int] = (9,),
) -> ProductComparison:
    """Compare predicted products with compatible normal isoforms and haplotypes.

    Parameters
    ----------
    products : iterable of RealizedTranscriptProduct or ClassifiedOutcome
        Products at one locus. Each outcome contributes its mutant prediction
        and automatically adds its paired baseline to the normal panel.
    normals : iterable of RealizedTranscriptProduct
        Additional compatible normal copies or reference isoforms. Supply the
        full set relevant to the comparison. No phase or expression is inferred.
    peptide_lengths : iterable of int
        Positive amino acid lengths. An empty iterable skips peptide comparison.

    Returns
    -------
    ProductComparison
        Paths in input order (empty for empty predictions) and the panel in
        supplied order followed by paired baselines. Novelty is relative to
        this panel. Missing origin or frame evidence remains ambiguous.

    Raises
    ------
    ValueError
        No normal products, incompatible references, invalid lengths or
        inconsistent coordinates.
    """
    sources = tuple(products)
    panel = tuple(normals) + tuple(s.baseline for s in sources if isinstance(s, ClassifiedOutcome))
    if not panel:
        raise ValueError("Provide normal products or paired outcomes")
    lengths = tuple(peptide_lengths)
    if any(type(n) is not int or n < 1 for n in lengths):
        raise ValueError("Peptide lengths must be positive integers")
    candidates = tuple(s.mutant if isinstance(s, ClassifiedOutcome) else s for s in sources)
    reference = None
    for p in panel + candidates:
        if not isinstance(p, RealizedTranscriptProduct):
            raise TypeError("Expected transcript products or classified outcomes")
        if p.transcript is None:
            if p.cdna_sequence is not None:
                raise ValueError("Product lacks a reference transcript")
            continue
        identity = reference_metadata(p.transcript.genome)
        if reference is not None and identity != reference:
            raise ValueError("Products must share one reference and annotation")
        reference = identity
    index = NormalPanel(panel)
    lengths = tuple(dict.fromkeys(lengths))
    return ProductComparison(panel, tuple(index.compare(s, lengths) for s in sources), tuple(index.incomplete))
