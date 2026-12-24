"""Import reference-based back-splice hypotheses from CIRCexplorer2 annotate."""

from dataclasses import replace

from .contigs import ContigResolver
from .mutant_transcript import MutantTranscript, ReferenceSegment
from .reference import infer_genome
from .reference_metadata import reference_metadata


def import_circexplorer(row: str, *, genome) -> tuple[MutantTranscript, ...]:
    """Import one exonic circularRNA_known.txt row in transcript orientation.

    Parameters
    ----------
    row : str
        An 18-column CIRCexplorer2 annotate circRNA row. Genomic bounds
        are zero-based half-open. Block offsets are relative to chromStart.
    genome : Genome, EnsemblRelease or int
        The producer's annotation, with matching transcript and gene names.
        The source file does not declare an assembly.

    Returns
    -------
    tuple of MutantTranscript
        One proposed lap for each same-gene transcript with the exact ordered
        exon blocks. The reported transcript comes first. The back-splice
        joins the one-based last base to the first in transcript order. Counts
        describe one junction shared by the alternatives. No underlying DNA
        variant, whole-molecule observation, initiation or frame is inferred.

    Raises
    ------
    ValueError
        Malformed or unsupported row, incompatible named transcript or
        reference sequence unavailable for a compatible interpretation.
    """
    raw = row.rstrip("\r\n")
    fields = raw.split("\t")
    if len(fields) != 18 or fields[13] != "circRNA" or fields[5] not in ("+", "-"):
        raise ValueError("Expected an exonic CIRCexplorer2 circularRNA_known.txt row")
    chrom, strand, gene, isoform = fields[0], fields[5], fields[14], fields[15]
    start, end, count, reads = (int(fields[i]) for i in (1, 2, 9, 12))
    sizes, offsets, indices = (
        tuple(map(int, fields[i].removesuffix(",").split(","))) for i in (10, 11, 16))
    if (not 0 <= start < end or count < 1 or reads < 0
            or not len(sizes) == len(offsets) == len(indices) == count
            or offsets[0] != 0 or start + offsets[-1] + sizes[-1] != end
            or min(sizes) < 1 or any(a + b > c for a, b, c in zip(offsets, sizes, offsets[1:]))):
        raise ValueError("Invalid back-splice bounds, block layout or read count")
    # Convert once into closed genomic exon coordinates in transcript order.
    blocks = [(start + offset + 1, start + offset + size) for offset, size in zip(offsets, sizes)]
    if strand == "-":
        blocks.reverse()
        indices = indices[::-1]
    annotation = infer_genome(genome)[0]
    reported = annotation.transcript_by_id(isoform)
    contig = ContigResolver([reported.contig], reference_name=annotation.reference_name).resolve(chrom)
    if (not contig.resolved or reported.strand != strand or reported.id != isoform
            or reported.gene_name != gene):
        raise ValueError("Incompatible CIRCexplorer2 contig, strand, gene or isoform")
    identity = reference_metadata(annotation)
    models = []
    for tx in [reported, *(t for t in reported.gene.transcripts if t.id != isoform)]:
        if tx.strand != strand or tx.contig != reported.contig:
            continue
        exons = [(e.start, e.end) for e in tx.exons]
        first = exons.index(blocks[0]) if blocks[0] in exons else -1
        if first < 0 or exons[first:first + count] != blocks:
            if tx is reported:
                raise ValueError("Blocks disagree with the named transcript")
            continue
        if tx is reported and indices != tuple(range(first + 1, first + count + 1)):
            raise ValueError("Exon indices disagree with the named transcript")
        segments = []
        for lo, hi in blocks:
            a = tx.spliced_offset(hi if strand == "-" else lo)
            segments.append(ReferenceSegment(tx, a, a + hi - lo + 1))
        evidence = {
            "evidence_kind": "rna", "reference": identity, "record": raw,
            "read_count": reads, "transcript_model_id": fields[3], "reported_transcript": isoform,
            "reference_completion": True, "partial_sequence": True, "start_codon_offset": None,
            "backsplice": (reported.contig, end if strand == "+" else start + 1,
                           start + 1 if strand == "+" else end, strand),
        }
        model = MutantTranscript.from_segments(segments)
        models.append(replace(model, annotator_name="CIRCexplorer2", evidence=evidence))
    return tuple(models)
