"""Compare edits on a fixed exon path or an omission against intact isoforms."""

import json
from dataclasses import asdict, fields

from .help import HelpArgumentParser


def attach_products_parser(parser):
    """Add arguments shared by help, completion and command execution."""
    parser.add_argument("--release", type=int, required=True, help="installed human Ensembl release")
    parser.add_argument("--transcript", required=True, help="Ensembl transcript ID")
    parser.add_argument("--skip-exons", type=int, default=[], nargs="+",
                        help="one-based exon numbers in transcript order")
    parser.add_argument("--variant", action="append", nargs=4, metavar=("CHR", "POS", "REF", "ALT"),
                        help="compare these phased edits on the same exon path (repeatable, '.' for an "
                             "empty allele). Without edits, compare an omission with intact gene isoforms.")
    parser.add_argument("--peptide-lengths", type=int, nargs="+", default=[9],
                        help="amino acid lengths to compare (default 9)")
    parser.add_argument("--germline-vcf", help="one genotyped normal VCF (single sample)")
    parser.add_argument("--germline-completeness", choices=("sparse", "complete"),
                        help="default sparse. Use complete only when missing loci imply reference")


def copy_record(product):
    """Identify the exact exonic alleles used to construct a copy."""
    return dict(transcript=product.transcript.id, phase_uncertain=product.evidence["phase_uncertain"],
                phase_assignment=product.evidence["phase_assignment"],
                variants=[dict(contig=v.contig, start=v.start, ref=v.ref, alt=v.alt)
                          for v in product.evidence["variants"]])


def path_record(path):
    """Keep coordinates and sequence together for downstream evidence checks."""
    prediction = path.product
    result = {f.name: getattr(path, f.name) for f in fields(path) if f.name not in ("source", "peptides")}
    origins = prediction.base_origins
    result.update(
        altered_protein_intervals=path.altered_protein_intervals,
        cdna_sequence=prediction.cdna_sequence, protein_sequence=prediction.protein_sequence,
        protein_completeness=prediction.evidence["protein_completeness"],
        start_codon_offset=prediction.evidence["start_codon_offset"],
        junction_flanks=[dict(cut=cut, left=origins[cut-1], right=origins[cut])
                         for cut in sorted(path.novel_junctions + path.ambiguous_junctions)],
        peptides=[asdict(w) for w in path.peptides])
    return result


def main(args_list=None):
    """Write predicted paths and their supplied comparators to stdout as JSON."""
    from pyensembl import cached_release

    from .. import (
        Completeness, GermlineContext, __version__, compare_transcript_products,
        Variant, germline_transcript_products, transcript_consequence, transcript_product,
    )
    from .variant_args import exit_on_user_error, parse_position

    parser = HelpArgumentParser(
        prog="varcode compare-products",
        description="Compare edits on a fixed exon path or an exon omission against all intact gene isoforms.")
    parser.add_argument("--version", action="version", version="varcode %s" % __version__)
    attach_products_parser(parser)
    args = parser.parse_args(args_list)
    if not args.variant and not args.skip_exons:
        parser.error("provide --variant or --skip-exons")
    if args.variant and args.germline_vcf:
        parser.error("--variant needs a phased copy. Use transcript_consequence with known cis germline alleles.")
    if args.germline_completeness and not args.germline_vcf:
        parser.error("--germline-completeness requires --germline-vcf")
    with exit_on_user_error(parser):
        tx = cached_release(args.release).transcript_by_id(args.transcript)
        germline = None
        if args.variant:
            variants = [Variant(chrom, parse_position(pos), ref, alt, genome=tx.genome)
                        for chrom, pos, ref, alt in args.variant]
            comparison = transcript_consequence(tx, variants=variants, skip_exons=args.skip_exons,
                                                peptide_lengths=args.peptide_lengths)
        elif args.germline_vcf:
            germline = GermlineContext.from_germline_vcf(
                args.germline_vcf, genome=tx.genome, distinct=False, parse_structural_variants=True,
                completeness=Completeness(args.germline_completeness or "sparse"))
            predictions = germline_transcript_products(tx, germline, skip_exons=args.skip_exons)
            normals = (p for t in tx.gene.transcripts for p in germline_transcript_products(t, germline))
            comparison = compare_transcript_products(
                predictions, normals=normals, peptide_lengths=args.peptide_lengths)
        else:
            comparison = compare_transcript_products(
                [transcript_product(tx, skip_exons=args.skip_exons)],
                normals=map(transcript_product, tx.gene.transcripts), peptide_lengths=args.peptide_lengths)
    result = dict(
        transcript=tx.id, release=args.release, hypothetical_skipped_exons=args.skip_exons,
        incomplete_normal_proteins=comparison.incomplete_normal_proteins,
        unresolved_normal_cdna=comparison.unresolved_normal_cdna,
        reference_isoforms=[p.transcript.id if p.transcript is not None else None
                            for p in comparison.normals])
    if args.variant:
        evidence = comparison.paths[0].product.evidence
        result.update(baseline="same_exon_path",
                      variants=[v.short_description for v in evidence["variants"]],
                      skipped_variants=[v.short_description for v in evidence["skipped_variants"]])
    if germline is None:
        result.update(path_record(comparison.paths[0]))
    else:
        result.update(sample=germline.sample, germline_completeness=germline.completeness.value,
                      normal_copies=[copy_record(p) for p in comparison.normals],
                      paths=[dict(**copy_record(p.product), **path_record(p)) for p in comparison.paths])
    print(json.dumps(result, indent=2))
    return 0
