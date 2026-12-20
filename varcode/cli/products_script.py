"""Compare an explicit exon omission with annotated products of the same gene."""

import json
from dataclasses import asdict, fields

from .help import HelpArgumentParser


def attach_products_parser(parser):
    """Add arguments shared by help, completion and command execution."""
    parser.add_argument("--release", type=int, required=True, help="installed human Ensembl release")
    parser.add_argument("--transcript", required=True, help="Ensembl transcript ID")
    parser.add_argument("--skip-exons", type=int, required=True, nargs="+",
                        help="one-based exon numbers in transcript order")
    parser.add_argument("--peptide-lengths", type=int, nargs="+", default=[9],
                        help="amino acid lengths to compare (default 9)")


def main(args_list=None):
    """Write one predicted path and its reference comparisons to stdout as JSON."""
    from pyensembl import cached_release

    from .. import __version__, compare_transcript_products, transcript_product
    from .variant_args import exit_on_user_error

    parser = HelpArgumentParser(
        prog="varcode compare-products",
        description="Compare a hypothetical exon omission with all annotated isoforms of the gene.")
    parser.add_argument("--version", action="version", version="varcode %s" % __version__)
    attach_products_parser(parser)
    args = parser.parse_args(args_list)
    with exit_on_user_error(parser):
        tx = cached_release(args.release).transcript_by_id(args.transcript)
        isoforms = tx.gene.transcripts
        prediction = transcript_product(tx, skip_exons=args.skip_exons)
        comparison = compare_transcript_products(
            [prediction], normals=map(transcript_product, isoforms),
            peptide_lengths=args.peptide_lengths)
    path = comparison.paths[0]
    result = {f.name: getattr(path, f.name) for f in fields(path) if f.name not in ("source", "peptides")}
    result.update(
        transcript=tx.id, release=args.release, hypothetical_skipped_exons=args.skip_exons,
        incomplete_normal_proteins=comparison.incomplete_normal_proteins,
        reference_isoforms=[t.id for t in isoforms],
        cdna_sequence=prediction.cdna_sequence, protein_sequence=prediction.protein_sequence,
        protein_completeness=prediction.evidence["protein_completeness"],
        start_codon_offset=prediction.evidence["start_codon_offset"],
        peptides=[asdict(w) for w in path.peptides])
    print(json.dumps(result, indent=2))
    return 0
