"""Tabulate validated allele placements, retaining unsuccessful rows."""

import csv
import sys

from .help import HelpArgumentParser


def attach_liftover_parser(parser):
    """Attach the liftover input arguments."""
    parser.add_argument("--vcf", required=True, help="input VCF, including filtered calls")
    for side in ("source", "target"):
        parser.add_argument("--" + side, required=True,
                            help=f"{side} assembly or Ensembl release")
        parser.add_argument(f"--{side}-fasta", required=True, help=f"{side} genomic FASTA")
    parser.add_argument("--chain", help="source-to-target chain file, required across builds")


def main(args_list=None):
    """Write one TSV row per allele to stdout."""
    from orfdata.liftover import ChainFile

    from .. import Genome, __version__, load_vcf
    from .variant_args import exit_on_user_error

    parser = HelpArgumentParser(
        prog="varcode liftover", description="Write placements and failures as TSV to stdout.")
    parser.add_argument("--version", action="version", version="varcode %s" % __version__)
    attach_liftover_parser(parser)
    args = parser.parse_args(args_list)
    with exit_on_user_error(parser):
        source, target = (
            Genome(int(build) if build.isdigit() else build, fasta=path)
            for build, path in [(args.source, args.source_fasta), (args.target, args.target_fasta)])
        chain = ChainFile(
            args.chain, source_build=getattr(source, "assembly", None) or source.reference_name,
            target_build=getattr(target, "assembly", None) or target.reference_name,
        ) if args.chain else None
        calls = load_vcf(args.vcf, genome=source, only_passing=False, distinct=False,
                         sort_key=None, parse_structural_variants=True)
        batch = calls.liftover(target, chain=chain)
        out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
        out.writerow(("source", "chrom", "pos", "ref", "alt", "target", "target_chrom",
                      "target_pos", "target_ref", "target_alt", "strand", "status",
                      "reason", "chain", "sha256"))
        for result in batch.results:
            v, mapped, resource = result.original, result.variant, result.resource
            allele = (mapped.contig, mapped.start, mapped.ref, mapped.alt) if mapped else ("",) * 4
            strand = result.placements[0][1] if len(result.placements) == 1 else ""
            out.writerow((source.reference_name, v.original_contig, v.original_start,
                          v.original_ref, getattr(v, "symbolic_alt", None) or v.original_alt,
                          target.reference_name, *allele, strand, result.status, result.reason,
                          resource.chain if resource else "", resource.sha256 if resource else ""))
        for star in calls.spanning_deletion_records:
            out.writerow((source.reference_name, star.original_contig, star.start, star.ref,
                          "*", target.reference_name, "", "", "", "", "", "unsupported",
                          "Spanning deletion placeholder", "", ""))
    return 0
