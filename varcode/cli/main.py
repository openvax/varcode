# PYTHON_ARGCOMPLETE_OK
"""The ``varcode`` command: one entry point with subcommands.

Subcommands:

``effects``        annotate variants with predicted coding effects
``genes``          annotate variants with overlapping genes
``liftover``       map literal variants between assemblies
``compare-products`` compare phased edits or an exon omission on a transcript path

For backward compatibility, ``varcode --vcf x.vcf ...`` with no subcommand is
the same as ``varcode effects --vcf x.vcf ...``.
"""

import os
import sys

import argcomplete

from ..version import __version__
from .help import HelpArgumentParser

SUBCOMMANDS = ("effects", "genes", "liftover", "compare-products")


def build_parser(*, attach_subcommands=False):
    """Build the top-level ``varcode`` argument parser without heavy imports."""
    parser = HelpArgumentParser(
        prog="varcode",
        description="Variant annotation in Python.",
        epilog="Run `varcode <subcommand> --help` for the options of each subcommand.",
    )
    parser.add_argument(
        "--version",
        action="version",
        version="varcode %s" % __version__,
    )
    subparsers = parser.add_subparsers(
        title="subcommands",
        dest="subcommand",
        metavar="{" + ",".join(SUBCOMMANDS) + "}",
    )
    effects_parser = subparsers.add_parser(
        "effects",
        help="annotate variants with overlapping genes and predicted coding effects (default when options come first)",
    )
    genes_parser = subparsers.add_parser(
        "genes",
        help="annotate variants with overlapping gene names",
    )
    liftover_parser = subparsers.add_parser(
        "liftover", help="map literal VCF alleles between assemblies and report failures")
    products_parser = subparsers.add_parser(
        "compare-products", help="compare phased edits or an exon omission on a transcript path")
    if attach_subcommands:
        from .products_script import attach_products_parser
        from .liftover_script import attach_liftover_parser
        from .effects_script import attach_effects_parser
        from .genes_script import attach_genes_parser

        for subparser in (effects_parser, genes_parser, liftover_parser, products_parser):
            subparser.add_argument(
                "--version",
                action="version",
                version="varcode %s" % __version__,
            )
        attach_effects_parser(effects_parser)
        attach_genes_parser(genes_parser)
        attach_liftover_parser(liftover_parser)
        attach_products_parser(products_parser)
    return parser


def run_subcommand(name, args):
    """
    Run one ``varcode`` subcommand, importing its module only when needed.

    Parameters
    ----------
    name : str
        One of ``effects``, ``genes``, ``liftover`` or ``compare-products``.
    args : list of str
        Arguments for the subcommand, excluding its name.

    Returns
    -------
    int or None
        Exit status of the subcommand; ``None`` means success.

    Raises
    ------
    ValueError
        If ``name`` is not a subcommand.
    """
    if name == "effects":
        from .effects_script import main as subcommand_main
    elif name == "genes":
        from .genes_script import main as subcommand_main
    elif name == "compare-products":
        from .products_script import main as subcommand_main
    elif name == "liftover":
        from .liftover_script import main as subcommand_main
    else:
        raise ValueError(
            "Unknown varcode subcommand %r; expected one of %s"
            % (name, ", ".join(SUBCOMMANDS)))
    return subcommand_main(args)


def completion_parser():
    """Use the effects parser if the first argument is a flag, even a partial one."""
    line = os.environ["COMP_LINE"]
    point = int(os.environ.get("COMP_POINT", len(line)))
    _, prefix, _, words, _ = argcomplete.split_line(line, point)
    # argcomplete counts leading words through the command name, including wrappers.
    args = words[int(os.environ["_ARGCOMPLETE"]):]
    first = args[0] if args else prefix
    if first.startswith("-"):
        from .effects_script import arg_parser

        return arg_parser
    return build_parser(attach_subcommands=bool(args))


def main(argv=None):
    """
    Run the ``varcode`` command.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments excluding the program name (default: sys.argv[1:]).

    Returns
    -------
    int or None
        Exit status; ``None`` means success.
    """
    if argv is None and "_ARGCOMPLETE" in os.environ:
        argcomplete.autocomplete(completion_parser())
        return 0
    args = list(sys.argv[1:] if argv is None else argv)
    if not args or args[0] in ("-h", "--help"):
        build_parser().print_help()
        return 0
    if args[0] in SUBCOMMANDS:
        return run_subcommand(args[0], args[1:])
    if args[0] == "--version":
        print("varcode %s" % __version__)
        return 0
    # Legacy form: no subcommand means `varcode effects`.
    return run_subcommand("effects", args)


if __name__ == "__main__":
    sys.exit(main())
