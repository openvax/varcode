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

"""Shared CLI argument parsing and variant-loading helpers for ``varcode`` commands."""

from contextlib import contextmanager
import os
import sys

from ..defaults import (
    DEFAULT_GERMLINE_OVERLAP,
    DEFAULT_GERMLINE_WINDOW_BP,
    DEFAULT_ONLY_PASSING,
    DEFAULT_RAISE_ON_ERROR,
)
from ..version import __version__
from .help import HelpArgumentParser, style_table_header


def configure_cli_logging():
    """Configure CLI loggers lazily (stderr, WARNING default for dependencies)."""
    from importlib import resources
    import logging.config

    # as_file, rather than str(), so that logging.conf is also readable when varcode
    # is zip-imported (zipapp, pex, shiv, zipped egg), where files() hands back a
    # zipfile.Path that open() can't use.
    with resources.as_file(resources.files(__package__ or "varcode.cli") / "logging.conf") as logging_conf:
        logging.config.fileConfig(logging_conf, disable_existing_loggers=False)


def write_cli_dataframe(df, *, stream=None, drop_display_columns=()):
    """Write ``df`` as an aligned table on a TTY or as CSV when piped/redirected."""
    out = sys.stdout if stream is None else stream
    if getattr(out, "isatty", lambda: False)():
        display = df.drop(
            columns=[c for c in drop_display_columns if c in df.columns]
        )
        if len(display) == 0:
            text = "  ".join(map(str, display.columns)) + "\n"
        else:
            text = display.to_string(index=False) + "\n"
        out.write(style_table_header(text, out))
    else:
        df.to_csv(out, index=False)


def collection_raise_on_error_from_args(args) -> bool | None:
    """Resolve --skip-errors for VariantCollection.effects, including composed CLIs."""
    return False if getattr(args, "skip_errors", False) else DEFAULT_RAISE_ON_ERROR


def add_germline_args(arg_parser):
    """Attach the shared matched-normal ``--germline-vcf`` option to ``arg_parser``.

    Parameters
    ----------
    arg_parser : argparse.ArgumentParser
        Parser to extend with a ``Matched germline`` argument group.

    Returns
    -------
    argparse._ArgumentGroup
        The created argument group.
    """
    germline_group = arg_parser.add_argument_group(
        title="Matched germline",
        description="Matched-normal germline variant files for patient-baseline annotation",
    )
    germline_group.add_argument(
        "--germline-vcf",
        default=[],
        action="append",
        metavar="VCF",
        help=(
            "Matched-normal VCF (repeatable). Use one normal sample across files. "
            "Only ALTs called in its genotype enter the baseline. Sites-only "
            "files contribute all listed ALTs."
        ),
    )
    germline_group.add_argument(
        "--germline-window-bp", metavar="BP|all",
        help="Load the normal within BP bases of each somatic span and mate "
             f"(default {DEFAULT_GERMLINE_WINDOW_BP}). Use all to include distant alleles on long transcripts.")
    germline_group.add_argument(
        "--germline-overlap", choices=("keep", "drop", "error"), default=DEFAULT_GERMLINE_OVERLAP,
        help="Keep exact shared alleles for overlap annotation (default), "
             "warn and drop them from the normal, or stop with an error.")
    return germline_group


def add_variant_args(arg_parser, *, include_germline=False, include_skip_errors=True, standalone=False):
    """
    Extends an ArgumentParser instance with the following commandline arguments:
        --vcf
        --genome
        --maf
        --variant
        --json-variants

    Parameters
    ----------
    arg_parser : argparse.ArgumentParser
        Parser to extend.
    include_germline : bool, default False
        When ``True``, also attach ``--germline-vcf`` via
        :func:`add_germline_args`. Defaults to ``False`` so existing downstream
        CLIs that still define their own ``--germline-vcf`` option do not hit
        an ``argparse`` conflict until they migrate.
    include_skip_errors : bool, default True
        Set to False when a host owns its annotation error policy. The host
        can use ``dest="skip_errors"`` to share the standard resolver.
    standalone : bool, default False
        Split intervals and error handling into a second help section.
        Embedded parsers keep all options in the existing Variants group.
    """
    variant_arg_group = arg_parser.add_argument_group(
        title="Variants",
        description="Genomic variant files")

    variant_arg_group.add_argument(
        "--genome-fasta",
        help="Chromosome DNA FASTA for this reference assembly; enables intronic/SV sequence analysis")

    variant_arg_group.add_argument(
        "--vcf",
        default=[],
        action="append",
        help="Genomic variants in VCF format, including SVs (repeatable)")

    variant_arg_group.add_argument(
        "--maf",
        default=[],
        action="append",
        help="Genomic variants in TCGA's MAF format (repeatable)",)

    variant_arg_group.add_argument(
        "--variant",
        default=[],
        action="append",
        nargs=4,
        metavar=("CHR", "POS", "REF", "ALT"),
        help=(
            "Individual variant as 4 arguments giving chromosome, position, ref,"
            " and alt. Example: chr1 3848 C G. Use '.' to indicate empty alleles"
            " for insertions or deletions. Repeatable."))

    variant_arg_group.add_argument(
        "--genome",
        type=str,
        help=(
            "What reference assembly your variant coordinates are using. "
            "Examples: 'hg19', 'GRCh38', or 'GRCm38'. "
            "Pin a numbered release or annotation date, e.g. 'GRCh38:93', "
            "'GRCh38:2026_04' or 'GRCh37:2013_09'; "
            "otherwise the most recent installed numbered release is used. "
            "This argument is ignored for MAF files, since each row includes "
            "the reference. "
            "For VCF files, this is used if specified, and otherwise is guessed from "
            "the header. For variants specified on the commandline with --variant, "
            "this option is required."))

    variant_arg_group.add_argument(
        "--download-reference-genome-data",
        action="store_true",
        default=False,
        help=(
            ("Automatically download genome reference data required for "
             "annotation using PyEnsembl. Otherwise you must first run "
             "'pyensembl install' for the release/species corresponding "
             "to the genome used in your VCF.")))

    variant_arg_group.add_argument(
        "--json-variants",
        default=[],
        action="append",
        help="Path to a VariantCollection JSON file (repeatable).")

    policy = arg_parser.add_argument_group("Intervals and error handling") if standalone else variant_arg_group
    policy.add_argument(
        "--interval-list", metavar="PATH", help="Picard capture targets with a SAM sequence dictionary")
    policy.add_argument(
        "--interval-mode", choices=("overlap", "contained"),
        help="Require any (default) or all affected bases, insertion flanks or breakend anchors")
    policy.add_argument(
        "--include-filtered", action="store_true", default=not DEFAULT_ONLY_PASSING,
        help="Include VCF records with FILTER values other than PASS or '.'")
    if include_skip_errors:
        policy.add_argument(
            "--skip-errors", action="store_true",
            help="Continue after annotation errors, retaining Failure rows in the output")
    policy.add_argument(
        "--skip-unannotated-contigs", action="store_true",
        help="Warn and skip variants whose primary contig is absent from the annotation")

    if include_germline:
        add_germline_args(arg_parser)

    return variant_arg_group


def make_variants_parser(
    *, add_version=False, include_germline=False, include_skip_errors=True, standalone=False, **kwargs
):
    """
    Parameters
    ----------
    add_version : bool, default False
        When ``True``, add a ``--version`` flag printing ``varcode <version>``.
        Defaults to ``False`` so downstream CLIs (e.g. ``isovar``, ``vaxrank``)
        building parsers with ``parents=[...]`` or defining their own
        ``--version`` option do not conflict with Varcode's.
    include_germline : bool, default False
        When ``True``, also attach ``--germline-vcf`` via
        :func:`add_germline_args`. Defaults to ``False`` for backwards
        compatibility with downstream CLIs that still declare ``--germline-vcf``
        independently.
    include_skip_errors : bool, default True
        Include the shared annotation error switch.
    standalone : bool, default False
        Use separate sections for variants and filtering options.
    **kwargs : dict
        Passed directly to HelpArgumentParser

    Creates HelpArgumentParser instance with options needed for loading
    variants from VCF, MAF, or JSON files.
    """
    parser = HelpArgumentParser(**kwargs)
    if add_version:
        parser.add_argument(
            "--version",
            action="version",
            version="varcode %s" % __version__,
        )
    add_variant_args(
        parser, include_germline=include_germline, include_skip_errors=include_skip_errors,
        standalone=standalone,
    )
    return parser


@contextmanager
def exit_on_user_error(arg_parser, errors=(ValueError, OSError)):
    """
    Report input and output errors as a one-line ``prog: error: ...`` message
    with exit status 1. Callers keep annotation outside this context so
    internal annotation errors retain their traceback.
    """
    try:
        yield
    except errors as e:
        arg_parser.exit(1, "%s: error: %s\n" % (
            arg_parser.prog, " ".join(str(e).splitlines())))


def check_output_directory(path):
    """
    Fail before any annotation work if an output file can't be written where
    the user asked for it.
    """
    if os.path.isdir(path):
        raise ValueError("output path is a directory: %s" % path)
    directory = os.path.dirname(os.path.abspath(path))
    if not os.path.isdir(directory):
        raise ValueError("output directory does not exist: %s" % directory)


# Genomic coordinates are 1-based. PyEnsembl looks up loci in SQLite, whose
# INTEGER is signed 64-bit; larger values raise OverflowError in the query.
MAX_POSITION = 2 ** 63 - 1


def parse_position(position):
    try:
        parsed = int(position)
    except ValueError:
        raise ValueError(
            "--variant position must be an integer, got %r" % (position,)
        ) from None
    if not 1 <= parsed <= MAX_POSITION:
        raise ValueError(
            "--variant position is out of range, got %s (must be between 1 and %d)" % (
                parsed, MAX_POSITION))
    return parsed


def download_and_install_reference_data(variant_collections):
    unique_genomes = {
        variant.genome
        for variant_collection in variant_collections
        for variant in variant_collection
    }
    for genome in unique_genomes:
        if not genome.required_local_files_exist():
            genome.download()
            genome.index()


def variant_collection_from_args(args, required=True):
    """Build a `VariantCollection` from parsed CLI arguments.

    Loads and combines variants from `--vcf`, `--maf`, `--variant`, and
    `--json-variants` inputs, optionally attaching `--genome-fasta`.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed CLI namespace produced by a parser configured with
        `add_variant_args()`.
    required : bool, default True
        If True, raise `ValueError` when no variant sources are specified.

    Returns
    -------
    VariantCollection
        Combined collection of loaded variants.
    """
    from ..maf import load_maf
    from ..variant import Variant
    from ..variant_collection import VariantCollection
    from ..vcf import load_vcf

    variant_collections = []
    fasta = getattr(args, "genome_fasta", None)
    if fasta is not None and not os.path.isfile(fasta):
        raise ValueError("--genome-fasta is not a readable FASTA file: %s" % fasta)

    for vcf_path in args.vcf:
        variant_collections.append(
            load_vcf(
                vcf_path, genome=args.genome, parse_structural_variants=True,
                only_passing=not args.include_filtered, warn_on_filtered=True))

    for maf_path in args.maf:
        variant_collections.append(load_maf(maf_path))

    if args.variant:
        if not args.genome:
            raise ValueError(
                "--genome must be specified when using --variant")

        variants = [
            Variant(
                chromosome,
                start=parse_position(position),
                ref=ref,
                alt=alt,
                genome=args.genome,
                convert_ucsc_contig_names=True)
            for (chromosome, position, ref, alt)
            in args.variant
        ]
        variant_collection = VariantCollection(variants)
        variant_collections.append(variant_collection)

    for json_path in args.json_variants:
        with open(json_path, "r") as f:
            variant_collections.append(
                VariantCollection.from_json(f.read()))

    if required and len(variant_collections) == 0:
        raise ValueError(
            "No variants loaded (use --maf, --vcf, --variant, or --json-variants options)")

    if fasta is not None:
        from ..genome import Genome
        assemblies = {v.reference_name for collection in variant_collections for v in collection}
        if len(assemblies) > 1:
            raise ValueError("--genome-fasta requires inputs from one reference assembly")
        genomes = {}
        wrapped = []
        for collection in variant_collections:
            replacements = {}
            for variant in collection:
                key = id(variant.genome)
                if key not in genomes:
                    genomes[key] = Genome(variant.genome, fasta=fasta)
                replacements[variant] = type(variant).from_dict({
                    **variant.to_dict(), "genome": genomes[key]})
            wrapped.append(VariantCollection(
                [replacements[v] for v in collection],
                sources=collection.sources,
                source_to_metadata_dict={
                    source: {replacements[v]: metadata for v, metadata in entries.items() if v in replacements}
                    for source, entries in collection.source_to_metadata_dict.items()}))
        variant_collections = wrapped

    if args.download_reference_genome_data:
        download_and_install_reference_data(variant_collections)

    # pylint: disable=no-value-for-parameter
    combined = VariantCollection.union(*variant_collections)
    mode = getattr(args, "interval_mode", None)
    if getattr(args, "interval_list", None):
        combined = combined.filter_by_interval_list(args.interval_list, mode=mode or "overlap")
    elif mode:
        raise ValueError("--interval-mode requires --interval-list")
    if getattr(args, "skip_unannotated_contigs", False):
        return combined.on_annotated_contigs()
    return combined


def germline_context_from_args(
    args,
    *,
    genome=None,
    somatic_variants=None,
    only_passing=None,
    completeness=None,
):
    """Build a :class:`~varcode.GermlineContext` from parsed ``--germline-vcf`` CLI args.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed CLI namespace produced by a parser configured with
        :func:`add_germline_args` (or an equivalent ``--germline-vcf`` option
        yielding a single path or a sequence of paths).
    genome : pyensembl.Genome, str, int, or None, optional
        Reference genome override passed to :func:`varcode.load_vcf`. When
        ``None``, falls back to ``getattr(args, "genome", None)``.
    somatic_variants : iterable of Variant, optional
        Scope matched-normal loading and apply the selected overlap policy.
        Omitting this argument preserves full-file loading.
    only_passing : bool or None, optional
        Whether to drop filtered VCF records. When ``None``, defaults to
        ``not getattr(args, "include_filtered", not DEFAULT_ONLY_PASSING)``.
    completeness : Completeness or None, optional
        Defaults to SPARSE for scoped loads and COMPLETE for full files.

    Returns
    -------
    GermlineContext or None
        Combined germline context across all supplied ``--germline-vcf`` files,
        or ``None`` if no germline VCF paths were provided.

    Raises
    ------
    ValueError
        If the supplied files use different reference assemblies or name
        more than one sample.
    """
    from ..germline import GermlineContext

    raw = getattr(args, "germline_vcf", None)
    if not raw:
        return None
    if isinstance(raw, (str, os.PathLike)):
        paths = [os.fspath(raw)]
    else:
        paths = [os.fspath(p) for p in raw if p]
    if not paths:
        return None

    resolved_genome = genome if genome is not None else getattr(args, "genome", None)
    resolved_only_passing = (
        not getattr(args, "include_filtered", not DEFAULT_ONLY_PASSING)
        if only_passing is None
        else only_passing
    )
    window = getattr(args, "germline_window_bp", None)
    if window is not None and somatic_variants is None:
        raise ValueError("--germline-window-bp requires somatic variants")
    if window is None:
        window = DEFAULT_GERMLINE_WINDOW_BP
    elif window == "all":
        window = None
    else:
        try:
            window = int(window)
            if window < 0:
                raise ValueError
        except ValueError:
            raise ValueError("--germline-window-bp must be a nonnegative integer or all") from None
    if somatic_variants is not None and window is not None:
        import warnings
        warnings.warn(
            f"Limiting the germline baseline to somatic spans and breakend mates "
            f"with {window} bp flanks. Use --germline-window-bp all to include "
            "distant alleles on long transcripts.", stacklevel=2)
    return GermlineContext.from_germline_vcf(
        paths, genome=resolved_genome,
        only_passing=resolved_only_passing, warn_on_filtered=True,
        completeness=completeness, metadata={"source_paths": tuple(paths)},
        somatic_variants=somatic_variants, window_bp=window,
        overlap_policy=getattr(args, "germline_overlap", DEFAULT_GERMLINE_OVERLAP),
    )
