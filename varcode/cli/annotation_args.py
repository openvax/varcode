"""Shared options for the complete preselection DNA annotation pass."""

from argparse import ArgumentParser, Namespace
from typing import TYPE_CHECKING, Any, Protocol

from .variant_args import check_output_directory, collection_raise_on_error_from_args, germline_context_from_args

if TYPE_CHECKING:
    from ..variant_collection import VariantCollection


class _ArgumentTarget(Protocol):
    """Public interface shared by argparse parsers and their help groups."""

    def add_argument(self, *args: str, **kwargs: Any) -> object: ...


def add_annotation_args(
    parser: ArgumentParser,
    *,
    annotation_group: _ArgumentTarget | None = None,
    output_group: _ArgumentTarget | None = None,
) -> ArgumentParser:
    """Add DNA annotation and export options to a shared variant parser.

    Parameters
    ----------
    parser : ArgumentParser
        Parser already configured with add_variant_args.
    annotation_group, output_group : argparse argument groups, optional
        Place the annotation and archive options in the supplied help sections.

    Returns
    -------
    ArgumentParser
        The same parser, ready for annotation_kwargs_from_args.
    """
    (annotation_group or parser).add_argument(
        "--extra-orfs", action="append", metavar="EVIDENCE",
        help="Add installed ORFdata consequences and AUG start predictions. "
             "Choose all or repeat ribosome, ms, proteomics or immunopeptidomics for any match.",
    )
    (output_group or parser).add_argument(
        "--output-effects-json", metavar="PATH",
        help="Archive all input DNA effects, failures, alternatives and settings before selection.",
    )
    return parser


def validate_output_paths_from_args(args: Namespace, variants: "VariantCollection") -> None:
    """Protect explicit input files and sources retained by the loaded variants."""
    from ..annotation import validate_annotation_outputs

    inputs = [getattr(args, key, None) for key in ("genome_fasta", "interval_list")]
    for name in ("vcf", "maf", "germline_vcf", "json_variants"):
        inputs.extend(getattr(args, name, ()))
    outputs = {}
    for name in ("output_csv", "translation_start_sites_csv", "output_effects_json"):
        path = getattr(args, name, None)
        if path:
            check_output_directory(path)
            outputs["--" + name.replace("_", "-")] = path
    validate_annotation_outputs(variants, outputs, inputs=inputs)


def annotation_kwargs_from_args(args: Namespace, variants: "VariantCollection") -> dict[str, Any]:
    """Resolve shared arguments before annotation, validating output paths.

    Parameters
    ----------
    args : Namespace
        Parsed variant, optional germline and DNA annotation arguments.
    variants : VariantCollection
        Loaded calls used to scope the normal and resolve ORF placements.

    Returns
    -------
    dict
        Keywords for varcode.annotate_variants. Invalid options raise ValueError.
    """
    from ..extra_orfs import GenomeExtraORFs, prepare_extra_orfs

    validate_output_paths_from_args(args, variants)
    selection = args.extra_orfs
    if selection and "all" in selection:
        if len(selection) != 1:
            raise ValueError("--extra-orfs all cannot be combined with evidence filters")
        selection = "all"
    prepared = prepare_extra_orfs(selection)
    if isinstance(prepared, GenomeExtraORFs):
        for genome in {id(v.genome): v.genome for v in variants}.values():
            prepared.for_genome(genome)
    return dict(
        raise_on_error=collection_raise_on_error_from_args(args), extra_orfs=prepared,
        germline=germline_context_from_args(args, somatic_variants=variants),
        input_settings=dict(
            only_passing=not args.include_filtered,
            germline_overlap=getattr(args, "germline_overlap", None),
            interval_list=args.interval_list,
            interval_mode=(args.interval_mode or "overlap") if args.interval_list else None,
            skip_unannotated_contigs=args.skip_unannotated_contigs,
        ),
        output_effects_json=args.output_effects_json,
    )
