# PYTHON_ARGCOMPLETE_OK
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

"""Implementation of the ``varcode effects`` CLI subcommand."""

import csv
from operator import attrgetter
from pathlib import Path
import sys

import argcomplete

from .variant_args import (
    add_variant_args,
    check_output_directory,
    configure_cli_logging,
    exit_on_user_error,
    collection_raise_on_error_from_args,
    germline_context_from_args,
    make_variants_parser,
    variant_collection_from_args,
    write_cli_dataframe,
)


def add_effects_args(parser):
    """Attach ``varcode effects`` options onto ``parser``."""
    parser.add_argument(
        "--output-csv", "--output", "-o", dest="output_csv",
        help="CSV output: variant coordinates, gene/transcript IDs, effect type and description, plus SV fields",
    )
    parser.add_argument(
        "--translation-start-sites-csv", "--initiation-csv", metavar="PATH",
        help="Write an additional CSV of competing translation start sites for each retained effect and "
             "transcript path. Includes mapped start and stop bases, phase and unresolved comparisons.",
    )
    parser.add_argument(
        "--titer", action="store_true",
        help="Add TITER context scores to --translation-start-sites-csv using ORFDATA_TITER_WEIGHTS_DIR "
             "or the local ORFdata cache. Requires varcode[titer].",
    )
    parser.add_argument(
        "--titer-weights-dir", metavar="DIR", type=Path,
        help="Look for verified TITER weights in DIR before the cache. Implies --titer.",
    )
    parser.add_argument(
        "--titer-download", action="store_true",
        help="Allow ORFdata to download missing pinned TITER weights. Implies --titer.",
    )
    parser.add_argument(
        "--extra-orfs", action="append", metavar="EVIDENCE",
        help="Add ORFdata consequences and predicted changes at AUG start sites. "
             "Choose all, ribosome, ms, proteomics or immunopeptidomics. "
             "Repeat to include ORFs with any selected evidence. Uses the ORF catalogues "
             "installed for the genome; `orfdata setup` installs more.",
    )
    parser.add_argument(
        "--one-per-variant",
        default=False,
        action="store_true",
        help=(
            "Only return highest priority effect overlapping a variant, "
            "otherwise all overlapping transcripts are returned."
        ),
    )
    parser.add_argument(
        "--only-coding",
        default=False,
        action="store_true",
        help="Filter silent and non-coding effects",
    )
    return parser


def attach_effects_parser(parser):
    """Attach both shared variant options and ``effects`` options onto a subparser."""
    add_variant_args(parser, include_germline=True)
    return add_effects_args(parser)


arg_parser = make_variants_parser(
    prog="varcode effects",
    description="Annotate variants with overlapping gene names and predicted coding effects",
    epilog="Other subcommands: varcode genes (see `varcode --help`)",
    add_version=True,
    include_germline=True,
)
add_effects_args(arg_parser)


def write_translation_start_sites_csv(stream, effects, titer_scorer):
    """Keep the original site columns and append paired model scores on request."""
    from ..translation_starts import TranslationStartSite, translation_start_sites

    fields = tuple(f for f in TranslationStartSite._fields if f not in ("score_deltas", "model_conflicts"))
    values = attrgetter(*fields)
    scorers = (titer_scorer,) if titer_scorer is not None else ()
    extra = (
        "ref_noderer", "alt_noderer", "ref_titer_context", "alt_titer_context",
        "titer_context_delta", "titer_unavailable_reason", "model_conflicts",
    ) if scorers else ()
    writer = csv.writer(stream)
    writer.writerow(("effect_index", *fields, *extra))
    for index, effect in enumerate(effects):
        for site in translation_start_sites(effect, extra_scorers=scorers):
            row = (index, *values(site))
            if scorers:
                noderer = site.score_delta("noderer2014")
                titer = site.score_delta("titer_context")
                row += (
                    noderer.ref_value if noderer else None, noderer.alt_value if noderer else None,
                    titer.ref_value if titer else None, titer.alt_value if titer else None,
                    titer.delta if titer else None, titer.unavailable_reason if titer else None,
                    "|".join(site.model_conflicts),
                )
            writer.writerow(row)


def main(args_list=None):
    """
    Script which loads variants and annotates them with overlapping genes
    and predicted coding effects.

    Example usage:
        varcode
            --vcf mutect.vcf \
            --vcf strelka.vcf \
            --maf tcga_brca.maf \
            --variant chr1 498584 C G \
            --json-variants more_variants.json
    """
    if args_list is None:
        argcomplete.autocomplete(arg_parser)
        args_list = sys.argv[1:]

    args = arg_parser.parse_args(args_list)
    configure_cli_logging()

    from ..effects import Failure
    from ..errors import ReferenceMismatchError

    with exit_on_user_error(arg_parser, errors=(ValueError, OSError, ImportError)):
        if args.output_csv:
            check_output_directory(args.output_csv)
        if args.translation_start_sites_csv:
            check_output_directory(args.translation_start_sites_csv)
            destination = Path(args.translation_start_sites_csv).resolve()
            other_files = [args.output_csv, args.genome_fasta, *args.vcf, *args.maf,
                           *args.germline_vcf, *args.json_variants]
            if any(destination == Path(f).resolve() for f in other_files if f):
                raise ValueError("--translation-start-sites-csv requires a separate path from the inputs and --output-csv")
        titer_scorer = None
        if args.titer or args.titer_weights_dir is not None or args.titer_download:
            if not args.translation_start_sites_csv:
                raise ValueError("TITER scoring requires --translation-start-sites-csv")
            from orfdata.models import titer_site_scorer

            directory = args.titer_weights_dir
            if directory is not None and not directory.expanduser().is_dir():
                raise ValueError(f"TITER weights directory not found: {directory}")
            titer_scorer = titer_site_scorer(weights_dir=directory, download=args.titer_download)
        variants = variant_collection_from_args(args)
        germline_context = germline_context_from_args(args, somatic_variants=variants)
        from ..extra_orfs import prepare_extra_orfs
        selection = args.extra_orfs
        if selection and "all" in selection:
            if len(selection) != 1:
                raise ValueError("--extra-orfs all cannot be combined with evidence filters")
            selection = "all"
        extra_orfs = prepare_extra_orfs(selection)
        if extra_orfs is not None:
            for genome in {id(v.genome): v.genome for v in variants}.values():
                extra_orfs.for_genome(genome)
    try:
        effects_kwargs = dict(
            raise_on_error=collection_raise_on_error_from_args(args),
            extra_orfs=extra_orfs,
        )
        if germline_context is not None:
            effects_kwargs["germline"] = germline_context
        effects = variants.effects(**effects_kwargs)
    except ReferenceMismatchError as error:
        arg_parser.exit(1, "%s: error: %s Use --skip-errors to retain failed annotations.\n" % (
            arg_parser.prog, error))
    # Annotation failures are diagnostics, not biological effects to rank or
    # discard with coding filters. Keep every failed transcript visible.
    failures = [effect for effect in effects if isinstance(effect, Failure)]
    effects = effects.filter(lambda effect: not isinstance(effect, Failure))
    if args.only_coding:
        effects = effects.drop_silent_and_noncoding()
    if args.one_per_variant:
        variant_to_effect_dict = effects.top_priority_effect_per_variant()
        effects = effects.clone_with_new_elements(list(variant_to_effect_dict.values()))

    effects = effects.clone_with_new_elements(list(effects) + failures)

    if args.translation_start_sites_csv:
        with exit_on_user_error(arg_parser), open(args.translation_start_sites_csv, "w", newline="") as stream:
            write_translation_start_sites_csv(stream, effects, titer_scorer)

    effects_dataframe = effects.to_dataframe(include_archive=True)
    if args.skip_errors or failures:
        effects_dataframe["annotation_error"] = [getattr(e, "error", None) for e in effects]
    if args.output_csv:
        with exit_on_user_error(arg_parser, errors=(OSError,)):
            effects_dataframe.to_csv(args.output_csv, index=False)
    else:
        write_cli_dataframe(effects_dataframe, drop_display_columns=("effect_json",))
