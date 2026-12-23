"""Resolve an input-level DNA annotation once for all consumers."""

from __future__ import annotations

from argparse import ArgumentParser, Namespace
from dataclasses import dataclass
from hashlib import file_digest
from pathlib import Path
from typing import TYPE_CHECKING

from .variant_args import (
    check_output_directory,
    collection_raise_on_error_from_args,
    germline_context_from_args,
)

if TYPE_CHECKING:
    from ..annotators import EffectAnnotator
    from ..effects import EffectCollection
    from ..extra_orfs import GenomeExtraORFs
    from ..germline import GermlineContext
    from ..variant_collection import VariantCollection


def add_effect_annotation_args(parser: ArgumentParser) -> ArgumentParser:
    """Register annotation and archive flags independently of summary options.

    Parameters
    ----------
    parser : ArgumentParser
        A parser with Varcode's variant and optional matched-normal options.

    Returns
    -------
    ArgumentParser
        The same parser. The consumer retains its own output and ranking options.
    """
    group = parser.add_argument_group("DNA annotation")
    group.add_argument("--extra-orfs", action="append", metavar="EVIDENCE",
                       help="Add ORFdata effects for all, ribosome, ms, proteomics or "
                            "immunopeptidomics. Repeat for any selected evidence.")
    group.add_argument("--extra-orf-catalog", action="append", metavar="NAME",
                       help="Require this ORFdata catalog with --extra-orfs (repeatable). "
                            "By default use the installed catalogs for this genome.")
    group.add_argument("--effect-annotator", metavar="NAME",
                       help="Registered effect annotator (default: current Varcode annotator).")
    group.add_argument("--effect-phase-sample", metavar="SAMPLE",
                       help="Include joint effects supported by the VCF phase sets for SAMPLE.")
    group.add_argument("--output-effects-json", metavar="PATH",
                       help="Archive all input effects, failures, alternatives and resolved settings "
                            "before any coding or priority filter.")
    return parser


@dataclass(frozen=True, slots=True)
class EffectRequest:
    """Resolved annotation of a specific input collection, before filtering."""

    variants: VariantCollection
    annotator: EffectAnnotator
    germline: GermlineContext | None
    phase_sample: str | None
    extra_orfs: GenomeExtraORFs | None
    raise_on_error: bool | None
    settings: dict
    output: Path | None

    def annotate(self) -> EffectCollection:
        """Run the resolved collection policy and write the requested archive.

        Returns
        -------
        EffectCollection
            All effects in the collection's native order. With no variants
            the result is an empty collection carrying the resolved settings.

        Raises
        ------
        OSError
            The requested output cannot be written. Annotation exceptions
            propagate according to the collection error policy.
        """
        from ..phasing import VCFPhaseResolver

        phase = VCFPhaseResolver(self.variants, self.phase_sample) if self.phase_sample else None
        effects = self.variants.effects(
            annotator=self.annotator, germline=self.germline, phase_resolver=phase,
            extra_orfs=self.extra_orfs, raise_on_error=self.raise_on_error,
        )
        effects.annotation_settings = dict(self.settings)
        if self.output is not None:
            effects.write_json(self.output)
        return effects


def effect_request_from_args(args: Namespace, variants: VariantCollection) -> EffectRequest:
    """Resolve the same inputs and settings used by ``varcode effects``.

    Parameters
    ----------
    args : Namespace
        Parsed variant and DNA annotation options.
    variants : VariantCollection
        Unfiltered inputs from ``variant_collection_from_args`` or the
        corresponding collection already held by a downstream consumer.

    Returns
    -------
    EffectRequest
        Call ``.annotate()`` once before selecting transcripts or refining
        phase with reads. Archive settings describe the original collection.

    Raises
    ------
    ValueError
        Incompatible options, unknown sample or unavailable named catalog.
    """
    from ..annotators import registered_annotators, resolve_annotator
    from ..defaults import DEFAULT_GERMLINE_OVERLAP
    from ..extra_orfs import GenomeExtraORFs, prepare_extra_orfs
    from ..reference_metadata import reference_metadata
    from ..version import __version__

    output = Path(args.output_effects_json) if args.output_effects_json else None
    fasta = getattr(args, "genome_fasta", None)
    if output:
        check_output_directory(str(output))
        paths = [fasta, getattr(args, "output_csv", None), getattr(args, "translation_start_sites_csv", None)]
        for option in ("vcf", "maf", "germline_vcf", "json_variants"):
            inputs = getattr(args, option, None) or []
            paths.extend([inputs] if isinstance(inputs, (str, Path)) else inputs)
        for path in filter(None, paths):
            other = Path(path)
            if output.resolve() == other.resolve() or (output.exists() and other.exists() and output.samefile(other)):
                raise ValueError("--output-effects-json requires a separate path from inputs and other outputs")
    sample = args.effect_phase_sample
    if sample is not None and sample not in variants.samples:
        raise ValueError(f"Unknown phase sample {sample!r}. Available samples {variants.samples}")
    if args.effect_annotator is not None and args.effect_annotator not in registered_annotators():
        raise ValueError(f"Unknown effect annotator {args.effect_annotator!r}")
    annotator = resolve_annotator(args.effect_annotator)
    germline = germline_context_from_args(args, somatic_variants=variants)
    selection = args.extra_orfs
    if selection and "all" in selection:
        if len(selection) != 1:
            raise ValueError("--extra-orfs all cannot be combined with evidence filters")
        selection = "all"
    orfs = prepare_extra_orfs(selection)
    if args.extra_orf_catalog:
        if orfs is None:
            raise ValueError("--extra-orf-catalog requires --extra-orfs")
        orfs = GenomeExtraORFs(orfs.evidence, catalogs=tuple(dict.fromkeys(args.extra_orf_catalog)))
    references = []
    for genome in {id(v.genome): v.genome for v in variants}.values():
        record = reference_metadata(genome)
        record["extra_orfs"] = {"status": "disabled"} if orfs is None else orfs.placement_summary(genome)
        references.append(record)
    fasta_identity = None
    if fasta:
        with open(fasta, "rb") as stream:
            fasta_identity = dict(name=Path(fasta).name, sha256=file_digest(stream, "sha256").hexdigest())
    policy = collection_raise_on_error_from_args(args)
    settings = dict(
        varcode_version=__version__, stage="input_dna", references=references, fasta=fasta_identity,
        input_count=len(variants), transcripts="all", phase_sample=sample,
        phase_source="vcf_ps" if sample else None, raise_on_error=policy,
        include_filtered=getattr(args, "include_filtered", False),
        skip_unannotated_contigs=getattr(args, "skip_unannotated_contigs", False),
        germline=None if germline is None else dict(
            sample=germline.sample, completeness=germline.completeness.name,
            window_bp=germline.metadata.get("window_bp"),
            sources=list(germline.metadata.get("source_paths", ())),
            overlap=getattr(args, "germline_overlap", DEFAULT_GERMLINE_OVERLAP),
        ),
    )
    return EffectRequest(variants, annotator, germline, sample, orfs, policy, settings, output)
