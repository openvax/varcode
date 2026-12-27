"""Complete DNA annotation and optional, independently selected views."""

from __future__ import annotations

from dataclasses import dataclass
import gzip
from hashlib import file_digest
import json
import os
from pathlib import Path
from typing import Any, Literal, Self

from serializable.helpers import to_serializable_repr

from .defaults import DEFAULT_RAISE_ON_ERROR
from .effects import EffectCollection, Failure
from .effects.structural_serialization import effect_collection_from_serializable_repr
from .extra_orfs import GenomeExtraORFs, prepare_extra_orfs
from .phasing import VCFPhaseResolver
from .reference_metadata import reference_metadata
from .variant_collection import VariantCollection
from .version import __version__


def orf_scope(prepared, genome):
    """Describe the exact placement used, including failures outside any locus."""
    if prepared is None:
        return {"status": "disabled"}
    evidence = prepared.evidence
    if isinstance(prepared, GenomeExtraORFs):
        placed = prepared.for_genome(genome)
        excluded = [(item.orf_id, item.reason) for item in prepared.excluded(genome)]
    else:
        placed = prepared
        excluded = [(record.orf_id, reason) for record, reason in placed.excluded]
        excluded.extend((item.orf_id, item.reason) for item in placed.unlifted)
    return {
        "status": "unavailable" if placed.missing and placed.metadata is None else "assessed",
        "missing": placed.missing,
        "catalog": placed.metadata,
        "evidence": evidence.to_dict() if evidence is not None else "all",
        "excluded": [{"orf_id": key, "reason": reason} for key, reason in excluded],
        "placements": len(placed.references) if placed.catalog is None else None,
    }


def reference_fasta_path(genome) -> Path | None:
    """Find an attached or installed DNA file without opening a new reader."""
    reader = getattr(genome, "_fasta_override", None)
    path = getattr(genome, "_fasta_path", None) or (
        getattr(reader, "filename", None) if reader is not None else getattr(genome, "genome_fasta_path", None))
    return Path(os.fsdecode(path)).expanduser().resolve() if path else None


def validate_annotation_outputs(variants, outputs, *, germline=None, inputs=()) -> None:
    """Reject output aliases of known inputs and other requested outputs."""
    if not any(path is not None for path in outputs.values()):
        return
    sources: list[object] = list(inputs)
    collections = [variants]
    if germline is not None:
        collections.append(germline.variants)
        sources.append(germline.metadata.get("source_path"))
    for calls in collections:
        sources.extend(calls.sources)
        genomes = {id(v.genome): v.genome for v in calls}
        sources.extend(reference_fasta_path(g) for g in genomes.values())
    paths = {
        Path(os.fsdecode(p)).expanduser().resolve()
        for p in sources
        if isinstance(p, (str, bytes, os.PathLike)) and p
    }
    for name, path in outputs.items():
        if path is None:
            continue
        destination = Path(os.fsdecode(path)).expanduser().resolve()
        if destination in paths or (destination.exists() and any(
                p.exists() and destination.samefile(p) for p in paths)):
            raise ValueError(f"{name} requires a separate path from inputs and other outputs")
        paths.add(destination)


def reference_scope(genome, prepared):
    """Record local DNA identity without opening or downloading an uninstalled genome."""
    reference = reference_metadata(genome)
    path = reference_fasta_path(genome)
    reference["fasta"] = None
    if path:
        with path.open("rb") as stream:
            reference["fasta"] = {"path": str(path), "sha256": file_digest(stream, "sha256").hexdigest()}
    elif (reader := getattr(genome, "_fasta_override", None)) is not None:
        reference["fasta"] = {"reader": type(reader).__qualname__, "sha256": None}
    reference["extra_orfs"] = orf_scope(prepared, genome)
    return reference


@dataclass(frozen=True, slots=True)
class DNAAnnotation:
    """An unfiltered effect graph and its resolved input-level settings."""

    effects: EffectCollection
    settings: dict[str, Any]

    def select(self, *, only_coding: bool = False, one_per_variant: bool = False,
               policy: Literal["canonical", "protein"] = "canonical") -> EffectCollection:
        """Select a display view while retaining every diagnostic.

        Parameters
        ----------
        only_coding : bool
            Drop silent and noncoding predictions before selection.
        one_per_variant : bool
            Choose one representative prediction per variant.
        policy : {"canonical", "protein"}
            Ranking rule for representative predictions.

        Returns
        -------
        EffectCollection
            Selected predictions and all failures, possibly empty.
        """
        predictions = self.effects.filter(lambda effect: not isinstance(effect, Failure))
        if only_coding:
            predictions = predictions.drop_silent_and_noncoding()
        if one_per_variant:
            predictions = predictions.clone_with_new_elements(
                list(predictions.top_priority_effect_per_variant(policy=policy).values()))
        failures = [effect for effect in self.effects if isinstance(effect, Failure)]
        return predictions.clone_with_new_elements([*predictions, *failures])

    def to_json(self) -> str:
        """Return the complete graph and settings in a versioned JSON envelope."""
        return json.dumps({"schema": "varcode.dna.v1", "settings": self.settings,
                           "effects": to_serializable_repr(self.effects)}, allow_nan=False)

    @classmethod
    def from_json(cls, data: str | bytes) -> Self:
        """Restore a complete archive without running annotation.

        Parameters
        ----------
        data : str or bytes
            Contents of an exported DNA JSON file.

        Returns
        -------
        DNAAnnotation
            The original graph and settings. An unsupported envelope or
            unrecognized class in the graph raises ValueError.
        """
        payload = json.loads(data)
        if (not isinstance(payload, dict) or payload.get("schema") != "varcode.dna.v1"
                or not isinstance(payload.get("settings"), dict)
                or payload["settings"].get("stage") not in ("input", "phase_refined")
                or "effects" not in payload):
            raise ValueError("Expected a varcode.dna.v1 archive")
        return cls(effect_collection_from_serializable_repr(payload["effects"]), payload["settings"])


def annotate_variants(
        variants: VariantCollection, *, extra_orfs=None, germline=None, phase_resolver=None,
        annotator=None, raise_on_error: bool | None = DEFAULT_RAISE_ON_ERROR,
        stage: Literal["input", "phase_refined"] = "input",
        input_settings: dict[str, Any] | None = None,
        output_effects_json: str | Path | None = None,
) -> DNAAnnotation:
    """Annotate every input before transcript selection, ranking or RNA refinement.

    Parameters
    ----------
    variants : VariantCollection
        All calls in scope. An empty collection yields an empty graph.
    extra_orfs : optional
        Installed ORFdata evidence selection or explicit ORFs, disabled by default.
    germline, phase_resolver, annotator : optional
        Same contracts as VariantCollection.effects.
    raise_on_error : bool or None
        None retains missing contigs as failures. False retains annotation
        errors too. True raises on either.
    stage : {"input", "phase_refined"}
        Identify a separate later pass without overwriting its baseline.
    input_settings : dict, optional
        JSON-compatible loading options supplied by the caller.
    output_effects_json : path-like, optional
        Write the complete native archive before selecting a display view.
        A path shared with a known input (including a separate VCF used by
        VCFPhaseResolver) raises ValueError before annotation. This check
        includes hard links and symlinks.

    Returns
    -------
    DNAAnnotation
        Every effect and failure with its original alternatives and provenance.
        Annotation and I/O errors propagate according to the requested policy.
    """
    if stage not in ("input", "phase_refined"):
        raise ValueError("Expected input or phase_refined stage")
    vcf_phase = isinstance(phase_resolver, VCFPhaseResolver)
    phase_sources = sorted(map(str, phase_resolver.sources)) if vcf_phase else []
    validate_annotation_outputs(
        variants, {"output_effects_json": output_effects_json}, germline=germline,
        inputs=((input_settings or {}).get("interval_list"), *phase_sources))
    prepared = prepare_extra_orfs(extra_orfs)
    genomes = {id(v.genome): v.genome for v in variants}
    effects = variants.effects(extra_orfs=prepared, germline=germline, phase_resolver=phase_resolver,
                               annotator=annotator, raise_on_error=raise_on_error)
    settings = {
        "varcode": __version__, "stage": stage,
        "annotator": effects.annotator, "annotator_version": effects.annotator_version,
        "transcript_scope": "all", "raise_on_error": raise_on_error,
        "references": [reference_scope(g, prepared) for g in genomes.values()],
        "input": input_settings or {}, "sources": sorted(map(str, variants.sources)),
        "germline": None if germline is None else {
            "sample": germline.sample, "window_bp": germline.metadata.get("window_bp"),
            "completeness": germline.completeness.value, "max_phase_hypotheses": germline.max_phase_hypotheses,
            "sources": sorted(map(str, germline.variants.sources)),
        },
        "phase": None if phase_resolver is None else {
            "resolver": type(phase_resolver).__qualname__, "source": getattr(phase_resolver, "phase_source", None),
            "sample": phase_resolver.sample if vcf_phase else getattr(phase_resolver, "_sample", None),
            "sources": phase_sources,
        },
    }
    result = DNAAnnotation(effects, settings)
    if output_effects_json is not None:
        destination = Path(os.fsdecode(output_effects_json)).expanduser()
        destination.parent.mkdir(parents=True, exist_ok=True)
        payload = result.to_json()
        if destination.suffix == ".gz":
            with gzip.open(destination, "wt", encoding="utf-8") as handle:
                handle.write(payload)
        else:
            destination.write_text(payload, encoding="utf-8")
    return result
