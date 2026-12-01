"""Portable evidence for one candidate without traversing its sibling effects."""

from __future__ import annotations

import json
from dataclasses import fields
from typing import Any

from serializable.helpers import to_json

from .effect_candidates import EffectCandidate
from .effect_hypotheses import RealizedTranscriptProduct
from .mutant_transcript import MutantTranscript
from .effect_traversal import Candidate
from .product_coordinates import compact_product_fields


def _plain_record(record):
    cls = record.pop("__class__", None)
    if cls is None:
        return record
    if cls["__module__"] == "builtins" and cls["__name__"] in (
        "tuple",
        "set",
        "frozenset",
    ):
        return record["__value__"]
    record["record_type"] = cls["__module__"] + "." + cls["__name__"]
    return record


def _product(
    model: RealizedTranscriptProduct | MutantTranscript | None,
    protein: str | None,
    include_positions: bool,
) -> dict[str, Any]:
    record: dict[str, Any] = {"cdna_sequence": None, "evidence": {}}
    if model is not None:
        record.update({f.name: getattr(model, f.name) for f in fields(model)})
        record.pop("mutant_protein_sequence", None)
        record["evidence"] = dict(model.evidence or {})
    record["protein_sequence"] = protein
    return record if include_positions else compact_product_fields(record)


def candidate_provenance(
    candidate: Candidate, *, include_genomic_positions: bool = False
) -> dict[str, Any]:
    """Export one native candidate as JSON-compatible evidence.

    Both annotators put paired products under ``outcomes[*].baseline`` and
    ``outcomes[*].mutant``. Each enumerated comparison keeps its hypothesis.
    A bare candidate has one comparison with a null hypothesis. Missing
    sequences are null. Coordinate runs encode (first, step, count) in cDNA
    order, including descending and unmapped runs. Set
    ``include_genomic_positions=True`` for the original per-base vectors.
    Unsupported wrapper types raise TypeError.
    """
    if not isinstance(candidate, EffectCandidate):
        raise TypeError(f"Unsupported candidate type: {type(candidate).__name__}")
    effect = candidate.effect
    ordinal_key = (
        candidate.ordinal_key
        if candidate.ordinal_key is not None
        else getattr(effect, "mechanism_rank", None)
    )
    probability = (
        candidate.probability
        if candidate.probability is not None
        else getattr(effect, "probability", None)
    )
    phase_mass = (
        candidate.phase_mass
        if candidate.phase_mass is not None
        else candidate.evidence.get("phase_mass")
    )
    record: dict[str, Any] = dict(
        source=candidate.source,
        evidence=dict(candidate.evidence),
        mechanisms=candidate.mechanisms,
        phase=candidate.phase,
        uncertainty=candidate.uncertainty,
        ordinal_key=ordinal_key,
        probability=probability,
        phase_mass=phase_mass,
    )
    if candidate.first_enumeration_index is not None:
        record["first_enumeration_index"] = candidate.first_enumeration_index

    outcomes = [
        dict(
            hypothesis=item.hypothesis,
            change_aa_offset=item.change_aa_offset,
            change_cdna_offset=item.change_cdna_offset,
            baseline=_product(
                item.baseline, item.baseline.protein_sequence, include_genomic_positions
            ),
            mutant=_product(
                item.mutant, item.mutant.protein_sequence, include_genomic_positions
            ),
        )
        for item in candidate.outcomes
    ]
    if not outcomes:
        effect = candidate.effect
        outcomes.append(
            dict(
                hypothesis=None,
                change_aa_offset=effect.aa_mutation_start_offset,
                change_cdna_offset=None,
                baseline=_product(
                    effect.baseline_transcript,
                    effect.original_protein_sequence,
                    include_genomic_positions,
                ),
                mutant=_product(
                    effect.mutant_transcript,
                    effect.mutant_protein_sequence,
                    include_genomic_positions,
                ),
            )
        )
    return json.loads(
        to_json({**record, "outcomes": outcomes}), object_hook=_plain_record
    )
