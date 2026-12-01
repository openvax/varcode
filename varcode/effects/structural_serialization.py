"""Versioned effect graphs, finite class registry, and safe typed JSON codec.

Effects and transcript-model records use graph references. Ordinary effects
retain their existing reference formats. The ORF schema additionally snapshots
reference RNAs and coding models, independently of an annotation database.

:func:`effect_serialization_classes` exposes the finite reviewed class allowlist
for native Varcode effect and :class:`~varcode.EffectCollection` archives, and
:func:`effect_from_json` / :func:`effect_collection_from_json` decode those
archives without importing arbitrary module or function names from input data.
"""

from __future__ import annotations

from collections import OrderedDict
from collections.abc import Mapping
from dataclasses import dataclass, fields, replace
from enum import Enum
from functools import lru_cache
from inspect import Parameter, signature
import json
from types import MappingProxyType
from typing import TYPE_CHECKING, Any

from serializable import DataclassSerializable
from serializable.helpers import (
    SERIALIZED_DICTIONARY_KEYS_FIELD,
    parse_serialized_keys_index,
    to_json as serializable_to_json,
)

from ..effect_candidates import EffectCandidate
from ..product_coordinates import compact_product_fields, restore_product_fields

if TYPE_CHECKING:
    from .effect_classes import MutationEffect
    from .effect_collection import EffectCollection


@dataclass(frozen=True)
class EffectReference(DataclassSerializable):
    """Zero-based node reference within a serialized native effect graph."""

    index: int


# Backwards-compatible alias for legacy serialized archives.
_EffectReference = EffectReference


# Explicit post-construction annotation state. Do not archive caches, logger
# handles, or arbitrary implementation attributes from __dict__.
_ATTACHED_FIELDS = (
    "mutant_transcript", "baseline_transcript", "affected_exons",
    "candidate_evidence", "extra_candidates", "_original_protein_sequence",
    "_mutant_protein_sequence", "_modifies_coding_sequence",
    "_modifies_protein_sequence", "modifies_coding_sequence",
    "modifies_protein_sequence", "variants", "phase_source", "annotator",
    "annotator_version", "observed_mutant_transcripts",
    "candidates", "realized_candidates", "hypotheses", "mechanism_rank",
    "probability", "splice_signal", "germline_unknown",
    "germline_phase_state", "germline_variants_in_window",
    "orf_annotation",
    "open_phase_blocks", "search_status", "refinement_conflicts",
)

# Legacy attachment keys written by pre-13.1 archives; still accepted on decode
# so older serialized archives remain readable without retaining private slots.
_LEGACY_ATTACHED_FIELDS = frozenset({
    "_cryptic_candidates",
    "_splice_candidates",
    "_extra_candidates",
    "most_likely_candidate",
    "highest_priority_candidate",
})

# A comparison describes one outcome, independently of candidate containers
# and back-references to an enclosing annotation. Its inert projection retains
# the mechanism, transcript model and evidence but does not archive siblings.
_ALTERNATIVE_FIELDS = {
    "primary_effects", "candidates", "extra_candidates", "hypotheses",
    "realized_candidates", "orf_annotation",
}

_PRIMITIVE_TYPES = (type(None), bool, int, float, str)
_COLLECTIONS_BUILT_FROM_VALUE = (set, frozenset, tuple)


_INIT_PARAM_CACHE: dict[type[Any], frozenset[str]] = {}


def _init_param_names(cls: type[Any]) -> frozenset[str]:
    cached = _INIT_PARAM_CACHE.get(cls)
    if cached is not None:
        return cached
    names = frozenset(
        name
        for name, parameter in signature(getattr(cls, "__init__")).parameters.items()
        if name != "self"
        and parameter.kind not in (Parameter.VAR_POSITIONAL, Parameter.VAR_KEYWORD)
    )
    _INIT_PARAM_CACHE[cls] = names
    return names


def needs_effect_graph_serialization(effect: Any) -> bool:
    """True when ``effect`` carries graph state beyond its constructor fields.

    Uses :data:`_ATTACHED_FIELDS` as the single source of truth so post-hoc
    attachments (``candidates``, ``realized_candidates``, ``mutant_transcript``,
    ``germline_*``, etc.) are never silently dropped by ``to_dict()``.
    """
    from .effect_classes import PhaseCandidateSet

    if isinstance(effect, PhaseCandidateSet):
        return True
    init_names = _init_param_names(type(effect))
    return any(
        name in effect.__dict__
        and name not in init_names
        and name.lstrip("_") not in init_names
        for name in _ATTACHED_FIELDS
    )


def _model_types() -> tuple[type, ...]:
    from ..effect_hypotheses import (
        ClassifiedOutcome,
        EffectHypothesis,
        RealizedEffectCandidate,
        RealizedTranscriptProduct,
        SpliceOption,
        SplicePlan,
        SpliceSiteKey,
    )
    from ..mutant_transcript import (
        AssembledAllele,
        MutantTranscript,
        ReferenceSegment,
        TranscriptEdit,
    )
    from ..orf_discovery import DiscoveredORF, ORFDiscoveryPolicy
    from ..transcript_layout import CrypticSplicePolicy

    return (
        CrypticSplicePolicy,
        DiscoveredORF,
        ORFDiscoveryPolicy,
        MutantTranscript,
        ReferenceSegment,
        TranscriptEdit,
        AssembledAllele,
        ClassifiedOutcome,
        EffectHypothesis,
        RealizedEffectCandidate,
        RealizedTranscriptProduct,
        SpliceOption,
        SplicePlan,
        SpliceSiteKey,
    )


@lru_cache(maxsize=1)
def _effect_graph_types() -> frozenset[type]:
    """Reviewed effect classes and the records used inside candidate graphs."""
    from . import effect_classes
    from ..effect_hypotheses import SpliceAxis
    from ..germline import PhasePartition
    from ..splice_outcomes import SpliceOutcomeSet

    return frozenset({
        *(getattr(effect_classes, name) for name in effect_classes.__all__),
        effect_classes.HypothesisLimit, SpliceOutcomeSet, EffectReference,
        EffectCandidate, SpliceAxis, PhasePartition, *_model_types(),
    })


@lru_cache(maxsize=1)
def _registry_bundle() -> tuple[
        Mapping[tuple[str, str], type],
        frozenset[type],
        Mapping[tuple[str, str], Any],
]:
    from pyensembl.ensembl_release import EnsemblRelease
    from pyensembl.exon import Exon
    from pyensembl.gene import Gene
    from pyensembl.genetic_code import GeneticCodeAssignment
    from pyensembl.genome import Genome as PyEnsemblGenome
    from pyensembl.pinned_genomes import PinnedGenome
    from pyensembl.protein import Protein
    from pyensembl.species import Species
    from pyensembl.transcript import Transcript

    from ..effect_hypotheses import SpliceAxis
    from ..genome import Genome
    from ..genotype import Genotype, Zygosity
    from ..germline import (
        Completeness,
        GermlineContext,
        PhaseHypothesis,
        PhasePartition,
    )
    from ..mutant_transcript import AssembledAllele
    from ..orf import (
        ORFAnnotation,
        ORFOutcome,
        ORFProduct,
        ORFProductAnnotation,
        ORFTranscriptView,
    )
    from ..orf_discovery import ORFDiscovery, ORFDiscoveryAssessment
    from ..orf_serialization import (
        ReferenceGenomeSnapshot,
        ReferenceTranscriptSnapshot,
        TranscriptFeatureSnapshot,
        orf_graph_types,
    )
    from ..rna_evidence import RNAEvidence
    from ..splice_outcomes import SpliceCandidateRNAEvidence, SpliceOutcomeSet  # noqa: F401
    from ..structural_variant import Breakend, StructuralVariant
    from ..variant import Variant
    from ..variant_collection import VariantCollection
    from .effect_collection import EffectCollection

    reviewed: set[type] = {
        tuple,
        set,
        frozenset,
        OrderedDict,
        EffectCollection,
        Variant,
        VariantCollection,
        StructuralVariant,
        Breakend,
        Genotype,
        Zygosity,
        Genome,
        PyEnsemblGenome,
        PinnedGenome,
        EnsemblRelease,
        Transcript,
        Gene,
        Exon,
        Protein,
        Species,
        GeneticCodeAssignment,
        EffectReference,
        EffectCandidate,
        SpliceAxis,
        ORFDiscovery,
        ORFDiscoveryAssessment,
        Completeness,
        GermlineContext,
        PhaseHypothesis,
        PhasePartition,
        RNAEvidence,
        SpliceCandidateRNAEvidence,
        ORFAnnotation,
        ORFOutcome,
        ORFProduct,
        ORFProductAnnotation,
        ORFTranscriptView,
        ReferenceGenomeSnapshot,
        TranscriptFeatureSnapshot,
        ReferenceTranscriptSnapshot,
        *_effect_graph_types(),
        *orf_graph_types(),
    }

    try:
        from orfdata import PinnedEnsemblGenome, ReferenceORF
        from orfdata.catalog import CatalogStatus
        from orfdata.rna import ProteinProduct, RNAFeature
        reviewed.update({
            ReferenceORF,
            CatalogStatus,
            ProteinProduct,
            RNAFeature,
            # Legacy pinned-genome subclass (orfdata>=0.53.0 returns plain
            # pyensembl.Genome; retain PinnedEnsemblGenome so pre-0.53 archives
            # still decode through the finite allowlist).
            PinnedEnsemblGenome,
        })
    except ImportError:
        pass

    by_key: dict[tuple[str, str], type] = {
        (cls.__module__, cls.__qualname__): cls for cls in reviewed
    }
    # Retain legacy ("varcode.effects.effect_classes", Name) keys for pre-13.2
    # archives written before effect_classes was split into domain modules.
    from . import effect_classes

    for export_name in effect_classes.__all__:
        exported_cls = getattr(effect_classes, export_name)
        if isinstance(exported_cls, type) and exported_cls in reviewed:
            by_key.setdefault(("varcode.effects.effect_classes", exported_cls.__qualname__), exported_cls)
    # Explicit legacy aliases for archives written under earlier 11.x-13.3 names.
    by_key.update({
        ("varcode.effects.base", "HypothesisLimit"): effect_classes.Unresolved,
        ("varcode.effects.effect_classes", "HypothesisLimit"): effect_classes.Unresolved,
        ("varcode.germline", "PhaseHypothesis"): PhaseHypothesis,
        ("varcode.germline", "PhasePartition"): PhasePartition,
        ("varcode.effects.structural_serialization", "_EffectReference"): EffectReference,
        ("varcode.mutant_transcript", "_AssembledAllele"): AssembledAllele,
        ("varcode.effects.structural", "_AssembledAllele"): AssembledAllele,
        ("varcode.orf", "_ORFTranscript"): ORFTranscriptView,
        ("varcode.uorf", "UORFAnnotation"): ORFAnnotation,
        ("varcode.uorf", "ORFTranscript"): ORFTranscriptView,
        ("varcode.orf_serialization", "_ReferenceGenome"): ReferenceGenomeSnapshot,
        ("varcode.orf_serialization", "_Feature"): TranscriptFeatureSnapshot,
        ("varcode.orf_serialization", "_ReferenceTranscript"): ReferenceTranscriptSnapshot,
    })
    from ..variant import variant_ascending_position_sort_key
    from .effect_collection import default_effect_sort_key
    from .effect_ordering import multi_gene_effect_sort_key

    allowed_callables: dict[tuple[str, str], Any] = {
        ("varcode.effects.effect_collection", "default_effect_sort_key"): default_effect_sort_key,
        ("varcode.effects.effect_collection", "_default_effect_sort_key"): default_effect_sort_key,
        ("varcode.effects.effect_ordering", "multi_gene_effect_sort_key"): multi_gene_effect_sort_key,
        ("varcode.variant", "variant_ascending_position_sort_key"): variant_ascending_position_sort_key,
    }
    return MappingProxyType(by_key), frozenset(by_key.values()), MappingProxyType(allowed_callables)


def effect_serialization_classes(*, effect_graph_only: bool = False) -> Mapping[tuple[str, str], type]:
    """Return the read-only finite allowlist of classes for native effect archives.

    Parameters
    ----------
    effect_graph_only : bool
        Limit the registry to native effects and their candidate records, including
        historical aliases. Useful for consumers that register variants, genomes,
        transcripts, and ORF types separately.

    Returns
    -------
    Mapping[tuple[str, str], type]
        Read-only mapping from ``(module_name, qualname)`` to reviewed Python
        classes accepted by :func:`effect_from_json`,
        :func:`effect_from_serializable_repr`,
        :func:`effect_collection_from_json`, and
        :func:`effect_collection_from_serializable_repr` (including legacy
        serialized class aliases such as ``_EffectReference`` and
        ``_AssembledAllele``). No functions or dynamic module imports are
        permitted.
    """
    registry = _registry_bundle()[0]
    if effect_graph_only:
        graph_types = _effect_graph_types()
        return MappingProxyType({key: cls for key, cls in registry.items() if cls in graph_types})
    return registry


def structural_effect_to_dict(
        root: Any, *, schema: str = "structural_effect_schema",
) -> dict[str, Any]:
    """Archive a native graph, or project one inert ``orf_comparison_schema`` outcome."""
    from ..effect_hypotheses import RealizedTranscriptProduct
    from ..mutant_transcript import MutantTranscript
    from ..structural_variant import StructuralVariant
    from ..variant import Variant
    from .effect_classes import MutationEffect, PhaseCandidateSet

    indices: dict[int, int] = {}
    nodes: list[Any] = []
    model_types = _model_types()
    comparison = schema == "orf_comparison_schema"
    orf = schema == "orf_effect_schema" or comparison
    special_types: tuple[type, ...] = (Variant, StructuralVariant)
    if orf:
        from orfdata import ReferenceORF
        from pyensembl import Transcript

        from ..orf import ORFTranscriptView
        from ..orf_serialization import (
            ReferenceGenomeSnapshot,
            ReferenceTranscriptSnapshot,
            orf_graph_types,
            record_fields,
        )
        model_types += orf_graph_types()
        special_types = (ReferenceORF, ORFTranscriptView, Variant, StructuralVariant)

    def encode(value: Any) -> Any:
        if orf and isinstance(value, Transcript):
            return ReferenceTranscriptSnapshot.capture(value)
        if isinstance(value, MutationEffect) or type(value) in model_types + special_types:
            key = id(value)
            if key not in indices:
                indices[key] = len(nodes)
                nodes.append(None)  # reserve before following self links
                if orf and isinstance(value, ReferenceORF):
                    state = (
                        dict(
                            snapshot=value.to_dict(),
                            transcript=ReferenceTranscriptSnapshot.capture(value.transcript),
                        )
                        if value.record is None
                        else dict(
                            record=value.record,
                            transcript=ReferenceTranscriptSnapshot.capture(value.transcript),
                            context=value.context,
                            any_transcript=True,
                        )
                    )
                    nodes[indices[key]] = (type(value), encode(state), {})
                    return EffectReference(indices[key])
                if orf and isinstance(value, ORFTranscriptView):
                    nodes[indices[key]] = (type(value), encode(dict(reference=value.reference_orf)), {})
                    return EffectReference(indices[key])
                if isinstance(value, Variant):
                    state = value.to_dict()
                    if orf:
                        state = {**state, "genome": ReferenceGenomeSnapshot.capture(value.genome)}
                    nodes[indices[key]] = (type(value), encode(state), {})
                    return EffectReference(indices[key])
                if type(value) in model_types:
                    state = record_fields(value) if orf else {
                        f.name: getattr(value, f.name) for f in fields(value)
                    }
                    if isinstance(value, (RealizedTranscriptProduct, MutantTranscript)):
                        state = compact_product_fields(state)
                    nodes[indices[key]] = (type(value), encode(state), {})
                    return EffectReference(indices[key])
                state = {}
                for name, parameter in signature(type(value).__init__).parameters.items():
                    if name == "self" or parameter.kind in (
                            Parameter.VAR_POSITIONAL, Parameter.VAR_KEYWORD):
                        continue
                    if comparison and name in _ALTERNATIVE_FIELDS:
                        continue
                    if isinstance(value, PhaseCandidateSet) and name == "candidates":
                        state[name] = value.candidate_effects
                    elif name == "candidates" and hasattr(value, "_candidates"):
                        state[name] = value._candidates
                    elif hasattr(value, name):
                        state[name] = getattr(value, name)
                    elif parameter.default is Parameter.empty:
                        raise ValueError("Missing effect constructor field: %s" % name)
                attached = {
                    name: value.__dict__[name]
                    for name in _ATTACHED_FIELDS
                    if name in value.__dict__
                    and name not in state
                    and not (comparison and name in _ALTERNATIVE_FIELDS)
                }
                nodes[indices[key]] = (type(value), encode(state), encode(attached))
            return EffectReference(indices[key])
        if isinstance(value, EffectCandidate):
            return replace(
                value,
                effect=encode(value.effect),
                evidence=encode(value.evidence),
                phase=encode(value.phase),
                outcomes=encode(value.outcomes),
            )
        if isinstance(value, dict):
            return {key: encode(item) for key, item in value.items()}
        if isinstance(value, (tuple, list)):
            return type(value)(encode(item) for item in value)
        return value

    encode(root)
    return {schema: 1, "nodes": tuple(nodes)}


def structural_effect_from_dict(
        root_class: type, state: Mapping[str, Any], *, schema: str = "structural_effect_schema",
) -> Any:
    """Reconstruct a validated native effect graph from ``state``."""
    from ..effect_hypotheses import RealizedTranscriptProduct
    from ..mutant_transcript import MutantTranscript
    from ..structural_variant import StructuralVariant
    from ..variant import Variant
    from .base import MutationEffect, Unresolved, normalize_legacy_hypothesis_limit_state
    from .hypothesis_limit import HypothesisLimit

    if schema == "orf_comparison_schema":
        raise ValueError("Comparison projections are inert, not reconstructable effect graphs")
    if state.get(schema) != 1:
        raise ValueError("Unsupported effect serialization schema")
    nodes = state["nodes"]
    if not nodes:
        raise ValueError("Effect root class does not match archive")
    model_types = _model_types()
    special_types: tuple[type, ...] = (Variant, StructuralVariant)
    if schema == "orf_effect_schema":
        from orfdata import ReferenceORF

        from ..orf import ORFTranscriptView
        from ..orf_serialization import orf_graph_types
        model_types += orf_graph_types()
        special_types = (ReferenceORF, ORFTranscriptView, Variant, StructuralVariant)
    objects: list[Any] = []
    for cls, _, attached in nodes:
        # Pickle resolves the old Python name directly, outside the JSON registry.
        if cls is HypothesisLimit:
            cls = Unresolved
        if not objects and cls is not root_class:
            raise ValueError("Effect root class does not match archive")
        if not isinstance(cls, type) or not (
                issubclass(cls, MutationEffect) or cls in model_types + special_types):
            raise ValueError("Effect graph contains an unsupported class")
        if cls in model_types and attached:
            raise ValueError("Unexpected transcript-model attachment")
        objects.append(object.__new__(cls))
    started: set[int] = set()

    def decode(value: Any) -> Any:
        if isinstance(value, EffectReference):
            index = value.index
            if type(index) is not int or not 0 <= index < len(nodes):
                raise ValueError("Invalid effect graph reference")
            if index not in started:
                started.add(index)
                _, node_fields, attached = nodes[index]
                cls = type(objects[index])
                values = decode(node_fields)
                if cls in (RealizedTranscriptProduct, MutantTranscript):
                    values = restore_product_fields(values)
                if schema == "orf_effect_schema" and cls is ReferenceORF and "snapshot" in values:
                    restored = cls.from_dict(values["snapshot"], values["transcript"])
                    for name, item in restored.__dict__.items():
                        object.__setattr__(objects[index], name, item)
                else:
                    if (
                        cls is Unresolved
                        and "mechanism" not in values
                        and ("max_hypotheses" in values or "phase" in values)
                    ):
                        values = normalize_legacy_hypothesis_limit_state(values)
                    cls.__init__(objects[index], **values)
                decoded_attached = decode(attached)
                for name, item in decoded_attached.items():
                    if name in _LEGACY_ATTACHED_FIELDS:
                        continue
                    if name not in _ATTACHED_FIELDS:
                        raise ValueError("Unknown effect attachment: %s" % name)
                    if name == "extra_candidates":
                        objects[index].add_candidates(item)
                    else:
                        setattr(objects[index], name, item)
                for name, item in decoded_attached.items():
                    if name in ("_extra_candidates", "_splice_candidates"):
                        objects[index].add_candidates(item)
                    elif name == "_cryptic_candidates":
                        from .structural_candidates import cryptic_exon_candidate

                        base_ev = dict(getattr(objects[index], "candidate_evidence", None) or {})
                        sv_type = getattr(getattr(objects[index], "variant", None), "sv_type", None)
                        if sv_type is not None:
                            base_ev["sv_type"] = sv_type
                        objects[index].add_candidates(
                            cryptic_exon_candidate(c, base_evidence=base_ev) for c in item
                        )
            return objects[index]
        if isinstance(value, EffectCandidate):
            return replace(
                value,
                effect=decode(value.effect),
                evidence=decode(value.evidence),
                phase=decode(value.phase),
                outcomes=decode(value.outcomes),
            )
        if isinstance(value, dict):
            return {key: decode(item) for key, item in value.items()}
        if isinstance(value, (tuple, list)):
            return type(value)(decode(item) for item in value)
        return value

    return decode(EffectReference(0))


def _safe_from_reconstructed_dict(
        x: dict[Any, Any],
        allowlist: Mapping[tuple[str, str], type],
        allowed_classes: frozenset[type],
        allowed_callables: Mapping[tuple[str, str], Any],
) -> Any:
    if "__function__" in x:
        raise ValueError("Function metadata is not permitted in effect archives")
    name = x.get("__name__")
    module_name = x.get("__module__")
    if len(x) == 2 and isinstance(name, str) and isinstance(module_name, str):
        key = (module_name, name)
        if key in allowlist:
            return allowlist[key]
        if key in allowed_callables:
            return allowed_callables[key]
        raise ValueError(
            "Unsupported class or function metadata in effect archive: %s.%s"
            % key)

    serialized_keys = x.get(SERIALIZED_DICTIONARY_KEYS_FIELD)
    if (
        isinstance(serialized_keys, list)
        and serialized_keys
        and all(isinstance(serialized_key, str) for serialized_key in serialized_keys)
    ):
        non_string_key_objects = [
            _safe_from_json_any(
                serialized_key, allowlist, allowed_classes, allowed_callables
            )
            for serialized_key in serialized_keys
        ]
        converted_dict: dict[Any, Any] = type(x)()
        for k, v in x.items():
            if k == SERIALIZED_DICTIONARY_KEYS_FIELD:
                continue
            serialized_key_index = parse_serialized_keys_index(k)
            if serialized_key_index is not None and serialized_key_index < len(non_string_key_objects):
                k = non_string_key_objects[serialized_key_index]
            converted_dict[k] = v
        x = converted_dict

    class_object = x.get("__class__")
    if not isinstance(class_object, type):
        if callable(class_object):
            raise ValueError(f"Expected __class__ to be a reviewed class, got {class_object!r}")
        return x
    if class_object not in allowed_classes:
        raise ValueError(
            "Unsupported class in effect archive: %s.%s"
            % (class_object.__module__, class_object.__qualname__))
    state = dict(x)
    del state["__class__"]
    if issubclass(class_object, Enum):
        if "__member__" in state:
            member = state["__member__"]
            if not isinstance(member, str):
                raise ValueError(f"Invalid enum member {member!r} for {class_object.__qualname__}")
            try:
                return class_object[member]
            except KeyError:
                raise ValueError(
                    f"{class_object.__qualname__} has no member named {member!r}"
                ) from None
        if "__value__" in state:
            return class_object(state["__value__"])
    elif "__value__" in state and class_object in _COLLECTIONS_BUILT_FROM_VALUE:
        return class_object(state["__value__"])
    if hasattr(class_object, "from_dict"):
        return class_object.from_dict(state)
    return class_object(**state)


def _safe_from_serializable_repr_any(
        x: Any,
        allowlist: Mapping[tuple[str, str], type],
        allowed_classes: frozenset[type],
        allowed_callables: Mapping[tuple[str, str], Any],
) -> Any:
    if isinstance(x, _PRIMITIVE_TYPES):
        return x
    if isinstance(x, list):
        return [
            _safe_from_serializable_repr_any(
                element, allowlist, allowed_classes, allowed_callables
            )
            for element in x
        ]
    if isinstance(x, dict):
        converted: dict[Any, Any] = type(x)()
        for k, v in x.items():
            if not isinstance(k, str):
                raise ValueError("Serialized dictionary keys must be strings")
            converted[k] = _safe_from_serializable_repr_any(
                v, allowlist, allowed_classes, allowed_callables
            )
        return _safe_from_reconstructed_dict(
            converted, allowlist, allowed_classes, allowed_callables
        )
    raise TypeError(
        f"Cannot convert {x!r} ({type(x).__name__}) from serializable representation")


def _safe_from_json_any(
        json_string: str | bytes,
        allowlist: Mapping[tuple[str, str], type],
        allowed_classes: frozenset[type],
        allowed_callables: Mapping[tuple[str, str], Any],
) -> Any:
    if not isinstance(json_string, (str, bytes)):
        raise TypeError(
            f"Expected JSON str or bytes, got {type(json_string).__name__}")
    return json.loads(
        json_string,
        object_hook=lambda d: _safe_from_reconstructed_dict(
            d, allowlist, allowed_classes, allowed_callables
        ),
    )


def effect_to_json(effect: MutationEffect) -> str:
    """Serialize one :class:`~varcode.MutationEffect` to native JSON.

    Parameters
    ----------
    effect : MutationEffect
        Ordinary, phased, germline, structural, or ORF mutation effect.

    Returns
    -------
    str
        JSON archive string preserving graph cycles, candidate ordering,
        baselines, and evidence.

    Raises
    ------
    TypeError
        If ``effect`` is not a :class:`~varcode.MutationEffect`.
    """
    from .effect_classes import MutationEffect

    if not isinstance(effect, MutationEffect):
        raise TypeError(f"Expected a MutationEffect, got {type(effect).__name__}")
    return serializable_to_json(effect)


def effect_from_serializable_repr(data: object) -> MutationEffect:
    """Decode one :class:`~varcode.MutationEffect` from parsed JSON data using the finite class allowlist.

    Parameters
    ----------
    data : object
        JSON-decoded dictionary produced by ``serializable.to_serializable_repr``
        or ``json.loads(effect_to_json(effect))``.

    Returns
    -------
    MutationEffect
        Reconstructed effect instance.

    Raises
    ------
    TypeError
        If ``data`` contains non-JSON container types.
    ValueError
        If ``data`` names an unreviewed class or function, violates graph or
        schema invariants, or does not decode to a :class:`~varcode.MutationEffect`.
    """
    from .effect_classes import MutationEffect

    allowlist, allowed_classes, allowed_callables = _registry_bundle()
    result = _safe_from_serializable_repr_any(
        data, allowlist, allowed_classes, allowed_callables
    )
    if not isinstance(result, MutationEffect):
        raise ValueError(
            f"Expected archive root to decode to MutationEffect, got {type(result).__name__}")
    return result


def effect_from_json(json_string: str | bytes) -> MutationEffect:
    """Decode one :class:`~varcode.MutationEffect` from JSON using the finite class allowlist.

    Parameters
    ----------
    json_string : str or bytes
        JSON archive produced by :func:`effect_to_json` or ``effect.to_json()``.

    Returns
    -------
    MutationEffect
        Reconstructed effect instance.

    Raises
    ------
    TypeError
        If ``json_string`` is not ``str`` or ``bytes``.
    ValueError
        If the archive is malformed, names an unreviewed class or function, or
        does not decode to a :class:`~varcode.MutationEffect`.
    """
    from .effect_classes import MutationEffect

    allowlist, allowed_classes, allowed_callables = _registry_bundle()
    result = _safe_from_json_any(
        json_string, allowlist, allowed_classes, allowed_callables
    )
    if not isinstance(result, MutationEffect):
        raise ValueError(
            f"Expected archive root to decode to MutationEffect, got {type(result).__name__}")
    return result


def effect_collection_to_json(effects: EffectCollection) -> str:
    """Serialize an :class:`~varcode.EffectCollection` to native JSON.

    Parameters
    ----------
    effects : EffectCollection
        Effect collection to archive.

    Returns
    -------
    str
        JSON archive string preserving collection provenance, ORF annotations,
        and per-effect candidate graphs.

    Raises
    ------
    TypeError
        If ``effects`` is not an :class:`~varcode.EffectCollection`.
    """
    from .effect_collection import EffectCollection

    if not isinstance(effects, EffectCollection):
        raise TypeError(f"Expected an EffectCollection, got {type(effects).__name__}")
    return serializable_to_json(effects)


def effect_collection_from_serializable_repr(data: object) -> EffectCollection:
    """Decode an :class:`~varcode.EffectCollection` from parsed JSON data using the finite class allowlist.

    Parameters
    ----------
    data : object
        JSON-decoded dictionary produced by ``json.loads(effect_collection_to_json(effects))``.

    Returns
    -------
    EffectCollection
        Reconstructed effect collection.

    Raises
    ------
    TypeError
        If ``data`` contains non-JSON container types.
    ValueError
        If ``data`` names an unreviewed class or function, violates graph or
        schema invariants, or does not decode to an :class:`~varcode.EffectCollection`.
    """
    from .effect_collection import EffectCollection

    allowlist, allowed_classes, allowed_callables = _registry_bundle()
    result = _safe_from_serializable_repr_any(
        data, allowlist, allowed_classes, allowed_callables
    )
    if not isinstance(result, EffectCollection):
        raise ValueError(
            f"Expected archive root to decode to EffectCollection, got {type(result).__name__}")
    return result


def effect_collection_from_json(json_string: str | bytes) -> EffectCollection:
    """Decode an :class:`~varcode.EffectCollection` from JSON using the finite class allowlist.

    Parameters
    ----------
    json_string : str or bytes
        JSON archive produced by :func:`effect_collection_to_json` or
        ``effects.to_json()``.

    Returns
    -------
    EffectCollection
        Reconstructed effect collection.

    Raises
    ------
    TypeError
        If ``json_string`` is not ``str`` or ``bytes``.
    ValueError
        If the archive is malformed, names an unreviewed class or function, or
        does not decode to an :class:`~varcode.EffectCollection`.
    """
    from .effect_collection import EffectCollection

    allowlist, allowed_classes, allowed_callables = _registry_bundle()
    result = _safe_from_json_any(
        json_string, allowlist, allowed_classes, allowed_callables
    )
    if not isinstance(result, EffectCollection):
        raise ValueError(
            f"Expected archive root to decode to EffectCollection, got {type(result).__name__}")
    return result


__all__ = [
    "EffectReference",
    "effect_collection_from_json",
    "effect_collection_from_serializable_repr",
    "effect_collection_to_json",
    "effect_from_json",
    "effect_from_serializable_repr",
    "effect_serialization_classes",
    "effect_to_json",
    "needs_effect_graph_serialization",
    "structural_effect_from_dict",
    "structural_effect_to_dict",
]
