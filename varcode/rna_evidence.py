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

"""RNA-evidence resolver protocol for refining DNA-predicted variant
effects with observed isoform / read-level evidence (#259).

Varcode's effect classifiers predict possibilities from genomic
coordinates alone — for many variants, especially structural ones,
the actual protein consequence depends on what's transcribed and
spliced. This module defines the contract that lets RNA-aware tools
(Isovar, Exacto, custom long-read pipelines) attach observed
:class:`~varcode.effect_candidates.EffectCandidate` objects to existing effects
without subclassing or churning the core classes.

The shape mirrors :mod:`varcode.phasing`: a runtime-checkable
:class:`Protocol`, an :func:`apply_rna_evidence_to_effects` walk that
refines multi-candidate effects, and a small :func:`make_rna_outcome`
factory for the common provenance fields. Like :mod:`varcode.phasing`,
nothing here imports Isovar — implementers duck-type the protocol.

Usage::

    resolver = MyIsovarResolver(reads=...)
    # Per-call:
    effects = vc.effects(rna_resolver=resolver)
    # Or apply post-hoc to an existing collection:
    apply_rna_evidence_to_effects(effects, resolver)

    # Every effect exposes its candidates uniformly:
    for effect in effects:
        for candidate in effect.candidates:
            model = candidate.effect.mutant_transcript
            if model is not None:
                print(model.cdna_sequence, model.evidence)
"""
from __future__ import annotations

from dataclasses import replace
from typing import Any, Iterable, Mapping, Optional, Protocol, Sequence, runtime_checkable

from .effect_candidates import EffectCandidate


def rna_observation_record(candidate: EffectCandidate) -> dict[str, Any]:
    """Copy producer evidence, including model metadata explicitly marked as RNA."""
    model = candidate.effect.mutant_transcript
    model_evidence = model.evidence if model is not None else {}
    record = {}
    if model_evidence and (
        model_evidence.get("evidence_kind") == "rna" or model_evidence.get("is_rna") is True
    ):
        record.update(model_evidence)
    record.update(candidate.evidence)
    record["source"] = candidate.source
    return record


def is_mutant_allele_linked_record(record: Mapping[str, Any]) -> bool:
    """Whether an RNA observation explicitly identifies the alternate allele.

    A haplotype identifier by itself carries no allele assignment. Explicit
    negative linkage or reference-allele declarations take precedence.
    """
    flags = tuple(record.get(k) for k in (
        "allele_linked", "mutant_allele_linked", "haplotype_linked"
    ))
    labels = {str(record.get(k, "")).strip().lower() for k in ("allele", "haplotype")}
    if any(flag is False for flag in flags) or labels.intersection(
        {"ref", "reference", "wt", "wildtype", "wild-type", "wild_type", "normal", "0"}
    ):
        return False
    return (
        any(flag is True for flag in flags)
        or bool(labels.intersection({"mutant", "alt", "alternate"}))
        or record.get("phase_state") in ("allele_linked", "cis")
    )


@runtime_checkable
class RNAEvidenceResolver(Protocol):
    """Source of RNA-observed outcomes for a ``(variant, transcript)``
    pair.

    Implementers return zero or more :class:`~varcode.effect_candidates.EffectCandidate`
    objects describing isoforms, fusions, or RNA-level events that were
    actually observed in reads. An empty sequence means "no evidence
    for this pair" — the existing DNA-predicted outcomes are left
    alone.

    Returned outcomes should set ``source`` to a producer-specific
    string (the name of the RNA assembler, long-read caller, fusion
    detector, etc.) and populate ``evidence`` with whatever shape that
    producer natively emits (transcript model IDs, junction read
    counts, etc.). See :func:`make_rna_outcome` for a convenience
    factory that fills the common fields.
    """

    def observed_outcomes(self, variant, transcript) -> Sequence[EffectCandidate]:
        """Return RNA-observed outcomes for ``variant`` on
        ``transcript``, or an empty sequence when no evidence is
        available. Must not raise on unknown ``(variant, transcript)``
        pairs — return an empty sequence instead."""
        ...


class NullRNAEvidenceResolver:
    """No-op resolver that always reports "no evidence".

    Useful as a default in pipelines where an RNA resolver is optional
    and as a baseline in tests. ``apply_rna_evidence_to_effects`` is
    safe to call with this resolver — it's a no-op walk."""

    def observed_outcomes(self, variant, transcript) -> Sequence[EffectCandidate]:
        return ()


class RNAEvidence:
    """Imported candidates, also usable as an RNAEvidenceResolver.

    Keeps each observed model separately; read counts do not become likelihoods.
    A fusion is available on both explicitly identified partner transcripts.
    """

    def __init__(self, candidates=()):
        self.candidates = tuple(candidates)

    def observed_outcomes(self, variant, transcript):
        def _candidate_transcript_ids(candidate):
            ids = {
                getattr(t, "id", None)
                for t in (
                    candidate.effect.transcript,
                    getattr(candidate.effect, "partner_transcript", None),
                )
            }
            model = getattr(candidate.effect, "mutant_transcript", None)
            if model is not None and model.reference_segments:
                for seg in model.reference_segments:
                    ids.add(getattr(seg.source, "id", None))
            ids.discard(None)
            return ids

        return tuple(
            candidate for candidate in self.candidates
            if candidate.effect.variant == variant
            and transcript.id in _candidate_transcript_ids(candidate)
        )


def make_fusion_outcome(
        variant, transcript, *, sequence, transcript_model_id,
        partner_transcript=None, cds_start=None, source="rna", read_count=None,
        extra_evidence=None, reference_segments=None) -> EffectCandidate:
    """Import one RNA junction/model using existing structural effect classes.

    ``sequence`` is the observed 5'-to-3' sequence, never genomic-forward
    sequence. ``transcript`` is its annotated 5' anchor. Supply a 3' partner
    only when the observed path joins that transcript in sense orientation;
    otherwise leave it None and retain the locus/orientation in evidence.
    An absent partner gives TranslocationToIntergenic, not a coding GeneFusion.

    Optionally pass ``reference_segments`` (an ordered sequence of
    :class:`~varcode.ReferenceSegment` objects) to record multi-partner (>2)
    ordered fusion paths with exact transcript provenance.

    No reference exons are appended and no ORF is guessed. An explicit
    zero-based ``cds_start`` requests translation of a complete start-to-stop
    ORF in the supplied sequence; invalid or incomplete ORFs raise ValueError.
    Such a protein is sequence-predicted, not evidence of translation.
    """
    from .effects.effect_classes import GeneFusion, TranslocationToIntergenic
    from .effects.codon_tables import codon_table_for_transcript, translate_sequence
    from .mutant_transcript import MutantTranscript, ReferenceSegment

    if not getattr(variant, "is_structural", False):
        raise ValueError("RNA fusion import requires a StructuralVariant")
    if not isinstance(sequence, str) or not sequence or set(sequence.upper()) - set("ACGTN"):
        raise ValueError("Observed sequence must be nonempty DNA (ACGTN)")
    if not transcript_model_id:
        raise ValueError("transcript_model_id is required")
    if read_count is not None and (isinstance(read_count, bool)
                                   or not isinstance(read_count, int) or read_count < 0):
        raise ValueError("read_count must be a non-negative integer or None")
    segments_tuple = None
    if reference_segments is not None:
        segments_tuple = tuple(reference_segments)
        if not segments_tuple or not all(
            isinstance(seg, ReferenceSegment) for seg in segments_tuple
        ):
            raise TypeError(
                "reference_segments must be a non-empty sequence of ReferenceSegment"
            )
    sequence = sequence.upper()
    protein = None
    evidence = dict(extra_evidence or {})
    evidence.update(sequence_status=evidence.get("sequence_status", "unknown"),
                    protein_status="not_determined")
    if cds_start is not None:
        if isinstance(cds_start, bool) or not isinstance(cds_start, int) or cds_start < 0:
            raise ValueError("cds_start must be a non-negative integer")
        coding = sequence[cds_start:]
        table = codon_table_for_transcript(transcript)
        if coding[:3] not in table.start_codons:
            raise ValueError("cds_start does not identify a start codon")
        stop = next((i for i in range(3, len(coding) - 2, 3)
                     if coding[i:i + 3] in table.stop_codons), None)
        if stop is None or "N" in coding[:stop]:
            raise ValueError("A complete, unambiguous start-to-stop ORF is required")
        protein = "M" + translate_sequence(coding[3:stop], codon_table=table)
        evidence.update(cds_start=cds_start, cds_end=cds_start + stop + 3,
                        protein_status="predicted_from_observed_rna")
        evidence.setdefault("protein_completeness", "start_to_stop")
    evidence.update(transcript_model_id=str(transcript_model_id))
    if read_count is not None:
        evidence["read_count"] = read_count
    if segments_tuple is not None:
        tx_ids = tuple(
            seg.source.id for seg in segments_tuple if hasattr(seg.source, "id")
        )
        if tx_ids:
            evidence.setdefault("fusion_path_transcript_ids", tx_ids)
        model = MutantTranscript(
            reference_transcript=transcript,
            reference_segments=segments_tuple,
            cdna_sequence=sequence,
            mutant_protein_sequence=protein,
            annotator_name=source,
            evidence=evidence,
        )
    else:
        model = MutantTranscript.from_sequence(
            sequence, reference_transcript=transcript,
            mutant_protein_sequence=protein, annotator_name=source, evidence=evidence)
    effect: Any
    if partner_transcript is None:
        effect = TranslocationToIntergenic(variant, transcript, mutant_transcript=model)
    else:
        if transcript.gene_id == partner_transcript.gene_id:
            raise ValueError("A gene fusion requires two different genes")
        effect = GeneFusion(variant, transcript, partner_transcript, mutant_transcript=model)
    return make_rna_outcome(effect, source=source, extra_evidence=evidence)


def make_rna_outcome(
        effect,
        *,
        source: str = "rna",
        transcript_model_id: Optional[str] = None,
        read_count: Optional[int] = None,
        extra_evidence: Optional[Mapping[str, Any]] = None) -> EffectCandidate:
    """Construct an :class:`~varcode.effect_candidates.EffectCandidate`
    carrying RNA-derived provenance.

    Convenience factory for the common fields a reads-based or
    long-read assembly tool wants on each observed outcome — keeps
    consumers from hand-rolling the ``evidence`` dict shape and lets
    downstream code rely on a small set of well-known keys. The factory
    records ``evidence_kind="rna"`` independently of the producer name.

    Parameters
    ----------
    effect : MutationEffect
        The effect this RNA-observed outcome represents.
    source : str
        Producer name; defaults to ``"rna"``. Set to a tool-specific
        string (RNA assembler, long-read caller, etc.) for downstream
        filtering. Opaque to varcode.
    transcript_model_id : str or None
        Stable ID of the observed transcript model from the producer.
        Stored under ``evidence["transcript_model_id"]``.
    read_count : int or None
        Supporting read count. Stored under ``evidence["read_count"]``.
    extra_evidence : Mapping or None
        Producer-specific extra fields, merged into the evidence dict
        on top of the well-known keys above. Allows tool-native fields
        (e.g. ``"tpm"``, ``"junction_id"``) to ride along without
        forcing a schema here.
    """
    evidence: dict = {"evidence_kind": "rna"}
    if transcript_model_id is not None:
        evidence["transcript_model_id"] = transcript_model_id
    if read_count is not None:
        evidence["read_count"] = read_count
    if extra_evidence:
        evidence.update(extra_evidence)
    return EffectCandidate(
        effect=effect,
        source=source,
        evidence=evidence,
    )


def replace_effects(effects, replacements):
    """Replace elements of an ``EffectCollection`` or mutable sequence in place.

    Parameters
    ----------
    effects : EffectCollection or sequence
        Target collection or sequence of effects.
    replacements : sequence of MutationEffect
        Updated effects in matching order.

    Returns
    -------
    EffectCollection or sequence
        Updated ``effects`` container (or a ``tuple`` when ``effects`` is immutable).
    """
    if hasattr(effects, "elements") and hasattr(effects, "effects"):
        effects.elements = replacements
        effects.effects = replacements
        return effects
    try:
        effects[:] = replacements
        return effects
    except TypeError:
        return tuple(replacements)


def effect_uses_paired_model(effect: Any) -> bool:
    """True when ``effect`` carries paired transcript-model outcomes or ``varcode.dna`` candidates."""
    if getattr(effect, "realized_candidates", None):
        return True
    is_structural = getattr(getattr(effect, "variant", None), "is_structural", False)
    for cand in effect.__dict__.get("candidates") or ():
        if isinstance(cand, EffectCandidate) and (
            bool(cand.outcomes) or (not is_structural and cand.source == "varcode.dna")
        ):
            return True
    return False


def _molecule_key(record: Mapping[str, Any]) -> tuple[Any, ...] | None:
    """Identity key preventing double-counting of shared molecules/reads."""
    sample = record.get("sample_id") or record.get("sample")
    for key in ("molecule_id", "umi", "read_id", "qname"):
        val = record.get(key)
        if val is not None:
            return (sample, key, str(val))
    return None


def _junctions(evidence: Mapping[str, Any]) -> set[tuple[str, int, int, str]]:
    out: set[tuple[str, int, int, str]] = set()
    for key in ("novel_junctions", "junctions", "observed_junctions"):
        for item in evidence.get(key) or ():
            if isinstance(item, (tuple, list)) and len(item) == 4:
                out.add((str(item[0]), int(item[1]), int(item[2]), str(item[3])))
    return out


def _back_junctions(evidence: Mapping[str, Any]) -> set[tuple[str, int, int, str]]:
    out: set[tuple[str, int, int, str]] = set()
    for item in evidence.get("back_junctions") or ():
        if isinstance(item, (tuple, list)) and len(item) == 4:
            out.add((str(item[0]), int(item[1]), int(item[2]), str(item[3])))
    return out


def _is_partial_or_completed(
    obs: EffectCandidate,
    record: Mapping[str, Any],
) -> tuple[bool, bool]:
    model = getattr(obs.effect, "mutant_transcript", None)
    model_ev = (model.evidence or {}) if model is not None else {}
    obs_ev = getattr(obs, "evidence", None) or {}
    partial = any(
        status in ("junction_fragment", "retained_reference_fragment")
        or (isinstance(status, str) and status.startswith("partial"))
        for status in (model_ev.get("sequence_status"), obs_ev.get("sequence_status"))
    )
    completed = (
        "reference_completion" in model_ev
        or "reference_completion" in record
        or obs.source == "varcode_reference_completion"
    )
    return partial, completed


def _outcome_mechanisms(outcome: Any) -> tuple[str, ...]:
    plan = getattr(outcome.hypothesis, "splice_plan", None)
    if plan is not None and plan.choices:
        mechs: list[str] = []
        for _, opt in plan.choices:
            if opt.mechanism not in mechs:
                mechs.append(opt.mechanism)
        if mechs:
            return tuple(mechs)
    return ("normal",)


def _matches_paired_outcome(
    outcome: Any,
    obs: EffectCandidate,
    transcript: Any,
    observed_junctions: set[tuple[str, int, int, str]],
    partial: bool,
    completed: bool,
    observed_back_junctions: set[tuple[str, int, int, str]] = set(),
) -> bool:
    if completed or outcome.hypothesis.evidence.get("rna_observation"):
        return False
    obs_mt = getattr(obs.effect, "mutant_transcript", None)
    obs_cdna = obs_mt.cdna_sequence if obs_mt is not None else None
    out_cdna = outcome.mutant.cdna_sequence

    if not partial and obs_cdna and out_cdna and obs_cdna == out_cdna:
        return True

    if observed_junctions:
        from .dna_annotator import novel_junctions_for_signature

        predicted = _junctions(outcome.mutant.evidence)
        if outcome.mutant.junction_signature:
            predicted.update(
                novel_junctions_for_signature(outcome.mutant.junction_signature, transcript)
            )
        if observed_junctions.intersection(predicted):
            return True

    if observed_back_junctions:
        from .dna_annotator import back_junctions_for_signature

        predicted_back = _back_junctions(outcome.mutant.evidence)
        if outcome.mutant.junction_signature:
            predicted_back.update(
                back_junctions_for_signature(outcome.mutant.junction_signature, transcript)
            )
        if observed_back_junctions.intersection(predicted_back):
            return True

    if partial or (obs_cdna and out_cdna and obs_cdna != out_cdna):
        return False

    obs_prot = obs.effect.mutant_protein_sequence
    out_prot = outcome.mutant.protein_sequence
    obs_mechs = tuple(getattr(obs, "mechanisms", ()) or ())
    out_mechs = _outcome_mechanisms(outcome)
    if obs_prot is not None and out_prot is not None and obs_prot == out_prot:
        if not obs_mechs or not out_mechs or obs_mechs == out_mechs:
            return True

    if obs_mechs == ("normal",) and out_mechs == ("normal",):
        if obs.effect.short_description == outcome.effect.short_description:
            return True

    return False


def _merge_rna_support(
    existing: Sequence[Mapping[str, Any]],
    incoming: Mapping[str, Any],
) -> tuple[tuple[Mapping[str, Any], ...], bool]:
    inc_mol = _molecule_key(incoming)
    for rec in existing:
        if rec == incoming:
            return tuple(existing), False
        if inc_mol is not None and _molecule_key(rec) == inc_mol:
            return tuple(existing), False
    return tuple(existing) + (incoming,), True


def _record_allele_linked_conflicts_from_candidates(
    candidates: Sequence[Any],
    source: str,
    conflicts: list[dict[str, Any]],
) -> None:
    by_partner: dict[str, set[str]] = {}
    for cand in candidates:
        cand_outcomes = getattr(cand, "outcomes", ()) or ()
        if cand_outcomes:
            linked_outcomes = [
                o for o in cand_outcomes
                if any(
                    is_mutant_allele_linked_record(r)
                    for r in (o.mutant.evidence.get("rna_support") or ())
                )
            ]
            if not linked_outcomes:
                continue
            cand_partner_states: dict[str, set[str]] = {}
            for o in linked_outcomes:
                for pv, st in getattr(o.hypothesis, "phase", ()) or ():
                    if st in ("cis", "trans"):
                        cand_partner_states.setdefault(str(pv), set()).add(st)
            for pstr, sts in cand_partner_states.items():
                if len(sts) == 1:
                    by_partner.setdefault(pstr, set()).update(sts)
        else:
            sup = tuple((getattr(cand, "evidence", None) or {}).get("rna_support") or ())
            if any(is_mutant_allele_linked_record(r) for r in sup):
                cand_partner_states = {}
                for pv, st in getattr(cand, "phase", ()) or ():
                    if st in ("cis", "trans"):
                        cand_partner_states.setdefault(str(pv), set()).add(st)
                for pstr, sts in cand_partner_states.items():
                    if len(sts) == 1:
                        by_partner.setdefault(pstr, set()).update(sts)
    for pstr, sts in by_partner.items():
        if len(sts) > 1:
            conflict_rec: dict[str, Any] = {
                "kind": "conflicting_allele_linked_phase",
                "partner": pstr,
                "states": tuple(sorted(sts)),
                "source": source,
            }
            if conflict_rec not in conflicts:
                conflicts.append(conflict_rec)


def reconcile_rna_observations(
    effect: Any,
    observations: Sequence[EffectCandidate],
) -> Any:
    """Reconcile RNA observations onto paired DNA/transcript-model outcomes."""
    from .dna_annotator import finalize_dna_effect
    from .effect_hypotheses import (
        ClassifiedOutcome,
        EffectHypothesis,
        RealizedTranscriptProduct,
        merge_classified_outcomes,
        order_realized_candidates,
    )
    from .effects.effect_classes import StructuralVariantEffect, Unresolved
    from .effects.effect_ordering import classification_priority
    from .mutant_transcript import MutantTranscript
    from .transcript_layout import classify_products
    from .transcript_model import attach_candidate_set, predict_transcript_model_effect

    transcript = effect.reference_transcript
    if transcript is None or not observations:
        return effect

    realized = getattr(effect, "realized_candidates", None)
    dna_cands = tuple(
        c for c in (effect.__dict__.get("candidates") or ())
        if isinstance(c, EffectCandidate) and c.outcomes
    )
    if realized:
        outcomes = [outcome for candidate in realized for outcome in candidate.outcomes]
        was_dna = False
    elif dna_cands:
        outcomes = [outcome for candidate in dna_cands for outcome in candidate.outcomes]
        was_dna = True
    elif any(
        isinstance(c, EffectCandidate) and c.source == "varcode.dna"
        for c in (effect.__dict__.get("candidates") or ())
    ):
        variant = getattr(effect, "variant", None)
        if variant is None or getattr(variant, "is_structural", False):
            return effect
        base_effect = predict_transcript_model_effect(
            getattr(effect, "variants", (variant,)), transcript
        )
        base_realized = getattr(base_effect, "realized_candidates", None)
        if not base_realized:
            return effect
        outcomes = [outcome for candidate in base_realized for outcome in candidate.outcomes]
        was_dna = True
    else:
        return effect

    if not outcomes:
        return effect

    conflicts: list[dict[str, Any]] = list(getattr(effect, "refinement_conflicts", ()) or ())
    allele_linked_sources: list[str] = []
    changed = False

    for obs in observations:
        model = getattr(obs.effect, "mutant_transcript", None)
        record = rna_observation_record(obs)
        obs_variant = getattr(obs.effect, "variant", None)
        if obs_variant is not None and "variant" not in record:
            record["variant"] = obs_variant
        observed_junctions = _junctions(record)
        observed_back_junctions = _back_junctions(record)
        if model is not None:
            observed_junctions.update(_junctions(model.evidence or {}))
            observed_back_junctions.update(_back_junctions(model.evidence or {}))
        if (
            record.get("read_count") == 0
            and not observed_junctions
            and not observed_back_junctions
        ):
            if not (model and model.cdna_sequence) and not obs.effect.mutant_protein_sequence:
                continue
        partial, completed = _is_partial_or_completed(obs, record)
        matches = [
            i for i, outcome in enumerate(outcomes)
            if _matches_paired_outcome(
                outcome,
                obs,
                transcript,
                observed_junctions,
                partial,
                completed,
                observed_back_junctions=observed_back_junctions,
            )
        ]
        if matches:
            for idx in matches:
                outcome = outcomes[idx]
                existing_support = tuple(outcome.mutant.evidence.get("rna_support") or ())
                merged_support, added = _merge_rna_support(existing_support, record)
                if added:
                    mutant = replace(
                        outcome.mutant,
                        evidence={**outcome.mutant.evidence, "rna_support": merged_support},
                    )
                    outcomes[idx] = replace(outcome, mutant=mutant)
                    changed = True
            if is_mutant_allele_linked_record(record):
                allele_linked_sources.append(obs.source)
            continue

        obs_cdna = model.cdna_sequence if model is not None else None
        inc_mol = _molecule_key(record)
        if any(
            (
                outcome.hypothesis.evidence.get("rna_observation") == record
                and outcome.mutant.cdna_sequence == obs_cdna
            )
            or (
                inc_mol is not None
                and isinstance(outcome.hypothesis.evidence.get("rna_observation"), Mapping)
                and _molecule_key(outcome.hypothesis.evidence["rna_observation"]) == inc_mol
            )
            for outcome in outcomes
        ):
            continue

        if model is None:
            model = MutantTranscript(
                reference_transcript=transcript,
                reference_segments=(),
                annotator_name=obs.source,
            )
        mutant = RealizedTranscriptProduct(
            transcript,
            model.cdna_sequence,
            model.mutant_protein_sequence,
            evidence={
                **(model.evidence or {}),
                "rna_observation": record,
                "unresolved_mechanisms": ("rna_transcript_comparison",),
                "unresolved_reason": (
                    "Supplied RNA model is not mapped to a supported phase/splice comparison"
                ),
            },
        )
        outcomes.append(
            ClassifiedOutcome(
                EffectHypothesis(
                    phase_probability=None,
                    evidence={"phase_state": "unknown", "rna_observation": record},
                    enumeration_index=len(outcomes),
                ),
                obs.effect,
                RealizedTranscriptProduct(transcript, None, None),
                mutant,
            )
        )
        changed = True

    if not changed:
        return effect

    refined = []
    for outcome in outcomes:
        obs_record = outcome.hypothesis.evidence.get("rna_observation")
        preserve_observed_effect = obs_record is not None and (
            isinstance(outcome.effect, StructuralVariantEffect)
            or (
                isinstance(outcome.effect, Unresolved)
                and outcome.effect.mechanism
                not in ("observed_rna", "rna_transcript_comparison")
            )
        )
        if preserve_observed_effect:
            classified = outcome.effect
        else:
            classified = classify_products(
                effect.variant, transcript, outcome.baseline, outcome.mutant
            )
        classified.variants = getattr(
            outcome.effect, "variants", getattr(effect, "variants", (effect.variant,))
        )
        classified.splice_signal = getattr(outcome.effect, "splice_signal", None)
        if obs_record and not preserve_observed_effect:
            if outcome.effect.mutant_transcript is not None:
                classified.mutant_transcript = outcome.effect.mutant_transcript
        refined.append(replace(outcome, effect=classified))

    merged = merge_classified_outcomes(refined)
    if allele_linked_sources:
        _record_allele_linked_conflicts_from_candidates(
            merged, allele_linked_sources[-1], conflicts
        )
    ordered = order_realized_candidates(merged, classification_priority)
    result = attach_candidate_set(ordered)
    for name in ("germline_unknown", "phase_source", "annotator", "annotator_version", "variants"):
        if name in effect.__dict__:
            setattr(result, name, getattr(effect, name))
    if hasattr(effect, "open_phase_blocks"):
        open_b = tuple(getattr(effect, "open_phase_blocks") or ())
        if open_b:
            setattr(result, "open_phase_blocks", open_b)
    if hasattr(effect, "search_status"):
        setattr(result, "search_status", getattr(effect, "search_status"))
    if conflicts:
        setattr(result, "refinement_conflicts", tuple(conflicts))
    if was_dna:
        result = finalize_dna_effect(result, effect.variant, transcript)
    return result


def apply_rna_evidence_to_effects(effects: Iterable, resolver) -> Iterable:
    """Attach RNA-observed candidates from ``resolver`` to each effect.

    Walks ``effects`` and, for any effect with a resolvable
    ``(variant, transcript)``, asks ``resolver.observed_outcomes``
    for RNA-observed candidates.

    Splice mechanism sets use RNA evidence as a reconciliation signal:
    a new set replaces the old one, retaining an audit trail of raw RNA
    evidence, added candidates, excluded DNA-predicted candidates, and
    per-current-candidate RNA support. Other multi-outcome effects append
    observed candidates via :meth:`~varcode.MutationEffect.add_candidates`
    so they are exposed through ``.candidates``.

    Transcript-model effects reconcile observations through their existing
    phase/splice candidates. Exact full-cDNA matches rank supported products
    first while retaining all compatible baselines and alternatives. Partial
    or unmatched products remain unresolved comparisons with their actual
    supplied sequence and an unknown baseline. Counts do not become
    probabilities; no reference completion or phase is inferred.

    Single-outcome point-variant effects without transcript-model candidates
    are left untouched. Single-outcome structural calls (e.g. Intronic) are
    wrapped in StructuralVariantEffect when observations exist, retaining the
    DNA classification alongside the imported models.

    Safe to call on a mixed collection where only some variants have
    RNA evidence; no-op when ``resolver`` is None or doesn't implement
    the protocol.

    Returns ``effects`` for chaining convenience.
    """
    if resolver is None:
        return effects
    if not hasattr(resolver, "observed_outcomes"):
        return effects

    # Lazy import to avoid an import cycle (effect_classes imports
    # from varcode.effect_candidates, which sits below us).
    from .effects.effect_classes import StructuralVariantEffect

    replacements = []
    changed = False
    for effect in effects:
        is_structural = getattr(getattr(effect, "variant", None), "is_structural", False)
        has_paired = effect_uses_paired_model(effect)
        has_candidates = (
            isinstance(effect, StructuralVariantEffect)
            or bool(effect.__dict__.get("candidates"))
        )
        if not has_candidates and not is_structural and not has_paired:
            replacements.append(effect)
            continue
        variant = getattr(effect, "variant", None)
        transcript = getattr(effect, "transcript", None)
        if variant is None or transcript is None:
            replacements.append(effect)
            continue
        # Coerce to tuple eagerly so we don't keep a generator that
        # would silently exhaust on a second candidates() read.
        members = getattr(effect, "variants", (variant,)) if has_paired else (variant,)
        observed_tuple = tuple(observation for member in members
                               for observation in resolver.observed_outcomes(member, transcript))
        if not observed_tuple:
            replacements.append(effect)
            continue
        if has_paired:
            refined = reconcile_rna_observations(effect, observed_tuple)
            changed = changed or refined is not effect
            replacements.append(refined)
            continue
        if not has_candidates:
            # An intronic/noncoding DNA call must not hide an observed SV model.
            effect = StructuralVariantEffect(
                variant, transcript, primary_effects=(effect,))
            changed = True
        effect.add_candidates(observed_tuple)
        replacements.append(effect)
    if changed:
        return replace_effects(effects, replacements)
    return effects
