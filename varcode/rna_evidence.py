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
        return tuple(
            candidate for candidate in self.candidates
            if candidate.effect.variant == variant
            and any(getattr(t, "id", None) == transcript.id for t in (
                candidate.effect.transcript,
                getattr(candidate.effect, "partner_transcript", None))))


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
    from .effects.effect_classes import MultiOutcomeEffect, SpliceSite, StructuralVariantEffect
    from .prediction_refinement import effect_uses_paired_model, refine_effect

    replacements = []
    changed = False
    for effect in effects:
        is_structural = getattr(getattr(effect, "variant", None), "is_structural", False)
        has_paired = effect_uses_paired_model(effect)
        has_candidates = (
            isinstance(effect, (MultiOutcomeEffect, SpliceSite))
            or bool(effect.__dict__.get("candidates"))
            or "_lazy_splice_state" in effect.__dict__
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
            refined = refine_effect(effect, rna_resolver=observed_tuple)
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
