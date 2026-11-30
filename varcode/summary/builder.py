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

"""Evidence classification, invariant analysis, equivalence grouping, and ``summarize_effect``."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING, Any

from .context import (
    build_feature_context,
    build_protein_preview,
    detect_splice_geometry,
    genome_label,
    infer_uncertainty_axes,
    mechanism_label,
    safe_short_label,
    short_variant,
    variant_label,
)
from .models import (
    EffectSummary,
    EquivalenceUnit,
    EvidenceSummary,
    EvidenceTier,
    InvariantScope,
    InvariantSummary,
    OutcomeSummary,
    ReferenceAnchor,
    SearchStatus,
    SummaryStatus,
    VALID_EQUIVALENCE,
)

if TYPE_CHECKING:
    from ..effects.base import MutationEffect

# Explicit non-mutant haplotype / allele labels that must never be treated as
# mutant-haplotype RNA linkage (#802).
_NON_MUTANT_HAPLOTYPES = frozenset({
    "",
    "unknown",
    "ref",
    "wt",
    "wildtype",
    "wild_type",
    "reference",
    "normal",
    "unphased",
    "0",
})

_JUNCTION_EVIDENCE_KEYS = (
    "novel_junctions",
    "observed_junctions",
    "junctions",
    "junction_reads",
    "splice_junction_support",
)


def is_mutant_allele_linked_record(record: Mapping[str, Any]) -> bool:
    """True only when ``record`` explicitly links RNA evidence to the mutant allele/haplotype (#802)."""
    if record.get("allele_linked") is False or record.get("mutant_allele_linked") is False:
        return False
    allele = record.get("allele")
    if allele is not None and str(allele).strip().lower() in _NON_MUTANT_HAPLOTYPES:
        return False
    if (
        record.get("allele_linked") is True
        or record.get("haplotype_linked") is True
        or record.get("mutant_allele_linked") is True
    ):
        return True
    if record.get("phase_state") in ("allele_linked", "cis"):
        return True
    haplotype = record.get("haplotype")
    if haplotype is not None:
        return str(haplotype).strip().lower() not in _NON_MUTANT_HAPLOTYPES
    return False


def _has_junction_evidence(
    effect: "MutationEffect",
    records: Sequence[Mapping[str, Any]],
) -> bool:
    """True only when actual splice-junction evidence is present (#802)."""
    mt = getattr(effect, "mutant_transcript", None)
    if mt is not None and bool(getattr(mt, "novel_junctions", None)):
        return True
    for rec in records:
        if rec.get("junction_observed") is True:
            return True
        for key in _JUNCTION_EVIDENCE_KEYS:
            val = rec.get(key)
            if isinstance(val, int) and not isinstance(val, bool):
                if val > 0:
                    return True
            elif val:
                return True
    return False


def _classify_candidate_evidence(
    cand: Any,
    *,
    is_uncertain: bool,
    is_phase_tied: bool,
    has_known_phase: bool,
) -> EvidenceSummary:
    """Classify candidate evidence using explicit structured provenance fields (#802)."""
    from ..effects.base import Unresolved

    effect = cand.effect
    source = str(getattr(cand, "source", "varcode") or "varcode")
    ev = getattr(cand, "evidence", None) or {}
    mt = getattr(effect, "mutant_transcript", None)
    mt_ev = (getattr(mt, "evidence", None) or {}) if mt is not None else {}

    sources: list[str] = [source]
    sample_ids: list[str] = []
    notes: list[str] = []

    rna_records: list[Mapping[str, Any]] = []
    for key in ("rna_support", "rna_observation"):
        val = ev.get(key) or mt_ev.get(key)
        if isinstance(val, Mapping):
            rna_records.append(val)
        elif isinstance(val, (tuple, list)):
            for item in val:
                if isinstance(item, Mapping):
                    rna_records.append(item)

    for rec in rna_records:
        src = rec.get("source")
        if src and str(src) not in sources:
            sources.append(str(src))
        for skey in ("sample", "sample_id"):
            sval = rec.get(skey)
            if sval and str(sval) not in sample_ids:
                sample_ids.append(str(sval))
    for skey in ("sample", "sample_id"):
        sval = ev.get(skey) or mt_ev.get(skey)
        if sval and str(sval) not in sample_ids:
            sample_ids.append(str(sval))

    explicit_rna_flag = (
        ev.get("evidence_kind") == "rna"
        or ev.get("is_rna") is True
        or mt_ev.get("evidence_kind") == "rna"
        or mt_ev.get("is_rna") is True
        or source == "rna"
    )
    has_rna = bool(rna_records) or explicit_rna_flag

    if has_rna:
        check_records: list[Mapping[str, Any]] = [*rna_records, ev, mt_ev]
        junction_observed = _has_junction_evidence(effect, check_records)
        allele_linked = any(is_mutant_allele_linked_record(r) for r in check_records)
        if allele_linked:
            notes.append("RNA supports this transcript on the mutant haplotype (not direct protein assay)")
            return EvidenceSummary(
                tier="rna_allele_linked",
                ranking_basis="rna_allele_linked_support",
                sources=tuple(sources),
                sample_ids=tuple(sample_ids),
                rna_junction_observed=junction_observed,
                rna_allele_linked=True,
                notes=tuple(notes),
            )
        notes.append("Observed in sample RNA without mutant-allele linkage")
        return EvidenceSummary(
            tier="rna_junction_unphased",
            ranking_basis="rna_junction_support" if junction_observed else "rna_support",
            sources=tuple(sources),
            sample_ids=tuple(sample_ids),
            rna_junction_observed=junction_observed,
            rna_allele_linked=False,
            notes=tuple(notes),
        )

    if isinstance(effect, Unresolved):
        reason = getattr(effect, "reason", None)
        if reason:
            notes.append(str(reason))
        return EvidenceSummary(
            tier="unresolved",
            ranking_basis="unresolved",
            sources=tuple(sources),
            sample_ids=tuple(sample_ids),
            notes=tuple(notes),
        )

    mechs = tuple(getattr(cand, "mechanisms", ()) or ())
    if is_phase_tied and not any(m != "normal" for m in mechs):
        notes.append("Phase unresolved; cis and trans states are tied")
        return EvidenceSummary(
            tier="dna_heuristic",
            ranking_basis="unphased_tie",
            sources=tuple(sources),
            sample_ids=tuple(sample_ids),
            notes=tuple(notes),
        )
    if is_uncertain or any(m != "normal" for m in mechs):
        notes.append("DNA ordinal preference only (not a calibrated probability)")
        return EvidenceSummary(
            tier="dna_heuristic",
            ranking_basis="dna_ordinal_preference",
            sources=tuple(sources),
            sample_ids=tuple(sample_ids),
            notes=tuple(notes),
        )
    if has_known_phase:
        return EvidenceSummary(
            tier="dna_phased",
            ranking_basis="dna_phased",
            sources=tuple(sources),
            sample_ids=tuple(sample_ids),
        )
    return EvidenceSummary(
        tier="dna_deterministic",
        ranking_basis="deterministic",
        sources=tuple(sources),
        sample_ids=tuple(sample_ids),
    )


def _detect_invariant(
    outcomes: Sequence[OutcomeSummary],
    *,
    search_status: SearchStatus,
) -> InvariantSummary | None:
    """Detect an invariant only when search coverage supports the claim (#803)."""
    from ..effects.base import Unresolved
    from ..effects.coding_effects import Substitution

    if search_status not in ("exhaustive", "certified_local"):
        return None
    if len(outcomes) <= 1:
        return None
    effects = [o.effect for o in outcomes]
    if any(isinstance(e, Unresolved) for e in effects):
        return None

    scope: InvariantScope = "exhaustive" if search_status == "exhaustive" else "local_interacting"
    qualifier = (
        "across all compatible states"
        if scope == "exhaustive"
        else "across locally interacting phase states (distant open blocks not enumerated)"
    )

    if all(isinstance(e, Substitution) for e in effects):
        positions = {getattr(e, "aa_mutation_start_offset", None) for e in effects}
        if len(positions) == 1:
            pos = next(iter(positions))
            if pos is not None:
                return InvariantSummary(
                    description="Missense at residue %d %s" % (pos + 1, qualifier),
                    kind="same_position_missense",
                    scope=scope,
                )
        return InvariantSummary(
            description="Missense substitution %s" % qualifier,
            kind="same_effect_class",
            scope=scope,
        )

    classes = {type(e).__name__ for e in effects}
    if len(classes) == 1:
        cls_name = next(iter(classes))
        return InvariantSummary(
            description="%s %s" % (cls_name, qualifier),
            kind="same_effect_class",
            scope=scope,
        )

    if all(e.modifies_protein_sequence is True for e in effects):
        return InvariantSummary(
            description="Modifies protein sequence %s" % qualifier,
            kind="always_modifies_protein",
            scope=scope,
        )

    if all(e.modifies_coding_sequence is True for e in effects):
        return InvariantSummary(
            description="Modifies coding sequence %s" % qualifier,
            kind="always_modifies_coding",
            scope=scope,
        )

    return None


def _equivalence_key(
    cand: Any,
    equivalence: EquivalenceUnit,
    label: str,
    phase_states: tuple[tuple[str, str], ...],
    evidence_tier: EvidenceTier,
) -> Any:
    """Deduplication key preserving patient baseline and evidence tier (#803)."""
    effect = cand.effect
    if equivalence == "protein":
        seq = effect.mutant_protein_sequence
        baseline_seq = effect.original_protein_sequence
        if seq is not None:
            return ("protein", baseline_seq, seq, evidence_tier)
        return (
            "protein_none",
            baseline_seq,
            type(effect).__name__,
            label,
            tuple(getattr(cand, "mechanisms", ()) or ()),
            evidence_tier,
        )
    if equivalence == "transcript":
        mt = getattr(effect, "mutant_transcript", None)
        bt = getattr(effect, "baseline_transcript", None)
        cdna = getattr(mt, "cdna_sequence", None) if mt is not None else None
        base_cdna = getattr(bt, "cdna_sequence", None) if bt is not None else None
        if cdna is not None:
            return ("transcript", base_cdna, cdna, evidence_tier)
        return (
            "transcript_none",
            base_cdna,
            type(effect).__name__,
            label,
            tuple(getattr(cand, "mechanisms", ()) or ()),
            evidence_tier,
        )
    return (
        "effect",
        type(effect).__name__,
        label,
        tuple(getattr(cand, "mechanisms", ()) or ()),
        phase_states,
    )


def summarize_effect(
    effect: "MutationEffect",
    *,
    max_outcomes: int = 3,
    equivalence: EquivalenceUnit = "effect",
) -> EffectSummary:
    """Build a structured, multi-resolution :class:`EffectSummary` for any effect."""
    from ..effect_candidates import EffectCandidate
    from ..effects.base import Unresolved

    if isinstance(max_outcomes, bool) or not isinstance(max_outcomes, int) or max_outcomes < 1:
        raise ValueError("max_outcomes must be a positive integer, got %r" % (max_outcomes,))
    if equivalence not in VALID_EQUIVALENCE:
        raise ValueError(
            "equivalence must be one of %r, got %r" % (VALID_EQUIVALENCE, equivalence)
        )

    uncertainty_axes = infer_uncertainty_axes(effect)
    splice_geom = detect_splice_geometry(effect)
    transcript = effect.reference_transcript

    raw_candidates = effect.candidates
    if not raw_candidates:
        raw_candidates = (
            EffectCandidate(
                effect=effect,
                source="varcode",
                mechanisms=("normal",),
                uncertainty=uncertainty_axes,
            ),
        )

    has_phase_uncertainty = "phasing" in uncertainty_axes
    has_known_phase = any(
        bool(getattr(c, "phase", ())) for c in raw_candidates
    ) and not has_phase_uncertainty

    def _pre_tier(cand: Any) -> EvidenceTier:
        return _classify_candidate_evidence(
            cand,
            is_uncertain=bool(uncertainty_axes),
            is_phase_tied=False,
            has_known_phase=has_known_phase,
        ).tier

    dedup_entries: list[tuple[Any, Any, list[Any]]] = []
    key_index: dict[Any, int] = {}
    for cand in raw_candidates:
        ceff = cand.effect
        lbl = safe_short_label(ceff)
        pstates = tuple((short_variant(v), str(st)) for v, st in (getattr(cand, "phase", ()) or ()))
        ekey = _equivalence_key(cand, equivalence, lbl, pstates, _pre_tier(cand))
        if ekey in key_index:
            dedup_entries[key_index[ekey]][2].append(cand)
        else:
            key_index[ekey] = len(dedup_entries)
            dedup_entries.append((ekey, cand, [cand]))

    def _tie_signature(cand: Any) -> tuple[Any, ...]:
        ev = getattr(cand, "evidence", None) or {}
        mt = getattr(cand.effect, "mutant_transcript", None)
        mt_ev = (getattr(mt, "evidence", None) or {}) if mt is not None else {}
        has_rna = bool(ev.get("rna_support") or ev.get("rna_observation") or mt_ev.get("rna_support"))
        mechs = tuple(getattr(cand, "mechanisms", ()) or ())
        pmass = ev.get("phase_mass")
        pmass_key = round(float(pmass), 9) if isinstance(pmass, (int, float)) else None
        return (has_rna, mechs, pmass_key)

    tie_sigs = [_tie_signature(cand) for _, cand, _ in dedup_entries]

    all_outcomes: list[OutcomeSummary] = []
    current_rank = 1
    for idx, ((_, cand, group), sig) in enumerate(zip(dedup_entries, tie_sigs)):
        if idx > 0 and sig != tie_sigs[idx - 1]:
            current_rank = idx + 1
        prev_same = idx > 0 and sig == tie_sigs[idx - 1]
        next_same = idx + 1 < len(tie_sigs) and sig == tie_sigs[idx + 1]
        is_tied = prev_same or next_same

        ceff = cand.effect
        mechs = tuple(getattr(cand, "mechanisms", ()) or ())
        pstates = tuple((short_variant(v), str(st)) for v, st in (getattr(cand, "phase", ()) or ()))
        ev_summary = _classify_candidate_evidence(
            cand,
            is_uncertain=bool(uncertainty_axes),
            is_phase_tied=is_tied and has_phase_uncertainty,
            has_known_phase=has_known_phase,
        )
        protein = build_protein_preview(ceff, mechs, ev_summary)
        merged_count = sum(
            int((getattr(g, "evidence", None) or {}).get("n_merged_outcomes", 1))
            for g in group
        )
        mt = getattr(ceff, "mutant_transcript", None)
        novel_j = tuple(mt.novel_junctions) if mt is not None else ()
        all_outcomes.append(
            OutcomeSummary(
                rank=current_rank,
                tied=is_tied,
                effect=ceff,
                effect_type=type(ceff).__name__,
                label=safe_short_label(ceff),
                mechanisms=mechs,
                mechanism_label=mechanism_label(cand, splice_geom, transcript),
                phase_states=pstates,
                protein=protein,
                evidence=ev_summary,
                novel_junctions=novel_j,
                n_merged_outcomes=merged_count,
            )
        )

    shortlist = tuple(all_outcomes[:max_outcomes])
    total_outcomes = len(all_outcomes)
    omitted_outcomes = max(0, total_outcomes - len(shortlist))

    rna_supported_count = sum(
        1 for o in all_outcomes if o.evidence.tier in ("rna_junction_unphased", "rna_allele_linked")
    )
    coexpressed = rna_supported_count >= 2

    ref_effect: MutationEffect | None = None
    conditional_on: str | None = None
    if isinstance(effect, Unresolved) and getattr(effect, "reference_effect", None) is not None:
        ref_effect = effect.reference_effect
    elif "splicing" in uncertainty_axes:
        conditional_on = "preserved_splicing"
        for o in all_outcomes:
            if o.mechanisms == ("normal",):
                ref_effect = o.effect
                break
        if ref_effect is None:
            from ..effects.splice_effects import NormalSplicing

            for o in all_outcomes:
                if isinstance(o.effect, NormalSplicing):
                    ref_effect = o.effect.coding_effect or o.effect
                    break
        if ref_effect is None:
            ref_effect = effect
    elif has_phase_uncertainty:
        for o in all_outcomes:
            if not any(st == "cis" for _, st in o.phase_states):
                ref_effect = o.effect
                break
        if ref_effect is None:
            ref_effect = effect
    else:
        ref_effect = effect

    ref_anchor: ReferenceAnchor | None = None
    if ref_effect is not None:
        ref_label = safe_short_label(ref_effect)
        ref_in_shortlist = any(
            (o.effect is ref_effect)
            or (type(o.effect) is type(ref_effect) and o.label == ref_label)
            for o in shortlist
        )
        ref_prot = ref_effect.mutant_protein_sequence
        if ref_prot is None:
            ref_prot = ref_effect.original_protein_sequence
        ref_anchor = ReferenceAnchor(
            effect=ref_effect,
            effect_type=type(ref_effect).__name__,
            short_description=ref_label,
            protein_length=len(ref_prot) if ref_prot is not None else None,
            conditional_on=conditional_on,
            in_sample_shortlist=ref_in_shortlist,
        )

    search_status_attr = getattr(effect, "search_status", None)
    if search_status_attr in ("exhaustive", "certified_top_k", "certified_local", "best_so_far", "capped"):
        search_status: SearchStatus = search_status_attr
    elif isinstance(effect, Unresolved) and getattr(effect, "mechanism", None) == "hypothesis_limit":
        search_status = "capped"
    elif getattr(effect, "open_phase_blocks", None):
        search_status = "certified_local"
    else:
        search_status = "exhaustive"

    if isinstance(effect, Unresolved):
        status: SummaryStatus = "unresolved"
    elif uncertainty_axes or total_outcomes > 1:
        status = "uncertain"
    else:
        status = "resolved"

    top_ev = all_outcomes[0].evidence
    all_sources = tuple(dict.fromkeys(s for o in all_outcomes for s in o.evidence.sources))
    all_samples = tuple(dict.fromkeys(s for o in all_outcomes for s in o.evidence.sample_ids))
    agg_notes: list[str] = list(top_ev.notes)
    if coexpressed:
        agg_notes.append("Multiple co-expressed RNA isoforms observed")
    overall_evidence = EvidenceSummary(
        tier=top_ev.tier,
        ranking_basis=top_ev.ranking_basis,
        sources=all_sources,
        sample_ids=all_samples,
        is_coexpressed=coexpressed,
        rna_junction_observed=any(o.evidence.rna_junction_observed for o in all_outcomes),
        rna_allele_linked=any(o.evidence.rna_allele_linked for o in all_outcomes),
        notes=tuple(dict.fromkeys(agg_notes)),
    )

    feature_context = build_feature_context(effect, uncertainty_axes, splice_geom)
    invariant = _detect_invariant(all_outcomes, search_status=search_status)

    orf = getattr(effect, "orf", None)
    orf_id = getattr(orf, "orf_id", None) if orf is not None else None

    return EffectSummary(
        effect=effect,
        gene_name=effect.gene_name,
        gene_id=effect.gene_id,
        variant_description=variant_label(effect),
        genome_label=genome_label(effect),
        transcript_id=effect.transcript_id,
        transcript_name=effect.transcript_name,
        orf_id=orf_id,
        status=status,
        uncertainty_axes=uncertainty_axes,
        search_status=search_status,
        equivalence=equivalence,
        feature_context=feature_context,
        reference=ref_anchor,
        invariant=invariant,
        outcomes=shortlist,
        total_outcomes=total_outcomes,
        omitted_outcomes=omitted_outcomes,
        coexpressed_outcomes=coexpressed,
        evidence=overall_evidence,
    )


__all__ = [
    "infer_uncertainty_axes",
    "is_mutant_allele_linked_record",
    "summarize_effect",
]
