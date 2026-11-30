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

"""Structured data records for multi-resolution :class:`~varcode.MutationEffect` summaries."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, Literal

if TYPE_CHECKING:
    from ..effects.base import MutationEffect

SummaryStyle = Literal["compact", "oneline", "detailed"]
EquivalenceUnit = Literal["effect", "protein", "transcript"]
SummaryStatus = Literal["resolved", "uncertain", "unresolved"]
SearchStatus = Literal["exhaustive", "certified_top_k", "certified_local", "best_so_far", "capped"]
EvidenceTier = Literal[
    "dna_deterministic",
    "dna_heuristic",
    "dna_phased",
    "rna_junction_unphased",
    "rna_allele_linked",
    "unresolved",
]
SequenceSource = Literal["dna_predicted", "rna_translated", "unavailable"]
FeatureKind = Literal[
    "splice_site",
    "phase_overlap",
    "structural",
    "coding",
    "noncoding",
    "unresolved",
]
InvariantScope = Literal["exhaustive", "local_interacting"]

VALID_STYLES: tuple[SummaryStyle, ...] = ("compact", "oneline", "detailed")
VALID_EQUIVALENCE: tuple[EquivalenceUnit, ...] = ("effect", "protein", "transcript")


@dataclass(frozen=True)
class ProteinPreview:
    """Human-readable summary of a predicted or RNA-translated protein product.

    ``sequence_source`` never asserts an experimentally observed protein; RNA
    models translate sequence in silico and are labeled ``"rna_translated"``.
    """

    length: int | None
    reference_length: int | None
    length_delta: int | None
    range_notation: str | None
    junction_flank: str | None
    unavailable_reason: str | None
    sequence_source: SequenceSource

    def format_compact(self) -> str:
        """Compact protein length/delta or unavailability string."""
        if self.length is None:
            if self.unavailable_reason:
                return "unavailable (%s)" % self.unavailable_reason
            return "unavailable"
        if self.length_delta:
            sign = "+" if self.length_delta > 0 else ""
            return "%d aa (%s%d aa)" % (self.length, sign, self.length_delta)
        return "%d aa" % self.length

    def to_dict(self) -> dict[str, Any]:
        return {
            "length": self.length,
            "reference_length": self.reference_length,
            "length_delta": self.length_delta,
            "range_notation": self.range_notation,
            "junction_flank": self.junction_flank,
            "unavailable_reason": self.unavailable_reason,
            "sequence_source": self.sequence_source,
        }


@dataclass(frozen=True)
class EvidenceSummary:
    """Normalized epistemic provenance and ranking basis for an effect or outcome."""

    tier: EvidenceTier
    ranking_basis: str
    sources: tuple[str, ...] = ()
    sample_ids: tuple[str, ...] = ()
    is_coexpressed: bool = False
    rna_junction_observed: bool = False
    rna_allele_linked: bool = False
    notes: tuple[str, ...] = ()

    @property
    def short_tag(self) -> str:
        """Short human badge naming the evidence tier."""
        if self.ranking_basis == "unphased_tie":
            return "DNA unphased"
        if self.tier == "rna_junction_unphased":
            return "RNA junction" if self.rna_junction_observed else "RNA"
        tags: dict[EvidenceTier, str] = {
            "dna_deterministic": "DNA",
            "dna_heuristic": "DNA heuristic",
            "dna_phased": "DNA phased",
            "rna_junction_unphased": "RNA junction",
            "rna_allele_linked": "RNA-cis",
            "unresolved": "unresolved",
        }
        return tags[self.tier]

    def to_dict(self) -> dict[str, Any]:
        return {
            "tier": self.tier,
            "ranking_basis": self.ranking_basis,
            "short_tag": self.short_tag,
            "sources": list(self.sources),
            "sample_ids": list(self.sample_ids),
            "is_coexpressed": self.is_coexpressed,
            "rna_junction_observed": self.rna_junction_observed,
            "rna_allele_linked": self.rna_allele_linked,
            "notes": list(self.notes),
        }


@dataclass(frozen=True)
class ReferenceAnchor:
    """Single-variant, reference-relative annotation kept visible alongside sample outcomes."""

    effect: "MutationEffect | None"
    effect_type: str
    short_description: str
    protein_length: int | None
    conditional_on: str | None = None
    in_sample_shortlist: bool = True

    def format_line(self) -> str:
        parts = [self.effect_type]
        if self.short_description and self.short_description.lower() != self.effect_type.lower():
            parts.append(self.short_description)
        base = " ".join(parts)
        if self.conditional_on == "preserved_splicing":
            base += " (if splicing preserved)"
        elif self.conditional_on:
            base += " (%s)" % self.conditional_on.replace("_", " ")
        if self.protein_length is not None:
            base += " · %d aa" % self.protein_length
        if not self.in_sample_shortlist:
            base += " [not in top shortlist]"
        return base

    def to_dict(self) -> dict[str, Any]:
        return {
            "effect_type": self.effect_type,
            "short_description": self.short_description,
            "protein_length": self.protein_length,
            "conditional_on": self.conditional_on,
            "in_sample_shortlist": self.in_sample_shortlist,
        }


@dataclass(frozen=True)
class FeatureContext:
    """What genomic or transcript feature triggered this effect or its uncertainty."""

    kind: FeatureKind
    label: str
    short_label: str
    so_terms: tuple[str, ...] = ()
    details: Mapping[str, Any] = field(default_factory=dict)

    @property
    def so_consequence(self) -> str:
        """Sequence Ontology / VEP style ``&``-joined consequence string."""
        return "&".join(self.so_terms)

    def to_dict(self) -> dict[str, Any]:
        return {
            "kind": self.kind,
            "label": self.label,
            "short_label": self.short_label,
            "so_terms": list(self.so_terms),
            "so_consequence": self.so_consequence,
            "details": dict(self.details),
        }


@dataclass(frozen=True)
class InvariantSummary:
    """Consequence property holding across every state in ``scope``."""

    description: str
    kind: str
    scope: InvariantScope = "exhaustive"

    def to_dict(self) -> dict[str, Any]:
        return {
            "description": self.description,
            "kind": self.kind,
            "scope": self.scope,
        }


@dataclass(frozen=True)
class OutcomeSummary:
    """One ranked, deduplicated sample outcome inside an :class:`EffectSummary`."""

    rank: int
    tied: bool
    effect: "MutationEffect"
    effect_type: str
    label: str
    mechanisms: tuple[str, ...]
    mechanism_label: str
    phase_states: tuple[tuple[str, str], ...]
    protein: ProteinPreview
    evidence: EvidenceSummary
    novel_junctions: tuple[tuple[str, int, int, str], ...] = ()
    n_merged_outcomes: int = 1

    @property
    def rank_label(self) -> str:
        return "#%d=" % self.rank if self.tied else "#%d" % self.rank

    def to_dict(self) -> dict[str, Any]:
        return {
            "rank": self.rank,
            "tied": self.tied,
            "rank_label": self.rank_label,
            "effect_type": self.effect_type,
            "label": self.label,
            "mechanisms": list(self.mechanisms),
            "mechanism_label": self.mechanism_label,
            "phase_states": [list(item) for item in self.phase_states],
            "protein": self.protein.to_dict(),
            "evidence": self.evidence.to_dict(),
            "novel_junctions": [list(j) for j in self.novel_junctions],
            "n_merged_outcomes": self.n_merged_outcomes,
        }


@dataclass(frozen=True)
class EffectSummary:
    """Unified, multi-resolution summary of a :class:`~varcode.MutationEffect`.

    Presentation rendering is delegated lazily to :mod:`varcode.summary.text`
    and :mod:`varcode.summary.html` so structured inspection and ``to_dict()``
    stay decoupled from display formatting.
    """

    effect: "MutationEffect"
    gene_name: str | None
    gene_id: str | None
    variant_description: str
    genome_label: str | None
    transcript_id: str | None
    transcript_name: str | None
    orf_id: str | None
    status: SummaryStatus
    uncertainty_axes: tuple[str, ...]
    search_status: SearchStatus
    equivalence: EquivalenceUnit
    feature_context: FeatureContext
    reference: ReferenceAnchor | None
    invariant: InvariantSummary | None
    outcomes: tuple[OutcomeSummary, ...]
    total_outcomes: int
    omitted_outcomes: int
    coexpressed_outcomes: bool
    evidence: EvidenceSummary

    def format(self, style: SummaryStyle = "detailed") -> str:
        """Render this summary at ``"compact"``, ``"oneline"``, or ``"detailed"`` density."""
        if style not in VALID_STYLES:
            raise ValueError(
                "style must be one of %r, got %r" % (VALID_STYLES, style)
            )
        from .text import render_compact, render_detailed, render_oneline

        if style == "compact":
            return render_compact(self)
        if style == "oneline":
            return render_oneline(self)
        return render_detailed(self)

    def __str__(self) -> str:
        return self.format("detailed")

    def _repr_html_(self) -> str:
        from .html import render_effect_html

        return render_effect_html(self)

    def to_dict(self) -> dict[str, Any]:
        """Serialize structured summary fields into JSON-friendly Python primitives."""
        return {
            "gene_name": self.gene_name,
            "gene_id": self.gene_id,
            "variant": self.variant_description,
            "genome": self.genome_label,
            "transcript_id": self.transcript_id,
            "transcript_name": self.transcript_name,
            "orf_id": self.orf_id,
            "status": self.status,
            "uncertainty_axes": list(self.uncertainty_axes),
            "search_status": self.search_status,
            "equivalence": self.equivalence,
            "feature_context": self.feature_context.to_dict(),
            "reference": None if self.reference is None else self.reference.to_dict(),
            "invariant": None if self.invariant is None else self.invariant.to_dict(),
            "outcomes": [o.to_dict() for o in self.outcomes],
            "total_outcomes": self.total_outcomes,
            "omitted_outcomes": self.omitted_outcomes,
            "coexpressed_outcomes": self.coexpressed_outcomes,
            "evidence": self.evidence.to_dict(),
        }


__all__ = [
    "EffectSummary",
    "EquivalenceUnit",
    "EvidenceSummary",
    "EvidenceTier",
    "FeatureContext",
    "FeatureKind",
    "InvariantScope",
    "InvariantSummary",
    "OutcomeSummary",
    "ProteinPreview",
    "ReferenceAnchor",
    "SearchStatus",
    "SequenceSource",
    "SummaryStatus",
    "SummaryStyle",
    "VALID_EQUIVALENCE",
    "VALID_STYLES",
]
