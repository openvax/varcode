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

"""Presentation-free lazy inspection and refinement delegators for :class:`~varcode.MutationEffect`."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, cast

if TYPE_CHECKING:
    from ..prediction_refinement import OutcomeQueryResult, PhaseSummary
    from ..splice_events import SpliceEventCollection
    from ..summary.models import EffectSummary, EquivalenceUnit, SummaryStyle
    from .base import MutationEffect


class EffectInspectionMixin:
    """Lazy inspection, summary, and refinement methods mixed onto :class:`~varcode.MutationEffect`.

    Does not import summary, text, or HTML rendering modules at class-definition time.
    """

    @property
    def local_modifies_protein_sequence(self) -> bool | None:
        """Whether this comparison changes protein sequence, excluding alternative SVs."""
        return cast("MutationEffect", self).modifies_protein_sequence

    @property
    def altered_protein_interval(self) -> tuple[int, int] | None:
        """Zero-based half-open span in this candidate's mutant protein.

        An empty span locates a deletion, truncation, or fusion junction. Return
        None for unchanged, unresolved, or unmappable products. The span can
        enclose unchanged residues between multiple differences; use
        :attr:`altered_protein_intervals` to obtain disjoint mutated spans.
        """
        from .protein_interval import altered_protein_interval

        return altered_protein_interval(self)

    @property
    def altered_protein_intervals(self) -> tuple[tuple[int, int], ...]:
        """Ordered disjoint zero-based half-open altered spans in the mutant protein.

        Excludes unchanged wild-type residues between distant cis mutations
        (for example, two phased missenses, an upstream missense plus a
        downstream frameshift/indel/splice change, or a fusion with a cis
        partner edit). Empty spans locate pure deletions, truncations, or
        fusion junctions. Returns an empty tuple for unchanged, unresolved,
        or unmappable products.
        """
        from .protein_interval import altered_protein_intervals

        return altered_protein_intervals(self)

    @property
    def uncertainty_axes(self) -> tuple[str, ...]:
        """Sorted axes of unresolved uncertainty for this effect."""
        from ..summary.builder import infer_uncertainty_axes

        return infer_uncertainty_axes(cast("MutationEffect", self))

    def summary(
        self,
        *,
        max_outcomes: int = 3,
        equivalence: EquivalenceUnit = "effect",
    ) -> EffectSummary:
        """Return a structured, multi-resolution :class:`~varcode.EffectSummary`."""
        from ..summary.builder import summarize_effect

        return summarize_effect(
            cast("MutationEffect", self),
            max_outcomes=max_outcomes,
            equivalence=equivalence,
        )

    def format_summary(
        self,
        style: SummaryStyle = "oneline",
        *,
        max_outcomes: int = 3,
        equivalence: EquivalenceUnit = "effect",
    ) -> str:
        """Render a human-readable summary at ``"compact"``, ``"oneline"``, or ``"detailed"`` density."""
        return self.summary(
            max_outcomes=max_outcomes, equivalence=equivalence
        ).format(style)

    def _repr_html_(self) -> str:
        """Jupyter notebook HTML representation of this effect and its alternatives."""
        from ..summary.html import render_effect_html

        return render_effect_html(self.summary())

    @property
    def splice_events(self) -> SpliceEventCollection:
        """Discoverable exon-level splice sites and dual-ranked splice events."""
        from ..splice_events import discover_splice_events

        return discover_splice_events(cast("MutationEffect", self))

    @property
    def phase_summary(self) -> PhaseSummary:
        """Structured summary of resolved, locally unphased, and open distant phase blocks."""
        from ..prediction_refinement import summarize_phase

        return summarize_phase(cast("MutationEffect", self))

    def query_outcomes(
        self,
        *,
        max_outcomes: int = 3,
        max_work: int = 64,
        equivalence: EquivalenceUnit = "effect",
    ) -> OutcomeQueryResult:
        """Request bounded ranked outcomes without exhaustive enumeration of distant blocks."""
        from ..prediction_refinement import query_effect_outcomes

        return query_effect_outcomes(
            cast("MutationEffect", self),
            max_outcomes=max_outcomes,
            max_work=max_work,
            equivalence=equivalence,
        )

    def refine(
        self,
        *,
        phase_resolver: Any = None,
        rna_resolver: Any = None,
        germline: Any = None,
        max_work: int = 64,
    ) -> MutationEffect:
        """Return a fresh, serializable effect refined with phased DNA or RNA evidence."""
        from ..prediction_refinement import refine_effect

        return refine_effect(
            cast("MutationEffect", self),
            phase_resolver=phase_resolver,
            rna_resolver=rna_resolver,
            germline=germline,
            max_work=max_work,
        )


__all__ = ["EffectInspectionMixin"]
