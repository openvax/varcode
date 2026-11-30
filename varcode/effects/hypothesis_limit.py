"""Construction and legacy type checks for hypothesis-limited effects."""

from __future__ import annotations

from typing import TYPE_CHECKING

from .base import Unresolved, hypothesis_limit_reason

if TYPE_CHECKING:
    from ..germline_phasing import PhasePartition


def unresolved_hypothesis_limit(
    variant,
    transcript,
    max_hypotheses: int,
    phase: PhasePartition,
    reference_effect=None,
) -> Unresolved:
    """Build an ``Unresolved`` effect when outcomes exceed ``max_hypotheses``."""
    return Unresolved(
        variant,
        transcript,
        mechanism="hypothesis_limit",
        reason=hypothesis_limit_reason(max_hypotheses, phase),
        reference_effect=reference_effect,
        details={"max_hypotheses": max_hypotheses, "phase": phase},
    )


class _HypothesisLimitType(type):
    def __instancecheck__(cls, effect: object) -> bool:
        return isinstance(effect, Unresolved) and effect.mechanism == "hypothesis_limit"

    __call__ = staticmethod(unresolved_hypothesis_limit)


class HypothesisLimit(Unresolved, metaclass=_HypothesisLimitType):
    """Historical constructor and type check for capped Unresolved effects."""

    @classmethod
    def from_dict(cls, state_dict):
        return Unresolved.from_dict(state_dict)
