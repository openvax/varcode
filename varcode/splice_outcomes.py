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

"""Multi-mechanism candidate builders for splice-disrupting variants.

When a variant disrupts a splice signal, :func:`enumerate_splice_outcomes`
attaches one :class:`~varcode.EffectCandidate` per plausible mechanism
(:class:`NormalSplicing`, :class:`ExonSkipping`, :class:`IntronRetention`,
:class:`CrypticDonor`, or :class:`CrypticAcceptor`) directly onto the
:class:`SpliceSite` effect (lazily materialized on first ``.candidates`` read).
"""

import copy

from .effects.effect_classes import (
    CrypticAcceptor,
    CrypticDonor,
    ExonSkipping,
    IntronRetention,
    NormalSplicing,
    SpliceSite,
)
from .splice_exon_builders import (
    build_exon_skipping_candidate,
    build_normal_splicing_candidate,
    mechanism_order_for,
)
from .splice_intron_builders import (
    build_cryptic_splice_candidate,
    build_intron_retention_candidate,
)


def _build_candidate_for(mechanism_cls, splice_effect, genomic_sequence):
    """Dispatch from a mechanism class to its builder."""
    if mechanism_cls is NormalSplicing:
        return build_normal_splicing_candidate(splice_effect)
    if mechanism_cls is ExonSkipping:
        return build_exon_skipping_candidate(splice_effect)
    if mechanism_cls is IntronRetention:
        return build_intron_retention_candidate(
            splice_effect, genomic_sequence=genomic_sequence)
    if mechanism_cls in (CrypticDonor, CrypticAcceptor):
        return build_cryptic_splice_candidate(
            splice_effect, mechanism_cls,
            genomic_sequence=genomic_sequence)
    raise ValueError(
        "Unknown splice mechanism class: %r" % (mechanism_cls,))


def materialize_splice_candidates(signal, mechanism_order, genomic_sequence=None):
    """Build the ordered tuple of splice-mechanism :class:`EffectCandidate` objects."""
    return tuple(
        _build_candidate_for(mech_cls, signal, genomic_sequence)
        for mech_cls in mechanism_order
    )


def enumerate_splice_outcomes(splice_effect, genomic_sequence=None):
    """Attach plausible splice-mechanism candidates onto a :class:`SpliceSite` effect.

    Non-``SpliceSite`` effects pass through unchanged. When ``genomic_sequence``
    is provided, :class:`IntronRetention` and cryptic-splice candidates resolve
    full mutant transcripts using the supplied sequence provider.
    """
    if not isinstance(splice_effect, SpliceSite):
        return splice_effect
    mechanism_order = mechanism_order_for(splice_effect)
    if mechanism_order is None:
        return splice_effect
    if genomic_sequence is None and (
        "_lazy_splice_state" in splice_effect.__dict__
        or "candidates" in splice_effect.__dict__
    ):
        return splice_effect

    # Keep a bare signal copy (without candidates) so SpliceMechanismEffect.splice_signal
    # never creates a reference cycle back to the parent effect.
    signal = copy.copy(splice_effect)
    signal.__dict__.pop("candidates", None)
    signal.__dict__.pop("extra_candidates", None)
    signal.__dict__.pop("_lazy_splice_state", None)

    attached = copy.copy(signal)
    attached.__dict__["_lazy_splice_state"] = (
        signal,
        mechanism_order,
        genomic_sequence,
    )
    return attached


def wrap_splice_effects_in_collection(effect_collection):
    """Apply :func:`enumerate_splice_outcomes` to every splice-related
    effect in an EffectCollection. Non-splice effects pass through.
    """
    new_effects = [enumerate_splice_outcomes(e) for e in effect_collection]
    return effect_collection.clone_with_new_elements(new_effects)
