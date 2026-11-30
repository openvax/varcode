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

"""Compatibility re-export facade for :mod:`varcode.summary` (#805)."""

from .effects.inspection import EffectInspectionMixin as EffectSummaryMixin
from .summary import (
    EffectSummary,
    EquivalenceUnit,
    EvidenceSummary,
    EvidenceTier,
    FeatureContext,
    FeatureKind,
    InvariantScope,
    InvariantSummary,
    OutcomeSummary,
    ProteinPreview,
    ReferenceAnchor,
    SearchStatus,
    SequenceSource,
    SummaryStatus,
    SummaryStyle,
    infer_uncertainty_axes,
    is_mutant_allele_linked_record,
    render_compact,
    render_detailed,
    render_effect_collection_html,
    render_effect_html,
    render_oneline,
    summarize_effect,
    summarize_effect_collection,
)

__all__ = [
    "EffectSummary",
    "EffectSummaryMixin",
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
    "infer_uncertainty_axes",
    "is_mutant_allele_linked_record",
    "render_compact",
    "render_detailed",
    "render_effect_collection_html",
    "render_effect_html",
    "render_oneline",
    "summarize_effect",
    "summarize_effect_collection",
]
