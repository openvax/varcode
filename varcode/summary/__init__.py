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

"""Modular multi-resolution variant effect summaries, text renderers, and HTML renderers."""

from .builder import (
    infer_uncertainty_axes,
    is_mutant_allele_linked_record,
    summarize_effect,
)
from .html import render_effect_collection_html, render_effect_html
from .models import (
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
)
from .text import (
    render_compact,
    render_detailed,
    render_oneline,
    summarize_effect_collection,
)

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
