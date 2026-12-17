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

"""Public barrel re-exporting all Varcode effect classes.

Effect classes are organized by domain across:

* :mod:`varcode.effects.base` — base hierarchy, non-coding, and exon-loss effects
* :mod:`varcode.effects.coding_effects` — coding-sequence and amino-acid effects
* :mod:`varcode.effects.structural_effects` — structural and haplotype effects
"""

from .base import (
    Exonic,
    ExonLoss,
    Failure,
    FivePrimeUTR,
    GermlineAlleleOverlap,
    IncompleteTranscript,
    Intergenic,
    Intragenic,
    Intronic,
    MutationEffect,
    NoncodingTranscript,
    ThreePrimeUTR,
    TranscriptMutationEffect,
    Unresolved,
)
from .coding_effects import (
    AlternateStartCodon,
    CodingMutation,
    ComplexSubstitution,
    Deletion,
    FrameShift,
    FrameShiftTruncation,
    Insertion,
    KnownAminoAcidChange,
    NonsilentCodingMutation,
    PrematureStop,
    Silent,
    StartGain,
    StartLoss,
    StopLoss,
    Substitution,
)
from .structural_effects import (
    CrypticExonCandidate,
    GeneFusion,
    HaplotypeEffect,
    Inversion,
    LargeDeletion,
    LargeDuplication,
    StructuralVariantEffect,
    TranslocationToIntergenic,
    TranslocationToUnannotatedContig,
)

__all__ = [
    # base & non-coding
    "MutationEffect",
    "Intergenic",
    "Intragenic",
    "TranscriptMutationEffect",
    "GermlineAlleleOverlap",
    "Failure",
    "Unresolved",
    "NoncodingTranscript",
    "IncompleteTranscript",
    "FivePrimeUTR",
    "ThreePrimeUTR",
    "Intronic",
    "Exonic",
    "ExonLoss",
    # coding
    "CodingMutation",
    "Silent",
    "AlternateStartCodon",
    "NonsilentCodingMutation",
    "StartGain",
    "StartLoss",
    "KnownAminoAcidChange",
    "Substitution",
    "ComplexSubstitution",
    "Insertion",
    "Deletion",
    "PrematureStop",
    "StopLoss",
    "FrameShift",
    "FrameShiftTruncation",
    # structural & haplotype
    "StructuralVariantEffect",
    "LargeDeletion",
    "LargeDuplication",
    "Inversion",
    "GeneFusion",
    "TranslocationToIntergenic",
    "TranslocationToUnannotatedContig",
    "CrypticExonCandidate",
    "HaplotypeEffect",
]
