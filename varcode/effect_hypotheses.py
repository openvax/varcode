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

"""Composable hypothesis and realized-product data types.

These types deliberately keep three concepts separate:

* a hypothesis records uncertain biological choices;
* a transcript product records what sequence those choices produce;
* a classified outcome compares a mutant product with the patient's own
  baseline product.

Keeping the baseline in the merge identity is load-bearing.  Two phase
hypotheses can produce the same mutant protein while deleting different
patient-specific residues; those are different effects even though the
mutant molecule alone is identical.
"""

import itertools
from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING, Any, Mapping, Optional, Tuple

from .errors import HypothesisLimitError
from .product_coordinates import product_origins

if TYPE_CHECKING:
    from .mutant_transcript import MutantTranscript
    from .effects.effect_classes import MutationEffect


@dataclass(frozen=True, order=True)
class SpliceSiteKey:
    """Stable identity of a splice site in a rearranged layout."""

    side: str
    exon_number: int
    occurrence: int = 1

    def __post_init__(self):
        if self.side not in ("donor", "acceptor"):
            raise ValueError("side must be 'donor' or 'acceptor'")
        if self.exon_number < 1 or self.occurrence < 1:
            raise ValueError("exon_number and occurrence must be positive")


@dataclass(frozen=True)
class SpliceOption:
    """One graph rewrite offered at a disrupted splice site.

    ``ordinal_rank`` expresses preference only.  It is not a probability.
    A calibrated scorer can independently populate ``probability``.
    """

    mechanism: str
    ordinal_rank: int
    skipped_runs: Tuple[Any, ...] = field(default_factory=tuple)
    required_runs: Tuple[Any, ...] = field(default_factory=tuple)
    probability: Optional[float] = None
    evidence: Mapping[str, Any] = field(default_factory=dict)

    def __post_init__(self):
        if self.ordinal_rank < 0:
            raise ValueError("ordinal_rank must be non-negative")
        if self.probability is not None and not 0.0 <= self.probability <= 1.0:
            raise ValueError("probability must be between zero and one")


@dataclass(frozen=True)
class SpliceAxis:
    """Choices attached to one splice-graph site."""

    key: SpliceSiteKey
    anchor_runs: Tuple[Any, ...]
    options: Tuple[SpliceOption, ...]

    def __post_init__(self):
        if not self.anchor_runs:
            raise ValueError("A splice axis requires at least one anchor run")
        if not self.options:
            raise ValueError("A splice axis requires at least one option")


@dataclass(frozen=True)
class SplicePlan:
    """A graph-valid set of splice choices."""

    choices: Tuple[Tuple[SpliceSiteKey, SpliceOption], ...]
    kept_runs: Tuple[Any, ...]

    @property
    def ordinal_key(self):
        """Lexicographic mechanism preference; lower is preferred."""
        return tuple(option.ordinal_rank for _, option in self.choices)

    @property
    def probability(self):
        """Joint probability only when every selected option is calibrated."""
        result = 1.0
        for _, option in self.choices:
            if option.probability is None:
                return None
            result *= option.probability
        return result


def enumerate_splice_plans(axes, run_keys, max_plans=64):
    """Enumerate graph-valid plans without multiplying dead splice sites.

    A Cartesian product treats every initially disrupted site as independent.
    That produces impossible combinations when one choice skips the exon that
    another choice needs.  Here every axis also has an implicit inactive
    choice.  It may be inactive only when another selected rewrite removes
    all of its anchor runs.  Conversely, a selected option is rejected when
    another rewrite removes one of its required runs.
    """
    axes = tuple(sorted(axes, key=lambda axis: axis.key))
    run_keys = tuple(run_keys)
    if not axes:
        return (SplicePlan((), run_keys),)
    plans = []
    # Put real choices before the inactive sentinel so enumeration order
    # follows each axis's declared biological preference.
    selections = [(axis.options + (None,)) for axis in axes]
    for combination in itertools.product(*selections):
        skipped_by = {}
        for axis, option in zip(axes, combination):
            if option is None:
                continue
            for run in option.skipped_runs:
                skipped_by.setdefault(run, set()).add(axis.key)
        kept = tuple(run for run in run_keys if run not in skipped_by)
        kept_set = set(kept)
        valid = True
        choices = []
        for axis, option in zip(axes, combination):
            removed_by_other = any(
                any(owner != axis.key for owner in skipped_by.get(run, ()))
                for run in axis.anchor_runs)
            if option is None:
                if not all(run not in kept_set for run in axis.anchor_runs):
                    valid = False
                    break
                continue
            if removed_by_other:
                valid = False
                break
            if any(run not in kept_set for run in option.required_runs):
                valid = False
                break
            choices.append((axis.key, option))
        if not valid:
            continue
        plans.append(SplicePlan(tuple(choices), kept))
        if len(plans) > max_plans:
            raise HypothesisLimitError(max_plans)
    return tuple(plans)


@dataclass(frozen=True)
class EffectHypothesis:
    """One assignment of phase, splicing and structural resolution."""

    phase: Tuple[Tuple[Any, str], ...] = field(default_factory=tuple)
    splice_plan: Optional[SplicePlan] = None
    phase_probability: Optional[float] = 1.0
    evidence: Mapping[str, Any] = field(default_factory=dict)
    enumeration_index: int = 0
    baseline_splice_plan: Optional[SplicePlan] = None


@dataclass(frozen=True)
class RealizedTranscriptProduct:
    """A materialized mRNA/protein plus its non-reference junctions."""

    transcript: Optional[Any]
    cdna_sequence: Optional[str]
    protein_sequence: Optional[str]
    junction_signature: Tuple[Tuple[Any, ...], ...] = field(
        default_factory=tuple)
    start_codon_present: Optional[bool] = None
    evidence: Mapping[str, Any] = field(default_factory=dict)

    @property
    def base_origins(self) -> tuple[tuple[str, int, str] | None, ...] | None:
        """Oriented genomic bases in cDNA order, or None without a mapping.

        Each mapped entry gives the contig, one-based position and strand.
        An unmapped entry is None. Only offsets in the product's
        inserted_base_offsets evidence identify known insertions.
        """
        return product_origins(self)

    def translate_from(self, start: int, *, start_codon: str | None = None) -> "RealizedTranscriptProduct":
        """Translate one proposed start without choosing among competing sites.

        Parameters
        ----------
        start : int
            Zero-based offset of the first base on this product's spliced cDNA.
        start_codon : str, optional
            Explicit DNA triplet for a proposed nonstandard initiator. By
            default require a start recognized by the transcript's genetic code.

        Returns
        -------
        RealizedTranscriptProduct
            A conditional translation sharing the original cDNA, junctions
            and ancestry. Evidence gives zero-based start and stop offsets.
            A missing stop gives None and a partial protein.

        Raises
        ------
        ValueError
            Missing cDNA or transcript, invalid start, ambiguous coding
            sequence, unsupported genetic code or recoding requirement.
        """
        from orfdata import genetic_code, read_orf_path
        from .effects.codon_tables import codon_table_for_transcript
        from .protein_completeness import ProteinCompleteness

        sequence = self.cdna_sequence
        if self.transcript is None or not sequence:
            raise ValueError("Translation requires a transcript and spliced cDNA")
        if type(start) is not int or not 0 <= start <= len(sequence) - 3:
            raise ValueError("Expected a complete start triplet inside the cDNA")
        if "U" in (getattr(self.transcript, "protein_sequence", None) or ""):
            raise ValueError("Selenocysteine requires an explicit recoding model")
        table = codon_table_for_transcript(self.transcript)
        codon = sequence[start:start + 3].upper()
        if codon not in table.forward_table:
            raise ValueError("A stop or ambiguous triplet cannot be a proposed start")
        _, protein, stopped, _ = read_orf_path(
            sequence, start, code=genetic_code(table.ncbi_id), start_codon=start_codon)
        completeness = ProteinCompleteness.START_TO_STOP if stopped else ProteinCompleteness.PARTIAL_END
        evidence = dict(self.evidence)
        evidence.pop("cds_start", None)
        evidence.pop("cds_end", None)
        return replace(self, protein_sequence=protein, start_codon_present=True, evidence={
            **evidence,
            "conditional_translation": True,
            "translation_table": table.ncbi_id,
            "start_codon": codon,
            "start_codon_offset": start,
            "stop_codon_offset": start + 3 * len(protein) if stopped else None,
            "protein_completeness": completeness.value,
        })

    def to_mutant_transcript(self) -> "MutantTranscript":
        """Expose this product through the standard transcript-sequence API.

        Keep the mapped CDS and origin evidence with the sequence. An absent
        annotated start does not establish an alternative translated protein.
        """
        from .mutant_transcript import MutantTranscript
        mutant_protein = (
            None if self.start_codon_present is False else self.protein_sequence)
        evidence = dict(self.evidence)
        source = evidence.get("source_path")
        if isinstance(source, MutantTranscript) and source.reference_segments and "base_origins" in evidence:
            # The edited sequence has its own map. Keep the ordered partner
            # slices when presenting it for a subsequent comparison.
            return MutantTranscript(
                reference_transcript=self.transcript, reference_segments=source.reference_segments,
                cdna_sequence=self.cdna_sequence, mutant_protein_sequence=mutant_protein,
                annotator_name="transcript_model", evidence=evidence)
        if self.cdna_sequence is not None:
            return MutantTranscript.from_sequence(
                self.cdna_sequence,
                reference_transcript=self.transcript,
                mutant_protein_sequence=mutant_protein,
                annotator_name="transcript_model",
                evidence=evidence)
        return MutantTranscript(
            reference_segments=(),
            reference_transcript=self.transcript,
            mutant_protein_sequence=mutant_protein,
            annotator_name="transcript_model",
            evidence=evidence)

    def local_protein(self, offset, flank=30):
        """Protein window around a change, or the full product if unknown."""
        if self.protein_sequence is None:
            return None
        if offset is None:
            return self.protein_sequence
        start = max(0, offset - flank)
        end = min(len(self.protein_sequence), offset + flank + 1)
        return self.protein_sequence[start:end]

    def local_cdna(self, offset, flank=90):
        """cDNA window for products with no translated difference."""
        if self.cdna_sequence is None:
            return None
        if offset is None:
            return self.cdna_sequence
        start = max(0, offset - flank)
        end = min(len(self.cdna_sequence), offset + flank + 1)
        return self.cdna_sequence[start:end]


def _effect_identity(effect):
    """Stable semantic fields used in candidate merge identity."""
    return (
        type(effect).__name__,
        getattr(effect, "aa_mutation_start_offset", None),
        getattr(effect, "aa_ref", None),
        getattr(effect, "aa_alt", None),
        getattr(effect, "splice_signal", None),
        getattr(effect, "mechanism", None),
        getattr(getattr(effect, "partner_transcript", None), "id", None),
    )


def _phase_identity(phase):
    """Hashable phase provenance even for duck-typed test variants."""
    return tuple((
        (
            getattr(variant, "contig", None),
            getattr(variant, "start", getattr(
                variant, "trimmed_base1_start", None)),
            getattr(variant, "ref", getattr(variant, "trimmed_ref", None)),
            getattr(variant, "alt", getattr(variant, "trimmed_alt", None)),
        ),
        state,
    ) for variant, state in phase)


@dataclass(frozen=True)
class ClassifiedOutcome:
    """An effect classified between a baseline and mutant product."""

    hypothesis: EffectHypothesis
    effect: "MutationEffect"
    baseline: RealizedTranscriptProduct
    mutant: RealizedTranscriptProduct
    change_aa_offset: Optional[int] = None
    change_cdna_offset: Optional[int] = None

    def merge_key(self, protein_flank=30, cdna_flank=90):
        """Full comparison identity, including distant sequence differences.

        Flank arguments remain accepted for compatibility; local equivalence
        cannot establish that two full transcripts are interchangeable.
        """
        key = (
            _effect_identity(self.effect),
            self.baseline.protein_sequence,
            self.mutant.protein_sequence,
            self.baseline.cdna_sequence,
            self.mutant.cdna_sequence,
            self.baseline.junction_signature,
            self.mutant.junction_signature,
        )
        if type(self.effect).__name__ == "Unresolved":
            # Unknown products cannot prove equivalence across phase.
            key += (_phase_identity(self.hypothesis.phase),)
        obs = self.hypothesis.evidence.get("rna_observation")
        if isinstance(obs, Mapping):
            key += (
                obs.get("source"),
                obs.get("transcript_model_id"),
                obs.get("backsplice"),
            )
        return key


def merge_classified_outcomes(outcomes, protein_flank=30, cdna_flank=90):
    """Merge only outcomes with identical baseline→mutant comparisons."""
    from .effect_candidates import EffectCandidate

    groups = {}
    order = []
    for outcome in outcomes:
        key = outcome.merge_key(protein_flank, cdna_flank)
        if key not in groups:
            groups[key] = []
            order.append(key)
        groups[key].append(outcome)

    candidates = []
    for key in order:
        group = tuple(groups[key])
        plans = [outcome.hypothesis.splice_plan for outcome in group]
        ordinal_keys = [
            (plan.ordinal_key if plan is not None else ()) + (
                outcome.hypothesis.baseline_splice_plan.ordinal_key
                if outcome.hypothesis.baseline_splice_plan is not None else ())
            for outcome, plan in zip(group, plans)]
        probabilities = []
        for outcome, plan in zip(group, plans):
            splice_probability = (
                plan.probability if plan is not None else 1.0)
            baseline_plan = outcome.hypothesis.baseline_splice_plan
            if baseline_plan is not None:
                shared = outcome.hypothesis.evidence.get("shared_splice_sites", ())
                active_mutant = dict(plan.choices) if plan is not None else {}
                for site_key, option in baseline_plan.choices:
                    if site_key in shared and site_key in active_mutant:
                        continue
                    if splice_probability is None or option.probability is None:
                        splice_probability = None
                    else:
                        splice_probability *= option.probability
            phase_probability = outcome.hypothesis.phase_probability
            probabilities.append(
                splice_probability * phase_probability
                if splice_probability is not None
                and phase_probability is not None
                else None)
        probability = (
            sum(value for value in probabilities if value is not None)
            if all(value is not None for value in probabilities) else None)
        # Several splice plans can describe the same phase assignment. Count
        # its mass once, rather than inflating it for each baseline choice.
        phase_probabilities = list(dict(
            (_phase_identity(outcome.hypothesis.phase),
             outcome.hypothesis.phase_probability) for outcome in group).values())
        phase_mass = (
            sum(value for value in phase_probabilities if value is not None)
            if all(value is not None for value in phase_probabilities)
            else None)
        candidates.append(EffectCandidate(
            effect=group[0].effect,
            source="varcode.transcript_model",
            outcomes=group,
            ordinal_key=min(ordinal_keys),
            probability=probability,
            phase_mass=phase_mass,
            first_enumeration_index=min(
                outcome.hypothesis.enumeration_index for outcome in group)))
    return tuple(candidates)


def order_realized_candidates(candidates, effect_priority_fn):
    """Order candidates without pretending ordinal rules are probabilities."""
    from .rna_evidence import is_mutant_allele_linked_record

    candidates = tuple(candidates)
    predicted = tuple(candidate for candidate in candidates if not all(
        outcome.hypothesis.evidence.get("rna_observation")
        for outcome in candidate.outcomes))
    all_calibrated = bool(predicted) and all(
        candidate.probability is not None for candidate in predicted)

    def key(candidate):
        support_records = [
            rec
            for outcome in candidate.outcomes
            for rec in (outcome.mutant.evidence.get("rna_support") or ())
        ]
        if any(is_mutant_allele_linked_record(r) for r in support_records):
            tier = 0
        elif support_records:
            tier = 1
        elif all(outcome.hypothesis.evidence.get("rna_observation")
                 for outcome in candidate.outcomes):
            tier = 3
        else:
            tier = 2
        observed_only = tier == 3
        probability_key = (
            -candidate.probability if all_calibrated and not observed_only else 0.0)
        return (
            tier,
            probability_key,
            candidate.ordinal_key or (),
            -effect_priority_fn(candidate.effect),
            candidate.n_cis,
            candidate.first_enumeration_index or 0,
        )

    return tuple(sorted(candidates, key=key))
