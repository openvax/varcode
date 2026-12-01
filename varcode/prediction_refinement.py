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

"""Bounded local phase/splice queries and iterative DNA/RNA refinement (#794, Wave 3).

This module moves computational budgets to concrete product queries and allows
predictions to be refined iteratively with phased DNA and RNA observations while
preserving unresolved phase blocks across JSON serialization:

* :func:`partition_local_phase_blocks` separates locally interacting germline
  phase blocks (same codon, splice window, frame/stop/start-altering, or
  structural) from independent distant blocks so 50 irrelevant blocks never
  prevent answering a local query.
* :func:`query_effect_outcomes` (exposed as ``effect.query_outcomes(...)``)
  returns bounded ranked outcomes with an explicit ``search_status``
  (``"exhaustive"``, ``"certified_local"``, ``"best_so_far"``, or ``"capped"``)
  and residual ``open_phase_blocks``.
* :func:`refine_effect` (exposed as ``effect.refine(...)``) applies additional
  :class:`~varcode.PhaseResolver` and :class:`~varcode.RNAEvidenceResolver`
  observations without mutating the original effect, distinguishing unphased
  sample RNA junctions from allele-linked RNA support, preserving co-expressed
  isoforms and conflicts, deduplicating shared molecules, and retaining open
  distant blocks through ``to_json()`` / ``from_json()``.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Any, Literal

from .effect_summary import (
    EffectSummary,
    EquivalenceUnit,
    InvariantSummary,
    OutcomeSummary,
    ReferenceAnchor,
    SearchStatus,
    summarize_effect,
)

if TYPE_CHECKING:
    from .effect_candidates import EffectCandidate
    from .effects.base import MutationEffect
    from .germline_phasing import PhasePartition

PhaseBlock = tuple[tuple[Any, ...], tuple[Any, ...]]


# ---------------------------------------------------------------------------
# Local-relevance phase partitioning
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class LocalPhaseSplit:
    """Partition of germline phase blocks into locally interacting vs distant open blocks."""

    interacting_phase: "PhasePartition"
    interacting_blocks: tuple[PhaseBlock, ...]
    open_blocks: tuple[PhaseBlock, ...]
    all_phase: "PhasePartition"

    @property
    def n_open_blocks(self) -> int:
        return len(self.open_blocks)


@dataclass(frozen=True)
class PhaseSummary:
    """Structured summary of resolved and unresolved germline phase around a variant."""

    cis_variants: tuple[Any, ...] = ()
    trans_variants: tuple[Any, ...] = ()
    unphased_local_variants: tuple[Any, ...] = ()
    open_distant_blocks: tuple[PhaseBlock, ...] = ()
    phase_state: Literal["resolved", "uncertain", "capped"] = "resolved"
    hgvs_phase_notation: str | None = None

    @property
    def n_open_distant_blocks(self) -> int:
        return len(self.open_distant_blocks)

    @property
    def has_unresolved_phase(self) -> bool:
        return bool(self.unphased_local_variants or self.open_distant_blocks)

    def format(self) -> str:
        parts: list[str] = ["phase=%s" % self.phase_state]
        if self.cis_variants:
            parts.append("cis=%d" % len(self.cis_variants))
        if self.trans_variants:
            parts.append("trans=%d" % len(self.trans_variants))
        if self.unphased_local_variants:
            parts.append("local_unphased=%d" % len(self.unphased_local_variants))
        if self.open_distant_blocks:
            parts.append("open_distant_blocks=%d" % len(self.open_distant_blocks))
        if self.hgvs_phase_notation:
            parts.append(self.hgvs_phase_notation)
        return " · ".join(parts)

    def __str__(self) -> str:
        return self.format()

    def to_dict(self) -> dict[str, Any]:
        return {
            "phase_state": self.phase_state,
            "cis_variants": [getattr(v, "short_description", str(v)) for v in self.cis_variants],
            "trans_variants": [getattr(v, "short_description", str(v)) for v in self.trans_variants],
            "unphased_local_variants": [
                getattr(v, "short_description", str(v)) for v in self.unphased_local_variants
            ],
            "n_open_distant_blocks": self.n_open_distant_blocks,
            "hgvs_phase_notation": self.hgvs_phase_notation,
        }


@dataclass(frozen=True)
class OutcomeQueryResult:
    """Result of a bounded outcome query on a :class:`~varcode.MutationEffect`."""

    summary: EffectSummary
    outcomes: tuple[OutcomeSummary, ...]
    reference: ReferenceAnchor | None
    invariant: InvariantSummary | None
    search_status: SearchStatus
    work_explored: int
    max_work: int
    open_phase_blocks: tuple[PhaseBlock, ...]
    residual_effect: "MutationEffect"

    @property
    def n_open_phase_blocks(self) -> int:
        return len(self.open_phase_blocks)

    def format(self, style: Literal["compact", "oneline", "detailed"] = "detailed") -> str:
        return self.summary.format(style)

    def __str__(self) -> str:
        return self.summary.format("detailed")

    def _repr_html_(self) -> str:
        return self.summary._repr_html_()

    def to_dict(self) -> dict[str, Any]:
        return {
            "search_status": self.search_status,
            "work_explored": self.work_explored,
            "max_work": self.max_work,
            "n_open_phase_blocks": self.n_open_phase_blocks,
            "summary": self.summary.to_dict(),
        }


def _cds_bounds(transcript: Any) -> tuple[int, int] | None:
    if not getattr(transcript, "is_protein_coding", False):
        return None
    try:
        cds_start = min(transcript.start_codon_spliced_offsets)
    except (AttributeError, ValueError):
        return None
    try:
        cds_end = max(transcript.stop_codon_spliced_offsets)
    except (AttributeError, ValueError):
        coding_seq = getattr(transcript, "coding_sequence", None)
        if not coding_seq:
            return None
        cds_end = cds_start + len(coding_seq) - 1
    return int(cds_start), int(cds_end)


def _in_splice_window(variant: Any, transcript: Any) -> bool:
    """True when ``variant`` touches an exon-intron splice window on ``transcript``."""
    exons = tuple(getattr(transcript, "exons", ()) or ())
    if not exons or getattr(variant, "is_structural", False):
        return True
    v_start = int(getattr(variant, "trimmed_base1_start", getattr(variant, "start", 0)))
    v_end = int(getattr(variant, "trimmed_base1_end", getattr(variant, "end", v_start)))
    strand = "-" if getattr(transcript, "on_backward_strand", False) else "+"
    last_idx = len(exons) - 1

    for idx, ex in enumerate(exons):
        ex_s = int(ex.start)
        ex_e = int(ex.end)
        # Check donor boundary (all exons except last)
        if idx < last_idx:
            donor_base = ex_e if strand == "+" else ex_s
            if strand == "+":
                if donor_base - 3 <= v_end and v_start <= donor_base + 6:
                    return True
            else:
                if donor_base - 6 <= v_end and v_start <= donor_base + 3:
                    return True
        # Check acceptor boundary (all exons except first)
        if idx > 0:
            acc_base = ex_s if strand == "+" else ex_e
            if strand == "+":
                if acc_base - 3 <= v_end and v_start <= acc_base + 1:
                    return True
            else:
                if acc_base - 1 <= v_end and v_start <= acc_base + 3:
                    return True
    return False


def _snv_creates_stop(variant: Any, transcript: Any, cds_start: int, cds_offset: int) -> bool:
    """Conservative check whether a germline SNV could create a premature stop codon."""
    from .effects.codon_tables import codon_table_for_transcript
    from .nucleotides import reverse_complement

    ref = getattr(variant, "trimmed_ref", "") or ""
    alt = getattr(variant, "trimmed_alt", "") or ""
    if len(ref) != 1 or len(alt) != 1:
        return True
    seq = str(getattr(transcript, "sequence", ""))
    codon_idx = cds_offset // 3
    codon_base = cds_start + codon_idx * 3
    if codon_base < 0 or codon_base + 3 > len(seq):
        return True
    codon = list(seq[codon_base : codon_base + 3].upper())
    alt_tx = reverse_complement(alt).upper() if getattr(transcript, "on_backward_strand", False) else alt.upper()
    codon[cds_offset % 3] = alt_tx
    table = codon_table_for_transcript(transcript)
    return "".join(codon) in table.stop_codons


def _variant_interacts_locally(
    germline_variant: Any,
    somatic_variants: Sequence[Any],
    transcript: Any,
) -> bool:
    """Conservative check whether ``germline_variant`` can alter the local somatic effect.

    Returns ``False`` only when ``germline_variant`` is provably an interior
    in-frame SNV outside splice windows, outside all somatic codons, outside
    start/stop codons, and not creating an upstream premature stop.
    """
    if getattr(germline_variant, "is_structural", False):
        return True
    if any(getattr(sv, "is_structural", False) for sv in somatic_variants):
        return True

    g_ref = getattr(germline_variant, "trimmed_ref", "") or ""
    g_alt = getattr(germline_variant, "trimmed_alt", "") or ""
    # Frame-altering or multi-bp indels stay in the interacting set conservatively.
    if len(g_ref) != 1 or len(g_alt) != 1:
        return True

    if _in_splice_window(germline_variant, transcript):
        return True
    if any(_in_splice_window(sv, transcript) for sv in somatic_variants):
        # If somatic variant itself disrupts splicing, germline variants in the same exon
        # interact with exon-skip/normal protein diffs; distant exons still do not alter local site.
        pass

    bounds = _cds_bounds(transcript)
    if bounds is None:
        return True
    cds_start, cds_end = bounds

    g_pos = int(getattr(germline_variant, "trimmed_base1_start", getattr(germline_variant, "start", 0)))
    try:
        g_spliced = int(transcript.spliced_offset(g_pos))
    except (KeyError, ValueError):
        # Intronic germline outside splice window does not alter coding codon.
        return False

    g_cds = g_spliced - cds_start
    cds_len = cds_end - cds_start + 1
    if g_cds < 0 or g_cds >= cds_len:
        # Pure UTR SNV outside splice window does not change coding codon.
        return False
    # Start codon or stop codon germline edits stay interacting conservatively.
    if g_cds < 3 or g_cds >= cds_len - 3:
        return True

    g_codon = g_cds // 3
    somatic_codons: set[int] = set()
    min_somatic_codon: int | None = None
    for sv in somatic_variants:
        s_start = int(getattr(sv, "trimmed_base1_start", getattr(sv, "start", 0)))
        s_end = int(getattr(sv, "trimmed_base1_end", getattr(sv, "end", s_start)))
        if s_start - 3 <= g_pos <= s_end + 3:
            return True
        for pos in (s_start, s_end):
            try:
                off = int(transcript.spliced_offset(pos)) - cds_start
            except (KeyError, ValueError):
                return True
            if 0 <= off < cds_len:
                c_idx = off // 3
                somatic_codons.add(c_idx)
                if min_somatic_codon is None or c_idx < min_somatic_codon:
                    min_somatic_codon = c_idx

    if g_codon in somatic_codons:
        return True

    # Upstream germline SNV creating a stop codon would mask/truncate the somatic site.
    if min_somatic_codon is not None and g_codon < min_somatic_codon:
        if _snv_creates_stop(germline_variant, transcript, cds_start, g_cds):
            return True

    return False


def partition_local_phase_blocks(
    somatic_variants: Sequence[Any],
    transcript: Any,
    phase: "PhasePartition",
) -> LocalPhaseSplit:
    """Split ``phase.blocks`` into locally interacting blocks vs independent open blocks."""
    from .germline_phasing import PhasePartition

    interacting_blocks: list[PhaseBlock] = []
    open_blocks: list[PhaseBlock] = []

    for block in phase.blocks:
        one, other = block
        members = tuple(one) + tuple(other)
        if any(_variant_interacts_locally(v, somatic_variants, transcript) for v in members):
            interacting_blocks.append((tuple(one), tuple(other)))
        else:
            open_blocks.append((tuple(one), tuple(other)))

    interacting_cis = tuple(
        v for v in phase.cis if _variant_interacts_locally(v, somatic_variants, transcript)
    )
    interacting_trans = tuple(
        v for v in phase.trans if _variant_interacts_locally(v, somatic_variants, transcript)
    )
    interacting_unphased = tuple(
        v for block in interacting_blocks for side in block for v in side
    )
    interacting_germline = tuple(
        v
        for v in phase.germline
        if v in interacting_cis or v in interacting_trans or v in interacting_unphased
    )
    linked_set = set(phase.linked)
    interacting_linked = tuple(b for b in interacting_blocks if b in linked_set)

    interacting_phase = PhasePartition(
        germline=interacting_germline,
        cis=interacting_cis,
        trans=interacting_trans,
        linked=interacting_linked,
        implicit=phase.implicit,
    )
    return LocalPhaseSplit(
        interacting_phase=interacting_phase,
        interacting_blocks=tuple(interacting_blocks),
        open_blocks=tuple(open_blocks),
        all_phase=phase,
    )


# ---------------------------------------------------------------------------
# Phase summary inspection
# ---------------------------------------------------------------------------


def _short_g_label(variant: Any) -> str:
    pos = getattr(variant, "start", None)
    ref = getattr(variant, "ref", None)
    alt = getattr(variant, "alt", None)
    if pos is not None and ref is not None and alt is not None:
        return "g.%s%s>%s" % (pos, ref or "-", alt or "-")
    return getattr(variant, "short_description", str(variant))


def summarize_phase(effect: "MutationEffect") -> PhaseSummary:
    """Build a structured :class:`PhaseSummary` for any :class:`~varcode.MutationEffect`."""
    from .effects.base import Unresolved

    open_blocks: tuple[PhaseBlock, ...] = tuple(getattr(effect, "open_phase_blocks", ()) or ())
    cis_list: list[Any] = []
    trans_list: list[Any] = []
    unphased_local: list[Any] = []

    if isinstance(effect, Unresolved) and getattr(effect, "mechanism", None) == "hypothesis_limit":
        phase_part = (getattr(effect, "details", None) or {}).get("phase")
        if phase_part is not None and effect.reference_transcript is not None:
            somatic_vs = getattr(effect, "variants", None) or (effect.variant,)
            split = partition_local_phase_blocks(
                somatic_vs, effect.reference_transcript, phase_part
            )
            cis_list.extend(split.interacting_phase.cis)
            trans_list.extend(split.interacting_phase.trans)
            unphased_local.extend(split.interacting_phase.unphased)
            if not open_blocks:
                open_blocks = split.open_blocks
            hgvs = None
            if unphased_local:
                hgvs = "%s(;)%s" % (
                    _short_g_label(effect.variant),
                    "(;)".join(_short_g_label(v) for v in unphased_local[:2]),
                )
            return PhaseSummary(
                cis_variants=tuple(cis_list),
                trans_variants=tuple(trans_list),
                unphased_local_variants=tuple(unphased_local),
                open_distant_blocks=open_blocks,
                phase_state="capped" if not unphased_local else "uncertain",
                hgvs_phase_notation=hgvs,
            )

    # Inspect candidates' phase assignments
    states_by_variant: dict[Any, set[str]] = {}
    variant_order: list[Any] = []
    for cand in effect.candidates:
        for pv, st in getattr(cand, "phase", ()) or ():
            if pv not in states_by_variant:
                states_by_variant[pv] = set()
                variant_order.append(pv)
            states_by_variant[pv].add(str(st))

    for pv in variant_order:
        sts = states_by_variant[pv]
        if sts == {"cis"}:
            cis_list.append(pv)
        elif sts == {"trans"}:
            trans_list.append(pv)
        else:
            unphased_local.append(pv)

    hgvs_not: str | None = None
    if unphased_local:
        hgvs_not = "%s(;)%s" % (
            _short_g_label(effect.variant),
            "(;)".join(_short_g_label(v) for v in unphased_local[:2]),
        )
    elif cis_list and not trans_list:
        hgvs_not = "[%s;%s]" % (
            _short_g_label(effect.variant),
            ";".join(_short_g_label(v) for v in cis_list[:2]),
        )
    elif trans_list and not cis_list:
        hgvs_not = "[%s];[%s]" % (
            _short_g_label(effect.variant),
            ";".join(_short_g_label(v) for v in trans_list[:2]),
        )

    state: Literal["resolved", "uncertain", "capped"] = (
        "uncertain" if (unphased_local or open_blocks) else "resolved"
    )
    return PhaseSummary(
        cis_variants=tuple(cis_list),
        trans_variants=tuple(trans_list),
        unphased_local_variants=tuple(unphased_local),
        open_distant_blocks=open_blocks,
        phase_state=state,
        hgvs_phase_notation=hgvs_not,
    )


# ---------------------------------------------------------------------------
# Bounded local outcome queries
# ---------------------------------------------------------------------------


def _realize_bounded_local_effect(
    effect: "MutationEffect",
    *,
    phase_resolver: Any = None,
    max_work: int = 64,
) -> tuple["MutationEffect", SearchStatus, int, tuple[PhaseBlock, ...]]:
    """Resolve a capped ``hypothesis_limit`` effect locally without enumerating distant blocks."""
    from .dna_annotator import finalize_dna_effect
    from .effect_hypotheses import merge_classified_outcomes, order_realized_candidates
    from .effects.base import Unresolved
    from .effects.effect_ordering import classification_priority
    from .germline_phasing import partition_germline_by_phase
    from .transcript_model import (
        predict_transcript_model_effect,
        provider_for_genome,
    )

    if not (
        isinstance(effect, Unresolved)
        and getattr(effect, "mechanism", None) == "hypothesis_limit"
    ):
        open_blocks = tuple(getattr(effect, "open_phase_blocks", ()) or ())
        status: SearchStatus = (
            "certified_local" if open_blocks else getattr(effect, "search_status", "exhaustive")
        )
        return effect, status, max(1, len(effect.candidates)), open_blocks

    transcript = effect.reference_transcript
    phase_part = (getattr(effect, "details", None) or {}).get("phase")
    if transcript is None or phase_part is None:
        return effect, "capped", 0, ()

    somatic_vs = tuple(getattr(effect, "variants", None) or (effect.variant,))
    # Re-partition if a new phase_resolver was supplied
    if phase_resolver is not None:
        phase_part = partition_germline_by_phase(
            effect.variant,
            phase_part.germline,
            phase_resolver=phase_resolver,
            cis_variants=somatic_vs,
        )

    split = partition_local_phase_blocks(somatic_vs, transcript, phase_part)
    local_phase = split.interacting_phase
    open_blocks = split.open_blocks
    local_count = local_phase.hypothesis_count

    if local_count <= max_work:
        # Certified local query: resolve all interacting blocks without enumerating distant ones!
        local_germline = local_phase.germline
        resolved = predict_transcript_model_effect(
            somatic_vs,
            transcript,
            germline_variants=local_germline,
            phase_resolver=phase_resolver,
            max_hypotheses=max(max_work, 16),
            max_phase_hypotheses=max(max_work, 16),
        )
        resolved = finalize_dna_effect(resolved, effect.variant, transcript)
        search_status: SearchStatus = "certified_local" if open_blocks else "exhaustive"
        if open_blocks:
            resolved.open_phase_blocks = open_blocks
        resolved.search_status = search_status
        return resolved, search_status, local_count, open_blocks

    # Even interacting blocks exceed max_work: explore strictly up to max_work hypotheses
    # and report best_so_far without claiming exhaustiveness or certainty!
    blocks = local_phase.blocks
    hyps = []
    for mask in range(min(max_work, 1 << min(len(blocks), 20))):
        cis_vars = list(local_phase.cis)
        for i, (one, other) in enumerate(blocks):
            chosen = one if (mask >> i) & 1 else other
            cis_vars.extend(chosen)
        cis_set = set(cis_vars)
        trans_vars = tuple(v for v in local_phase.germline if v not in cis_set)
        from .germline_phasing import PhaseHypothesis

        hyps.append(
            PhaseHypothesis(
                cis=tuple(cis_vars),
                trans=trans_vars,
                haplotype="A_bounded_%d" % mask,
                phase_state="unknown",
            )
        )

    seq_provider = provider_for_genome(effect.variant.genome, transcript)
    from .transcript_model import predict_transcript_model_effect as _unused  # noqa: F401
    # Evaluate each bounded hypothesis individually so we never blow up or raise HypothesisLimitError
    all_outcomes = []
    for h in hyps:
        sub = predict_transcript_model_effect(
            somatic_vs,
            transcript,
            germline_variants=h.cis,
            homozygous_germline=h.cis,
            sequence_provider=seq_provider,
            max_hypotheses=max(max_work, 16),
        )
        for rc in getattr(sub, "realized_candidates", ()) or ():
            for out in rc.outcomes:
                phase_items = tuple((v, "cis") for v in h.cis) + tuple(
                    (v, "trans") for v in h.trans
                )
                new_hyp = replace(
                    out.hypothesis,
                    phase=phase_items,
                    phase_probability=None,  # truncated search never claims exact probabilities
                    evidence={**dict(out.hypothesis.evidence), "truncated_search": True},
                )
                all_outcomes.append(replace(out, hypothesis=new_hyp))

    if not all_outcomes:
        return effect, "capped", 0, tuple(blocks) + open_blocks

    merged = merge_classified_outcomes(all_outcomes)
    ordered = order_realized_candidates(merged, classification_priority)
    top = ordered[0].effect
    top.candidates = ordered
    top.realized_candidates = ordered
    top.probability = None
    top = finalize_dna_effect(top, effect.variant, transcript)
    residual_open = tuple(blocks) + open_blocks
    top.open_phase_blocks = residual_open
    top.search_status = "best_so_far"
    return top, "best_so_far", len(hyps), residual_open


def query_effect_outcomes(
    effect: "MutationEffect",
    *,
    max_outcomes: int = 3,
    max_work: int = 64,
    equivalence: EquivalenceUnit = "effect",
) -> OutcomeQueryResult:
    """Query bounded ranked outcomes for ``effect`` without exhaustive enumeration of distant blocks.

    Parameters
    ----------
    effect : MutationEffect
        Any Varcode effect, including a capped ``Unresolved(mechanism="hypothesis_limit")``.
    max_outcomes : int, default 3
        Maximum number of distinct ranked outcomes returned.
    max_work : int, default 64
        Maximum number of local phase/splice hypotheses explored when resolving
        a capped effect.
    equivalence : {"effect", "protein", "transcript"}, default "effect"
        Unit of outcome deduplication.

    Returns
    -------
    OutcomeQueryResult
    """
    if isinstance(max_work, bool) or not isinstance(max_work, int) or max_work < 1:
        raise ValueError("max_work must be a positive integer, got %r" % (max_work,))

    resolved, search_status, work_explored, open_blocks = _realize_bounded_local_effect(
        effect, max_work=max_work
    )
    summary = summarize_effect(
        resolved, max_outcomes=max_outcomes, equivalence=equivalence
    )
    if summary.search_status != search_status:
        summary = replace(summary, search_status=search_status)
    return OutcomeQueryResult(
        summary=summary,
        outcomes=summary.outcomes,
        reference=summary.reference,
        invariant=summary.invariant,
        search_status=search_status,
        work_explored=work_explored,
        max_work=max_work,
        open_phase_blocks=open_blocks,
        residual_effect=resolved,
    )


# ---------------------------------------------------------------------------
# Iterative DNA / RNA refinement (with allele-linkage, co-expression, dedup & conflicts)
# ---------------------------------------------------------------------------


def _molecule_key(record: Mapping[str, Any]) -> tuple[Any, ...] | None:
    """Identity key preventing double-counting of shared molecules/reads."""
    sample = record.get("sample_id") or record.get("sample")
    for key in ("molecule_id", "umi", "read_id", "qname"):
        val = record.get(key)
        if val is not None:
            return (sample, key, str(val))
    return None


def _is_allele_linked_record(record: Mapping[str, Any]) -> bool:
    if record.get("allele_linked") is True or record.get("haplotype_linked") is True:
        return True
    if record.get("haplotype") not in (None, "", "unknown"):
        return True
    if record.get("phase_state") in ("phased", "cis", "allele_linked"):
        return True
    return False


def _candidate_junctions(cand: Any) -> set[tuple[str, int, int, str]]:
    mt = getattr(cand.effect, "mutant_transcript", None)
    ev = getattr(cand, "evidence", None) or {}
    mt_ev = (getattr(mt, "evidence", None) or {}) if mt is not None else {}
    out: set[tuple[str, int, int, str]] = set()
    for src in (ev, mt_ev):
        for key in ("novel_junctions", "junctions", "observed_junctions"):
            raw = src.get(key) or ()
            for item in raw:
                if isinstance(item, (tuple, list)) and len(item) == 4:
                    out.add((str(item[0]), int(item[1]), int(item[2]), str(item[3])))
    return out


def _matches_rna_observation(
    dna_cand: "EffectCandidate",
    obs_cand: "EffectCandidate",
) -> bool:
    """True when an RNA observation matches ``dna_cand`` by cDNA, protein, junction, or phase."""
    obs_mt = getattr(obs_cand.effect, "mutant_transcript", None)
    dna_mt = getattr(dna_cand.effect, "mutant_transcript", None)

    # 1. Exact cDNA sequence match
    if (
        obs_mt is not None
        and dna_mt is not None
        and obs_mt.cdna_sequence
        and dna_mt.cdna_sequence
        and obs_mt.cdna_sequence == dna_mt.cdna_sequence
    ):
        return True

    # 2. Observed junction matches candidate's predicted novel junction
    obs_j = _candidate_junctions(obs_cand)
    dna_j = _candidate_junctions(dna_cand)
    if obs_j and dna_j and (obs_j & dna_j):
        return True

    # 3. Exact protein sequence + mechanism match (e.g. allele-linked RNA assembly matching p.S159T in cis)
    obs_prot = obs_cand.effect.mutant_protein_sequence
    dna_prot = dna_cand.effect.mutant_protein_sequence
    obs_mechs = tuple(getattr(obs_cand, "mechanisms", ()) or ())
    dna_mechs = tuple(getattr(dna_cand, "mechanisms", ()) or ())
    if obs_prot is not None and dna_prot is not None and obs_prot == dna_prot:
        if not obs_mechs or not dna_mechs or obs_mechs == dna_mechs:
            return True

    # 4. Matching mechanism + effect description (e.g. preserved normal splicing observed in RNA)
    if obs_mechs and obs_mechs == dna_mechs and obs_mechs == ("normal",):
        if obs_cand.effect.short_description == dna_cand.effect.short_description:
            return True

    return False


def _merge_rna_support(
    existing: Sequence[Mapping[str, Any]],
    incoming: Mapping[str, Any],
) -> tuple[tuple[Mapping[str, Any], ...], bool]:
    """Append ``incoming`` unless it duplicates an existing record or shared molecule."""
    inc_mol = _molecule_key(incoming)
    for rec in existing:
        if rec == incoming:
            return tuple(existing), False
        if inc_mol is not None and _molecule_key(rec) == inc_mol:
            return tuple(existing), False
    return tuple(existing) + (incoming,), True


def _apply_rna_observations(
    effect: "MutationEffect",
    observations: Sequence["EffectCandidate"],
) -> "MutationEffect":
    """Reconcile RNA observations onto ``effect`` preserving co-expression, provenance, and conflicts."""
    from .effect_candidates import EffectCandidate

    # Filter out missing-coverage / zero-read non-evidence entries (missing coverage = unknown!)
    valid_obs: list[EffectCandidate] = []
    for obs in observations:
        ev = getattr(obs, "evidence", None) or {}
        rc = ev.get("read_count")
        mt = getattr(obs.effect, "mutant_transcript", None)
        has_seq = bool(mt and (mt.cdna_sequence or mt.mutant_protein_sequence)) or bool(
            obs.effect.mutant_protein_sequence
        )
        has_j = bool(_candidate_junctions(obs))
        if rc == 0 and not has_seq and not has_j:
            continue
        valid_obs.append(obs)

    if not valid_obs:
        return effect

    current_cands = list(effect.candidates)
    if not current_cands:
        current_cands = [
            EffectCandidate(
                effect=effect,
                source="varcode.dna",
                mechanisms=("normal",),
            )
        ]

    conflicts: list[dict[str, Any]] = list(getattr(effect, "refinement_conflicts", ()) or ())
    updated_cands: list[Any] = list(current_cands)
    changed = False

    for obs in valid_obs:
        obs_mt = getattr(obs.effect, "mutant_transcript", None)
        obs_mt_ev = (getattr(obs_mt, "evidence", None) or {}) if obs_mt is not None else {}
        record: dict[str, Any] = {
            **obs_mt_ev,
            **(getattr(obs, "evidence", None) or {}),
            "source": obs.source,
        }
        matched_indices = [
            i for i, cand in enumerate(updated_cands) if _matches_rna_observation(cand, obs)
        ]

        if matched_indices:
            for idx in matched_indices:
                cand = updated_cands[idx]
                ev_dict = dict(cand.evidence or {})
                existing_support = tuple(ev_dict.get("rna_support") or ())
                merged_support, added = _merge_rna_support(existing_support, record)
                if added:
                    ev_dict["rna_support"] = merged_support
                    updated_cands[idx] = replace(cand, evidence=ev_dict)
                    changed = True

            # Record explicit conflict if allele-linked RNA supports contradictory phase states
            if _is_allele_linked_record(record):
                linked_phases = set()
                for cand in updated_cands:
                    sup = tuple((cand.evidence or {}).get("rna_support") or ())
                    if any(_is_allele_linked_record(r) for r in sup):
                        for pv, st in getattr(cand, "phase", ()) or ():
                            linked_phases.add((str(pv), st))
                # If same germline partner has both cis and trans allele-linked RNA support
                by_partner: dict[str, set[str]] = {}
                for pstr, st in linked_phases:
                    by_partner.setdefault(pstr, set()).add(st)
                for pstr, sts in by_partner.items():
                    if len(sts) > 1:
                        conflict_rec = {
                            "kind": "conflicting_allele_linked_phase",
                            "partner": pstr,
                            "states": tuple(sorted(sts)),
                            "source": obs.source,
                        }
                        if conflict_rec not in conflicts:
                            conflicts.append(conflict_rec)
        else:
            # Unmatched novel RNA product: append without dropping existing DNA candidates
            ev_dict = {**(getattr(obs, "evidence", None) or {}), "rna_observation": record}
            new_cand = replace(obs, evidence=ev_dict)
            if not any(
                (c.evidence or {}).get("rna_observation") == record for c in updated_cands
            ):
                updated_cands.append(new_cand)
                changed = True

    if not changed:
        return effect

    # Rank candidates: allele-linked RNA (0) < unphased RNA (1) < DNA-only (2),
    # preserving relative order within each tier (co-expressed isoforms stay together!).
    def _cand_tier(cand: EffectCandidate) -> int:
        ev = cand.evidence or {}
        records: list[Mapping[str, Any]] = []
        sup = ev.get("rna_support")
        if isinstance(sup, (tuple, list)):
            records.extend(r for r in sup if isinstance(r, Mapping))
        obs_rec = ev.get("rna_observation")
        if isinstance(obs_rec, Mapping):
            records.append(obs_rec)
        if any(_is_allele_linked_record(r) for r in records):
            return 0
        if records:
            return 1
        return 2

    ranked = tuple(
        cand for _, cand in sorted(enumerate(updated_cands), key=lambda p: (_cand_tier(p[1]), p[0]))
    )

    # Create a fresh top effect copy carrying updated candidates & preserved metadata
    top_eff = ranked[0].effect
    # Clone via shallow __dict__ copy on the same class so we never mutate the input effect
    fresh = object.__new__(type(top_eff))
    fresh.__dict__.update(top_eff.__dict__)
    fresh.candidates = ranked
    if hasattr(effect, "open_phase_blocks"):
        setattr(fresh, "open_phase_blocks", tuple(getattr(effect, "open_phase_blocks")))
    if hasattr(effect, "search_status"):
        setattr(fresh, "search_status", getattr(effect, "search_status"))
    if conflicts:
        setattr(fresh, "refinement_conflicts", tuple(conflicts))
    for attr in ("variants", "phase_source", "annotator", "annotator_version"):
        if attr in effect.__dict__ and attr not in fresh.__dict__:
            setattr(fresh, attr, getattr(effect, attr))
    return fresh


def refine_effect(
    effect: "MutationEffect",
    *,
    phase_resolver: Any = None,
    rna_resolver: Any = None,
    germline: Any = None,
    max_work: int = 64,
) -> "MutationEffect":
    """Iteratively refine ``effect`` with additional phase, germline, or RNA evidence.

    Returns a fresh, serializable :class:`~varcode.MutationEffect` without
    mutating ``effect``. Preserves still-open distant phase blocks, co-expressed
    RNA isoforms, conflicts, and sample/source provenance across JSON
    round-trips. Missing coverage leaves unresolved alternatives intact.
    """
    from .effects.base import Unresolved

    current = effect
    transcript = current.reference_transcript

    # 1. If a capped hypothesis_limit effect is being refined, resolve locally first
    if isinstance(current, Unresolved) and getattr(current, "mechanism", None) == "hypothesis_limit":
        current, _, _, _ = _realize_bounded_local_effect(
            current, phase_resolver=phase_resolver, max_work=max_work
        )
    elif (phase_resolver is not None or germline is not None) and transcript is not None:
        # Re-evaluate local phase with newly supplied phase_resolver / germline context
        from .dna_annotator import finalize_dna_effect
        from .transcript_model import predict_transcript_model_effect

        open_blocks = tuple(getattr(current, "open_phase_blocks", ()) or ())
        existing_germline: list[Any] = []
        for cand in current.candidates:
            for pv, _ in getattr(cand, "phase", ()) or ():
                if pv not in existing_germline:
                    existing_germline.append(pv)
        if germline is not None:
            g_vars = (
                germline.variants_in_window(transcript.contig, transcript.start, transcript.end)
                if hasattr(germline, "variants_in_window")
                else tuple(germline)
            )
            for gv in g_vars:
                if gv not in existing_germline:
                    existing_germline.append(gv)

        if existing_germline:
            somatic_vs = tuple(getattr(current, "variants", None) or (current.variant,))
            re_eval = predict_transcript_model_effect(
                somatic_vs,
                transcript,
                germline_variants=tuple(existing_germline),
                phase_resolver=phase_resolver,
                max_hypotheses=max(max_work, 16),
                max_phase_hypotheses=max(max_work, 16),
            )
            re_eval = finalize_dna_effect(re_eval, current.variant, transcript)
            if open_blocks:
                re_eval.open_phase_blocks = open_blocks
                re_eval.search_status = "certified_local"
            current = re_eval

    # 2. Apply RNA evidence (accepts RNAEvidenceResolver protocol OR iterable of EffectCandidate)
    if rna_resolver is not None:
        if hasattr(rna_resolver, "observed_outcomes"):
            observations: Sequence[Any] = (
                tuple(rna_resolver.observed_outcomes(current.variant, transcript))
                if transcript is not None
                else ()
            )
        elif isinstance(rna_resolver, Iterable):
            observations = tuple(rna_resolver)
        else:
            raise TypeError(
                "rna_resolver must implement observed_outcomes(variant, transcript) "
                "or be an iterable of EffectCandidate, got %s"
                % type(rna_resolver).__name__
            )
        current = _apply_rna_observations(current, observations)

    return current


__all__ = [
    "LocalPhaseSplit",
    "OutcomeQueryResult",
    "PhaseSummary",
    "partition_local_phase_blocks",
    "query_effect_outcomes",
    "refine_effect",
    "summarize_phase",
]
