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


"""Germline phase partitioning, hypothesis enumeration, and baseline classification."""

from __future__ import annotations

from dataclasses import dataclass
import logging
from typing import Optional, Tuple

from serializable import DataclassSerializable

from .effects.hypothesis_limit import unresolved_hypothesis_limit as unresolved_hypothesis_limit
from .effects.transcript_helpers import has_complete_coding_sequence
from .errors import HypothesisLimitError
from .germline import (
    Completeness,
    DEFAULT_MAX_PHASE_HYPOTHESES,
    GermlineContext,
    _contig_key,
    check_max_hypotheses,
    default_germline_window,
    detect_germline_overlap,
)
from .phasing import query_in_cis

logger = logging.getLogger(__name__)


def _point_edit_span(variant):
    """Return ``(contig_key, start, end)`` for a point variant, or ``None`` for structural edits."""
    if getattr(variant, "is_structural", False):
        return None
    start = getattr(variant, "trimmed_base1_start", None)
    if start is None:
        return None
    ref = getattr(variant, "trimmed_ref", "")
    end = variant.trimmed_base1_end if ref else start
    contig_key = _contig_key(
        variant.contig,
        reference_name=getattr(variant, "reference_name", None),
        chrm_is_rcrs=bool(getattr(variant, "chrm_is_rcrs", False)),
    )
    return contig_key, start, end


def _spans_overlap(first_span, second_span) -> bool:
    if first_span is None or second_span is None:
        return False
    return (
        first_span[0] == second_span[0]
        and first_span[1] <= second_span[2]
        and second_span[1] <= first_span[2]
    )


def _variants_conflict_in_cis(first, second) -> bool:
    """Return whether two distinct point variants overlap in reference coordinates and cannot co-occur in cis."""
    if first == second:
        return False
    return _spans_overlap(_point_edit_span(first), _point_edit_span(second))


def _conflict_adjacency(variants):
    """Return conflict adjacency sets (by index) among ``variants``."""
    spans = [_point_edit_span(v) for v in variants]
    adj = [set() for _ in range(len(variants))]
    for i in range(len(variants)):
        span_i = spans[i]
        if span_i is None:
            continue
        for j in range(i + 1, len(variants)):
            if variants[i] != variants[j] and _spans_overlap(span_i, spans[j]):
                adj[i].add(j)
                adj[j].add(i)
    return adj


def _has_cis_conflict(variants) -> bool:
    """Return whether any two distinct variants in ``variants`` conflict in cis."""
    return any(_conflict_adjacency(variants))


def _is_bipartite_component(component, adj) -> bool:
    """Return whether the induced subgraph on ``component`` is 2-colorable."""
    colors = {}
    for start in component:
        if start in colors:
            continue
        colors[start] = 0
        queue = [start]
        while queue:
            node = queue.pop()
            next_color = 1 - colors[node]
            for neighbor in adj[node]:
                if neighbor not in colors:
                    colors[neighbor] = next_color
                    queue.append(neighbor)
                elif colors[neighbor] != next_color:
                    return False
    return True


@dataclass(frozen=True)
class PhaseHypothesis:
    """One way the somatic variant might be phased relative to the
    germline variants in its window.

    ``cis`` are germline variants on the same haplotype as the
    somatic; ``trans`` are on the other haplotype. The somatic's
    effect at this locus is determined entirely by the cis set —
    edits in trans live on the haplotype the somatic *didn't* hit and
    don't change the codon the somatic edits.

    ``haplotype`` is a stable opaque label (``"A"``, ``"B"``, etc.)
    that callers use to align outcomes across axes — e.g. an RNA
    resolver returning ``evidence={"haplotype": "B"}`` aligns with the
    hypothesis whose ``haplotype == "B"``.

    ``phase_state`` mirrors the table in #268: ``"phased"``,
    ``"implicit"`` (hemizygous), or ``"unknown"`` (enumerated).
    """
    cis: Tuple = ()
    trans: Tuple = ()
    haplotype: str = "unknown"
    phase_state: str = "unknown"




@dataclass(frozen=True)
class PhasePartition(DataclassSerializable):
    """Germline variants near a somatic variant, split by what is known
    about their phase relative to it.

    ``germline`` holds every nearby germline variant in input order;
    ``cis`` and ``trans`` are those whose phase relative to the somatic
    variant is known, and :attr:`unphased` is the rest. ``linked`` lists
    groups of unphased variants whose phase relative to each other is
    known, as ``(one_haplotype, other_haplotype)`` pairs with the group's
    first variant on ``one_haplotype``; each group changes sides as a unit. ``implicit`` is true on hemizygous contigs
    (chrM, chrY), where every germline variant is cis without evidence.
    Build one with :func:`partition_germline_by_phase`.
    """
    germline: Tuple = ()
    cis: Tuple = ()
    trans: Tuple = ()
    linked: Tuple = ()
    implicit: bool = False

    @property
    def unphased(self) -> Tuple:
        return tuple(
            v for v in self.germline if v not in self.cis and v not in self.trans)

    @property
    def blocks(self) -> Tuple:
        """Units of unknown phase as ``(one_haplotype, other_haplotype)``
        pairs: each ``linked`` group, then each other unphased variant."""
        grouped = tuple(v for block in self.linked for side in block for v in side)
        return self.linked + tuple(
            ((v,), ()) for v in self.unphased if v not in grouped)

    def _valid_block_sides(self, blocks):
        """Return per-block allowed choices ``((0, other), (1, one))`` avoiding cis conflicts."""
        fixed_spans = [_point_edit_span(v) for v in self.cis]
        result = []
        for one, other in blocks:
            sides = []
            for bit, side in ((0, other), (1, one)):
                side_spans = [_point_edit_span(v) for v in side]
                conflict = False
                for i in range(len(side)):
                    if side_spans[i] is None:
                        continue
                    for j in range(i + 1, len(side)):
                        if side[i] != side[j] and _spans_overlap(side_spans[i], side_spans[j]):
                            conflict = True
                            break
                    if conflict:
                        break
                    for fixed_v, fixed_span in zip(self.cis, fixed_spans):
                        if side[i] != fixed_v and _spans_overlap(side_spans[i], fixed_span):
                            conflict = True
                            break
                    if conflict:
                        break
                if not conflict:
                    sides.append((bit, side, side_spans))
            result.append(tuple(sides))
        return result

    @property
    def hypothesis_count(self) -> int:
        """Number of physically valid phase hypotheses across :attr:`blocks`."""
        blocks = self.blocks
        if not blocks or not _has_cis_conflict(self.germline):
            return 2 ** len(blocks)
        if _has_cis_conflict(self.cis):
            return 0
        valid_sides = self._valid_block_sides(blocks)
        if any(not sides for sides in valid_sides):
            return 0
        # Build conflict graph over blocks and multiply counts across connected components.
        block_items = [
            [(v, _point_edit_span(v)) for _, side, _ in sides for v in side]
            for sides in valid_sides
        ]
        block_adj = [set() for _ in range(len(blocks))]
        for i in range(len(blocks)):
            for j in range(i + 1, len(blocks)):
                if any(
                    v1 != v2 and _spans_overlap(s1, s2)
                    for v1, s1 in block_items[i]
                    for v2, s2 in block_items[j]
                ):
                    block_adj[i].add(j)
                    block_adj[j].add(i)
        visited = set()
        total = 1
        for start in range(len(blocks)):
            if start in visited:
                continue
            comp = []
            stack = [start]
            visited.add(start)
            while stack:
                node = stack.pop()
                comp.append(node)
                for neighbor in block_adj[node]:
                    if neighbor not in visited:
                        visited.add(neighbor)
                        stack.append(neighbor)
            if len(comp) == 1:
                total *= len(valid_sides[comp[0]])
                continue
            comp.sort()
            chosen: list[tuple] = []

            def count_component(pos: int) -> int:
                if pos == len(comp):
                    return 1
                sub = 0
                for _, side, side_spans in valid_sides[comp[pos]]:
                    if any(
                        v1 != v2 and _spans_overlap(s1, s2)
                        for v1, s1 in zip(side, side_spans)
                        for v2, s2 in chosen
                    ):
                        continue
                    prev_len = len(chosen)
                    chosen.extend(zip(side, side_spans))
                    sub += count_component(pos + 1)
                    del chosen[prev_len:]
                return sub

            total *= count_component(0)
            if total == 0:
                return 0
        return total

    def hypotheses(
            self, max_hypotheses: int = DEFAULT_MAX_PHASE_HYPOTHESES,
    ) -> Tuple[PhaseHypothesis, ...]:
        """Enumerate phase hypotheses, keeping known phase fixed in each.

        Known phase gives one hypothesis (``phase_state`` ``"phased"``,
        or ``"implicit"`` on hemizygous contigs). Otherwise there is one
        ``"unknown"`` hypothesis per physically valid assignment of
        :attr:`blocks` (overlapping/multi-allelic germline variants are never
        placed together in ``cis``). Haplotype labels depend only on the cis
        set: ``"A"`` when every germline variant is cis, ``"B"`` when none is,
        otherwise ``"A_mixed_<mask>"`` over :attr:`germline`.

        Raises
        ------
        HypothesisLimitError
            When :attr:`hypothesis_count` exceeds ``max_hypotheses``.
        """
        max_hypotheses = check_max_hypotheses(max_hypotheses)
        blocks = self.blocks
        if not blocks:
            return (self._hypothesis(
                self.cis, "implicit" if self.implicit else "phased"),)
        if not _has_cis_conflict(self.germline):
            if self.hypothesis_count > max_hypotheses:
                raise HypothesisLimitError(max_hypotheses)
            return tuple(
                self._hypothesis(self.cis + tuple(
                    v for i, (one, other) in enumerate(blocks)
                    for v in (one if mask >> i & 1 else other)), "unknown")
                for mask in range(self.hypothesis_count))

        valid_sides = self._valid_block_sides(blocks)
        results: list[PhaseHypothesis] = []
        chosen_items: list[tuple] = []

        def backtrack(idx: int) -> None:
            if idx < 0:
                if len(results) >= max_hypotheses:
                    raise HypothesisLimitError(max_hypotheses)
                cis = self.cis + tuple(v for v, _ in chosen_items)
                results.append(self._hypothesis(cis, "unknown"))
                return
            for _, side, side_spans in valid_sides[idx]:
                if any(
                    v1 != v2 and _spans_overlap(s1, s2)
                    for v1, s1 in zip(side, side_spans)
                    for v2, s2 in chosen_items
                ):
                    continue
                prev_len = len(chosen_items)
                chosen_items.extend(zip(side, side_spans))
                backtrack(idx - 1)
                del chosen_items[prev_len:]

        if not _has_cis_conflict(self.cis):
            backtrack(len(blocks) - 1)
        return tuple(results)

    def _hypothesis(self, cis, phase_state):
        in_cis = [v in cis for v in self.germline]
        if all(in_cis):
            haplotype = "A"
        elif not any(in_cis):
            haplotype = "B"
        else:
            haplotype = "A_mixed_%d" % sum(
                1 << i for i, c in enumerate(in_cis) if c)
        return PhaseHypothesis(
            cis=tuple(v for v, c in zip(self.germline, in_cis) if c),
            trans=tuple(v for v, c in zip(self.germline, in_cis) if not c),
            haplotype=haplotype,
            phase_state=phase_state)


def partition_germline_by_phase(
        somatic_variant, germline_variants, phase_resolver=None,
        homozygous=(), cis_variants=()) -> PhasePartition:
    """Split ``germline_variants`` by their phase relative to ``somatic_variant``.

    Variants in ``homozygous`` sit on both haplotypes and are always cis,
    as is every germline variant on a hemizygous contig (chrM, chrY; chrX
    is treated as diploid, since Varcode has no sex information). The
    rest are placed by :func:`~varcode.phasing.query_in_cis` answers
    between every pair of variants, so phase can follow through another
    germline variant. Variants whose phase is known only relative to each
    other become ``linked`` groups. An answer that contradicts earlier
    ones is ignored with a warning.

    ``cis_variants`` supplies additional variants known to be in cis with
    the somatic variant. They anchor the phase graph before resolver answers,
    so germline phase can follow through any member of that group.
    Homozygous alleles do not link the two haplotypes through this graph.
    """
    germline = tuple(germline_variants)
    homozygous = tuple(homozygous)
    germline_adj = _conflict_adjacency(germline)
    is_hemizygous = str(somatic_variant.contig).lstrip("chr").upper() in ("M", "MT", "Y")
    if is_hemizygous and not any(germline_adj):
        return PhasePartition(germline=germline, cis=germline, implicit=True)
    if is_hemizygous:
        fixed_cis = tuple(
            g for idx, g in enumerate(germline) if not germline_adj[idx]
        )
    else:
        conflicting_hom = [
            g for idx, g in enumerate(germline)
            if g in homozygous and germline_adj[idx]
        ]
        if conflicting_hom:
            logger.warning(
                "Conflicting overlapping germline variants marked homozygous "
                "(%s); treating them as mutually exclusive alternatives",
                conflicting_hom,
            )
        fixed_cis = tuple(
            g for idx, g in enumerate(germline)
            if g in homozygous and not germline_adj[idx]
        )
    rest = [g for g in germline if g not in fixed_cis]
    # Union-find over the somatic variant (node 0), ``rest``, and any
    # additional cis-group members. Parity is 0 for the same haplotype
    # as the parent node and 1 for the other one.
    nodes = [somatic_variant] + rest
    rest_count = len(rest)
    rest_adj = _conflict_adjacency(rest)
    cis_variants = tuple(cis_variants)
    for variant in cis_variants:
        if not detect_germline_overlap(variant, nodes + list(fixed_cis)):
            nodes.append(variant)
    parent = list(range(len(nodes)))
    parity = [0] * len(nodes)

    def find(i):
        if parent[i] != i:
            root, root_parity = find(parent[i])
            parent[i], parity[i] = root, parity[i] ^ root_parity
        return parent[i], parity[i]

    def can_merge(root_a, root_b, flip) -> bool:
        if not any(rest_adj):
            return True
        resolved = [find(idx + 1) for idx in range(rest_count)]
        for u in range(rest_count):
            if not rest_adj[u]:
                continue
            r_u, p_u = resolved[u]
            if r_u != root_a:
                continue
            for v in rest_adj[u]:
                r_v, p_v = resolved[v]
                if r_v == root_b and (p_u ^ flip) == p_v:
                    return False
        return True

    for i, variant in enumerate(nodes):
        if i == 0:
            continue
        if detect_germline_overlap(variant, cis_variants):
            root_i, par_i = find(i)
            root_0, par_0 = find(0)
            flip = par_i ^ par_0
            if root_i != root_0 and can_merge(root_i, root_0, flip):
                parent[root_i] = root_0
                parity[root_i] = flip

    # Physically overlapping / multi-allelic germline alleles cannot sit on
    # the same haplotype. For any 2-colorable (bipartite) overlap component
    # (including every diploid split multi-allelic pair), link overlapping
    # alleles in trans so they form one linked alternative block. Non-bipartite
    # components (3+ mutually overlapping alleles) remain unlinked and are
    # filtered for conflict-free cis sets in PhasePartition.hypotheses().
    visited_conflict = set()
    for start_idx in range(rest_count):
        if start_idx in visited_conflict or not rest_adj[start_idx]:
            continue
        component = []
        stack = [start_idx]
        visited_conflict.add(start_idx)
        while stack:
            cur = stack.pop()
            component.append(cur)
            for nb in rest_adj[cur]:
                if nb not in visited_conflict:
                    visited_conflict.add(nb)
                    stack.append(nb)
        if _is_bipartite_component(component, rest_adj):
            for u in sorted(component):
                for v in sorted(rest_adj[u]):
                    if u < v:
                        (root_u, par_u), (root_v, par_v) = find(u + 1), find(v + 1)
                        flip = par_u ^ par_v ^ 1
                        if root_u != root_v and can_merge(root_u, root_v, flip):
                            parent[root_u] = root_v
                            parity[root_u] = flip

    for i in range(len(nodes)):
        for j in range(i + 1, len(nodes)):
            answer = query_in_cis(phase_resolver, nodes[i], nodes[j])
            if answer is None:
                continue
            (root_i, parity_i), (root_j, parity_j) = find(i), find(j)
            relation = 0 if answer else 1
            if root_i != root_j:
                flip = parity_i ^ parity_j ^ relation
                if not can_merge(root_i, root_j, flip):
                    logger.warning(
                        "Ignoring phase answer for %s and %s that contradicts "
                        "physical mutual exclusion of overlapping alleles",
                        nodes[i], nodes[j])
                    continue
                parent[root_i] = root_j
                parity[root_i] = flip
            elif parity_i ^ parity_j != relation:
                logger.warning(
                    "Ignoring phase answer for %s and %s that contradicts "
                    "earlier answers", nodes[i], nodes[j])
    somatic_root, somatic_parity = find(0)
    cis, trans, groups = [], [], {}
    for i, g in enumerate(rest, 1):
        root, node_parity = find(i)
        if root != somatic_root:
            groups.setdefault(root, []).append((g, node_parity))
        elif node_parity == somatic_parity:
            cis.append(g)
        else:
            trans.append(g)
    return PhasePartition(
        germline=germline,
        cis=tuple(g for g in germline if g in fixed_cis or g in cis),
        trans=tuple(trans),
        linked=tuple(
            (tuple(g for g, p in members if p == members[0][1]),
             tuple(g for g, p in members if p != members[0][1]))
            for members in groups.values() if len(members) > 1))


def enumerate_phase_hypotheses(
        somatic_variant,
        germline_in_window,
        phase_resolver=None,
        max_hypotheses: int = DEFAULT_MAX_PHASE_HYPOTHESES,
) -> Tuple[PhaseHypothesis, ...]:
    """Enumerate the phase configurations of ``somatic_variant``
    relative to ``germline_in_window``.

    Shorthand for :func:`partition_germline_by_phase` followed by
    :meth:`PhasePartition.hypotheses`. Raises
    :class:`~varcode.HypothesisLimitError` when the unphased variants
    need more than ``max_hypotheses`` hypotheses.
    """
    return partition_germline_by_phase(
        somatic_variant, germline_in_window, phase_resolver
    ).hypotheses(max_hypotheses)


def classify_against_patient_baseline(
        somatic_variant, transcript, hypothesis: PhaseHypothesis):
    """Build the patient-baseline and post-somatic haplotypes for a
    single phase hypothesis, then classify the somatic effect via
    the protein-diff classifier.

    Returns a :class:`MutationEffect` instance. The effect's class
    (Missense, FrameShift, etc.) reflects the diff against the
    patient's baseline — not the reference's — when ``hypothesis.cis``
    is non-empty. If those edits cannot be composed or the required proteins
    are unavailable, return ``Unresolved`` rather than discard the cis edits.
    Its ``reference_effect`` is diagnostic reference-only evidence, not a
    patient-relative prediction.

    For the all-trans case (``hypothesis.cis`` empty), the patient
    baseline is identical to the reference, so the diff degenerates
    to today's reference-relative classification. That's the
    structural back-compat: when no germline lands on the somatic's
    haplotype, this branch produces what the protein-diff annotator
    would produce on its own.
    """
    from .effects.classify import classify_from_protein_diff
    from .effects.codon_tables import codon_table_for_transcript, initiator_as_met
    from .mutant_transcript import apply_variants_to_transcript

    cis_germline = list(hypothesis.cis)
    baseline = None

    def unavailable(reason):
        from .effects import Unresolved, predict_variant_effect_on_transcript
        reference = predict_variant_effect_on_transcript(
            somatic_variant, transcript, annotator="fast")
        # With no cis edits there is no patient/reference distinction to lose.
        if not cis_germline:
            return reference
        return Unresolved(
            somatic_variant, transcript, mechanism="germline_composition",
            reason=reason, reference_effect=reference)

    # Patient baseline: just the cis germline applied. Empty cis →
    # baseline is the reference transcript (no edits).
    if cis_germline:
        baseline = apply_variants_to_transcript(cis_germline, transcript)
        if baseline is None:
            return unavailable(
                "Cis germline edits could not be applied to the reference transcript")
        baseline_protein = baseline.mutant_protein_sequence
        baseline_length_delta = baseline.total_length_delta
    else:
        # No cis germline → patient haplotype == reference at this
        # locus. Normalize annotated alternate initiators just as the
        # mutant builder does for germline and joint haplotypes (#634).
        baseline_protein = str(transcript.protein_sequence) if (
            getattr(transcript, "protein_sequence", None)) else None
        cds_start = min(transcript.start_codon_spliced_offsets)
        baseline_protein = initiator_as_met(
            baseline_protein, str(transcript.sequence)[cds_start:cds_start + 3],
            codon_table_for_transcript(transcript))
        baseline_length_delta = 0

    # Post-somatic: cis germline + somatic on the same haplotype.
    joint_variants = cis_germline + [somatic_variant]
    joint = apply_variants_to_transcript(joint_variants, transcript)
    if joint is None:
        return unavailable(
            "Cis germline and somatic edits could not be applied together to the reference transcript")
    if joint.mutant_protein_sequence is None:
        return unavailable(
            "Protein sequence is unavailable for the joint germline/somatic transcript")

    if baseline_protein is None:
        return unavailable(
            "Protein sequence is unavailable for the patient germline baseline")

    # Length delta of the somatic alone, after stripping the germline-
    # only baseline shift. classify_from_protein_diff expects the diff
    # delta, not the joint delta.
    somatic_length_delta = joint.total_length_delta - baseline_length_delta

    return classify_from_protein_diff(
        variant=somatic_variant,
        transcript=transcript,
        ref_protein=baseline_protein,
        mut_protein=joint.mutant_protein_sequence,
        length_delta=somatic_length_delta,
        mutant_transcript=joint,
        baseline_transcript=baseline)


def predict_germline_aware_effect(
        somatic_variant,
        transcript,
        germline_ctx: GermlineContext,
        annotator,
        phase_resolver=None,
        window_fn=default_germline_window,
        max_hypotheses: Optional[int] = None):
    """Predict the effect of ``somatic_variant`` on ``transcript``
    against the patient's germline-applied transcript.

    Single entry point for germline-aware effect prediction.
    :func:`varcode.effects.predict_variant_effects` calls this whenever
    a non-empty :class:`GermlineContext` is supplied; otherwise it
    bypasses the germline path entirely and the existing annotator
    dispatch produces today's reference-relative output unchanged.

    Behaviour by case:

    * **Somatic allele matches a germline allele** — a
      ``GermlineAlleleOverlap``, without inferring zygosity, LOH, or a
      new allele sequence.
    * **Phase cannot matter** (no germline in the somatic's window, or a
      noncoding or incompletely annotated transcript) — delegate to
      ``annotator``. With no germline nearby, SPARSE / HOTSPOTS_ONLY
      contexts mark the result ``effect.germline_unknown = True``.
    * **Phase known** (resolver answers, homozygous germline, or a
      hemizygous contig) — classify
      against the single patient haplotype via
      :func:`classify_against_patient_baseline`.
    * **Phase unknown** — classify each hypothesis and wrap them in a
      :class:`~varcode.effects.effect_classes.PhaseCandidateSet`.
    * **Cis composition unavailable** — keep an ``Unresolved`` result for
      that hypothesis, with its reference-only annotation in ``reference_effect``.
    * **Too many hypotheses** — an :class:`~varcode.Unresolved` effect with
      ``mechanism="hypothesis_limit"`` recording the phase partition and cap in
      ``details`` plus the reference-relative effect in ``reference_effect``.

    ``max_hypotheses`` overrides ``germline_ctx.max_phase_hypotheses``.
    ``window_fn`` is the pluggable window selector — defaults to
    :func:`default_germline_window` (codon-level, with splice-signal
    expansion when the somatic is splice-adjacent). Callers that
    need different windows pass their own.
    """
    from pyensembl import Transcript
    from .effect_candidates import EffectCandidate
    from .effects.effect_classes import GermlineAlleleOverlap
    from .effects.effect_ordering import effect_priority

    limit = check_max_hypotheses(
        germline_ctx.max_phase_hypotheses if max_hypotheses is None
        else max_hypotheses)
    if not isinstance(transcript, Transcript):
        # Mirrors annotator entry: SVs and other non-Transcript
        # consumers don't go through germline-aware prediction.
        return annotator.annotate_on_transcript(somatic_variant, transcript)

    contig, start, end = window_fn(somatic_variant, transcript)
    germline_in_window = germline_ctx.variants_in_window(contig, start, end)
    if detect_germline_overlap(somatic_variant, germline_in_window):
        return GermlineAlleleOverlap(somatic_variant, transcript)

    if not (germline_in_window and transcript.is_protein_coding
            and has_complete_coding_sequence(transcript)):
        effect = annotator.annotate_on_transcript(somatic_variant, transcript)
        if effect is NotImplemented:
            return effect
        if not germline_in_window and germline_ctx.completeness in (
                Completeness.SPARSE, Completeness.HOTSPOTS_ONLY):
            effect.germline_unknown = True
        return effect

    phase = partition_germline_by_phase(
        somatic_variant, germline_in_window, phase_resolver,
        homozygous=germline_ctx.homozygous(germline_in_window))
    try:
        hypotheses = phase.hypotheses(limit)
    except HypothesisLimitError:
        from .effects import predict_variant_effect_on_transcript
        return unresolved_hypothesis_limit(
            somatic_variant, transcript, limit, phase,
            predict_variant_effect_on_transcript(
                somatic_variant, transcript, annotator=annotator))

    if len(hypotheses) == 1:
        effect = classify_against_patient_baseline(
            somatic_variant, transcript, hypotheses[0])
        # Stash the phase metadata on the effect so consumers /
        # serializers can recover it. Single-hypothesis effects don't
        # need a possibility set, but the evidence is still useful.
        effect.germline_phase_state = hypotheses[0].phase_state
        effect.germline_variants_in_window = tuple(germline_in_window)
        return effect

    paired = sorted(
        (
            (classify_against_patient_baseline(somatic_variant, transcript, h), h)
            for h in hypotheses
        ),
        key=lambda pair: -effect_priority(pair[0]),
    )
    candidates = tuple(
        EffectCandidate(
            effect=candidate_effect,
            source="varcode_germline",
            phase=tuple((v, "cis") for v in h.cis) + tuple((v, "trans") for v in h.trans),
            uncertainty=("phasing",),
            evidence={
                "phase_state": h.phase_state,
                "haplotype": h.haplotype,
                "germline_variants": tuple(h.cis),
            },
        )
        for candidate_effect, h in paired
    )
    primary = paired[0][0]
    primary.candidates = candidates
    primary.germline_phase_state = "unknown"
    primary.germline_variants_in_window = tuple(germline_in_window)
    return primary


__all__ = [
    "PhaseHypothesis",
    "PhasePartition",
    "classify_against_patient_baseline",
    "enumerate_phase_hypotheses",
    "partition_germline_by_phase",
    "predict_germline_aware_effect",
]
