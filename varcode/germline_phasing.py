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


"""Germline phase partitioning, local phase blocks, and hypothesis enumeration."""

from __future__ import annotations

from dataclasses import dataclass
import logging
from typing import Tuple

from serializable import DataclassSerializable

from .effects.hypothesis_limit import unresolved_hypothesis_limit as unresolved_hypothesis_limit
from .germline import (
    DEFAULT_MAX_PHASE_HYPOTHESES,
    check_max_hypotheses,
    detect_germline_overlap,
)
from .germline_conflicts import (
    bipartite_conflict_edges,
    conflict_adjacency,
    count_partition_hypotheses,
    enumerate_partition_cis_sets,
)
from .local_phase_blocks import (
    PhaseBlock as PhaseBlock,
    partition_local_phase_blocks as partition_local_phase_blocks,
)
from .phasing import query_in_cis, resolve_somatic_germline_copies

logger = logging.getLogger(__name__)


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
    cis_copies: Tuple = ()

    @property
    def unphased(self) -> Tuple:
        if not self.cis_copies:
            return tuple(
                v for v in self.germline if v not in self.cis and v not in self.trans)
        copy_phased = tuple(v for copy in self.cis_copies for v in copy)
        return tuple(
            v for v in self.germline
            if v not in self.cis and v not in self.trans and v not in copy_phased)

    @property
    def blocks(self) -> Tuple:
        """Units of unknown phase as ``(one_haplotype, other_haplotype)``
        pairs: each ``linked`` group, then each other unphased variant."""
        grouped = tuple(v for block in self.linked for side in block for v in side)
        return self.linked + tuple(
            ((v,), ()) for v in self.unphased if v not in grouped)

    @property
    def hypothesis_count(self) -> int:
        """Number of physically valid phase hypotheses across :attr:`blocks`."""
        base_copies = self.cis_copies or (self.cis,)
        return count_partition_hypotheses(base_copies, self.blocks, self.germline)

    def hypotheses(
            self, max_hypotheses: int = DEFAULT_MAX_PHASE_HYPOTHESES,
    ) -> Tuple[PhaseHypothesis, ...]:
        """Enumerate phase hypotheses, keeping known phase fixed in each.

        Known phase gives one hypothesis per somatic-bearing chromosome copy
        (``phase_state`` ``"phased"``, or ``"implicit"`` on hemizygous contigs).
        Otherwise there is one ``"unknown"`` hypothesis per physically valid
        assignment of :attr:`blocks` (overlapping/multi-allelic germline
        variants are never placed together in ``cis``). Haplotype labels depend
        only on the cis set: ``"A"`` when every germline variant is cis,
        ``"B"`` when none is, otherwise ``"A_mixed_<mask>"`` over
        :attr:`germline`.

        Raises
        ------
        HypothesisLimitError
            When :attr:`hypothesis_count` exceeds ``max_hypotheses``.
        """
        max_hypotheses = check_max_hypotheses(max_hypotheses)
        blocks = self.blocks
        base_copies = self.cis_copies or (self.cis,)
        phase_state = ("implicit" if self.implicit else "phased") if not blocks else "unknown"
        cis_sets = enumerate_partition_cis_sets(
            base_copies, blocks, self.germline, max_hypotheses)
        return tuple(self._hypothesis(cis, phase_state) for cis in cis_sets)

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
    germline_adj = conflict_adjacency(germline)
    is_hemizygous = str(somatic_variant.contig).lstrip("chr").upper() in ("M", "MT", "Y")
    if is_hemizygous and not any(germline_adj):
        return PhasePartition(germline=germline, cis=germline, implicit=True)
    if is_hemizygous:
        fixed_cis = tuple(g for idx, g in enumerate(germline) if not germline_adj[idx])
    else:
        conflicting_hom = [g for idx, g in enumerate(germline) if g in homozygous and germline_adj[idx]]
        if conflicting_hom:
            logger.warning(
                "Conflicting overlapping germline variants marked homozygous (%s); "
                "treating them as mutually exclusive alternatives", conflicting_hom)
        fixed_cis = tuple(g for idx, g in enumerate(germline) if g in homozygous and not germline_adj[idx])
    rest = [g for g in germline if g not in fixed_cis]
    cis_variants = tuple(cis_variants)
    copy_resolved = (
        resolve_somatic_germline_copies(
            somatic_variant, germline, rest, fixed_cis, cis_variants, phase_resolver)
        if phase_resolver is not None and rest else None
    )
    if copy_resolved is not None:
        unique_copies, shared_cis, known_trans, remaining_rest = copy_resolved
        anchor = type("_Anchor", (), {"contig": somatic_variant.contig})()
        linked = (
            partition_germline_by_phase(anchor, remaining_rest, phase_resolver).linked
            if len(remaining_rest) > 1 else ()
        )
        return PhasePartition(
            germline=germline, cis=shared_cis, trans=known_trans,
            linked=linked, implicit=False, cis_copies=unique_copies)
    # Union-find over the somatic variant (node 0), ``rest``, and any
    # additional cis-group members. Parity is 0 for the same haplotype
    # as the parent node and 1 for the other one.
    nodes = [somatic_variant] + rest
    rest_count = len(rest)
    rest_adj = conflict_adjacency(rest)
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

    # Link bipartite overlap components (e.g. diploid split multi-allelic pairs)
    # in trans; non-bipartite components (3+ mutually overlapping alleles) stay
    # unlinked and are pruned for conflict-free cis sets in hypotheses().
    for u, v in bipartite_conflict_edges(rest_adj):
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


__all__ = [
    "PhaseBlock",
    "PhaseHypothesis",
    "PhasePartition",
    "enumerate_phase_hypotheses",
    "partition_germline_by_phase",
    "partition_local_phase_blocks",
]
