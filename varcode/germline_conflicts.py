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

"""Overlap-conflict detection and conflict-free phase block enumeration."""

from __future__ import annotations

from typing import Any, Sequence

from .contigs import annotation_contig_name
from .errors import HypothesisLimitError


def point_edit_span(variant: Any) -> tuple[str, int, int] | None:
    """Return ``(contig_key, start, end)`` for a point variant, or ``None`` for structural edits."""
    if getattr(variant, "is_structural", False):
        return None
    start = getattr(variant, "trimmed_base1_start", None)
    if start is None:
        return None
    ref = getattr(variant, "trimmed_ref", "")
    end = variant.trimmed_base1_end if ref else start
    contig = variant.contig
    if (isinstance(contig, str) and contig == "0") or (type(contig) is int and contig == 0):
        contig_key = "0"
    else:
        contig_key = annotation_contig_name(
            contig,
            reference_name=getattr(variant, "reference_name", None),
            convert_ucsc=True,
            chrm_is_rcrs=bool(getattr(variant, "chrm_is_rcrs", False)),
        )
    return contig_key, start, end


def spans_overlap(
    first_span: tuple[str, int, int] | None,
    second_span: tuple[str, int, int] | None,
) -> bool:
    """Return whether two 1-based inclusive ``(contig, start, end)`` spans overlap."""
    if first_span is None or second_span is None:
        return False
    return (
        first_span[0] == second_span[0]
        and first_span[1] <= second_span[2]
        and second_span[1] <= first_span[2]
    )


def conflict_adjacency(variants: Sequence[Any]) -> list[set[int]]:
    """Return conflict adjacency sets (by index) among distinct overlapping point variants."""
    spans = [point_edit_span(v) for v in variants]
    adj: list[set[int]] = [set() for _ in range(len(variants))]
    for i in range(len(variants)):
        span_i = spans[i]
        if span_i is None:
            continue
        for j in range(i + 1, len(variants)):
            if variants[i] != variants[j] and spans_overlap(span_i, spans[j]):
                adj[i].add(j)
                adj[j].add(i)
    return adj


def has_cis_conflict(variants: Sequence[Any]) -> bool:
    """Return whether any two distinct variants in ``variants`` overlap in reference coordinates."""
    return any(conflict_adjacency(variants))


def is_bipartite_component(component: Sequence[int], adj: Sequence[set[int]]) -> bool:
    """Return whether the induced conflict subgraph on ``component`` is 2-colorable."""
    colors: dict[int, int] = {}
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


def bipartite_conflict_edges(adj: Sequence[set[int]]) -> list[tuple[int, int]]:
    """Return ``(u, v)`` pairs (``u < v``) from every 2-colorable conflict component."""
    edges: list[tuple[int, int]] = []
    visited: set[int] = set()
    for start_idx in range(len(adj)):
        if start_idx in visited or not adj[start_idx]:
            continue
        component = []
        stack = [start_idx]
        visited.add(start_idx)
        while stack:
            cur = stack.pop()
            component.append(cur)
            for nb in adj[cur]:
                if nb not in visited:
                    visited.add(nb)
                    stack.append(nb)
        if is_bipartite_component(component, adj):
            for u in sorted(component):
                for v in sorted(adj[u]):
                    if u < v:
                        edges.append((u, v))
    return edges


def _valid_block_sides(
    fixed_cis: tuple[Any, ...],
    blocks: Sequence[tuple[tuple[Any, ...], tuple[Any, ...]]],
) -> list[tuple[tuple[int, tuple[Any, ...], list[tuple[str, int, int] | None]], ...]]:
    fixed_spans = [point_edit_span(v) for v in fixed_cis]
    result = []
    for one, other in blocks:
        sides = []
        for bit, side in ((0, other), (1, one)):
            side_spans = [point_edit_span(v) for v in side]
            conflict = False
            for i in range(len(side)):
                if side_spans[i] is None:
                    continue
                for j in range(i + 1, len(side)):
                    if side[i] != side[j] and spans_overlap(side_spans[i], side_spans[j]):
                        conflict = True
                        break
                if conflict:
                    break
                for fixed_v, fixed_span in zip(fixed_cis, fixed_spans):
                    if side[i] != fixed_v and spans_overlap(side_spans[i], fixed_span):
                        conflict = True
                        break
                if conflict:
                    break
            if not conflict:
                sides.append((bit, side, side_spans))
        result.append(tuple(sides))
    return result


def count_valid_phase_hypotheses(
    fixed_cis: tuple[Any, ...],
    blocks: Sequence[tuple[tuple[Any, ...], tuple[Any, ...]]],
) -> int:
    """Count conflict-free phase assignments across ``blocks`` by connected component."""
    if has_cis_conflict(fixed_cis):
        return 0
    valid_sides = _valid_block_sides(fixed_cis, blocks)
    if any(not sides for sides in valid_sides):
        return 0
    block_items = [
        [(v, point_edit_span(v)) for _, side, _ in sides for v in side]
        for sides in valid_sides
    ]
    block_adj: list[set[int]] = [set() for _ in range(len(blocks))]
    for i in range(len(blocks)):
        for j in range(i + 1, len(blocks)):
            if any(
                v1 != v2 and spans_overlap(s1, s2)
                for v1, s1 in block_items[i]
                for v2, s2 in block_items[j]
            ):
                block_adj[i].add(j)
                block_adj[j].add(i)
    visited: set[int] = set()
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
        chosen: list[tuple[Any, tuple[str, int, int] | None]] = []

        def count_component(pos: int) -> int:
            if pos == len(comp):
                return 1
            sub = 0
            for _, side, side_spans in valid_sides[comp[pos]]:
                if any(
                    v1 != v2 and spans_overlap(s1, s2)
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


def enumerate_valid_cis_sets(
    fixed_cis: tuple[Any, ...],
    blocks: Sequence[tuple[tuple[Any, ...], tuple[Any, ...]]],
    max_hypotheses: int,
) -> tuple[tuple[Any, ...], ...]:
    """Enumerate conflict-free cis tuples across ``blocks``, raising past ``max_hypotheses``."""
    if has_cis_conflict(fixed_cis):
        return ()
    valid_sides = _valid_block_sides(fixed_cis, blocks)
    results: list[tuple[Any, ...]] = []
    chosen_items: list[tuple[Any, tuple[str, int, int] | None]] = []

    def backtrack(idx: int) -> None:
        if idx < 0:
            if len(results) >= max_hypotheses:
                raise HypothesisLimitError(max_hypotheses)
            results.append(fixed_cis + tuple(v for v, _ in chosen_items))
            return
        for _, side, side_spans in valid_sides[idx]:
            if any(
                v1 != v2 and spans_overlap(s1, s2)
                for v1, s1 in zip(side, side_spans)
                for v2, s2 in chosen_items
            ):
                continue
            prev_len = len(chosen_items)
            chosen_items.extend(zip(side, side_spans))
            backtrack(idx - 1)
            del chosen_items[prev_len:]

    backtrack(len(blocks) - 1)
    return tuple(results)


def count_partition_hypotheses(
    base_copies: Sequence[tuple[Any, ...]],
    blocks: Sequence[tuple[tuple[Any, ...], tuple[Any, ...]]],
    germline: Sequence[Any],
) -> int:
    """Count physically valid phase hypotheses across ``base_copies`` and ``blocks``."""
    if not blocks:
        return len(base_copies)
    if not has_cis_conflict(germline):
        return len(base_copies) * (2 ** len(blocks))
    return sum(count_valid_phase_hypotheses(copy, blocks) for copy in base_copies)


def enumerate_partition_cis_sets(
    base_copies: Sequence[tuple[Any, ...]],
    blocks: Sequence[tuple[tuple[Any, ...], tuple[Any, ...]]],
    germline: Sequence[Any],
    max_hypotheses: int,
) -> tuple[tuple[Any, ...], ...]:
    """Enumerate valid cis germline sets across ``base_copies`` × ``blocks``."""
    if not blocks:
        if len(base_copies) > max_hypotheses:
            raise HypothesisLimitError(max_hypotheses)
        return tuple(tuple(c) for c in base_copies)
    if not has_cis_conflict(germline):
        per_copy = 2 ** len(blocks)
        if len(base_copies) * per_copy > max_hypotheses:
            raise HypothesisLimitError(max_hypotheses)
        return tuple(
            tuple(copy) + tuple(
                v for i, (one, other) in enumerate(blocks)
                for v in (one if mask >> i & 1 else other))
            for copy in base_copies
            for mask in range(per_copy)
        )
    results: list[tuple[Any, ...]] = []
    for copy in base_copies:
        remaining = max_hypotheses - len(results)
        if remaining <= 0:
            raise HypothesisLimitError(max_hypotheses)
        results.extend(enumerate_valid_cis_sets(copy, blocks, remaining))
    return tuple(results)
