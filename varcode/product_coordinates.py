"""Per-base cDNA coordinates and their lossless run representation."""

from collections.abc import Iterable, Iterator
from functools import cache
from itertools import chain, islice, repeat

PositionRun = tuple[int | None, int, int]


def product_origins(product):
    """Normalize explicit ancestry, never infer it by sequence alignment."""
    evidence = product.evidence
    origins = evidence.get("base_origins")
    if origins is not None:
        result = []
        for origin in origins:
            if origin is None:
                result.append(None)
            elif (len(origin) == 3 and isinstance(origin[0], str)
                  and type(origin[1]) is int and origin[1] > 0 and origin[2] in ("+", "-")):
                result.append(tuple(origin))
            else:
                raise ValueError("base_origins require (contig, positive position, strand) or None")
        return tuple(result)
    positions = evidence.get("genomic_positions")
    transcript = product.transcript
    if positions is None or transcript is None:
        return None
    if any(p is not None and (type(p) is not int or p < 1) for p in positions):
        raise ValueError("genomic_positions require positive integers or None")
    strand = "-" if transcript.on_backward_strand else "+"
    opposite = "+" if strand == "-" else "-"
    inverted = set()
    for start, end in evidence.get("inverted_intervals", ()):
        if not 0 <= start < end <= len(positions):
            raise ValueError("Invalid inverted cDNA interval")
        inverted.update(range(start, end))
    return tuple(None if p is None else (str(transcript.contig), p, opposite if i in inverted else strand)
                 for i, p in enumerate(positions))


def append_position_run(
        runs: list[PositionRun], first: int | None, step: int, count: int) -> None:
    """Join contiguous runs split by edits that preserve coordinate order."""
    if runs:
        prev, stride, size = runs[-1]
        following = None if prev is None else prev + stride * size
        if stride == step and following == first:
            runs[-1] = (prev, stride, size + count)
            return
    runs.append((first, step, count))


def expand_position_runs(runs: Iterable[PositionRun]) -> Iterator[int | None]:
    """Iterate bases in product order, preserving copies and unmapped bases."""
    return chain.from_iterable(
        repeat(first, count) if first is None or step == 0
        else range(first, first + step * count, step)
        for first, step, count in runs)


def position_tuple(runs: tuple[PositionRun, ...]) -> tuple[int | None, ...]:
    """Materialize the immutable public vector from its ordered runs."""
    return tuple(expand_position_runs(runs))


def first_shifted_codon(
        reference: Iterable[int | None], mutant: Iterable[int | None],
        ref_start: int, mut_start: int) -> int | None:
    """Return the first codon with a shared base in a different reading frame.

    Retain the last baseline offset for repeated origins, as in the original
    product comparison. Unmapped bases advance the offset but cannot match.
    """
    offsets = {p: i for i, p in enumerate(islice(reference, ref_start, None))
               if p is not None}
    return min((min(i, offsets[p]) // 3
                for i, p in enumerate(islice(mutant, mut_start, None))
                if p in offsets and (i - offsets[p]) % 3), default=None)


class PositionCache:
    """Share immutable coordinate results for one prediction or archive.

    The cache lives only as long as its caller. Never cache products or
    sequence-dependent results, even when their coordinates are identical.
    """

    def __init__(self):
        self.position_tuple = cache(position_tuple)
        self.first_shifted_codon = cache(first_shifted_codon)


def _position_runs(positions):
    """Group adjacent positions with the same signed unit step, including gaps."""
    runs = []
    index = 0
    while index < len(positions):
        first = positions[index]
        end = index + 1
        step = 0
        if first is None:
            while end < len(positions) and positions[end] is None:
                end += 1
        elif end < len(positions) and positions[end] is not None:
            delta = positions[end] - first
            if delta in (-1, 0, 1):
                step = delta
                while (
                    end < len(positions)
                    and positions[end] == first + (end - index) * step
                ):
                    end += 1
        runs.append((first, step, end - index))
        index = end
    return runs


def compact_product_fields(state):
    """Move supported coordinate vectors into a reserved product archive field."""
    evidence = state.get("evidence") or {}
    positions = evidence.get("genomic_positions")
    cdna = state.get("cdna_sequence")
    if (
        not isinstance(positions, (list, tuple))
        or not isinstance(cdna, str)
        or len(positions) != len(cdna)
        or any(p is not None and type(p) is not int for p in positions)
    ):
        return state
    evidence = dict(evidence)
    del evidence["genomic_positions"]
    return {
        **state,
        "evidence": evidence,
        "genomic_position_runs": {
            "container": "tuple" if isinstance(positions, tuple) else "list",
            "runs": _position_runs(positions),
        },
    }


def restore_product_fields(state, *, position_cache: PositionCache | None = None):
    """Restore exact list/tuple coordinates when reconstructing a live product."""
    if "genomic_position_runs" not in state:
        return state
    state = dict(state)
    packed = state.pop("genomic_position_runs")
    cdna = state.get("cdna_sequence")
    if (
        not isinstance(cdna, str)
        or not isinstance(packed, dict)
        or packed.get("container") not in ("tuple", "list")
        or not isinstance(packed.get("runs"), (list, tuple))
    ):
        raise ValueError("Invalid genomic position vector")
    remaining = len(cdna)
    runs: list[PositionRun] = []
    for run in packed["runs"]:
        if not isinstance(run, (list, tuple)) or len(run) != 3:
            raise ValueError("Invalid genomic position run")
        first, step, count = run
        if (
            type(count) is not int
            or not 0 < count <= remaining
            or type(step) is not int
            or step not in (-1, 0, 1)
            or (first is None and step != 0)
            or (first is not None and type(first) is not int)
        ):
            raise ValueError("Invalid genomic position run")
        remaining -= count
        runs.append((first, step, count))
    if remaining:
        raise ValueError("Invalid genomic position vector")
    evidence = state.get("evidence")
    if evidence is None:
        evidence = {}
    elif not isinstance(evidence, dict):
        raise ValueError("Invalid genomic position vector")
    expand = position_tuple if position_cache is None else position_cache.position_tuple
    state["evidence"] = {
        **evidence,
        "genomic_positions": expand(tuple(runs))
        if packed["container"] == "tuple"
        else list(expand_position_runs(runs)),
    }
    return state
