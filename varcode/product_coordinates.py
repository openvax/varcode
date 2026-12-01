"""Lossless wire representation of per-base coordinates on a cDNA product."""

from itertools import repeat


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


def restore_product_fields(state):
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
    positions: list[int | None] = []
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
        if first is None or step == 0:
            positions.extend(repeat(first, count))
        else:
            positions.extend(range(first, first + step * count, step))
    if remaining:
        raise ValueError("Invalid genomic position vector")
    evidence = state.get("evidence")
    if evidence is None:
        evidence = {}
    elif not isinstance(evidence, dict):
        raise ValueError("Invalid genomic position vector")
    state["evidence"] = {
        **evidence,
        "genomic_positions": tuple(positions)
        if packed["container"] == "tuple"
        else positions,
    }
    return state
