"""Lossless pooling and sequence-delta compaction for serialized effect graphs.

Multi-hypothesis annotations on long transcripts (for example ``TTN`` or
``NEB`` with several unphased germline variants in the window) can instantiate
dozens of :class:`~varcode.MutantTranscript` and
:class:`~varcode.effect_hypotheses.RealizedTranscriptProduct` nodes whose
cDNAs, proteins, exon runs, and genomic-position runs are identical or differ
by only a handful of point edits.

This module deduplicates repeated pure-data values into a flat per-graph
``shared_values`` table and delta-encodes near-identical long sequences against
a base string in the same family (cDNA vs. protein). All pooled values are
plain JSON primitives so archives remain compatible with finite-allowlist
decoders without adding new serialized classes.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any


_MIN_POOLED_STRING_LEN = 256
_MIN_DELTA_STRING_LEN = 512
_MIN_PACKED_RUNS_SINGLE = 16
_DIFF_CHUNK = 256
_DIFF_ANCHOR = 24
_DIFF_WINDOW = 8192
_DIFF_OFFSET_LIMIT = 512

_PRODUCT_STRING_FIELDS: tuple[tuple[str, str], ...] = (
    ("cdna_sequence", "cdna"),
    ("protein_sequence", "protein"),
    ("mutant_protein_sequence", "protein"),
)
_ATTACHED_STRING_FIELDS: tuple[tuple[str, str], ...] = (
    ("_original_protein_sequence", "protein"),
    ("_mutant_protein_sequence", "protein"),
)


def diff_sequence(base: str, target: str) -> list[list[Any]]:
    """Return ordered lossless ``[start, delete_len, insert_str]`` edits transforming ``base`` into ``target``.

    Uses chunked prefix scanning and bounded anchor resynchronization so
    multi-SNV, indel, and exon-skip differences across >100 kb transcripts
    complete in linear time without quadratic alignment overhead.
    """
    if base == target:
        return []
    n = len(base)
    m = len(target)
    edits: list[list[Any]] = []
    i = 0
    j = 0
    while i < n and j < m:
        if base[i : i + _DIFF_CHUNK] == target[j : j + _DIFF_CHUNK]:
            i += _DIFF_CHUNK
            j += _DIFF_CHUNK
            continue
        while i < n and j < m and base[i] == target[j]:
            i += 1
            j += 1
        if i >= n or j >= m:
            break
        si = i
        sj = j
        if n - i == m - j:
            while i < n and base[i] != target[j]:
                i += 1
                j += 1
            edits.append([si, i - si, target[sj:j]])
        else:
            found = False
            win_base = base[si : si + _DIFF_WINDOW]
            max_off = min(_DIFF_OFFSET_LIMIT, m - sj - _DIFF_ANCHOR + 1)
            for off in range(0, max_off, 8):
                needle = target[sj + off : sj + off + _DIFF_ANCHOR]
                pos = win_base.find(needle)
                if pos != -1:
                    bi = si + pos
                    tj = sj + off
                    while bi > si and tj > sj and base[bi - 1] == target[tj - 1]:
                        bi -= 1
                        tj -= 1
                    edits.append([si, bi - si, target[sj:tj]])
                    i = bi
                    j = tj
                    found = True
                    break
            if not found:
                # Fall back to exact longest common suffix for large structural shifts.
                lim = min(n - si, m - sj)
                suf = 0
                while (
                    suf + _DIFF_CHUNK <= lim
                    and base[n - suf - _DIFF_CHUNK : n - suf]
                    == target[m - suf - _DIFF_CHUNK : m - suf]
                ):
                    suf += _DIFF_CHUNK
                while suf < lim and base[n - 1 - suf] == target[m - 1 - suf]:
                    suf += 1
                edits.append([si, (n - suf) - si, target[sj : m - suf]])
                i = n - suf
                j = m - suf
    if i < n or j < m:
        edits.append([i, n - i, target[j:]])
    return edits


def apply_sequence_edits(base: str, edits: Sequence[Any]) -> str:
    """Reconstruct a string from ``base`` and validated ``[start, delete_len, insert_str]`` edits."""
    if not isinstance(base, str):
        raise ValueError("Invalid sequence delta base: expected str")
    if not isinstance(edits, (list, tuple)):
        raise ValueError("Invalid sequence delta edits: expected list")
    parts: list[str] = []
    cursor = 0
    base_len = len(base)
    for edit in edits:
        if not isinstance(edit, (list, tuple)) or len(edit) != 3:
            raise ValueError("Invalid sequence delta edit")
        start, delete_len, insert = edit
        if (
            type(start) is not int
            or type(delete_len) is not int
            or not isinstance(insert, str)
            or start < cursor
            or delete_len < 0
            or start + delete_len > base_len
        ):
            raise ValueError("Invalid sequence delta edit bounds")
        parts.append(base[cursor:start])
        if insert:
            parts.append(insert)
        cursor = start + delete_len
    parts.append(base[cursor:])
    return "".join(parts)


def _is_int_tuple(value: Any) -> bool:
    return isinstance(value, tuple) and all(type(x) is int for x in value)


def _is_tuple_of_int_tuples(value: Any) -> bool:
    return isinstance(value, tuple) and all(
        isinstance(item, tuple) and all(type(x) is int for x in item)
        for item in value
    )


def _pack_position_runs_entry(value: Mapping[str, Any]) -> tuple[Any, dict[str, Any]] | None:
    container = value.get("container")
    runs = value.get("runs")
    if container not in ("tuple", "list") or not isinstance(runs, (list, tuple)):
        return None
    norm_runs: list[list[Any]] = []
    key_runs: list[tuple[Any, ...]] = []
    for run in runs:
        if not isinstance(run, (list, tuple)) or len(run) != 3:
            return None
        first, step, count = run
        norm_runs.append([first, step, count])
        key_runs.append((first, step, count))
    key = ("genomic_position_runs", container, tuple(key_runs))
    return key, {"container": container, "runs": norm_runs}


def _pack_exon_runs_entry(value: Any) -> tuple[Any, dict[str, Any]] | None:
    if not _is_tuple_of_int_tuples(value) or not value:
        return None
    key = ("exon_runs", value)
    return key, {"tuple_of_int_tuples": [list(item) for item in value]}


def _pack_junction_offsets_entry(value: Any) -> tuple[Any, dict[str, Any]] | None:
    if not _is_int_tuple(value) or not value:
        return None
    key = ("junction_offsets", value)
    return key, {"int_tuple": list(value)}


def _delta_is_compact(edits: list[list[Any]], target_len: int) -> bool:
    approx_bytes = sum(len(ins) + 16 for _, _, ins in edits)
    return approx_bytes < target_len // 3


def compact_effect_graph(
    nodes: Sequence[tuple[type, Any, Any]],
) -> tuple[list[tuple[type, Any, Any]], list[Any]]:
    """Compact repeated long sequences and coordinate vectors in ``nodes`` into a flat pool.

    Returns ``(compacted_nodes, shared_values)``. When nothing benefits from
    pooling or delta-encoding, returns the original nodes and an empty list so
    small single-node archives remain byte-for-byte unchanged.
    """
    from ..effect_hypotheses import RealizedTranscriptProduct
    from ..mutant_transcript import MutantTranscript

    product_classes = (RealizedTranscriptProduct, MutantTranscript)

    # Pass 1: count candidate values to decide what belongs in the pool.
    string_counts: dict[tuple[str, str], int] = {}
    family_long_strings: dict[str, set[str]] = {"cdna": set(), "protein": set()}
    struct_counts: dict[Any, int] = {}
    struct_len: dict[Any, int] = {}

    for cls, node_fields, attached in nodes:
        if cls in product_classes and isinstance(node_fields, dict):
            for field_name, family in _PRODUCT_STRING_FIELDS:
                val = node_fields.get(field_name)
                if isinstance(val, str) and len(val) >= _MIN_POOLED_STRING_LEN:
                    key = (family, val)
                    string_counts[key] = string_counts.get(key, 0) + 1
                    if len(val) >= _MIN_DELTA_STRING_LEN:
                        family_long_strings[family].add(val)
            gpr = node_fields.get("genomic_position_runs")
            if isinstance(gpr, dict):
                packed = _pack_position_runs_entry(gpr)
                if packed is not None:
                    skey, sentry = packed
                    struct_counts[skey] = struct_counts.get(skey, 0) + 1
                    struct_len[skey] = len(sentry["runs"])
            ev = node_fields.get("evidence")
            if isinstance(ev, dict):
                er = ev.get("exon_runs")
                packed_er = _pack_exon_runs_entry(er)
                if packed_er is not None:
                    skey, sentry = packed_er
                    struct_counts[skey] = struct_counts.get(skey, 0) + 1
                    struct_len[skey] = len(sentry["tuple_of_int_tuples"])
                jo = ev.get("junction_offsets")
                packed_jo = _pack_junction_offsets_entry(jo)
                if packed_jo is not None:
                    skey, sentry = packed_jo
                    struct_counts[skey] = struct_counts.get(skey, 0) + 1
                    struct_len[skey] = len(sentry["int_tuple"])
        if isinstance(attached, dict) and attached:
            for field_name, family in _ATTACHED_STRING_FIELDS:
                val = attached.get(field_name)
                if isinstance(val, str) and len(val) >= _MIN_POOLED_STRING_LEN:
                    key = (family, val)
                    string_counts[key] = string_counts.get(key, 0) + 1
                    if len(val) >= _MIN_DELTA_STRING_LEN:
                        family_long_strings[family].add(val)

    has_compactable_strings = any(c >= 2 for c in string_counts.values()) or any(
        len(s) >= 2 for s in family_long_strings.values()
    )
    has_compactable_structs = any(
        c >= 2 or struct_len.get(k, 0) >= _MIN_PACKED_RUNS_SINGLE
        for k, c in struct_counts.items()
    )
    if not has_compactable_strings and not has_compactable_structs:
        return list(nodes), []

    shared_values: list[Any] = []
    exact_string_ref: dict[tuple[str, str], int] = {}
    delta_cache: dict[tuple[str, str], dict[str, Any]] = {}
    family_bases: dict[str, list[tuple[int, str]]] = {"cdna": [], "protein": []}
    struct_ref: dict[Any, int] = {}

    def encode_string(family: str, value: str) -> Any:
        if len(value) < _MIN_POOLED_STRING_LEN:
            return value
        key = (family, value)
        existing_idx = exact_string_ref.get(key)
        if existing_idx is not None:
            return {"ref": existing_idx}
        cached_delta = delta_cache.get(key)
        if cached_delta is not None:
            return cached_delta

        # Try lossless delta encoding against an existing base string in the same family.
        if len(value) >= _MIN_DELTA_STRING_LEN:
            for base_idx, base_str in family_bases[family]:
                if abs(len(value) - len(base_str)) * 2 <= max(len(value), len(base_str)):
                    edits = diff_sequence(base_str, value)
                    if _delta_is_compact(edits, len(value)):
                        ref_obj = {"base": base_idx, "edits": edits}
                        delta_cache[key] = ref_obj
                        return ref_obj

        should_pool = (
            string_counts.get(key, 0) >= 2
            or (
                len(value) >= _MIN_DELTA_STRING_LEN
                and len(family_long_strings[family]) >= 2
            )
        )
        if not should_pool:
            return value

        idx = len(shared_values)
        shared_values.append(value)
        exact_string_ref[key] = idx
        if len(value) >= _MIN_DELTA_STRING_LEN and len(family_bases[family]) < 8:
            family_bases[family].append((idx, value))
        return {"ref": idx}

    def encode_struct(packed: tuple[Any, dict[str, Any]] | None, original: Any) -> Any:
        if packed is None:
            return original
        skey, sentry = packed
        if struct_counts.get(skey, 0) < 2 and struct_len.get(skey, 0) < _MIN_PACKED_RUNS_SINGLE:
            return original
        idx = struct_ref.get(skey)
        if idx is None:
            idx = len(shared_values)
            shared_values.append(sentry)
            struct_ref[skey] = idx
        return {"ref": idx}

    compacted_nodes: list[tuple[type, Any, Any]] = []
    for cls, node_fields, attached in nodes:
        new_fields = node_fields
        new_attached = attached
        if cls in product_classes and isinstance(node_fields, dict):
            updated_fields: dict[str, Any] | None = None
            for field_name, family in _PRODUCT_STRING_FIELDS:
                val = node_fields.get(field_name)
                if isinstance(val, str):
                    encoded = encode_string(family, val)
                    if encoded is not val:
                        if updated_fields is None:
                            updated_fields = dict(node_fields)
                        updated_fields[field_name] = encoded
            gpr = node_fields.get("genomic_position_runs")
            if isinstance(gpr, dict):
                encoded_gpr = encode_struct(_pack_position_runs_entry(gpr), gpr)
                if encoded_gpr is not gpr:
                    if updated_fields is None:
                        updated_fields = dict(node_fields)
                    updated_fields["genomic_position_runs"] = encoded_gpr
            ev = node_fields.get("evidence")
            if isinstance(ev, dict):
                updated_ev: dict[str, Any] | None = None
                if "exon_runs" in ev:
                    er = ev["exon_runs"]
                    encoded_er = encode_struct(_pack_exon_runs_entry(er), er)
                    if encoded_er is not er:
                        updated_ev = dict(ev)
                        updated_ev["exon_runs"] = encoded_er
                if "junction_offsets" in ev:
                    jo = ev["junction_offsets"]
                    encoded_jo = encode_struct(_pack_junction_offsets_entry(jo), jo)
                    if encoded_jo is not jo:
                        if updated_ev is None:
                            updated_ev = dict(ev)
                        updated_ev["junction_offsets"] = encoded_jo
                if updated_ev is not None:
                    if updated_fields is None:
                        updated_fields = dict(node_fields)
                    updated_fields["evidence"] = updated_ev
            if updated_fields is not None:
                new_fields = updated_fields

        if isinstance(attached, dict) and attached:
            updated_attached: dict[str, Any] | None = None
            for field_name, family in _ATTACHED_STRING_FIELDS:
                val = attached.get(field_name)
                if isinstance(val, str):
                    encoded = encode_string(family, val)
                    if encoded is not val:
                        if updated_attached is None:
                            updated_attached = dict(attached)
                        updated_attached[field_name] = encoded
            if updated_attached is not None:
                new_attached = updated_attached

        compacted_nodes.append((cls, new_fields, new_attached))

    return compacted_nodes, shared_values


def _resolve_pool_index(pool: Sequence[Any], index: Any) -> Any:
    if type(index) is not int or not 0 <= index < len(pool):
        raise ValueError("Invalid effect graph shared_values reference")
    return pool[index]


def _decode_pooled_string(value: Any, pool: Sequence[Any]) -> Any:
    if not isinstance(value, dict):
        return value
    keys = set(value)
    if keys == {"ref"}:
        resolved = _resolve_pool_index(pool, value["ref"])
        if not isinstance(resolved, str):
            raise ValueError("Expected str in effect graph shared_values pool")
        return resolved
    if keys == {"base", "edits"}:
        base = _resolve_pool_index(pool, value["base"])
        return apply_sequence_edits(base, value["edits"])
    raise ValueError("Malformed pooled string reference in effect graph")


def _decode_pooled_position_runs(
    value: Any,
    pool: Sequence[Any],
    cache: dict[int, dict[str, Any]],
) -> Any:
    if not isinstance(value, dict) or set(value) != {"ref"}:
        return value
    idx = value["ref"]
    if type(idx) is int and idx in cache:
        return cache[idx]
    entry = _resolve_pool_index(pool, idx)
    if (
        not isinstance(entry, dict)
        or entry.get("container") not in ("tuple", "list")
        or not isinstance(entry.get("runs"), (list, tuple))
    ):
        raise ValueError("Malformed pooled genomic_position_runs in effect graph")
    restored = {
        "container": entry["container"],
        "runs": [
            tuple(run) if isinstance(run, (list, tuple)) else run
            for run in entry["runs"]
        ],
    }
    cache[idx] = restored
    return restored


def _decode_pooled_tuple_of_int_tuples(
    value: Any,
    pool: Sequence[Any],
    cache: dict[int, tuple[tuple[int, ...], ...]],
) -> Any:
    if not isinstance(value, dict) or set(value) != {"ref"}:
        return value
    idx = value["ref"]
    if type(idx) is int and idx in cache:
        return cache[idx]
    entry = _resolve_pool_index(pool, idx)
    if (
        not isinstance(entry, dict)
        or set(entry) != {"tuple_of_int_tuples"}
        or not isinstance(entry["tuple_of_int_tuples"], (list, tuple))
    ):
        raise ValueError("Malformed pooled exon_runs in effect graph")
    items = entry["tuple_of_int_tuples"]
    restored_list: list[tuple[int, ...]] = []
    for item in items:
        if not isinstance(item, (list, tuple)) or not all(type(x) is int for x in item):
            raise ValueError("Malformed pooled exon_runs entry in effect graph")
        restored_list.append(tuple(item))
    restored = tuple(restored_list)
    cache[idx] = restored
    return restored


def _decode_pooled_int_tuple(
    value: Any,
    pool: Sequence[Any],
    cache: dict[int, tuple[int, ...]],
) -> Any:
    if not isinstance(value, dict) or set(value) != {"ref"}:
        return value
    idx = value["ref"]
    if type(idx) is int and idx in cache:
        return cache[idx]
    entry = _resolve_pool_index(pool, idx)
    if (
        not isinstance(entry, dict)
        or set(entry) != {"int_tuple"}
        or not isinstance(entry["int_tuple"], (list, tuple))
        or not all(type(x) is int for x in entry["int_tuple"])
    ):
        raise ValueError("Malformed pooled junction_offsets in effect graph")
    restored = tuple(entry["int_tuple"])
    cache[idx] = restored
    return restored


def expand_effect_graph(
    nodes: Sequence[tuple[type, Any, Any]],
    shared_values: Any,
) -> list[tuple[type, Any, Any]]:
    """Expand pooled strings, sequence deltas, and coordinate runs in ``nodes``."""
    from ..effect_hypotheses import RealizedTranscriptProduct
    from ..mutant_transcript import MutantTranscript

    if not isinstance(shared_values, (list, tuple)):
        raise ValueError("Invalid effect graph shared_values table")

    product_classes = (RealizedTranscriptProduct, MutantTranscript)
    pos_runs_cache: dict[int, dict[str, Any]] = {}
    exon_runs_cache: dict[int, tuple[tuple[int, ...], ...]] = {}
    junction_cache: dict[int, tuple[int, ...]] = {}

    expanded_nodes: list[tuple[type, Any, Any]] = []
    for cls, node_fields, attached in nodes:
        new_fields = node_fields
        new_attached = attached
        if cls in product_classes and isinstance(node_fields, dict):
            updated_fields: dict[str, Any] | None = None
            for field_name, _family in _PRODUCT_STRING_FIELDS:
                val = node_fields.get(field_name)
                if isinstance(val, dict):
                    if updated_fields is None:
                        updated_fields = dict(node_fields)
                    updated_fields[field_name] = _decode_pooled_string(val, shared_values)
            gpr = node_fields.get("genomic_position_runs")
            if isinstance(gpr, dict) and set(gpr) == {"ref"}:
                if updated_fields is None:
                    updated_fields = dict(node_fields)
                updated_fields["genomic_position_runs"] = _decode_pooled_position_runs(
                    gpr, shared_values, pos_runs_cache
                )
            ev = node_fields.get("evidence")
            if isinstance(ev, dict):
                updated_ev: dict[str, Any] | None = None
                if isinstance(ev.get("exon_runs"), dict) and set(ev["exon_runs"]) == {"ref"}:
                    updated_ev = dict(ev)
                    updated_ev["exon_runs"] = _decode_pooled_tuple_of_int_tuples(
                        ev["exon_runs"], shared_values, exon_runs_cache
                    )
                if (
                    isinstance(ev.get("junction_offsets"), dict)
                    and set(ev["junction_offsets"]) == {"ref"}
                ):
                    if updated_ev is None:
                        updated_ev = dict(ev)
                    updated_ev["junction_offsets"] = _decode_pooled_int_tuple(
                        ev["junction_offsets"], shared_values, junction_cache
                    )
                if updated_ev is not None:
                    if updated_fields is None:
                        updated_fields = dict(node_fields)
                    updated_fields["evidence"] = updated_ev
            if updated_fields is not None:
                new_fields = updated_fields

        if isinstance(attached, dict) and attached:
            updated_attached: dict[str, Any] | None = None
            for field_name, _family in _ATTACHED_STRING_FIELDS:
                val = attached.get(field_name)
                if isinstance(val, dict):
                    if updated_attached is None:
                        updated_attached = dict(attached)
                    updated_attached[field_name] = _decode_pooled_string(val, shared_values)
            if updated_attached is not None:
                new_attached = updated_attached

        expanded_nodes.append((cls, new_fields, new_attached))

    return expanded_nodes


__all__ = [
    "apply_sequence_edits",
    "compact_effect_graph",
    "diff_sequence",
    "expand_effect_graph",
]
