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

"""Parse VCF symbolic alleles, breakends and single breakends into
:class:`StructuralVariant` objects.

Kept as a small, self-contained module so the VCF loader can call it
without pulling in SV annotation. The parser is deliberately lenient
— unknown symbolic types collapse to ``sv_type="BND"`` with the raw
ALT preserved, so a VCF with novel SV extensions still loads rather
than silently dropping rows.
"""

import re
from collections.abc import Mapping
from numbers import Integral
from typing import Any, Optional

from .contigs import normalize_contig_name
from .structural_variant import StructuralVariant, SV_TYPES


# VCF 4.3 symbolic ALT grammar: <TYPE> or <TYPE:SUBTYPE> (e.g.
# <INS:ME:ALU>), plus slash-separated Sniffles labels.
_SYMBOLIC_RE = re.compile(r"^<([A-Za-z0-9_:]+(?:/[A-Za-z0-9_]+)*)>$")


# VCF 4.1 §5.4 breakend grammar. An ALT is one of four shapes:
#   t[CHROM:POS[   — joined-after, orientation +[
#   t]CHROM:POS]   — joined-after, orientation +]
#   [CHROM:POS[t   — joined-before, orientation [+
#   ]CHROM:POS]t   — joined-before, orientation ]+
# where ``t`` is the REF-adjacent base(s) and [/] encode strandedness
# of the mate. We capture (prefix, open_bracket, mate_contig, mate_pos,
# close_bracket, suffix). Either prefix or suffix is non-empty, not
# both.
_BREAKEND_RE = re.compile(
    r"^(?P<prefix>[ACGTNacgtn]*)"
    r"(?P<open>[\[\]])"
    r"(?P<mate_contig>[^:\[\]]+):(?P<mate_pos>\d+)"
    r"(?P<close>[\[\]])"
    r"(?P<suffix>[ACGTNacgtn]*)$"
)


# VCF 4.2 §5.4.9 single breakend: ``.ACGT`` or ``ACGT.`` — a breakpoint
# joined to sequence the caller couldn't place (often a repeat or
# mobile-element insertion). The dot marks the unplaced side; the bases
# are the REF-adjacent base plus any assembled inserted sequence.
_SINGLE_BREAKEND_RE = re.compile(
    r"^(?:\.(?P<joined_before>[ACGTNacgtn]+)"
    r"|(?P<joined_after>[ACGTNacgtn]+)\.)$"
)


def breakend_sides(alt):
    """Which side of each breakpoint a VCF breakend ALT keeps.

    Returns ``(this_side, mate_side)``, each ``"left"`` (bases up to
    the position are kept) or ``"right"`` (bases from the position
    on), or ``None`` when ``alt`` isn't a well-formed breakend:
    ``t[p[`` keeps left / right, ``t]p]`` left / left, ``]p]t``
    right / left and ``[p[t`` right / right.
    """
    m = _BREAKEND_RE.match(alt or "")
    if m is None or m.group("open") != m.group("close"):
        return None
    if bool(m.group("prefix")) == bool(m.group("suffix")):
        return None
    this_side = "left" if m.group("prefix") else "right"
    mate_side = "right" if m.group("open") == "[" else "left"
    return this_side, mate_side


def breakend_mate(alt):
    """``(mate_contig, mate_position, mate_orientation)`` named by a
    well-formed VCF breakend ALT, or ``None``. The contig is as
    written; the orientation is the two brackets, ``"[["`` or
    ``"]]"``."""
    if breakend_sides(alt) is None:
        return None
    m = _BREAKEND_RE.match(alt)
    assert m is not None  # The same immutable ALT passed breakend_sides above.
    return (m.group("mate_contig"), int(m.group("mate_pos")),
            m.group("open") + m.group("close"))


def breakend_local_allele(alt: str) -> str | tuple[str, str]:
    """Keep the replacement and its side when mate fields are stored separately."""
    match = _BREAKEND_RE.fullmatch(alt)
    if match is None or breakend_sides(alt) is None:
        return alt
    return match.group("prefix"), match.group("suffix")


def breakend_local_side(alt):
    """Return the retained local side (``"left"`` or ``"right"``) of a breakend ALT.

    Parameters
    ----------
    alt : str or None
        VCF breakend or single-breakend ALT string.

    Returns
    -------
    {"left", "right"} or None
        Local retained side, including single breakends without a mate, or
        ``None`` when ``alt`` is not a breakend.
    """
    sides = breakend_sides(alt)
    if sides is not None:
        return sides[0]
    single = _SINGLE_BREAKEND_RE.match(alt or "")
    if single is not None:
        return "right" if single.group("joined_before") else "left"
    return None


# Delly INFO/CT and BEDPE/LUMPY/Sniffles2 INFO/STRANDS kept-side mappings.
# Verified against VCF 4.2 §5.4 and LUMPY SV_VcfVariant.cpp / SURVIVOR Merge_VCF.cpp:
# '+' / '3' keeps the left (3'-terminated) segment; '-' / '5' keeps the right
# (5'-terminated) segment.
_CONNECTION_TYPE_SIDES: dict[str, tuple[str, str]] = {
    "3to5": ("left", "right"),
    "5to3": ("right", "left"),
    "3to3": ("left", "left"),
    "5to5": ("right", "right"),
}

_STRANDS_SIDES: dict[str, tuple[str, str]] = {
    "+-": ("left", "right"),
    "-+": ("right", "left"),
    "++": ("left", "left"),
    "--": ("right", "right"),
}

_STRANDS_TOKEN_RE = re.compile(r"^([+-]{2})(?::\d+)?$")


def decode_connection_type(value: Optional[str]) -> Optional[tuple[str, str]]:
    """Decode Delly ``INFO/CT`` into ``(this_side, mate_side)``.

    Parameters
    ----------
    value : str or None
        Connection-type token such as ``"3to5"``, ``"5to3"``, ``"3to3"``, or
        ``"5to5"`` (case-insensitive).

    Returns
    -------
    tuple of (str, str) or None
        ``(this_side, mate_side)`` each in ``{"left", "right"}``, or ``None``
        when ``value`` is missing, ``"NtoN"``, or unrecognized.
    """
    if not isinstance(value, str):
        return None
    return _CONNECTION_TYPE_SIDES.get(value.strip().lower())


def decode_strands(value: Any) -> Optional[tuple[str, str]]:
    """Decode BEDPE-style ``INFO/STRANDS`` into ``(this_side, mate_side)``.

    Follows the LUMPY / Sniffles2 / CuteSV / SURVIVOR convention where ``+-``
    is deletion-like (``3to5``), ``-+`` is duplication-like (``5to3``), ``++``
    is tail-to-tail (``3to3``), and ``--`` is head-to-head (``5to5``). Optional
    ``:count`` suffixes (e.g. ``"+-:5"``) and multi-entry values are supported;
    when entries disagree (such as a balanced inversion ``"++:3,--:4"``),
    returns ``None``.

    Parameters
    ----------
    value : str, sequence of str, or None
        Raw ``STRANDS`` value from a VCF INFO mapping or ``sv.info``.

    Returns
    -------
    tuple of (str, str) or None
        ``(this_side, mate_side)`` each in ``{"left", "right"}``, or ``None``
        when missing, unrecognized, or ambiguous across multiple orientations.
    """
    if value is None:
        return None
    if isinstance(value, str):
        raw_items = [value]
    elif isinstance(value, (list, tuple)):
        raw_items = list(value)
    else:
        return None

    resolved: set[tuple[str, str]] = set()
    for item in raw_items:
        if item is None:
            continue
        if not isinstance(item, str):
            return None
        for part in item.split(","):
            token = part.strip()
            if not token or token == ".":
                continue
            match = _STRANDS_TOKEN_RE.match(token)
            if match is None:
                return None
            resolved.add(_STRANDS_SIDES[match.group(1)])
    return next(iter(resolved)) if len(resolved) == 1 else None


def decode_breakend_info_sides(
        info: Optional[Mapping[str, Any]],
) -> Optional[tuple[str, str]]:
    """Decode ``(this_side, mate_side)`` from ``CT`` and/or ``STRANDS`` in ``info``.

    Parameters
    ----------
    info : Mapping[str, Any] or None
        Structural-variant ``info`` mapping. Recognizes normalized keys
        (``"connection_type"``, ``"strands"``) and raw VCF INFO keys
        (``"CT"``, ``"STRANDS"``).

    Returns
    -------
    tuple of (str, str) or None
        ``(this_side, mate_side)`` each in ``{"left", "right"}``, or ``None``
        when neither field provides an unambiguous orientation.

    Raises
    ------
    ValueError
        If multiple orientation fields in ``info`` resolve to conflicting
        kept sides.
    """
    if not isinstance(info, Mapping):
        return None
    resolved: list[tuple[str, tuple[str, str]]] = []
    for key in ("connection_type", "CT"):
        sides = decode_connection_type(info.get(key))
        if sides is not None:
            resolved.append((key, sides))
    for key in ("strands", "STRANDS"):
        sides = decode_strands(info.get(key))
        if sides is not None:
            resolved.append((key, sides))
    if not resolved:
        return None
    unique = {sides for _, sides in resolved}
    if len(unique) > 1:
        detail = ", ".join(
            "%s=%r->%r" % (key, info.get(key), sides) for key, sides in resolved
        )
        raise ValueError("Conflicting breakend orientations in info: %s" % detail)
    return resolved[0][1]


def breakend_inserted_sequence(ref, alt):
    """Inserted bases in the local forward strand, or ``None`` if unknown.

    VCF 4.5 section 5.4.1 places the retained REF anchor before the insert
    in a prefix ALT and after it in a suffix ALT. Only single-base anchors
    are supported here: a longer replacement needs explicit reference-span
    handling. An empty string denotes a known absence of inserted bases.
    """
    sides = breakend_sides(alt)
    if sides is None or not ref or len(ref) != 1:
        return None
    match = _BREAKEND_RE.match(alt)
    assert match is not None  # Orientation validation above requires this match.
    ref = ref.upper()
    if sides[0] == "left":
        bases = match.group("prefix").upper()
        return bases[1:] if bases.startswith(ref) else None
    bases = match.group("suffix").upper()
    return bases[:-1] if bases.endswith(ref) else None


def _extract_info(info: Optional[Mapping[str, Any]], key: str) -> Any:
    """Pull an INFO field value, handling list-of-ints from CIPOS /
    CIEND and plain ints/strings otherwise. Missing fields return None;
    malformed consumed values are validated by their field-specific readers.
    """
    if info is None:
        return None
    if not isinstance(info, Mapping):
        raise ValueError('SV INFO must be a mapping')
    return info.get(key)


def _extract_info_scalar(info: Optional[Mapping[str, Any]], key: str) -> Any:
    """Like :func:`_extract_info` but unwraps a single-element list
    to its sole value. The header-driven INFO parser keeps undeclared
    String fields as 1-element lists (no ``Number=1`` to unwrap on);
    most SV callers don't declare ``INSSEQ``/``SVINSSEQ`` even though
    each row carries exactly one inserted sequence — so the natural
    consumer wants the bare string.

    Reject multiple values instead of selecting an unspecified ALT.
    """
    val = _extract_info(info, key)
    if isinstance(val, (list, tuple)):
        if len(val) != 1:
            raise ValueError('INFO/%s requires one value for the selected ALT' % key)
        val = val[0]
    return val


def _string_info(info: Optional[Mapping[str, Any]], key: str) -> Optional[str]:
    """Read an optional consumed string field; flags are not string values."""
    value = _extract_info_scalar(info, key)
    if value is None or value == '.':
        return None
    if not isinstance(value, str) or not value:
        raise ValueError('INFO/%s requires a nonempty string' % key)
    return value


def _strands_info(info: Optional[Mapping[str, Any]]) -> Optional[str]:
    """Read optional ``INFO/STRANDS``, accepting scalar or ``Number=.`` lists."""
    value = _extract_info(info, "STRANDS")
    if value is None or value == ".":
        return None
    if isinstance(value, str):
        if not value:
            raise ValueError("INFO/STRANDS requires a nonempty string")
        return value
    if isinstance(value, (list, tuple)):
        if not value:
            raise ValueError("INFO/STRANDS requires a nonempty string")
        if len(value) == 1 and value[0] in (None, "."):
            return None
        tokens = []
        for item in value:
            if not isinstance(item, str) or not item:
                raise ValueError("INFO/STRANDS requires nonempty string values")
            if item != ".":
                tokens.append(item)
        return ",".join(tokens) if tokens else None
    raise ValueError("INFO/STRANDS requires string values")


def _integer_value(value: object, key: str) -> int:
    """Require an integer or its literal spelling; never truncate floats."""
    if isinstance(value, Integral) and not isinstance(value, bool):
        return int(value)
    if isinstance(value, str) and re.fullmatch(r'[+-]?\d+', value):
        return int(value)
    raise ValueError('INFO/%s requires integer values' % key)


def _int_info(info: Optional[Mapping[str, Any]], key: str) -> Optional[int]:
    value = _extract_info_scalar(info, key)
    return None if value is None or value == '.' else _integer_value(value, key)


def insertion_evidence(
        info: Mapping[str, Any] | None,
) -> tuple[int | None, str | None, str | None]:
    """Read one ALT's reported insertion length and both sequence claims."""
    length = _int_info(info, "SVLEN")
    return (abs(length) if length is not None else None,
            _string_info(info, "INSSEQ"), _string_info(info, "SVINSSEQ"))


def _end_info(info: Optional[Mapping[str, Any]]) -> Optional[int]:
    return _int_info(info, 'END')


def _confidence_interval(info: Optional[Mapping[str, Any]], key: str) -> Optional[tuple[int, int]]:
    """Read one ALT's ordered confidence offsets, retaining signed values."""
    value = _extract_info(info, key)
    if value is None or value == '.':
        return None
    values = value.split(',') if isinstance(value, str) else value
    if isinstance(values, (tuple, list)) and len(values) == 1 and values[0] in (None, '.'):
        return None  # A header parser may represent the whole-field '.' as [None].
    if not isinstance(values, (tuple, list)) or len(values) != 2:
        raise ValueError('INFO/%s requires two confidence-interval offsets for the selected ALT' % key)
    if all(item is None or item == '.' for item in values):
        return None
    lower, upper = (_integer_value(item, key) for item in values)
    if lower > upper:
        raise ValueError('INFO/%s confidence-interval offsets must be ordered' % key)
    return lower, upper


_SVCLAIM_VALUES = frozenset({"D", "J", "DJ"})
_CI_KEYS = ("CIPOS", "CIEND", "CILEN")


def _svclaim_info(info: Optional[Mapping[str, Any]]) -> Optional[str]:
    """Read and validate optional VCF 4.5 ``INFO/SVCLAIM`` (``D``, ``J``, or ``DJ``)."""
    raw = _string_info(info, "SVCLAIM")
    if raw is None:
        return None
    claim = raw.upper()
    if claim not in _SVCLAIM_VALUES:
        raise ValueError(
            "INFO/SVCLAIM must be one of D, J, or DJ, got %r" % (raw,)
        )
    return claim


def symbolic_span_end(
        sv_type: str,
        start: int,
        svlen: int | None,
        raw_end: int | None,
) -> int | None:
    """Resolve the 1-based inclusive end of a symbolic DEL/DUP/INV/CNV span (#980, #989).

    Per VCF 4.5 §1.6.1 (p. 17), per-ALT ``SVLEN`` defines the affected
    reference span (``POS + abs(SVLEN)``) and takes precedence over deprecated
    record-level ``END``. Falls back to ``raw_end`` when ``SVLEN`` is absent
    (or ``0`` on a legacy VCF 4.2/4.3 ``INV``).

    When ``INFO/END`` is explicitly provided, it must exceed ``POS``;
    degenerate ``END <= POS`` values are rejected rather than silently
    overridden from ``SVLEN`` (#989).
    """
    if raw_end is not None and int(raw_end) <= int(start):
        raise ValueError("A symbolic %s requires END greater than POS" % sv_type)
    if svlen is not None:
        if sv_type in ("DEL", "CNV"):
            if svlen == 0:
                raise ValueError("A symbolic %s requires nonzero SVLEN" % sv_type)
            return int(start) + abs(int(svlen))
        if sv_type == "DUP":
            if svlen <= 0:
                raise ValueError("A symbolic DUP requires positive SVLEN")
            return int(start) + int(svlen)
        if sv_type == "INV":
            if svlen < 0:
                raise ValueError("A symbolic INV requires nonnegative SVLEN")
            if svlen > 0:
                return int(start) + int(svlen)
    return int(raw_end) if raw_end is not None else None


def vcf_record_span_end(pos: int, ref: str, alt_str: str, info_str: str) -> int:
    """Compute the 1-based inclusive genomic end of a raw VCF record (#980).

    Shares :func:`symbolic_span_end` with symbolic SV parsing so streaming
    windows, tabix queries, and full loads agree on VCF 4.5 ``SVLEN``-only
    and mixed-length multiallelic rows.
    """
    span_end = pos + len(ref) - 1
    if not info_str or info_str == ".":
        return span_end
    cleaned_info = info_str.rstrip()
    end_match = re.search(r"(?:^|;)END=(\d+)(?:;|$)", cleaned_info)
    raw_end = int(end_match[1]) if end_match is not None else None
    if raw_end is not None and raw_end > span_end:
        span_end = raw_end

    svlen_match = re.search(r"(?:^|;)SVLEN=([^;]+)(?:;|$)", cleaned_info)
    if svlen_match is None:
        return span_end
    raw_svlens: list[int | None] = []
    for token in svlen_match[1].split(","):
        if token in (".", ""):
            raw_svlens.append(None)
        elif re.fullmatch(r"[+-]?\d+", token):
            raw_svlens.append(int(token))
        else:
            raw_svlens.append(None)

    svtype_match = re.search(r"(?:^|;)SVTYPE=([^;]+)(?:;|$)", cleaned_info)
    svtype_label = svtype_match[1].upper() if svtype_match is not None else ""
    alts = alt_str.split(",")
    for idx, alt_token in enumerate(alts):
        m = _SYMBOLIC_RE.match(alt_token)
        if m is None:
            continue
        top = m.group(1).upper().partition(":")[0]
        if _CN_TOKEN_RE.match(top):
            top = "CNV"
        if top not in SV_TYPES and svtype_label in SV_TYPES:
            top = svtype_label
        if top not in {"DEL", "DUP", "INV", "CNV"}:
            continue
        if len(raw_svlens) == len(alts):
            alt_svlen = raw_svlens[idx]
        elif len(alts) == 1 and len(raw_svlens) == 1:
            alt_svlen = raw_svlens[0]
        else:
            alt_svlen = None
        try:
            alt_end = symbolic_span_end(top, pos, alt_svlen, raw_end)
        except ValueError:
            alt_end = raw_end
        if alt_end is not None and alt_end > span_end:
            span_end = alt_end
    return span_end


def _alt_is_explicitly_precise(info: Mapping[str, Any], index: int, count: int) -> bool:
    """Apply VCF 4.5 pp. 17-19 mixed-record precision rules for multiallelic IMPRECISE rows (#981).

    On a multiallelic record carrying ``IMPRECISE``, an individual ALT allele
    is precise iff at least one per-ALT CI key (``CIPOS``/``CIEND``/``CILEN``)
    is declared on the record, every present CI key gives ``(0, 0)`` for this
    ALT, and at least one sibling ALT is not explicitly ``(0, 0)`` (accounting
    for the record-level ``IMPRECISE`` flag).
    """
    if count <= 1 or not info.get("IMPRECISE"):
        return False
    present_keys: list[tuple[str, Any]] = []
    has_per_alt_ci = False
    for key in _CI_KEYS:
        val = info.get(key)
        if val is None or val == ".":
            continue
        if isinstance(val, (tuple, list)) and len(val) == 1 and val[0] in (None, "."):
            continue
        present_keys.append((key, val))
        if isinstance(val, (tuple, list)) and len(val) == 2 * count:
            has_per_alt_ci = True
    if not has_per_alt_ci:
        return False

    def _is_zero_all_present(alt_idx: int) -> bool:
        for key, val in present_keys:
            slice_val = (
                val[2 * alt_idx:2 * alt_idx + 2]
                if isinstance(val, (tuple, list)) and len(val) == 2 * count
                else val
            )
            try:
                parsed = _confidence_interval({key: slice_val}, key)
            except ValueError:
                return False
            if parsed != (0, 0):
                return False
        return True

    if not _is_zero_all_present(index):
        return False
    return any(not _is_zero_all_present(j) for j in range(count) if j != index)


def structural_info_for_alt(
        info: Optional[Mapping[str, Any]], index: int, count: int,
) -> Optional[Mapping[str, Any]]:
    """Select per-ALT insertions, lengths, claims, and confidence offsets without changing metadata.

    Parameters
    ----------
    info : mapping or None
        Parsed VCF INFO mapping for the record.
    index : int
        Zero-based ALT index within the record.
    count : int
        Total number of ALT alleles on the record.

    Returns
    -------
    mapping or None
        INFO mapping scoped to ``index`` for per-allele insertions, lengths,
        ``SVCLAIM``, paired confidence offsets (``CIPOS``/``CIEND``/``CILEN``),
        and VCF 4.5 per-ALT ``IMPRECISE`` resolution. The loader keeps the
        original mapping in metadata.
    """
    if info is None or count == 1:
        return info
    selected = dict(info)
    lengths = selected.get("SVLEN")
    if isinstance(lengths, (tuple, list)) and len(lengths) == count:
        selected["SVLEN"] = lengths[index]
    else:
        # A lone length on a multiallelic row cannot identify an anchor.
        selected.pop("SVLEN", None)
    claims = selected.get("SVCLAIM")
    if claims is not None:
        if isinstance(claims, (tuple, list)) and len(claims) == count:
            selected["SVCLAIM"] = claims[index]
        else:
            raise ValueError("INFO/SVCLAIM requires one value per ALT allele")
    for key in ("INSSEQ", "SVINSSEQ"):
        values = selected.get(key)
        if isinstance(values, (tuple, list)) and len(values) == count:
            selected[key] = values[index]
    for key in _CI_KEYS:
        values = selected.get(key)
        if isinstance(values, (tuple, list)) and len(values) == 2 * count:
            selected[key] = values[2 * index:2 * index + 2]
    if _alt_is_explicitly_precise(info, index, count):
        selected.pop("IMPRECISE", None)
    return selected


# Copy-number ALT, captured separately from the generic symbolic regex
# so we can pull the integer out of ``CN0`` / ``CN3`` etc. into a typed
# field. ``<CNV>`` (no number) is matched here too with copy_number=None.
_CN_TOKEN_RE = re.compile(r"^CN(?P<n>\d*)$")


def is_compound_type(label: str) -> bool:
    """Recognize Sniffles compound labels without picking one of their components."""
    return label == "INVDUP" or (
        "/" in label and all(part in {"DEL", "DUP", "INS", "INV", "INVDUP"}
                             for part in label.split("/")))


def allele_writers(info: Mapping[str, Any] | None, vcf_sources: tuple[str, ...]) -> tuple[str, ...]:
    """Identify VCF writers from the row method and source declarations."""
    method = _extract_info(info, "SVMETHOD")
    methods = method if isinstance(method, (list, tuple)) else (method,)
    return tuple(s.lower() for s in (*methods, *vcf_sources) if isinstance(s, str))


def uses_shifted_pbsv_ref(info: Mapping[str, Any] | None, vcf_sources: tuple[str, ...]) -> bool:
    """Recognize pbsv 2.0.1, preferring a record's method to merged file headers."""
    writers = allele_writers(info, () if _extract_info(info, "SVMETHOD") else vcf_sources)
    return any(re.match(r"pbsv\s+v?2\.0\.1(?:\s|$)", w) for w in writers)


def resolved_sv_type(
        ref: str, alt: str, info: Mapping[str, Any] | None, vcf_sources: tuple[str, ...],
        start: int,
) -> str | None:
    """Recognize literal SV alleles without reinterpreting ordinary ambiguous bases."""
    # pbsv 2.0.1 fetched padding one base ahead of the reported
    # insertion junction. Require a consistent, length-resolved allele.
    if (len(ref) == 1 and ref.upper() in {"A", "C", "G", "T"}
            and len(alt) > 1 and alt[0].upper() == ref.upper()
            and re.fullmatch("[ACGTNacgtn]+", alt)
            and (_string_info(info, "SVTYPE") or "").upper() == "INS"
            and uses_shifted_pbsv_ref(info, vcf_sources)):
        if _end_info(info) != start or _int_info(info, "SVLEN") != len(alt) - 1:
            raise ValueError("Legacy pbsv INS requires END=POS and SVLEN=len(ALT)-1")
        return "INS"
    # pbsv 2.0.1 emitted the deleted bases at POS+1..END as REF,
    # repeating their first base as ALT. Ordinary padded deletions
    # instead have END-POS == len(REF)-1 (#895).
    if (len(ref) > 1 and len(alt) == 1 and alt.upper() == ref[0].upper()
            and (_string_info(info, "SVTYPE") or "").upper() == "DEL"
            and uses_shifted_pbsv_ref(info, vcf_sources)):
        end, length = _end_info(info), _int_info(info, "SVLEN")
        if end == start + len(ref) or length == -len(ref):
            if end != start + len(ref) or length != -len(ref):
                raise ValueError("Legacy pbsv DEL requires END and SVLEN to agree with the full REF")
            return "DEL"
    insertion = ref in ("N", "n") and re.fullmatch("[ACGTNacgtn]+", alt) is not None
    deletion = (alt in ("N", "n") and len(ref) > 1
                and re.fullmatch("[ACGTNacgtn]+", ref) is not None)
    if not (insertion or deletion):
        return None
    label = (_string_info(info, "SVTYPE") or "").upper()
    if insertion and label == "INS":
        return "INS"
    # Sniffles 1 writes the read sequence opposite N. SURVIVOR can
    # retain those alleles but shorten a compound label to its first type.
    # A row method is more specific than a merged file's source list.
    writers = allele_writers(info, () if _extract_info(info, "SVMETHOD") else vcf_sources)
    if not any(re.match(r"(sniffles|survivor)(?:$|[ _-]?v?1(?:\.|$))", w) for w in writers):
        return None
    if deletion and label == "DEL":
        return "DEL"
    if is_compound_type(label) or (insertion and label == "DUP"):
        return "CPX"
    return None


def parse_symbolic_alt(
        contig: str,
        start: int,
        ref: str,
        alt: str,
        info: Optional[Mapping[str, Any]] = None,
        genome=None,
        normalize_contig_names: bool = True,
        convert_ucsc_contig_names: Optional[bool] = None,
        chrm_is_rcrs: bool = False,
        *,
        vcf_sources: tuple[str, ...] = (),
) -> Optional[StructuralVariant]:
    """Parse a symbolic ALT, breakend or sequence-resolved structural allele.

    Returns a :class:`StructuralVariant` or ``None`` for other alleles.

    ``info`` is an optional mapping (e.g. a ``pyvcf`` INFO dict) that
    may carry ``END``, ``SVTYPE``, ``CIPOS``, ``CIEND``, ``MATEID``,
    etc. Literal alleles require a structural label. Local deletions,
    duplications, inversions and complex records require END.

    ``normalize_contig_names``, ``convert_ucsc_contig_names`` and
    ``chrm_is_rcrs`` mean the same as for :class:`~varcode.Variant` and
    apply to both ``contig`` and a breakend's mate contig. The VCF loader
    forwards its own settings.

    Consumed INFO fields must have valid scalar types; CIPOS/CIEND must be
    ordered pairs for this ALT. Malformed values raise ValueError. A singleton
    list is accepted for scalar fields. Missing confidence intervals remain
    unknown. An explicit IMPRECISE flag is retained as ``info["imprecise"]``
    even without confidence intervals.

    ``vcf_sources`` contains the VCF header's ``##source`` values. For REF=N
    insertions, retain the complete ALT from placeholder writers. Otherwise
    remove a shared leading N from the assembly only when an exact SVLEN
    confirms VCF padding. The original allele is always retained.

    For pbsv 2.0.1 literal insertions with concrete REF, END=POS and
    SVLEN=len(ALT)-1, the padding base comes from POS+1. Keep the
    insertion at POS and record the one-based REF position in info.

    Legacy Sniffles and SURVIVOR deletions with ALT=N require an explicit
    END. Complex variants retain both labels without inferring a junction.
    """
    if not alt:
        return None

    precision = {"imprecise": True} if _extract_info(info, "IMPRECISE") else {}
    svclaim = _svclaim_info(info)
    claim_info = {"svclaim": svclaim} if svclaim is not None else {}
    resolved = resolved_sv_type(ref, alt, info, vcf_sources, start)
    m = _SYMBOLIC_RE.match(alt)
    if m or resolved:
        token = m.group(1).upper() if m else resolved
        assert token is not None
        # Top-level type is the first colon-delimited token; e.g.
        # ``INS:ME:ALU`` → ``INS``. The rest stays in ``info`` under
        # the custom ``symbolic_subtype`` key.
        top, _, subtype = token.partition(":")

        # Copy-number alleles: <CN0>, <CN1>, <CN2>, ..., <CNV>. We collapse
        # to sv_type="CNV" but preserve the integer count separately so
        # downstream code can distinguish a deletion (CN0 / CN1 in a
        # diploid) from a duplication (CN3+) without re-parsing the ALT.
        copy_number = None
        cn_match = _CN_TOKEN_RE.match(top)
        if cn_match:
            cn_digits = cn_match.group("n")
            if cn_digits:
                copy_number = int(cn_digits)
            top = "CNV"

        svtype_from_info = _string_info(info, "SVTYPE")
        label = (svtype_from_info or "").upper()
        if "/" in top and not is_compound_type(top):
            return None
        if is_compound_type(top) or is_compound_type(label) or top == "CPX":
            # A merged record may say ALT=<DEL/INV> and SVTYPE=DEL.
            # Neither label establishes a specific sequence of edits.
            subtype = token if m else None
            top = "CPX"
        else:
            if top not in SV_TYPES:
                subtype = token
                top = "BND"
            if label in SV_TYPES:
                top = label

        raw_end = _end_info(info)
        if top == "CPX" or resolved == "DEL":
            chr2 = _string_info(info, "CHR2")
            if chr2 and normalize_contig_name(chr2) != normalize_contig_name(contig):
                raise ValueError("A local %s requires CHR2 to match CHROM" % top)
        ci_start = _confidence_interval(info, "CIPOS")
        ci_end = _confidence_interval(info, "CIEND")
        ci_len = _confidence_interval(info, "CILEN")

        # Symbolic inter-chromosomal / breakend calls (e.g. Sniffles2/Delly
        # <TRA> with INFO/CHR2 + POS2 or END) place the mate coordinate in
        # POS2/END rather than a span end on the local contig (#877).
        mate_contig = None
        mate_start = None
        if top == "BND":
            chr2 = _string_info(info, "CHR2")
            if chr2 is not None:
                mate_contig = chr2
                pos2 = _int_info(info, "POS2")
                mate_start = pos2 if pos2 is not None else raw_end
                end = int(start)
            else:
                end = raw_end if raw_end is not None else int(start)
        elif top in {"DEL", "DUP", "INV", "CNV"} and resolved != "DEL":
            svlen = _int_info(info, "SVLEN")
            resolved_end = symbolic_span_end(top, int(start), svlen, raw_end)
            end = resolved_end if resolved_end is not None else int(start)
        else:
            end = raw_end if raw_end is not None else int(start)

        # Inserted-sequence hint for INS rows. Long-read callers ship
        # the assembled inserted sequence as INSSEQ (Manta) or
        # SVINSSEQ (some Sniffles/PBSV variants). Both are accepted;
        # the resolved sequence flows through StructuralVariant's
        # ``alt_assembly`` slot, where the SV annotator already prefers
        # it over inferring from breakpoint coordinates alone.
        sv_info: dict[str, Any] = {**precision, **claim_info}
        alt_assembly = None
        if resolved == "INS":
            end = int(start)
            alt_assembly = alt.upper()
            if ref.upper() != "N":
                sv_info["ref_start"] = int(start) + 1
                alt_assembly = alt_assembly[1:]
            elif (len(alt) > 1 and alt_assembly.startswith("N")
                    and not _extract_info(info, "IMPRECISE")
                    and not any(writer.startswith(("severus", "sniffles", "survivor"))
                                for writer in allele_writers(info, vcf_sources))
                    and _int_info(info, "SVLEN") == len(alt) - 1):
                alt_assembly = alt_assembly[1:]
        if top == "INS":
            length, primary, alternate = insertion_evidence(info)
            alt_assembly = alt_assembly or primary or alternate
            if length is not None and (not alt_assembly or length != len(alt_assembly)):
                sv_info["SVLEN"] = length
            # Keep the caller's preferred assembly, but retain disagreements
            # so a downstream conversion cannot claim an exact allele.
            for name, sequence in (("INSSEQ", primary), ("SVINSSEQ", alternate)):
                if sequence and alt_assembly and sequence != alt_assembly and sequence.upper() != alt_assembly.upper():
                    sv_info[name] = sequence

        if top == "CPX":
            if svtype_from_info:
                sv_info["svtype"] = svtype_from_info
            if raw_end is None or raw_end < int(start):
                raise ValueError("A complex SV requires END at or after POS")
        if subtype:
            sv_info["symbolic_subtype"] = subtype
        if copy_number is not None:
            sv_info["copy_number"] = copy_number
        ct = _string_info(info, "CT")
        if ct is not None:
            sv_info["connection_type"] = ct
        strands = _strands_info(info)
        if strands is not None:
            sv_info["strands"] = strands

        # VCF symbolic POS is the retained padding base before the event.
        # Keep record/junction coordinates unchanged; span consumers already
        # use affected_start/end for paired breakends (#404).
        affected_start = None
        if top in {"DEL", "DUP", "INV", "CNV"}:
            if int(end) <= int(start):
                raise ValueError("A symbolic %s requires SVLEN or END greater than POS" % top)
            affected_start = int(start) + 1

        return StructuralVariant(
            contig=contig,
            start=int(start),
            end=int(end),
            affected_start=affected_start,
            sv_type=top,
            alt=alt,
            ref=ref or "N",
            mate_contig=mate_contig,
            mate_start=mate_start,
            alt_assembly=alt_assembly,
            ci_start=ci_start,
            ci_end=ci_end,
            ci_len=ci_len,
            info=sv_info,
            genome=genome,
            normalize_contig_names=normalize_contig_names,
            convert_ucsc_contig_names=convert_ucsc_contig_names,
            chrm_is_rcrs=chrm_is_rcrs,
        )

    # Breakend: t[CHROM:POS[ etc. Four orientation shapes per §5.4.
    m = _BREAKEND_RE.match(alt)
    if m:
        prefix = m.group("prefix")
        suffix = m.group("suffix")
        open_br = m.group("open")
        close_br = m.group("close")
        mate_contig = m.group("mate_contig")
        mate_pos = int(m.group("mate_pos"))
        # Two-letter orientation token captures which side the REF
        # base is on (prefix = joined-after, suffix = joined-before)
        # and the bracket direction (mate strand).
        orientation = open_br + close_br
        # One record is one breakend, even when the caller labels it
        # SVTYPE=DEL / DUP / INV: that label describes the event both
        # halves make together, which
        # :func:`~varcode.transforms.pair_breakends` builds from the
        # pair. The label rides along in ``info`` for it to read.
        bnd_info = {
            **precision,
            **claim_info,
            "mateid": _string_info(info, "MATEID"),
            "parid": _string_info(info, "PARID"),
            "bnd_anchor": prefix or suffix,
            "svtype": _string_info(info, "SVTYPE"),
        }
        ct = _string_info(info, "CT")
        if ct is not None:
            bnd_info["connection_type"] = ct
        strands = _strands_info(info)
        if strands is not None:
            bnd_info["strands"] = strands
        return StructuralVariant(
            contig=contig,
            start=int(start),
            end=int(start),
            sv_type="BND",
            alt=alt,
            ref=ref or "N",
            mate_contig=mate_contig,
            mate_start=mate_pos,
            mate_orientation=orientation,
            ci_start=_confidence_interval(info, "CIPOS"),
            ci_end=_confidence_interval(info, "CIEND"),
            ci_len=_confidence_interval(info, "CILEN"),
            info=bnd_info,
            genome=genome,
            normalize_contig_names=normalize_contig_names,
            convert_ucsc_contig_names=convert_ucsc_contig_names,
            chrm_is_rcrs=chrm_is_rcrs,
        )

    # Single breakend: ``.ACGT`` / ``ACGT.``. There's no mate to point
    # at, so it's a BND with ``mate_contig=None``, which the annotator
    # treats like a breakend into intergenic space.
    m = _SINGLE_BREAKEND_RE.match(alt)
    if m:
        return StructuralVariant(
            contig=contig,
            start=int(start),
            end=int(start),
            sv_type="BND",
            alt=alt,
            ref=ref or "N",
            ci_start=_confidence_interval(info, "CIPOS"),
            ci_end=_confidence_interval(info, "CIEND"),
            ci_len=_confidence_interval(info, "CILEN"),
            info={**precision, **claim_info, "single_breakend": True,
                  "bnd_anchor": (m.group("joined_before")
                                 or m.group("joined_after")),
                  "svtype": _string_info(info, "SVTYPE")},
            genome=genome,
            normalize_contig_names=normalize_contig_names,
            convert_ucsc_contig_names=convert_ucsc_contig_names,
            chrm_is_rcrs=chrm_is_rcrs,
        )

    # Spanning-deletion placeholder. VCF 4.2+ uses ``*`` to mean "this
    # position is covered by a deletion recorded on another row".
    # We drop these like before — there's no SV object to construct.
    return None
