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


"""MATEID-paired breakend merging transform (:func:`pair_breakends`)."""

from __future__ import annotations

import warnings

from ..contigs import allele_contig
from ..genotype import Genotype, genotypes_compatible_for_alt
from ..structural_variant import StructuralVariant
from ..variant_collection import RecordMetadataDict, VariantCollection

__all__ = ["pair_breakends"]


def _is_breakend(variant):
    """A breakend row. Typed DEL / DUP / INV variants are events rather
    than records — :func:`pair_breakends` builds those from two
    breakends — so they never pair again."""
    return getattr(variant, "sv_type", None) == "BND"


def _mate_reference(variant):
    """Return the MATEID/PARID string for a BND variant, or ``None``.

    Looks in the variant's ``info`` dict for ``mateid`` / ``MATEID`` /
    ``parid`` / ``PARID`` — the SV parser writes the lowercase form;
    callers constructing variants directly may use either.
    """
    info = getattr(variant, "info", None) or {}
    for key in ("mateid", "MATEID", "parid", "PARID"):
        value = info.get(key)
        if value is None or value == ".":
            continue
        if isinstance(value, (list, tuple)):
            if not value:
                continue
            value = value[0]
        return str(value)
    return None


def compatible_breakends(a, b):
    """Check reciprocal loci, retained sides and positional confidence.

    VCF 4.5 allows a remote ALT anchor to differ from its mate's POS
    within microhomology. A PARID alone describes the other side of the
    original cut, so require exact reciprocal ALTs for legacy PARID pairs.
    """
    if a.reference_name != b.reference_name or not a.junctions or not b.junctions:
        return False
    if getattr(a.genome, "sequence_sha256", None) != getattr(b.genome, "sequence_sha256", None):
        return False
    legacy = any(not (v.info.get("mateid") or v.info.get("MATEID")) for v in (a, b))
    for local, other in ((a, b), (b, a)):
        end = local.junctions[0][0]
        remote = other.junctions[0][1]
        if (allele_contig(end.contig, local.reference_name, local.chrm_is_rcrs)
                != allele_contig(remote.contig, other.reference_name, other.chrm_is_rcrs)):
            return False
        if end.keeps != remote.keeps or end.keeps is None:
            return False
        if end.position != remote.position:
            low, high = local.ci_start or (0, 0)
            lo, hi = other.ci_end or (0, 0)
            offset = remote.position - end.position
            if legacy or offset + hi < low or offset + lo > high:
                return False
    return True


def endpoint_confidence(local, other, position):
    """Envelope both descriptions of one anchor, relative to its stored position."""
    if local.ci_start is None and other.ci_end is None:
        return None
    offsets = [base + delta - position
               for base, interval in ((local.start, local.ci_start), (other.mate_start, other.ci_end))
               for delta in (interval or (0, 0))]
    return min(offsets), max(offsets)


def _merge_alt_assembly(a, b, a_id, b_id):
    """Pick the combined variant's ``alt_assembly`` from the two halves.

    None+None -> None; one populated -> that one; both equal -> shared;
    both different -> warn and take A's (deterministic via lex source
    ordering).
    """
    aa, ba = a.alt_assembly, b.alt_assembly
    if aa is None and ba is None:
        return None
    if aa is None:
        return ba
    if ba is None:
        return aa
    if aa == ba:
        return aa
    warnings.warn(
        "pair_breakends: paired BND rows %r and %r carry different "
        "alt_assembly sequences; keeping %r's. Inspect "
        "combined.source_variants for both originals."
        % (a_id, b_id, a_id),
        stacklevel=3)
    return aa


def _merge_info(a, b, a_id, b_id):
    """Merge two BND halves' ``info`` dicts into the combined variant's.

    Per-key rules:
      * Both halves agree -> agreed value.
      * Exactly one half has it -> that value.
      * Both halves disagree -> A's value (log at debug-warning level
        if it's a non-trivial field; agree-or-warn would be
        configurable later if needed).

    ``paired_with`` is added pointing at B's row ID for round-trip
    debugging — same info reachable via ``source_variants``, but cheap
    enough to keep as a first-class hint.
    """
    a_info = dict(a.info or {})
    b_info = dict(b.info or {})
    merged = {}
    all_keys = set(a_info) | set(b_info)
    for key in all_keys:
        if key in ("mateid", "MATEID", "parid", "PARID"):
            # The mate pointers no longer apply to the combined row.
            continue
        if key in a_info and key in b_info:
            if a_info[key] == b_info[key]:
                merged[key] = a_info[key]
            else:
                merged[key] = a_info[key]
        elif key in a_info:
            merged[key] = a_info[key]
        else:
            merged[key] = b_info[key]
    if b_id is not None:
        merged["paired_with"] = b_id
    return merged


def _build_combined(a, b, a_id, b_id):
    """Construct the combined ``StructuralVariant`` for a paired BND.

    A is the lex-earlier source row by VCF ID. The combined variant's
    primary endpoint and remote ALT anchor follow A. The latter may
    differ from B's POS within microhomology.
    """
    from ..structural_variant import typed_event_details_from_breakends
    mate_contig, mate_start = a.mate_contig, a.mate_start
    # When both halves carry the same DEL / DUP / INV label from their
    # caller and their kept sides fit it, the pair describes that event
    # and the combined row spans it. Otherwise it stays a breakend at
    # A's position.
    typed = typed_event_details_from_breakends(a, b)
    ci_start = endpoint_confidence(a, b, a.start)
    ci_end = endpoint_confidence(b, a, mate_start)
    if typed:
        sv_type, start, end, affected_start, affected_end = typed
        # Typed spans are genomic low to high, independent of VCF ID order.
        if a.start > b.start:
            ci_start, ci_end = ci_end, ci_start
    else:
        sv_type, start, end = "BND", a.start, a.start
        affected_start, affected_end = start, end
    return StructuralVariant(
        contig=a.contig,
        start=start,
        end=end,
        affected_start=affected_start,
        affected_end=affected_end,
        sv_type=sv_type,
        alt=a.symbolic_alt,
        ref=a.ref,
        mate_contig=mate_contig,
        mate_start=mate_start,
        mate_orientation=a.mate_orientation,
        ci_start=ci_start,
        ci_end=ci_end,
        source_variants=(a, b),
        alt_assembly=_merge_alt_assembly(a, b, a_id, b_id),
        info=_merge_info(a, b, a_id, b_id),
        genome=a.genome,
        normalize_contig_names=False,
        chrm_is_rcrs=a.chrm_is_rcrs,
    )


def _merge_sample_info(a_sample, b_sample, a_id, b_id, *, a_alt_index=1, b_alt_index=1):
    """Merge per-sample dicts across paired breakend halves (#985)."""
    if a_sample is None and b_sample is None:
        return None
    if a_sample is None:
        return dict(b_sample)
    if b_sample is None:
        return dict(a_sample)
    merged = {}
    for sample_name in set(a_sample) | set(b_sample):
        a_fields = a_sample.get(sample_name) or {}
        b_fields = b_sample.get(sample_name) or {}
        a_raw, b_raw = a_fields.get("GT"), b_fields.get("GT")
        if a_raw is not None and b_raw is not None and not genotypes_compatible_for_alt(
            Genotype.from_sample_info(a_fields), a_alt_index,
            Genotype.from_sample_info(b_fields), b_alt_index,
        ):
            raise ValueError(
                "pair_breakends: paired BND rows %r and %r disagree on genotype for "
                "sample %r (%r vs %r). Drop one half before pairing if intentional."
                % (a_id, b_id, sample_name, a_raw, b_raw)
            )
        out_fields = dict(a_fields)
        for key, value in b_fields.items():
            out_fields.setdefault(key, value)
        merged[sample_name] = out_fields
    return merged


def _merge_filter(a_filter, b_filter):
    """Union the two halves' FILTER sets — the stricter filter wins.

    VCF FILTER comes through as a list, a string, or ``None``/``PASS``.
    Normalize to a sorted tuple; ``PASS``-only stays ``("PASS",)``;
    any non-PASS label demotes the row.
    """
    def _norm(f):
        if f is None:
            return frozenset()
        if isinstance(f, (list, tuple, set, frozenset)):
            tokens = [str(x) for x in f if x]
        else:
            tokens = [t for t in str(f).split(";") if t]
        return frozenset(tokens) - {"PASS", ".", ""}
    union = _norm(a_filter) | _norm(b_filter)
    if not union:
        return ["PASS"]
    return sorted(union)


def _merge_metadata(a_meta, b_meta, a_id, b_id):
    """Build the combined variant's per-source metadata entry."""
    if a_meta is None and b_meta is None:
        return None
    a_meta = a_meta or {}
    b_meta = b_meta or {}
    qual_a = a_meta.get("qual")
    qual_b = b_meta.get("qual")
    if qual_a is not None and qual_b is not None:
        qual = min(qual_a, qual_b)
    else:
        qual = qual_a if qual_a is not None else qual_b
    a_alt_index = 1 + (a_meta.get("alt_allele_index") or 0)
    b_alt_index = 1 + (b_meta.get("alt_allele_index") or 0)
    return {
        "id": a_id,
        "qual": qual,
        "filter": _merge_filter(a_meta.get("filter"), b_meta.get("filter")),
        "info": _merge_info_from_metadata(a_meta.get("info"),
                                          b_meta.get("info"),
                                          a_id, b_id),
        "sample_info": _merge_sample_info(a_meta.get("sample_info"),
                                          b_meta.get("sample_info"),
                                          a_id, b_id,
                                          a_alt_index=a_alt_index,
                                          b_alt_index=b_alt_index),
        "alt_allele_index": a_meta.get("alt_allele_index"),
    }


def _merge_info_from_metadata(a_info, b_info, a_id, b_id):
    """Merge metadata-level INFO dicts. Same rules as ``_merge_info``
    but operating on the dict captured at VCF load time (which may be
    richer than the slim ``StructuralVariant.info``)."""
    if a_info is None and b_info is None:
        return None
    a_info = dict(a_info or {})
    b_info = dict(b_info or {})
    merged = {}
    for key in set(a_info) | set(b_info):
        if key in ("MATEID", "PARID"):
            continue
        if key in a_info and key in b_info:
            merged[key] = a_info[key]
        elif key in a_info:
            merged[key] = a_info[key]
        else:
            merged[key] = b_info[key]
    merged["paired_with"] = b_id
    return merged


def pair_breakends(vc):
    """Merge MATEID-paired BND rows into a single combined
    ``StructuralVariant`` per rearrangement event. (reduces)

    For each pair of :class:`~varcode.StructuralVariant` rows where
    row A's ``MATEID`` references row B's VCF ID (and vice versa),
    emit one combined row carrying both endpoints. The combined
    variant's ``source_variants`` attribute holds the two originals.

    Non-BND variants, single-row TRA, and single-ended BNDs (no
    ``MATEID``) pass through unchanged with ``source_variants=()``.

    Pairing rules:

    * Primary key: ``MATEID`` field on each variant's ``info`` dict
      against the VCF row ID stored in the collection's source
      metadata within one source file. Both records must describe
      reciprocal ends and orientations within their confidence intervals.
    * A legacy PARID pair requires exact reciprocal coordinates and sides.
    * Symmetric: row A's ``MATEID`` must equal row B's ID and row B's
      ``MATEID`` must equal row A's ID. Asymmetric references are
      warned and left unpaired.
    * If a ``MATEID`` points to an ID not present in this collection
      (filtered out, chunked load), a warning is emitted and the
      variant passes through unpaired.
    * If three or more rows share a ``MATEID`` group, the whole group
      is left unpaired with a warning (pairing is ambiguous).
    * Already-paired input (``source_variants`` non-empty) passes
      through unchanged — :func:`pair_breakends` is idempotent.

    Metadata merge for paired rows:

    * Genotype: both halves must agree on the per-sample ``GT``. The
      combined variant inherits the shared genotype. Disagreement
      raises :class:`ValueError`.
    * ``alt_assembly``: if exactly one half carries an assembled
      sequence, the combined variant inherits it. If both differ,
      A's wins (deterministic via lex source-ID ordering) with a
      warning.
    * ``filter``: union of both halves' FILTER tokens; ``PASS`` is
      dropped if any non-PASS label is present (stricter wins).
    * ``qual``: minimum of the two halves' quality scores.
    * Other INFO fields: prefer A's; the other half is reachable
      via ``combined.source_variants``.

    Parameters
    ----------
    vc : VariantCollection
        Input collection. May contain a mix of structural and
        non-structural variants.

    Returns
    -------
    VariantCollection
        A new collection. SV rows that were halves of paired BNDs
        are replaced by combined rows; everything else (including
        SNVs/indels/MNVs and unpaired SVs) passes through.
    """
    # VCF IDs are file-local. A union can also collapse an equal row
    # across files, losing the one-to-one association with a mate pointer.
    variant_to_id = {}
    ambiguous = set()
    id_to_variants = {}
    for path, by_variant in vc.source_to_metadata_dict.items():
        for variant in vc:
            row_id = (by_variant.get(variant) or {}).get("id")
            if row_id in (None, ".", ""):
                continue
            key = (path, str(row_id))
            if id(variant) in variant_to_id:
                if _is_breakend(variant) and _mate_reference(variant):
                    warnings.warn("pair_breakends: BND in multiple sources left unpaired. "
                                  "Pair each file before taking the union.", stacklevel=2)
                ambiguous.add(id(variant))
            else:
                variant_to_id[id(variant)] = key
            id_to_variants.setdefault(key, []).append(variant)
    for identity in ambiguous:
        del variant_to_id[identity]

    # Equal alleles can have different IDs and mate pointers. Index by
    # instance throughout, including when two pairs produce equal events.
    # For each BND variant, what does it claim as its mate?
    bnd_to_mateid = {}
    for variant in vc:
        if not _is_breakend(variant):
            continue
        if getattr(variant, "source_variants", ()):
            continue
        mate_id = _mate_reference(variant)
        own = variant_to_id.get(id(variant))
        if mate_id is None or own is None:
            continue
        bnd_to_mateid[id(variant)] = (own[0], mate_id)

    # How many rows reference each ID as their mate? An ID with
    # in-degree > 1 indicates ambiguity — a clean pair requires the
    # MATEID pointer to be 1:1.
    mate_in_degree = {}
    for mate_id in bnd_to_mateid.values():
        mate_in_degree[mate_id] = mate_in_degree.get(mate_id, 0) + 1

    # Walk BND variants and resolve each to one of: paired (with a
    # specific mate variant), ambiguous (skip with warning naming the
    # connected component), missing-mate (warn), asymmetric (warn).
    replacement = {}     # original variant -> combined variant
    processed = set()    # variants whose pairing decision is final
    ambiguity_warned = set()   # connected-component ids already warned about

    def _component_ids(seed_id):
        """Connected component of mate references reachable from
        ``seed_id``. Used to produce one warning per ambiguous group
        rather than one per row."""
        visited = set()
        stack = [seed_id]
        while stack:
            node = stack.pop()
            if node in visited:
                continue
            visited.add(node)
            # Outgoing: variants whose ID is `node` -- find their mateids.
            for v in id_to_variants.get(node, ()):
                mid = bnd_to_mateid.get(id(v))
                if mid is not None and mid not in visited:
                    stack.append(mid)
            # Incoming: any mateid pointing AT `node`.
            for key, mid in bnd_to_mateid.items():
                if mid == node:
                    own = variant_to_id.get(key)
                    if own is not None and own not in visited:
                        stack.append(own)
        return visited

    for variant in vc:
        if not _is_breakend(variant):
            continue
        if id(variant) in processed:
            continue
        if getattr(variant, "source_variants", ()):
            continue
        own_id = variant_to_id.get(id(variant))
        if own_id is None:
            continue
        mate_id = bnd_to_mateid.get(id(variant))
        if mate_id is None:
            continue
        if mate_id not in id_to_variants:
            warnings.warn(
                "pair_breakends: BND %r references MATEID/PARID %r "
                "which is not in this collection; left unpaired. "
                "This typically means the mate row was filter-dropped "
                "or split across chunked loads."
                % (own_id, mate_id),
                stacklevel=2)
            processed.add(id(variant))
            continue
        # Identify BND rows at own_id and mate_id (a multiallelic VCF row can
        # share its ID with a non-BND sibling allele such as an SNV).
        own_bnds = [v for v in id_to_variants[own_id] if _is_breakend(v)]
        mate_candidates = [v for v in id_to_variants[mate_id] if _is_breakend(v)]
        if not mate_candidates:
            warnings.warn(
                "pair_breakends: BND %r references MATEID %r but that "
                "ID is held by a non-BND variant; left unpaired."
                % (own_id, mate_id),
                stacklevel=2)
            processed.add(id(variant))
            continue
        # Ambiguity: multiple BND alleles share an ID or this variant or its
        # claimed mate has incoming mate-degree > 1, meaning at least one other
        # row also points at the same target. Whole connected component is unsafe.
        if (len(own_bnds) != 1 or len(mate_candidates) != 1
                or mate_id == own_id or mate_in_degree.get(own_id, 0) > 1
                or mate_in_degree.get(mate_id, 0) > 1):
            component = _component_ids(own_id)
            component_key = frozenset(component)
            if component_key not in ambiguity_warned:
                ambiguity_warned.add(component_key)
                warnings.warn(
                    "pair_breakends: BND ID group %r has ambiguous "
                    "MATEID/PARID references (at least one ID is "
                    "referenced by more than one row); left unpaired. "
                    "Each rearrangement should produce exactly two BND "
                    "rows with 1:1 mate pointers."
                    % sorted(component),
                    stacklevel=2)
            # Mark every variant in the component as processed so we
            # don't re-warn from a different vantage point.
            for cid in component:
                for v in id_to_variants.get(cid, ()):
                    processed.add(id(v))
            continue
        mate = mate_candidates[0]
        # Symmetric check: mate must point back at us.
        if bnd_to_mateid.get(id(mate)) != own_id:
            warnings.warn(
                "pair_breakends: BND %r mate reference is asymmetric "
                "(this row -> %r but mate -> %r); left unpaired."
                % (own_id, mate_id, bnd_to_mateid.get(id(mate))),
                stacklevel=2)
            processed.add(id(variant))
            processed.add(id(mate))
            continue
        if not compatible_breakends(variant, mate):
            warnings.warn(
                f"pair_breakends: incompatible breakend loci or orientations "
                f"for {own_id!r} and {mate_id!r}, left unpaired.", stacklevel=2)
            processed.update((id(variant), id(mate)))
            continue
        # Clean pair.
        a, b = sorted([variant, mate], key=lambda v: variant_to_id[id(v)])
        a_id = variant_to_id[id(a)][1]
        b_id = variant_to_id[id(b)][1]
        combined = _build_combined(a, b, a_id, b_id)
        replacement[id(a)] = combined
        replacement[id(b)] = combined
        processed.add(id(a))
        processed.add(id(b))

    if not replacement:
        return vc

    # Build output VC. Pass-through variants land first-occurrence; paired
    # variants are replaced by their combined variant the first time either
    # half is encountered, then the second half is skipped to preserve
    # ordering and cardinality.
    out_variants = []
    emitted_combined = set()
    for variant in vc:
        combined = replacement.get(id(variant))
        if combined is None:
            out_variants.append(variant)
            continue
        if id(combined) in emitted_combined:
            continue
        emitted_combined.add(id(combined))
        out_variants.append(combined)

    # Build output metadata. Pass-through variants reuse the existing
    # metadata entries by reference; combined variants get a freshly
    # merged entry written to every source path that contained either
    # half.
    out_metadata = {}
    for path, by_variant in vc.source_to_metadata_dict.items():
        records = []
        for variant in out_variants:
            if id(variant) in emitted_combined:
                a, b = variant.source_variants
                if variant_to_id[id(a)][0] != path:
                    continue
                meta = _merge_metadata(
                    by_variant.get(a), by_variant.get(b),
                    variant_to_id[id(a)][1], variant_to_id[id(b)][1])
                # Raw INFO offsets cannot be copied from one end to the other.
                if meta and meta["info"] is not None:
                    for key, ci in (("CIPOS", variant.ci_start), ("CIEND", variant.ci_end)):
                        if ci is None:
                            meta["info"].pop(key, None)
                        else:
                            meta["info"][key] = list(ci)
                records.append((variant, meta))
            elif variant in by_variant:
                records.append((variant, by_variant[variant]))
        out_metadata[path] = RecordMetadataDict.from_records(records, distinct=vc.distinct)

    return VariantCollection(
        variants=out_variants,
        distinct=vc.distinct,
        sort_key=vc.sort_key,
        sources=vc.sources,
        declared_samples=vc.declared_samples,
        source_to_metadata_dict=out_metadata,
        spanning_deletion_records=vc.spanning_deletion_records,
    )
