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

"""Splice-site state and graph-valid mechanism enumeration on layouts."""

from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from typing import Any, Mapping, Optional

from .circular_origin import TranscriptFrame, exon_number_before_origin, origin_partners
from .effect_hypotheses import (
    SpliceAxis,
    SpliceOption,
    SpliceSiteKey,
    enumerate_splice_plans,
)
from .genomic_layout import SequenceUnavailable
from .errors import HypothesisLimitError
from .nucleotides import reverse_complement
from .transcript_layout import (
    DEFAULT_CRYPTIC_SPLICE_POLICY,
    build_exon_runs,
    enumerate_cryptic_boundaries,
)


_ACTIVE_VARIANT_INFO: ContextVar[Optional[Mapping[Any, Mapping[str, Any]]]] = ContextVar(
    "_ACTIVE_VARIANT_INFO", default=None
)


@contextmanager
def variant_info_scope(info_by_variant: Optional[Mapping[Any, Mapping[str, Any]]]):
    """Temporarily bind per-variant VCF INFO dicts for ML splice-score lookup."""
    if not info_by_variant:
        yield
        return
    token = _ACTIVE_VARIANT_INFO.set(info_by_variant)
    try:
        yield
    finally:
        _ACTIVE_VARIANT_INFO.reset(token)


def variant_info_for(variant: Any) -> Optional[Mapping[str, Any]]:
    """Return INFO metadata attached to ``variant`` or the active collection."""
    direct = getattr(variant, "info", None)
    if direct is not None and isinstance(direct, Mapping) and direct:
        return direct
    active = _ACTIVE_VARIANT_INFO.get()
    if active is not None:
        meta = active.get(variant)
        if isinstance(meta, Mapping):
            info = meta.get("info")
            if isinstance(info, Mapping) and info:
                return info
    return None


def _spliceai_raw_entries(info: Optional[Mapping[str, Any]]) -> tuple[str, ...]:
    if not info:
        return ()
    raw = info.get("SpliceAI")
    if raw is None:
        raw = info.get("SPLICEAI")
    if raw is None:
        return ()
    if isinstance(raw, str):
        parts = [p.strip() for p in raw.split(",") if p.strip()]
        return tuple(parts)
    if isinstance(raw, (list, tuple)):
        entries: list[str] = []
        for item in raw:
            if isinstance(item, str):
                entries.extend(p.strip() for p in item.split(",") if p.strip())
        return tuple(entries)
    return ()


def variant_has_ml_splice_info(variant: Any) -> bool:
    """Fast check for whether ``variant`` carries parseable SpliceAI INFO metadata."""
    return bool(_spliceai_raw_entries(variant_info_for(variant)))


def parse_spliceai_info(
    info: Optional[Mapping[str, Any]],
    variant: Any,
    transcript: Any,
) -> tuple[dict[str, Any], ...]:
    """Parse Illumina VCF ``INFO/SpliceAI`` scores into normalized splice signals.

    Per Illumina SpliceAI (``spliceai/utils.py``), ``DP_AG``, ``DP_AL``,
    ``DP_DG``, and ``DP_DL`` are signed genomic-forward offsets relative to
    the 1-based VCF ``POS`` (``genomic_position = pos + dp`` on both ``+``
    and ``-`` strands), marking the first exonic base for acceptors and the
    last exonic base for donors.
    """
    entries = _spliceai_raw_entries(info)
    if not entries:
        return ()
    gene_names = {
        str(x).upper()
        for x in (
            getattr(transcript, "gene_name", None),
            getattr(transcript, "gene_id", None),
            getattr(getattr(transcript, "gene", None), "name", None),
            getattr(getattr(transcript, "gene", None), "id", None),
        )
        if x
    }
    variant_alts = {
        str(x).upper()
        for x in (
            getattr(variant, "original_alt", None),
            getattr(variant, "trimmed_alt", None),
            getattr(variant, "alt", None),
        )
        if x
    }
    base_pos = getattr(variant, "original_start", None)
    if base_pos is None:
        base_pos = getattr(variant, "start", None)
    if base_pos is None:
        return ()
    base_pos = int(base_pos)

    signals: list[dict[str, Any]] = []
    for entry in entries:
        fields = entry.split("|")
        if len(fields) < 10:
            continue
        allele, symbol = fields[0].strip(), fields[1].strip()
        if (
            allele
            and allele != "."
            and variant_alts
            and not getattr(variant, "is_structural", False)
            and allele.upper() not in variant_alts
        ):
            continue
        if symbol and symbol != "." and gene_names and symbol.upper() not in gene_names:
            continue
        pairs = (
            ("acceptor", "gain", fields[2], fields[6]),
            ("acceptor", "loss", fields[3], fields[7]),
            ("donor", "gain", fields[4], fields[8]),
            ("donor", "loss", fields[5], fields[9]),
        )
        for side, kind, ds_raw, dp_raw in pairs:
            ds_s, dp_s = ds_raw.strip(), dp_raw.strip()
            if not ds_s or ds_s == "." or not dp_s or dp_s == ".":
                continue
            try:
                delta = float(ds_s)
                dp = int(dp_s)
            except ValueError:
                continue
            if delta <= 0.0:
                continue
            signals.append({
                "side": side,
                "kind": kind,
                "genomic_position": base_pos + dp,
                "delta_score": min(1.0, max(0.0, delta)),
                "source": "spliceai",
            })
    return tuple(signals)


def collect_ml_splice_signals(
    variants: Any,
    transcript: Any,
    layout: Any,
    policy: Any,
) -> tuple[dict[str, Any], ...]:
    """Gather normalized ML splice signals from VCF SpliceAI INFO and ``policy.splice_scorer``."""
    if not variants:
        return ()
    threshold = float(getattr(policy, "min_splice_delta", 0.2))
    scorer = getattr(policy, "splice_scorer", None)
    best: dict[tuple[str, str, int], dict[str, Any]] = {}

    def _ingest(raw_signals, default_source):
        if not raw_signals:
            return
        for sig in raw_signals:
            if not isinstance(sig, Mapping):
                continue
            side = sig.get("side")
            kind = sig.get("kind")
            pos = sig.get("genomic_position")
            delta = sig.get("delta_score")
            if side not in ("donor", "acceptor") or kind not in ("loss", "gain"):
                continue
            if isinstance(pos, bool) or not isinstance(pos, int):
                continue
            if isinstance(delta, bool) or not isinstance(delta, (int, float)):
                continue
            delta_f = float(delta)
            if delta_f < threshold or delta_f > 1.0:
                continue
            source = str(sig.get("source") or default_source)
            key = (side, kind, pos)
            prev = best.get(key)
            if prev is None or delta_f > prev["delta_score"]:
                best[key] = {
                    "side": side,
                    "kind": kind,
                    "genomic_position": pos,
                    "delta_score": delta_f,
                    "source": source,
                }

    for variant in variants:
        info = variant_info_for(variant)
        if info:
            _ingest(parse_spliceai_info(info, variant, transcript), "spliceai")
        if scorer is not None:
            _ingest(scorer(variant, transcript, layout), "splice_scorer")

    return tuple(
        sorted(
            best.values(),
            key=lambda s: (-s["delta_score"], s["side"], s["kind"], s["genomic_position"]),
        )
    )


@dataclass(frozen=True)
class SpliceSiteStatus:
    """State of one donor or acceptor on a realized genomic layout."""

    key: SpliceSiteKey
    run_key: tuple
    strength: str
    reason: str
    context: tuple = ()
    predicted_cryptic_sites: tuple = ()
    extra_evidence: tuple = ()


def _base(layout, offset):
    """Return base metadata, tolerating absent tier-0 sequence."""
    try:
        base, contig, position, kind = layout.base(offset)
    except SequenceUnavailable:
        base = None
        contig, position, kind = layout.origin(offset)
    return base, contig, position, kind


def _at_expected_origin(layout, offset, contig, position):
    if offset < 0 or offset >= layout.length:
        return False
    actual_contig, actual_position, kind = layout.origin(offset)
    return (
        actual_contig == contig
        and actual_position == position
        and kind not in ("inserted", "inverted"))


def _motif_changed(transcript, layout, offsets, canonical):
    """Compare edited bases with the annotated site, including GC/AT-AC.

    Annotation establishes an unedited site's existence even without genomic
    FASTA. Canonical bases are only a fallback for explicitly edited positions
    whose reference bases are unavailable, never a test of an unedited site.
    """
    for offset, fallback in zip(offsets, canonical):
        contig, position, kind = layout.origin(offset)
        if kind in ("reference", "duplicated"):
            continue
        base = _base(layout, offset)[0]
        reference = fallback
        # VCF REF is evidence even when no chromosome FASTA is attached.
        segment = layout.slice(offset, offset + 1).segments[0]
        source = segment.source_variant
        if source is not None and not getattr(source, "is_structural", False):
            source_offset = (
                layout.genomic(contig, position) - source.trimmed_base1_start)
            reference = source.trimmed_ref[source_offset:source_offset + 1] or fallback
            if transcript.on_backward_strand:
                reference = reverse_complement(reference)
        if layout.sequence_provider is not None:
            try:
                reference = layout.sequence_provider(contig, position, position)
            except SequenceUnavailable:
                pass
            else:
                if transcript.on_backward_strand:
                    reference = reverse_complement(reference)
        if base is not None and base.upper() != reference.upper():
            return True
    return False


def _site_context(layout, run, side):
    """Comparable sequence/origin context for coupling unchanged sites."""
    offsets = (range(run.layout_end - 3, run.layout_end + 6)
               if side == "donor" else
               range(run.layout_start - 3, run.layout_start + 1))
    return tuple(
        _base(layout, offset)[:3] if 0 <= offset < layout.length else None
        for offset in offsets)


def donor_status(transcript, layout, run):
    """Return ``(strength, reason)`` for an exon occurrence's donor."""
    backward = transcript.on_backward_strand
    direction = -1 if backward else 1
    expected = run.reference_start if backward else run.reference_end
    last_offset = run.layout_end - 1
    if layout.is_contiguous_reference_window(
            last_offset - 2, last_offset + 6,
            transcript.contig, "-" if backward else "+",
            last_offset, expected):
        return "intact", ""
    contig, position, _ = layout.origin(last_offset)
    if contig != transcript.contig or position != expected:
        return "lost", "exon end removed"
    canonical_offsets = (last_offset + 1, last_offset + 2)
    if not all(
            _at_expected_origin(
                layout, offset, transcript.contig,
                expected + direction * distance)
            for offset, distance in zip(canonical_offsets, (1, 2))):
        return "lost", "donor +1/+2 removed"
    if _motif_changed(transcript, layout, canonical_offsets, "GT"):
        return "lost", "donor motif changed"
    for distance in range(3, 7):
        offset = last_offset + distance
        if not _at_expected_origin(
                layout, offset, transcript.contig,
                expected + direction * distance):
            return "weak_intronic", "donor +%d changed" % distance
        if layout.origin(offset)[2] not in ("reference", "duplicated"):
            return "weak_intronic", "donor +%d changed" % distance
    for distance in range(3):
        offset = last_offset - distance
        if not _at_expected_origin(
                layout, offset, transcript.contig,
                expected - direction * distance):
            return "weak_exonic", "exonic donor region changed"
        if layout.origin(offset)[2] not in ("reference", "duplicated"):
            reason = (
                "last exon base changed" if distance == 0
                else "exonic donor region changed")
            return "weak_exonic", reason
    return "intact", ""


def acceptor_status(transcript, layout, run):
    """Return ``(strength, reason)`` for an exon occurrence's acceptor."""
    backward = transcript.on_backward_strand
    direction = -1 if backward else 1
    expected = run.reference_end if backward else run.reference_start
    first_offset = run.layout_start
    if layout.is_contiguous_reference_window(
            first_offset - 3, first_offset,
            transcript.contig, "-" if backward else "+",
            first_offset, expected):
        return "intact", ""
    contig, position, _ = layout.origin(first_offset)
    if contig != transcript.contig or position != expected:
        return "lost", "exon start removed"
    canonical_offsets = (first_offset - 2, first_offset - 1)
    if not all(
            _at_expected_origin(
                layout, offset, transcript.contig,
                expected - direction * distance)
            for offset, distance in zip(canonical_offsets, (2, 1))):
        return "lost", "acceptor -2/-1 removed"
    if _motif_changed(transcript, layout, canonical_offsets, "AG"):
        return "lost", "acceptor motif changed"
    offset = first_offset - 3
    if (not _at_expected_origin(
            layout, offset, transcript.contig, expected - direction * 3)
            or layout.origin(offset)[2] not in ("reference", "duplicated")):
        return "weak_intronic", "acceptor -3 changed"
    if layout.origin(first_offset)[2] not in ("reference", "duplicated"):
        return "weak_exonic", "first exon base changed"
    return "intact", ""


def _locate_gain_boundary(transcript, layout, genomic_pos, side):
    """Map a 1-based genomic splice-site base onto an interbase layout boundary."""
    contig = transcript.contig
    for image_start, _ in layout._images(contig, genomic_pos, genomic_pos):
        try:
            offset, _, _, segment = layout._locate(
                contig, image_start, frozenset(("reference", "alternate", "duplicated"))
            )
        except KeyError:
            continue
        if segment.origin_kind == "inverted":
            continue
        return offset + 1 if side == "donor" else offset
    return None


def disrupted_splice_sites(
        transcript, layout, runs=None, *, variants=(), cryptic_policy=None):
    """Return every non-intact or ML-flagged donor/acceptor in the realized layout."""
    if runs is None:
        runs = build_exon_runs(transcript, layout)
    n_exons = len(TranscriptFrame(transcript).exon_intervals)
    # The exons on either side of a circular origin meet without an intron.
    exon_before_origin = exon_number_before_origin(transcript)
    statuses_by_key: dict[SpliceSiteKey, SpliceSiteStatus] = {}
    for run in runs:
        if run.exon_number < n_exons and run.exon_number != exon_before_origin:
            strength, reason = donor_status(transcript, layout, run)
            if strength != "intact":
                key = SpliceSiteKey("donor", run.exon_number, run.occurrence)
                statuses_by_key[key] = SpliceSiteStatus(
                    key, run.key, strength, reason, _site_context(layout, run, "donor")
                )
        if run.exon_number > 1 and run.exon_number - 1 != exon_before_origin:
            strength, reason = acceptor_status(transcript, layout, run)
            if strength != "intact":
                key = SpliceSiteKey("acceptor", run.exon_number, run.occurrence)
                statuses_by_key[key] = SpliceSiteStatus(
                    key, run.key, strength, reason, _site_context(layout, run, "acceptor")
                )

    policy = cryptic_policy if cryptic_policy is not None else DEFAULT_CRYPTIC_SPLICE_POLICY
    if variants and (
        getattr(policy, "splice_scorer", None) is not None
        or any(variant_has_ml_splice_info(v) for v in variants)
    ):
        signals = collect_ml_splice_signals(variants, transcript, layout, policy)
        for sig in signals:
            side = sig["side"]
            kind = sig["kind"]
            gpos = sig["genomic_position"]
            delta = sig["delta_score"]
            source = sig["source"]
            if kind == "loss":
                for run in runs:
                    if side == "donor":
                        if run.exon_number >= n_exons or run.exon_number == exon_before_origin:
                            continue
                        if layout.genomic(transcript.contig, run.last_genomic_position) != gpos:
                            continue
                    else:
                        if run.exon_number <= 1 or run.exon_number - 1 == exon_before_origin:
                            continue
                        if layout.genomic(transcript.contig, run.first_genomic_position) != gpos:
                            continue
                    key = SpliceSiteKey(side, run.exon_number, run.occurrence)
                    ev_tuple = (
                        ("discovery_status", "ml_splice_prediction"),
                        ("splice_delta_score", delta),
                        ("splice_source", source),
                    )
                    existing = statuses_by_key.get(key)
                    if existing is None:
                        strength = "predicted_loss_high" if delta >= 0.5 else "predicted_loss"
                        statuses_by_key[key] = SpliceSiteStatus(
                            key=key,
                            run_key=run.key,
                            strength=strength,
                            reason="%s %s loss (delta=%.2f)" % (source, side, delta),
                            context=_site_context(layout, run, side),
                            extra_evidence=ev_tuple,
                        )
                    else:
                        merged_ev = dict(existing.extra_evidence)
                        merged_ev.update(ev_tuple)
                        statuses_by_key[key] = SpliceSiteStatus(
                            key=existing.key,
                            run_key=existing.run_key,
                            strength=existing.strength,
                            reason=existing.reason,
                            context=existing.context,
                            predicted_cryptic_sites=existing.predicted_cryptic_sites,
                            extra_evidence=tuple(sorted(merged_ev.items())),
                        )
            elif kind == "gain":
                boundary = _locate_gain_boundary(transcript, layout, gpos, side)
                if boundary is None:
                    continue
                for idx, run in enumerate(runs):
                    if side == "donor":
                        if (
                            idx + 1 >= len(runs)
                            or run.exon_number >= n_exons
                            or run.exon_number == exon_before_origin
                        ):
                            continue
                        valid_low = run.layout_start + 1
                        valid_high = runs[idx + 1].layout_start - 1
                        canonical = run.layout_end
                    else:
                        if (
                            idx == 0
                            or run.exon_number <= 1
                            or run.exon_number - 1 == exon_before_origin
                        ):
                            continue
                        valid_low = runs[idx - 1].layout_end + 1
                        valid_high = run.layout_end - 1
                        canonical = run.layout_start
                    if boundary == canonical or not (valid_low <= boundary <= valid_high):
                        continue
                    key = SpliceSiteKey(side, run.exon_number, run.occurrence)
                    site_entry = (boundary, gpos, delta, source)
                    existing = statuses_by_key.get(key)
                    if existing is None:
                        strength = "predicted_gain_high" if delta >= 0.5 else "predicted_gain"
                        statuses_by_key[key] = SpliceSiteStatus(
                            key=key,
                            run_key=run.key,
                            strength=strength,
                            reason="%s cryptic %s gain at %d (delta=%.2f)" % (
                                source, side, gpos, delta
                            ),
                            context=_site_context(layout, run, side),
                            predicted_cryptic_sites=(site_entry,),
                            extra_evidence=(
                                ("discovery_status", "ml_splice_prediction"),
                                ("splice_delta_score", delta),
                                ("splice_source", source),
                            ),
                        )
                    else:
                        sites = existing.predicted_cryptic_sites
                        if site_entry not in sites:
                            sites = tuple(sorted(
                                sites + (site_entry,),
                                key=lambda item: (-item[2], item[0]),
                            ))
                        statuses_by_key[key] = SpliceSiteStatus(
                            key=existing.key,
                            run_key=existing.run_key,
                            strength=existing.strength,
                            reason=existing.reason,
                            context=existing.context,
                            predicted_cryptic_sites=sites,
                            extra_evidence=existing.extra_evidence,
                        )
                    break

    return tuple(sorted(statuses_by_key.values(), key=lambda status: status.key))


_MECHANISM_ORDER = {
    ("donor", "lost"): (
        "exon_skip", "intron_retention", "cryptic", "normal"),
    ("acceptor", "lost"): (
        "exon_skip", "intron_retention", "cryptic", "normal"),
    ("donor", "weak_intronic"): (
        "normal", "exon_skip", "intron_retention", "cryptic"),
    ("acceptor", "weak_intronic"): (
        "normal", "exon_skip", "intron_retention", "cryptic"),
    ("donor", "weak_exonic"): (
        "normal", "exon_skip", "cryptic", "intron_retention"),
    ("acceptor", "weak_exonic"): (
        "normal", "exon_skip", "cryptic", "intron_retention"),
    ("donor", "predicted_loss_high"): (
        "exon_skip", "intron_retention", "cryptic", "normal"),
    ("acceptor", "predicted_loss_high"): (
        "exon_skip", "intron_retention", "cryptic", "normal"),
    ("donor", "predicted_loss"): (
        "normal", "exon_skip", "intron_retention", "cryptic"),
    ("acceptor", "predicted_loss"): (
        "normal", "exon_skip", "intron_retention", "cryptic"),
    ("donor", "predicted_gain_high"): (
        "cryptic", "normal"),
    ("acceptor", "predicted_gain_high"): (
        "cryptic", "normal"),
    ("donor", "predicted_gain"): (
        "normal", "cryptic"),
    ("acceptor", "predicted_gain"): (
        "normal", "cryptic"),
}


def cryptic_candidates_for_status(
        layout, runs, status, policy=DEFAULT_CRYPTIC_SPLICE_POLICY):
    """Enumerate distinct graph-valid cryptic boundaries for one disrupted site.

    Returns ``tuple[(boundary_offset, genomic_position, motif_score), ...]`` or
    ``()`` when flanking genomic sequence is unavailable or no boundary meets
    ``policy``.
    """
    run_by_key = {run.key: run for run in runs}
    run = run_by_key.get(status.run_key)
    if run is None:
        return ()
    index = runs.index(run)
    if status.key.side == "donor":
        if index + 1 >= len(runs):
            return ()
        valid_interval = (run.layout_start + 1, runs[index + 1].layout_start - 1)
        canonical = run.layout_end
    else:
        if index == 0:
            return ()
        valid_interval = (runs[index - 1].layout_end + 1, run.layout_end - 1)
        canonical = run.layout_start
    if valid_interval[0] > valid_interval[1]:
        return ()
    try:
        candidates = enumerate_cryptic_boundaries(
            layout, canonical, status.key.side, valid_interval, policy=policy
        )
    except (SequenceUnavailable, KeyError, ValueError):
        return ()
    resolved = []
    for boundary, score in candidates:
        contig, position, _ = layout.origin(
            boundary - 1 if status.key.side == "donor" else boundary
        )
        genomic_position = layout.genomic(contig, position)
        resolved.append((boundary, genomic_position, score))
    return tuple(resolved)


def splice_axes(
        transcript, statuses, run_keys=None, *,
        layout=None, runs=None, cryptic_policy=None):
    """Convert disrupted sites into ordinal, uncalibrated graph choices."""
    axes = []
    n_exons = len(transcript.exons)
    run_keys = tuple(run_keys or ())
    policy = cryptic_policy if cryptic_policy is not None else DEFAULT_CRYPTIC_SPLICE_POLICY
    if layout is not None and runs is None:
        runs = build_exon_runs(transcript, layout)
    for status in statuses:
        mechanisms = _MECHANISM_ORDER[(status.key.side, status.strength)]
        if (
            status.predicted_cryptic_sites
            and max(site[2] for site in status.predicted_cryptic_sites) >= 0.5
            and "cryptic" in mechanisms
            and status.strength in ("weak_intronic", "weak_exonic")
        ):
            mechanisms = ("cryptic",) + tuple(m for m in mechanisms if m != "cryptic")
        # Exons meeting at a circular origin are one exon on the circle and
        # are skipped together.
        skipped_exons = origin_partners(transcript, status.key.exon_number)
        options = []
        option_rank = 0
        for mechanism in mechanisms:
            if (mechanism == "exon_skip"
                    and (1 in skipped_exons or n_exons in skipped_exons)):
                continue
            base_evidence = {
                "strength": status.strength,
                "reason": status.reason,
                **dict(status.extra_evidence),
            }
            if mechanism == "cryptic" and status.predicted_cryptic_sites:
                for site_rank, (boundary, genomic_pos, delta, source) in enumerate(
                    status.predicted_cryptic_sites
                ):
                    options.append(SpliceOption(
                        mechanism="cryptic",
                        ordinal_rank=option_rank,
                        required_runs=(status.run_key,),
                        evidence={
                            **base_evidence,
                            "cryptic_boundary_offset": boundary,
                            "cryptic_genomic_position": genomic_pos,
                            "cryptic_motif_score": float(delta),
                            "splice_delta_score": float(delta),
                            "splice_source": source,
                            "cryptic_rank": site_rank,
                            "discovery_status": "ml_splice_prediction",
                            "cryptic_search_policy": policy.as_evidence(),
                        },
                    ))
                    option_rank += 1
                continue
            if mechanism == "cryptic" and layout is not None and policy.max_sites_per_junction > 1:
                cryptic_sites = cryptic_candidates_for_status(
                    layout, runs, status, policy=policy
                )
                if cryptic_sites:
                    for site_rank, (boundary, genomic_pos, score) in enumerate(cryptic_sites):
                        options.append(SpliceOption(
                            mechanism="cryptic",
                            ordinal_rank=option_rank,
                            required_runs=(status.run_key,),
                            evidence={
                                **base_evidence,
                                "cryptic_boundary_offset": boundary,
                                "cryptic_genomic_position": genomic_pos,
                                "cryptic_motif_score": score,
                                "cryptic_rank": site_rank,
                                "discovery_status": "heuristic_dna_motif",
                                "cryptic_search_policy": policy.as_evidence(),
                            },
                        ))
                        option_rank += 1
                    continue
            option_evidence = (
                {**base_evidence, "cryptic_search_policy": policy.as_evidence()}
                if mechanism == "cryptic"
                else base_evidence
            )
            if mechanism == "exon_skip":
                occurrence = status.run_key[1]
                skipped_runs = tuple(
                    key for key in ((number, occurrence) for number in skipped_exons)
                    if key == status.run_key or key in run_keys)
                options.append(SpliceOption(
                    mechanism=mechanism,
                    ordinal_rank=option_rank,
                    evidence=option_evidence,
                    skipped_runs=skipped_runs,
                ))
            else:
                required = [status.run_key]
                if mechanism == "intron_retention" and status.run_key in run_keys:
                    run_index = run_keys.index(status.run_key)
                    neighbor_index = (
                        run_index + 1
                        if status.key.side == "donor" else run_index - 1)
                    if 0 <= neighbor_index < len(run_keys):
                        required.append(run_keys[neighbor_index])
                options.append(SpliceOption(
                    mechanism=mechanism,
                    ordinal_rank=option_rank,
                    evidence=option_evidence,
                    required_runs=tuple(required),
                ))
            option_rank += 1
        axes.append(SpliceAxis(
            key=status.key,
            anchor_runs=(status.run_key,),
            options=tuple(options)))
    return tuple(axes)


def enumerate_layout_splice_plans(
        transcript, layout, max_plans=64, *, cryptic_policy=None):
    """Detect disrupted sites and enumerate only graph-valid plans."""
    runs = build_exon_runs(transcript, layout)
    statuses = disrupted_splice_sites(transcript, layout, runs)
    run_keys = tuple(run.key for run in runs)
    axes = splice_axes(
        transcript, statuses, run_keys,
        layout=layout, runs=runs, cryptic_policy=cryptic_policy,
    )
    if not axes:
        return enumerate_splice_plans((), run_keys, 1)
    return enumerate_splice_plans(
        axes, run_keys, max_plans=max_plans)


def _shared_choice_matches(baseline_option, mutant_option):
    if baseline_option.mechanism != mutant_option.mechanism:
        return False
    if baseline_option.mechanism == "cryptic":
        return (
            baseline_option.evidence.get("cryptic_genomic_position")
            == mutant_option.evidence.get("cryptic_genomic_position")
        )
    return True


def enumerate_paired_splice_plans(
        transcript, baseline_statuses, mutant_statuses,
        baseline_run_keys, mutant_run_keys, shared_keys, max_plans=64, *,
        baseline_layout=None, mutant_layout=None,
        baseline_runs=None, mutant_runs=None, cryptic_policy=None):
    """Preserve uncertain baseline choices and couple unchanged active sites.

    Each side is graph-valid independently. Shared sites use the same mechanism
    (and cryptic boundary genomic position when enumerated) when present in
    both plans. If a rewrite removes the site on one side, the other side
    retains all compatible choices instead of an arbitrary default. The limit
    applies to complete comparisons, never a truncated candidate set.
    """
    baseline_plans = enumerate_splice_plans(
        splice_axes(
            transcript, baseline_statuses, baseline_run_keys,
            layout=baseline_layout, runs=baseline_runs, cryptic_policy=cryptic_policy,
        ),
        baseline_run_keys, max_plans=max_plans)
    mutant_plans = enumerate_splice_plans(
        splice_axes(
            transcript, mutant_statuses, mutant_run_keys,
            layout=mutant_layout, runs=mutant_runs, cryptic_policy=cryptic_policy,
        ),
        mutant_run_keys, max_plans=max_plans)
    pairs = []
    for mutant in mutant_plans:
        mutant_choices = dict(mutant.choices)
        for baseline in baseline_plans:
            baseline_choices = dict(baseline.choices)
            active_shared = shared_keys & baseline_choices.keys() & mutant_choices.keys()
            if any(not _shared_choice_matches(baseline_choices[key], mutant_choices[key])
                   for key in active_shared):
                continue
            pairs.append((baseline, mutant))
            if len(pairs) > max_plans:
                raise HypothesisLimitError(max_plans)
    return tuple(pairs)
