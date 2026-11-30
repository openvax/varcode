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

"""Discoverable exon-level splice events and dual rankings (#794, Wave 2).

Starting from a variant and its transcript annotation, callers can discover
affected splice sites and ranked exon-level splice events without knowing an
exon ID or ordinal in advance::

    skips = effect.splice_events.exon_skips()
    for skip in skips:
        print(skip.exons, skip.within_mechanism_rank, skip.overall_rank)
        print(skip.evidence, skip.protein_candidates)

Filtering by an :class:`ExonRef`, annotation exon ID, genomic locus, or
transcript-local ordinal is supported as a secondary step
(``effect.splice_events.exon_skips(exon=...)``) and retains multi-mechanism
candidates containing that skip.

Two orthogonal rankings are exposed on every :class:`SpliceEvent`:

* :attr:`SpliceEvent.within_mechanism_rank` — ranks events *conditional on
  that mechanism* (for example, which exon(s) are most likely to be skipped if
  skipping occurs).
* :attr:`SpliceEvent.overall_rank` — compares the event against competing
  mechanisms for the same variant (preserved splicing, exon skipping, intron
  retention, cryptic donor/acceptor, or novel RNA junction).

Multiple protein candidates (for example from unresolved germline phase) collapse
onto a single exon-level :class:`SpliceEvent` without inflating its weight or
rank. Novel/unannotated RNA events report explicit observed boundaries with
``exon_id=None`` and ``is_novel=True`` rather than inventing stable exon IDs.
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, field
import html as _html
from typing import TYPE_CHECKING, Any, Literal

from .effect_summary import EvidenceSummary, ProteinPreview

if TYPE_CHECKING:
    from .effect_candidates import EffectCandidate
    from .effects.base import MutationEffect

SpliceEventKind = Literal[
    "exon_skip",
    "preserved_splicing",
    "intron_retention",
    "cryptic_donor",
    "cryptic_acceptor",
    "novel_junction",
]
SpliceSide = Literal["donor", "acceptor"]
ExonQuery = Any  # ExonRef | str | int | tuple[str, int, int] | tuple[str, int, int, str]


# ---------------------------------------------------------------------------
# Coordinate & annotation metadata helpers
# ---------------------------------------------------------------------------


def _normalize_contig(contig: str) -> str:
    text = str(contig)
    return text[3:] if text.lower().startswith("chr") else text


def _display_contig(contig: str) -> str:
    text = str(contig)
    return text if text.lower().startswith("chr") else "chr%s" % text


def _genome_annotation_meta(
    effect: "MutationEffect",
) -> tuple[str | None, int | str | None, str | None]:
    """Return ``(annotation_source, annotation_release, assembly)``."""
    genome = getattr(effect.variant, "genome", None) or getattr(
        effect.reference_transcript, "genome", None
    )
    if genome is None:
        return None, None, None
    release = getattr(genome, "release", None)
    assembly = getattr(genome, "reference_name", None)
    source = getattr(genome, "annotation_name", None)
    if source is None:
        cls_name = type(genome).__name__.lower()
        if "ensembl" in cls_name or release is not None:
            source = "Ensembl"
    return (
        str(source) if source is not None else None,
        release,
        str(assembly) if assembly is not None else None,
    )


def _exon_interval_junction(
    left_exon: Any,
    right_exon: Any,
    strand: str,
) -> tuple[str, int, int, str] | None:
    """1-based inclusive ascending intron coordinates between two ordered exons."""
    contig = str(getattr(left_exon, "contig", ""))
    if strand == "+":
        donor_base = int(left_exon.end)
        acceptor_base = int(right_exon.start)
        start = donor_base + 1
        end = acceptor_base - 1
    else:
        donor_base = int(left_exon.start)
        acceptor_base = int(right_exon.end)
        start = acceptor_base + 1
        end = donor_base - 1
    if start > end:
        return None
    return (contig, start, end, strand)


# ---------------------------------------------------------------------------
# Public structured dataclasses
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ExonRef:
    """Explicit exon identity anchored to a transcript and genomic interval.

    ``ordinal`` is a transcript-local 1-based display label (for example exon 4
    in ``ENST00000003084``); ``exon_id`` is the stable annotation identifier
    when available (for example ``ENSE00000718611``) and ``None`` for
    unannotated/novel exons. Coordinates are always 1-based inclusive
    (``start <= end``) on both ``"+"`` and ``"-"`` strands.
    """

    contig: str
    start: int
    end: int
    strand: str
    exon_id: str | None = None
    transcript_id: str | None = None
    transcript_name: str | None = None
    annotation_source: str | None = None
    annotation_release: int | str | None = None
    assembly: str | None = None
    ordinal: int | None = None
    coordinate_system: str = "1-based inclusive"
    is_novel: bool = False

    @property
    def interval_label(self) -> str:
        """Human-readable genomic interval with explicit coordinate convention."""
        return "%s:%d–%d (%s), %s" % (
            _display_contig(self.contig),
            self.start,
            self.end,
            self.strand,
            self.coordinate_system,
        )

    @property
    def display_label(self) -> str:
        """Concise human label preferring stable exon ID plus transcript-local ordinal."""
        if self.exon_id and self.ordinal is not None:
            return "%s (exon %d)" % (self.exon_id, self.ordinal)
        if self.exon_id:
            return self.exon_id
        if self.ordinal is not None:
            return "exon %d" % self.ordinal
        prefix = "novel exon" if self.is_novel else "unannotated exon"
        return "%s %s:%d–%d (%s)" % (
            prefix,
            _display_contig(self.contig),
            self.start,
            self.end,
            self.strand,
        )

    def matches(self, query: ExonQuery) -> bool:
        """Match against an :class:`ExonRef`, exon ID, genomic locus, or ordinal."""
        if query is None:
            return True
        if isinstance(query, ExonRef):
            if self.exon_id and query.exon_id:
                return self.exon_id == query.exon_id
            return (
                _normalize_contig(self.contig) == _normalize_contig(query.contig)
                and self.start == query.start
                and self.end == query.end
                and self.strand == query.strand
            )
        if isinstance(query, str):
            return self.exon_id is not None and self.exon_id == query
        if isinstance(query, int) and not isinstance(query, bool):
            return self.ordinal is not None and self.ordinal == query
        if isinstance(query, (tuple, list)):
            if len(query) == 3:
                q_contig, q_start, q_end = query
                return (
                    _normalize_contig(self.contig) == _normalize_contig(str(q_contig))
                    and self.start == int(q_start)
                    and self.end == int(q_end)
                )
            if len(query) == 4:
                q_contig, q_start, q_end, q_strand = query
                return (
                    _normalize_contig(self.contig) == _normalize_contig(str(q_contig))
                    and self.start == int(q_start)
                    and self.end == int(q_end)
                    and self.strand == str(q_strand)
                )
        # Support duck-typed PyEnsembl Exon objects
        q_exon_id = getattr(query, "exon_id", None)
        if q_exon_id is not None and self.exon_id is not None:
            return str(q_exon_id) == self.exon_id
        q_start_attr = getattr(query, "start", None)
        q_end_attr = getattr(query, "end", None)
        q_contig_attr = getattr(query, "contig", None)
        if q_start_attr is not None and q_end_attr is not None and q_contig_attr is not None:
            return (
                _normalize_contig(self.contig) == _normalize_contig(str(q_contig_attr))
                and self.start == int(q_start_attr)
                and self.end == int(q_end_attr)
            )
        return False

    def to_dict(self) -> dict[str, Any]:
        return {
            "exon_id": self.exon_id,
            "transcript_id": self.transcript_id,
            "transcript_name": self.transcript_name,
            "annotation_source": self.annotation_source,
            "annotation_release": self.annotation_release,
            "assembly": self.assembly,
            "contig": self.contig,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "ordinal": self.ordinal,
            "coordinate_system": self.coordinate_system,
            "is_novel": self.is_novel,
            "interval_label": self.interval_label,
        }


@dataclass(frozen=True)
class SpliceJunctionRef:
    """Intron junction in 1-based inclusive ascending genomic coordinates."""

    contig: str
    start: int
    end: int
    strand: str
    is_annotated: bool = True
    donor_exon: ExonRef | None = None
    acceptor_exon: ExonRef | None = None
    coordinate_system: str = "1-based inclusive"

    @property
    def as_tuple(self) -> tuple[str, int, int, str]:
        return (self.contig, self.start, self.end, self.strand)

    @property
    def interval_label(self) -> str:
        return "%s:%d–%d (%s), %s" % (
            _display_contig(self.contig),
            self.start,
            self.end,
            self.strand,
            self.coordinate_system,
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "contig": self.contig,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "is_annotated": self.is_annotated,
            "coordinate_system": self.coordinate_system,
            "donor_exon": None if self.donor_exon is None else self.donor_exon.to_dict(),
            "acceptor_exon": None if self.acceptor_exon is None else self.acceptor_exon.to_dict(),
            "interval_label": self.interval_label,
        }


@dataclass(frozen=True)
class AffectedSpliceSite:
    """One donor or acceptor splice signal affected by the input variant."""

    side: SpliceSide
    offset_bp: int | None
    region: str
    exon: ExonRef
    relationship_to_variant: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "side": self.side,
            "offset_bp": self.offset_bp,
            "region": self.region,
            "exon": self.exon.to_dict(),
            "relationship_to_variant": self.relationship_to_variant,
        }


@dataclass(frozen=True)
class SpliceEvent:
    """One deduplicated exon/junction-level splice event with dual rankings.

    ``within_mechanism_rank`` ranks events of the same ``kind`` against one
    another (e.g., which exon is most likely skipped if skipping occurs).
    ``overall_rank`` ranks this event against all splice outcomes for the
    variant (preserved splicing, exon skipping, retention, cryptic, novel).

    Multiple compatible protein candidates (e.g. from germline phasing) are
    grouped in :attr:`protein_candidates` without inflating this event's rank
    or evidence weight.
    """

    kind: SpliceEventKind
    exons: tuple[ExonRef, ...]
    original_junctions: tuple[SpliceJunctionRef, ...]
    predicted_junctions: tuple[SpliceJunctionRef, ...]
    affected_sites: tuple[AffectedSpliceSite, ...]
    relationship_to_variant: str
    within_mechanism_rank: int
    within_mechanism_tied: bool
    overall_rank: int
    overall_tied: bool
    ranking_basis: str
    evidence: EvidenceSummary
    protein_candidates: tuple["EffectCandidate", ...] = ()
    protein_previews: tuple[ProteinPreview, ...] = ()
    mechanisms: tuple[str, ...] = ()
    transcript_id: str | None = None
    transcript_name: str | None = None
    annotation_source: str | None = None
    annotation_release: int | str | None = None
    assembly: str | None = None
    metadata: Mapping[str, Any] = field(default_factory=dict)

    @property
    def is_novel(self) -> bool:
        """True when this event involves an unannotated exon or novel junction without exon ID."""
        if self.kind == "novel_junction":
            return True
        return any(ex.is_novel for ex in self.exons)

    @property
    def overall_rank_label(self) -> str:
        return "#%d=" % self.overall_rank if self.overall_tied else "#%d" % self.overall_rank

    @property
    def within_mechanism_rank_label(self) -> str:
        return (
            "#%d=" % self.within_mechanism_rank
            if self.within_mechanism_tied
            else "#%d" % self.within_mechanism_rank
        )

    @property
    def description(self) -> str:
        """Plain-language summary of this splice event."""
        if self.kind == "exon_skip":
            if self.exons:
                exon_txt = ", ".join(ex.display_label for ex in self.exons)
                return "Skip %s" % exon_txt
            return "Exon skip"
        if self.kind == "preserved_splicing":
            return "Preserved canonical splicing"
        if self.kind == "intron_retention":
            if self.exons:
                return "Retain intron adjacent to %s" % self.exons[0].display_label
            return "Intron retention"
        if self.kind == "cryptic_donor":
            if self.predicted_junctions:
                return "Cryptic donor (%s)" % self.predicted_junctions[0].interval_label
            return "Cryptic donor"
        if self.kind == "cryptic_acceptor":
            if self.predicted_junctions:
                return "Cryptic acceptor (%s)" % self.predicted_junctions[0].interval_label
            return "Cryptic acceptor"
        if self.predicted_junctions:
            return "Novel junction (%s)" % self.predicted_junctions[0].interval_label
        return "Novel splice event"

    def matches_exon(self, query: ExonQuery) -> bool:
        """True when any exon involved in this event matches ``query``."""
        if query is None:
            return True
        return any(ex.matches(query) for ex in self.exons)

    def to_dict(self) -> dict[str, Any]:
        return {
            "kind": self.kind,
            "description": self.description,
            "exons": [ex.to_dict() for ex in self.exons],
            "original_junctions": [j.to_dict() for j in self.original_junctions],
            "predicted_junctions": [j.to_dict() for j in self.predicted_junctions],
            "affected_sites": [s.to_dict() for s in self.affected_sites],
            "relationship_to_variant": self.relationship_to_variant,
            "within_mechanism_rank": self.within_mechanism_rank,
            "within_mechanism_tied": self.within_mechanism_tied,
            "overall_rank": self.overall_rank,
            "overall_tied": self.overall_tied,
            "ranking_basis": self.ranking_basis,
            "evidence": self.evidence.to_dict(),
            "n_protein_candidates": len(self.protein_candidates),
            "protein_previews": [p.to_dict() for p in self.protein_previews],
            "mechanisms": list(self.mechanisms),
            "transcript_id": self.transcript_id,
            "transcript_name": self.transcript_name,
            "annotation_source": self.annotation_source,
            "annotation_release": self.annotation_release,
            "assembly": self.assembly,
            "is_novel": self.is_novel,
        }


@dataclass(frozen=True)
class SpliceEventCollection:
    """Discoverable splice sites and dual-ranked splice events for one effect."""

    affected_sites: tuple[AffectedSpliceSite, ...] = ()
    events: tuple[SpliceEvent, ...] = ()
    transcript_id: str | None = None
    transcript_name: str | None = None
    annotation_source: str | None = None
    annotation_release: int | str | None = None
    assembly: str | None = None

    def __bool__(self) -> bool:
        return bool(self.events or self.affected_sites)

    def __len__(self) -> int:
        return len(self.events)

    def __iter__(self) -> Iterator[SpliceEvent]:
        return iter(self.events)

    def all_events(self, *, exon: ExonQuery = None) -> tuple[SpliceEvent, ...]:
        """All splice events ordered by overall rank, optionally filtered by exon."""
        if exon is None:
            return self.events
        return tuple(ev for ev in self.events if ev.matches_exon(exon))

    def exon_skips(self, *, exon: ExonQuery = None) -> tuple[SpliceEvent, ...]:
        """Discover ranked exon-skipping events for this variant without prior exon IDs.

        Parameters
        ----------
        exon : ExonRef, str, int, tuple, or None, optional
            Optional secondary filter by a returned :class:`ExonRef`,
            annotation exon ID (e.g. ``"ENSE00000718611"``), 1-based inclusive
            genomic locus ``(contig, start, end[, strand])``, or transcript-local
            1-based ordinal. Matches pure skips as well as multi-mechanism
            events that include the skipped exon.
        """
        skips = [
            ev
            for ev in self.events
            if ev.kind == "exon_skip" or "exon_skip" in ev.mechanisms
        ]
        if exon is not None:
            skips = [ev for ev in skips if ev.matches_exon(exon)]
        skips.sort(key=lambda ev: (ev.within_mechanism_rank, ev.overall_rank))
        return tuple(skips)

    def intron_retentions(self, *, exon: ExonQuery = None) -> tuple[SpliceEvent, ...]:
        """Ranked intron-retention events, optionally filtered by adjacent exon."""
        items = [
            ev
            for ev in self.events
            if ev.kind == "intron_retention" or "intron_retention" in ev.mechanisms
        ]
        if exon is not None:
            items = [ev for ev in items if ev.matches_exon(exon)]
        items.sort(key=lambda ev: (ev.within_mechanism_rank, ev.overall_rank))
        return tuple(items)

    def cryptic_sites(self, *, exon: ExonQuery = None) -> tuple[SpliceEvent, ...]:
        """Ranked cryptic donor/acceptor events, optionally filtered by exon."""
        items = [
            ev
            for ev in self.events
            if ev.kind in ("cryptic_donor", "cryptic_acceptor") or "cryptic" in ev.mechanisms
        ]
        if exon is not None:
            items = [ev for ev in items if ev.matches_exon(exon)]
        items.sort(key=lambda ev: (ev.within_mechanism_rank, ev.overall_rank))
        return tuple(items)

    def preserved_splicing(self) -> tuple[SpliceEvent, ...]:
        """Preserved canonical splicing event(s) for comparison against aberrant paths."""
        return tuple(ev for ev in self.events if ev.kind == "preserved_splicing")

    def novel_junctions(self) -> tuple[SpliceEvent, ...]:
        """Unannotated / novel RNA junction events without an annotated exon ID."""
        return tuple(ev for ev in self.events if ev.is_novel)

    def format(self, style: Literal["compact", "oneline", "detailed"] = "detailed") -> str:
        """Render splice sites and events at compact, oneline, or detailed density."""
        if style not in ("compact", "oneline", "detailed"):
            raise ValueError("style must be 'compact', 'oneline', or 'detailed', got %r" % (style,))
        if not self:
            return "no splice events"
        skips = self.exon_skips()
        if style == "compact":
            if skips:
                top_skip = skips[0]
                ex_lbl = ", ".join(ex.display_label for ex in top_skip.exons) or "exon"
                return "skip %s (overall %s)" % (ex_lbl, top_skip.overall_rank_label)
            return "%s (%s)" % (self.events[0].description, self.events[0].overall_rank_label)
        if style == "oneline":
            site_txt = self.affected_sites[0].relationship_to_variant if self.affected_sites else "splice event"
            top = self.events[0]
            return "%s · top %s: %s (%d splice events)" % (
                site_txt, top.overall_rank_label, top.description, len(self.events)
            )
        lines: list[str] = []
        if self.affected_sites:
            for site in self.affected_sites:
                lines.append("Affected %s  %s" % (site.side, site.relationship_to_variant))
                lines.append(
                    "Exon interval   %s" % site.exon.interval_label
                )
        if self.transcript_id:
            rel = (
                " · %s %s" % (self.annotation_source or "Release", self.annotation_release)
                if self.annotation_release is not None
                else ""
            )
            lines.append("Transcript      %s%s" % (self.transcript_id, rel))
        lines.append("Splice events (%d total):" % len(self.events))
        for ev in self.events:
            prot_txt = (
                ev.protein_previews[0].format_compact()
                if ev.protein_previews
                else "unavailable"
            )
            if len(ev.protein_candidates) > 1:
                prot_txt += " (%d protein candidates)" % len(ev.protein_candidates)
            lines.append(
                "  overall %-4s within %-4s %-34s %-22s [%s]"
                % (
                    ev.overall_rank_label,
                    ev.within_mechanism_rank_label,
                    ev.description,
                    prot_txt,
                    ev.evidence.short_tag,
                )
            )
        return "\n".join(lines)

    def __str__(self) -> str:
        return self.format("detailed")

    def _repr_html_(self) -> str:
        esc = _html.escape
        if not self:
            return "<div class='varcode-splice-events'><em>No splice events</em></div>"
        rows = []
        for ev in self.events:
            prot = ev.protein_previews[0].format_compact() if ev.protein_previews else "unavailable"
            if len(ev.protein_candidates) > 1:
                prot += " (%d candidates)" % len(ev.protein_candidates)
            ex_txt = ", ".join(ex.display_label for ex in ev.exons) or "-"
            j_txt = ", ".join(j.interval_label for j in ev.predicted_junctions[:2]) or "-"
            rows.append(
                "<tr style='border-top:1px solid #e9ecef;'>"
                "<td style='padding:4px 8px;font-weight:600;'>%s</td>"
                "<td style='padding:4px 8px;'>%s</td>"
                "<td style='padding:4px 8px;'>%s</td>"
                "<td style='padding:4px 8px;'><code>%s</code></td>"
                "<td style='padding:4px 8px;'>%s</td>"
                "<td style='padding:4px 8px;'>%s</td>"
                "<td style='padding:4px 8px;'>%s</td>"
                "</tr>"
                % (
                    esc(ev.overall_rank_label),
                    esc(ev.within_mechanism_rank_label),
                    esc(ev.description),
                    esc(ex_txt),
                    esc(j_txt),
                    esc(prot),
                    esc(ev.evidence.short_tag),
                )
            )
        site_html = ""
        if self.affected_sites:
            site_html = "<div style='margin-bottom:6px;font-size:12.5px;'>" + "<br>".join(
                "<strong>Affected %s:</strong> %s · <code>%s</code>"
                % (esc(s.side), esc(s.relationship_to_variant), esc(s.exon.interval_label))
                for s in self.affected_sites
            ) + "</div>"
        return (
            "<div class='varcode-splice-events' style='font-family:system-ui,-apple-system,sans-serif;"
            "border:1px solid #dee2e6;border-radius:6px;padding:10px 14px;font-size:12.5px;'>"
            "%s"
            "<table style='border-collapse:collapse;width:100%%;'>"
            "<thead><tr style='text-align:left;color:#555;border-bottom:1px solid #ced4da;'>"
            "<th style='padding:4px 8px;'>Overall</th>"
            "<th style='padding:4px 8px;'>Within</th>"
            "<th style='padding:4px 8px;'>Event</th>"
            "<th style='padding:4px 8px;'>Exon(s)</th>"
            "<th style='padding:4px 8px;'>Predicted junction(s)</th>"
            "<th style='padding:4px 8px;'>Protein</th>"
            "<th style='padding:4px 8px;'>Evidence</th>"
            "</tr></thead><tbody>%s</tbody></table></div>"
            % (site_html, "".join(rows))
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "transcript_id": self.transcript_id,
            "transcript_name": self.transcript_name,
            "annotation_source": self.annotation_source,
            "annotation_release": self.annotation_release,
            "assembly": self.assembly,
            "affected_sites": [s.to_dict() for s in self.affected_sites],
            "events": [ev.to_dict() for ev in self.events],
        }


# ---------------------------------------------------------------------------
# Builder: extract exon refs, sites, junctions, and dual rankings from any effect
# ---------------------------------------------------------------------------


def _build_exon_refs(
    effect: "MutationEffect",
) -> tuple[list[ExonRef], dict[int, ExonRef], dict[str, ExonRef]]:
    transcript = effect.reference_transcript
    if transcript is None:
        return [], {}, {}
    source, release, assembly = _genome_annotation_meta(effect)
    tx_id = getattr(transcript, "id", None)
    tx_name = getattr(transcript, "name", None)
    exons = tuple(getattr(transcript, "exons", ()) or ())
    refs: list[ExonRef] = []
    by_ordinal: dict[int, ExonRef] = {}
    by_id: dict[str, ExonRef] = {}
    tx_strand = "-" if getattr(transcript, "on_backward_strand", False) else "+"

    for ordinal, ex in enumerate(exons, start=1):
        raw_id = getattr(ex, "exon_id", None)
        exon_id = str(raw_id) if raw_id else None
        strand = str(getattr(ex, "strand", None) or tx_strand)
        ref = ExonRef(
            contig=str(getattr(ex, "contig", getattr(transcript, "contig", ""))),
            start=int(ex.start),
            end=int(ex.end),
            strand=strand,
            exon_id=exon_id,
            transcript_id=tx_id,
            transcript_name=tx_name,
            annotation_source=source,
            annotation_release=release,
            assembly=assembly,
            ordinal=ordinal,
            coordinate_system="1-based inclusive",
            is_novel=False,
        )
        refs.append(ref)
        by_ordinal[ordinal] = ref
        if exon_id:
            by_id[exon_id] = ref
    return refs, by_ordinal, by_id


def _build_canonical_junctions(
    exon_refs: Sequence[ExonRef],
) -> tuple[list[SpliceJunctionRef], dict[tuple[str, int, int, str], SpliceJunctionRef]]:
    junctions: list[SpliceJunctionRef] = []
    by_tuple: dict[tuple[str, int, int, str], SpliceJunctionRef] = {}
    if len(exon_refs) < 2:
        return junctions, by_tuple
    strand = exon_refs[0].strand
    for left, right in zip(exon_refs, exon_refs[1:]):
        jt = _exon_interval_junction(left, right, strand)
        if jt is None:
            continue
        jref = SpliceJunctionRef(
            contig=jt[0],
            start=jt[1],
            end=jt[2],
            strand=jt[3],
            is_annotated=True,
            donor_exon=left,
            acceptor_exon=right,
        )
        junctions.append(jref)
        by_tuple[jt] = jref
    return junctions, by_tuple


def _infer_affected_sites(
    effect: "MutationEffect",
    exon_refs: Sequence[ExonRef],
    by_ordinal: Mapping[int, ExonRef],
    by_id: Mapping[str, ExonRef],
) -> tuple[AffectedSpliceSite, ...]:
    from .effects.splice_effects import (
        ExonicSpliceSite,
        IntronicSpliceSite,
        SpliceAcceptor,
        SpliceDonor,
        SpliceSite,
    )

    transcript = effect.reference_transcript
    variant = getattr(effect, "variant", None)
    if transcript is None or not exon_refs:
        return ()

    # Collect (side, exon_ref) seeds from SplicePlans and SpliceSignal objects.
    seeds: list[tuple[SpliceSide | None, ExonRef]] = []
    seen_keys: set[tuple[str | None, int | None, str | None]] = set()

    def _add_seed(side: SpliceSide | None, ex_ref: ExonRef | None) -> None:
        if ex_ref is None:
            return
        k = (side, ex_ref.ordinal, ex_ref.exon_id)
        if k not in seen_keys:
            seen_keys.add(k)
            seeds.append((side, ex_ref))

    # Check SplicePlan choices first (most accurate for default dna / transcript_model)
    for cand in effect.candidates:
        for outcome in getattr(cand, "outcomes", ()) or ():
            splan = getattr(outcome.hypothesis, "splice_plan", None)
            if splan is None:
                continue
            for site_key, _ in getattr(splan, "choices", ()) or ():
                side_raw = getattr(site_key, "side", None)
                ex_num = getattr(site_key, "exon_number", None)
                if side_raw in ("donor", "acceptor") and isinstance(ex_num, int):
                    _add_seed(side_raw, by_ordinal.get(ex_num))

    # Also check legacy SpliceSite / SpliceOutcomeSet signals
    signals: list[Any] = []
    if isinstance(effect, SpliceSite):
        signals.append(effect)
    sig_attr = getattr(effect, "splice_signal", None)
    if sig_attr is not None:
        signals.append(sig_attr)
    for cand in effect.candidates:
        csig = getattr(cand.effect, "splice_signal", None)
        if csig is not None:
            signals.append(csig)
    for sig in signals:
        nearest = getattr(sig, "nearest_exon", None)
        ex_ref = None
        if nearest is not None:
            nid = getattr(nearest, "exon_id", None)
            if nid and str(nid) in by_id:
                ex_ref = by_id[str(nid)]
            else:
                for ref in exon_refs:
                    if ref.start == int(nearest.start) and ref.end == int(nearest.end):
                        ex_ref = ref
                        break
        if ex_ref is not None:
            side_hint: SpliceSide | None = None
            if isinstance(sig, SpliceDonor):
                side_hint = "donor"
            elif isinstance(sig, SpliceAcceptor):
                side_hint = "acceptor"
            _add_seed(side_hint, ex_ref)

    if not seeds:
        return ()

    # Deduplicate None-side seeds when an explicit side seed exists for the same exon
    explicit_exons = {(ex.ordinal, ex.exon_id) for side, ex in seeds if side is not None}
    filtered_seeds = [
        (side, ex)
        for side, ex in seeds
        if side is not None or (ex.ordinal, ex.exon_id) not in explicit_exons
    ]

    strand = exon_refs[0].strand
    direction = 1 if strand == "+" else -1
    is_sv = bool(getattr(variant, "is_structural", False)) if variant is not None else False
    v_start = (
        int(getattr(variant, "trimmed_base1_start", getattr(variant, "start", 0)))
        if (variant is not None and not is_sv)
        else None
    )
    v_end = (
        int(getattr(variant, "trimmed_base1_end", getattr(variant, "end", v_start or 0)))
        if (variant is not None and not is_sv)
        else None
    )

    sites: list[AffectedSpliceSite] = []
    for side_hint, ex_ref in filtered_seeds:
        donor_base = ex_ref.end if strand == "+" else ex_ref.start
        acceptor_base = ex_ref.start if strand == "+" else ex_ref.end
        side: SpliceSide = side_hint or "donor"
        offset_bp: int | None = None
        region = "splice_site"

        if v_start is not None and v_end is not None:
            d_donor = (v_start - donor_base) * direction
            d_acceptor = (v_start - acceptor_base) * direction
            if side_hint is None:
                side = "donor" if abs(d_donor) <= abs(d_acceptor) else "acceptor"
            if side == "donor":
                raw = (v_start - donor_base) * direction
                if raw > 0:
                    offset_bp = raw
                    region = "canonical_donor" if raw <= 2 else "intronic_splice_region"
                else:
                    ex_pos = (v_end - donor_base) * direction
                    offset_bp = ex_pos - 1
                    region = "exonic_splice_region"
            else:
                raw = (v_start - acceptor_base) * direction
                if raw < 0:
                    offset_bp = raw
                    region = "canonical_acceptor" if raw >= -2 else "intronic_splice_region"
                else:
                    offset_bp = raw + 1
                    region = "exonic_splice_region"
        elif signals:
            s0 = signals[0]
            if isinstance(s0, SpliceDonor):
                region = "canonical_donor"
            elif isinstance(s0, SpliceAcceptor):
                region = "canonical_acceptor"
            elif isinstance(s0, ExonicSpliceSite):
                region = "exonic_splice_region"
            elif isinstance(s0, IntronicSpliceSite):
                region = "intronic_splice_region"

        exon_ident = ex_ref.exon_id or (
            "exon %d" % ex_ref.ordinal if ex_ref.ordinal is not None else ex_ref.interval_label
        )
        if offset_bp is not None:
            off_s = "+%d" % offset_bp if offset_bp > 0 else str(offset_bp)
            if region == "exonic_splice_region":
                detail = " (last exonic base)" if (side == "donor" and offset_bp == -1) else (
                    " (first exonic base)" if (side == "acceptor" and offset_bp == 1) else ""
                )
                rel = "%s inside %s%s" % (off_s, exon_ident, detail)
            elif side == "donor":
                rel = "%s after %s" % (off_s, exon_ident)
            else:
                rel = "%s before %s" % (off_s, exon_ident)
        else:
            rel = "%s of %s" % (side, exon_ident)

        sites.append(
            AffectedSpliceSite(
                side=side,
                offset_bp=offset_bp,
                region=region,
                exon=ex_ref,
                relationship_to_variant=rel,
            )
        )
    return tuple(sites)


def _extract_novel_junction_tuples(effect: "MutationEffect") -> tuple[tuple[str, int, int, str], ...]:
    mt = getattr(effect, "mutant_transcript", None)
    if mt is None:
        return ()
    ev = getattr(mt, "evidence", None) or {}
    raw = ev.get("novel_junctions") or ()
    out: list[tuple[str, int, int, str]] = []
    for item in raw:
        if isinstance(item, (tuple, list)) and len(item) == 4:
            out.append((str(item[0]), int(item[1]), int(item[2]), str(item[3])))
    return tuple(out)


def _match_exon_by_junction_span(
    j_tuple: tuple[str, int, int, str],
    exon_refs: Sequence[ExonRef],
) -> tuple[ExonRef, ...]:
    """Identify annotated exons strictly inside a skipping junction span."""
    contig, j_start, j_end, strand = j_tuple
    norm_c = _normalize_contig(contig)
    skipped = [
        ex
        for ex in exon_refs
        if _normalize_contig(ex.contig) == norm_c
        and ex.strand == strand
        and j_start <= ex.start
        and ex.end <= j_end
    ]
    if strand == "-":
        skipped.sort(key=lambda ex: ex.start, reverse=True)
    else:
        skipped.sort(key=lambda ex: ex.start)
    return tuple(skipped)


def _junction_endpoints(
    j_tuple: tuple[str, int, int, str],
    exon_refs: Sequence[ExonRef],
) -> tuple[ExonRef | None, ExonRef | None]:
    contig, j_start, j_end, strand = j_tuple
    norm_c = _normalize_contig(contig)
    donor_ex: ExonRef | None = None
    acceptor_ex: ExonRef | None = None
    for ex in exon_refs:
        if _normalize_contig(ex.contig) != norm_c or ex.strand != strand:
            continue
        if strand == "+":
            if ex.end == j_start - 1:
                donor_ex = ex
            if ex.start == j_end + 1:
                acceptor_ex = ex
        else:
            if ex.start == j_end + 1:
                donor_ex = ex
            if ex.end == j_start - 1:
                acceptor_ex = ex
    return donor_ex, acceptor_ex


def _classify_candidate_event(
    cand: Any,
    exon_refs: Sequence[ExonRef],
    by_ordinal: Mapping[int, ExonRef],
    by_id: Mapping[str, ExonRef],
    canonical_j_map: Mapping[tuple[str, int, int, str], SpliceJunctionRef],
    affected_sites: Sequence[AffectedSpliceSite],
) -> tuple[
    SpliceEventKind,
    tuple[ExonRef, ...],
    tuple[SpliceJunctionRef, ...],
    tuple[SpliceJunctionRef, ...],
    int | None,
]:
    """Extract event kind, exons, original/predicted junctions, and best DNA ordinal rank."""
    from .effects.splice_effects import (
        CrypticAcceptor,
        CrypticDonor,
        ExonSkipping,
        IntronRetention,
        NormalSplicing,
    )

    ceff = cand.effect
    mechs = tuple(getattr(cand, "mechanisms", ()) or ())
    novel_j_tuples = _extract_novel_junction_tuples(ceff)

    # Extract skipped/affected exon numbers and DNA ordinal rank from SplicePlan if present
    skipped_nums: list[int] = []
    site_nums: list[int] = []
    site_sides: list[str] = []
    min_ordinal_rank: int | None = None
    for outcome in getattr(cand, "outcomes", ()) or ():
        splan = getattr(outcome.hypothesis, "splice_plan", None)
        if splan is None:
            continue
        okey = getattr(splan, "ordinal_key", None)
        if okey:
            rank_val = int(sum(okey))
            if min_ordinal_rank is None or rank_val < min_ordinal_rank:
                min_ordinal_rank = rank_val
        for skey, opt in getattr(splan, "choices", ()) or ():
            ex_n = getattr(skey, "exon_number", None)
            side = getattr(skey, "side", None)
            if isinstance(ex_n, int) and ex_n not in site_nums:
                site_nums.append(ex_n)
            if isinstance(side, str) and side not in site_sides:
                site_sides.append(side)
            if getattr(opt, "mechanism", None) == "exon_skip":
                for run in getattr(opt, "skipped_runs", ()) or ():
                    rn = run[0] if isinstance(run, tuple) and run else None
                    if isinstance(rn, int) and rn not in skipped_nums:
                        skipped_nums.append(rn)

    # Determine SpliceEventKind
    kind: SpliceEventKind
    if isinstance(ceff, ExonSkipping) or "exon_skip" in mechs:
        kind = "exon_skip"
    elif isinstance(ceff, IntronRetention) or "intron_retention" in mechs:
        kind = "intron_retention"
    elif isinstance(ceff, CrypticDonor) or ("cryptic" in mechs and "donor" in site_sides):
        kind = "cryptic_donor"
    elif isinstance(ceff, CrypticAcceptor) or ("cryptic" in mechs and "acceptor" in site_sides):
        kind = "cryptic_acceptor"
    elif "cryptic" in mechs:
        default_side = affected_sites[0].side if affected_sites else "donor"
        kind = "cryptic_donor" if default_side == "donor" else "cryptic_acceptor"
    elif isinstance(ceff, NormalSplicing) or mechs == ("normal",):
        # Check if this is an unmatched novel RNA junction candidate without annotated exon
        ev = getattr(cand, "evidence", None) or {}
        if novel_j_tuples and (ev.get("rna_observation") or ev.get("rna_support")):
            matched_skipped = _match_exon_by_junction_span(novel_j_tuples[0], exon_refs)
            donor_ex, acceptor_ex = _junction_endpoints(novel_j_tuples[0], exon_refs)
            if matched_skipped and donor_ex is not None and acceptor_ex is not None:
                kind = "exon_skip"
            else:
                kind = "novel_junction"
        else:
            kind = "preserved_splicing"
    elif novel_j_tuples:
        kind = "novel_junction"
    else:
        kind = "preserved_splicing"

    # Build ExonRef tuple
    exons: list[ExonRef] = []
    if kind == "exon_skip":
        for n in skipped_nums:
            if n in by_ordinal and by_ordinal[n] not in exons:
                exons.append(by_ordinal[n])
        if not exons and isinstance(ceff, ExonSkipping):
            aff = getattr(ceff, "affected_exon", None)
            if aff is not None:
                aid = getattr(aff, "exon_id", None)
                if aid and str(aid) in by_id:
                    exons.append(by_id[str(aid)])
                else:
                    for ref in exon_refs:
                        if ref.start == int(aff.start) and ref.end == int(aff.end):
                            exons.append(ref)
                            break
        if not exons and novel_j_tuples:
            for jt in novel_j_tuples:
                for ref in _match_exon_by_junction_span(jt, exon_refs):
                    if ref not in exons:
                        exons.append(ref)
        if not exons and affected_sites:
            exons.append(affected_sites[0].exon)
    elif kind == "novel_junction":
        # Novel RNA junction: never invent an exon ID! Attach explicit observed boundary ExonRef only if supplied.
        ev = getattr(cand, "evidence", None) or {}
        mt = getattr(ceff, "mutant_transcript", None)
        mt_ev = (getattr(mt, "evidence", None) or {}) if mt is not None else {}
        novel_span = ev.get("novel_exon_interval") or mt_ev.get("novel_exon_interval")
        if isinstance(novel_span, (tuple, list)) and len(novel_span) >= 3:
            n_strand = str(novel_span[3]) if len(novel_span) >= 4 else (exon_refs[0].strand if exon_refs else "+")
            exons.append(
                ExonRef(
                    contig=str(novel_span[0]),
                    start=int(novel_span[1]),
                    end=int(novel_span[2]),
                    strand=n_strand,
                    exon_id=None,
                    transcript_id=exon_refs[0].transcript_id if exon_refs else None,
                    transcript_name=exon_refs[0].transcript_name if exon_refs else None,
                    ordinal=None,
                    is_novel=True,
                )
            )
    else:
        for n in site_nums:
            if n in by_ordinal and by_ordinal[n] not in exons:
                exons.append(by_ordinal[n])
        if not exons and affected_sites:
            for s in affected_sites:
                if s.exon not in exons:
                    exons.append(s.exon)

    # Build original & predicted SpliceJunctionRef tuples
    original_junctions: list[SpliceJunctionRef] = []
    predicted_junctions: list[SpliceJunctionRef] = []

    if kind == "exon_skip" and exons:
        strand = exons[0].strand
        ordinals = sorted(ex.ordinal for ex in exons if ex.ordinal is not None)
        if ordinals:
            # Canonical junctions flanking the skipped exon block
            for left_ord in range(ordinals[0] - 1, ordinals[-1] + 1):
                left_ex = by_ordinal.get(left_ord)
                right_ex = by_ordinal.get(left_ord + 1)
                if left_ex is not None and right_ex is not None:
                    flank_jt = _exon_interval_junction(left_ex, right_ex, strand)
                    if flank_jt is not None and flank_jt in canonical_j_map:
                        original_junctions.append(canonical_j_map[flank_jt])
            # Predicted skip junction joining exon before first skipped to exon after last skipped
            if not novel_j_tuples:
                prev_ex = by_ordinal.get(ordinals[0] - 1)
                next_ex = by_ordinal.get(ordinals[-1] + 1)
                if prev_ex is not None and next_ex is not None:
                    skip_jt = _exon_interval_junction(prev_ex, next_ex, strand)
                    if skip_jt is not None:
                        predicted_junctions.append(
                            SpliceJunctionRef(
                                contig=skip_jt[0],
                                start=skip_jt[1],
                                end=skip_jt[2],
                                strand=skip_jt[3],
                                is_annotated=skip_jt in canonical_j_map,
                                donor_exon=prev_ex,
                                acceptor_exon=next_ex,
                            )
                        )
    elif exons and affected_sites:
        strand = exons[0].strand
        for s in affected_sites:
            ord_n = s.exon.ordinal
            if ord_n is None:
                continue
            if s.side == "donor":
                right_ex = by_ordinal.get(ord_n + 1)
                if right_ex is not None:
                    donor_jt = _exon_interval_junction(s.exon, right_ex, strand)
                    if donor_jt is not None and donor_jt in canonical_j_map:
                        jref = canonical_j_map[donor_jt]
                        if jref not in original_junctions:
                            original_junctions.append(jref)
            else:
                left_ex = by_ordinal.get(ord_n - 1)
                if left_ex is not None:
                    acc_jt = _exon_interval_junction(left_ex, s.exon, strand)
                    if acc_jt is not None and acc_jt in canonical_j_map:
                        jref = canonical_j_map[acc_jt]
                        if jref not in original_junctions:
                            original_junctions.append(jref)
        if kind == "preserved_splicing":
            predicted_junctions.extend(original_junctions)

    for jt in novel_j_tuples:
        d_ex, a_ex = _junction_endpoints(jt, exon_refs)
        jref = SpliceJunctionRef(
            contig=jt[0],
            start=jt[1],
            end=jt[2],
            strand=jt[3],
            is_annotated=jt in canonical_j_map,
            donor_exon=d_ex,
            acceptor_exon=a_ex,
        )
        if jref not in predicted_junctions:
            predicted_junctions.append(jref)

    return (
        kind,
        tuple(exons),
        tuple(original_junctions),
        tuple(predicted_junctions),
        min_ordinal_rank,
    )


def _event_dedup_key(
    kind: SpliceEventKind,
    exons: tuple[ExonRef, ...],
    predicted_junctions: tuple[SpliceJunctionRef, ...],
) -> tuple[Any, ...]:
    """Stable event identity independent of germline phase / protein variants."""
    exon_key = tuple(
        (ex.exon_id, _normalize_contig(ex.contig), ex.start, ex.end, ex.strand)
        for ex in exons
    )
    junc_key = tuple(
        (_normalize_contig(j.contig), j.start, j.end, j.strand)
        for j in predicted_junctions
    )
    if kind in ("exon_skip", "intron_retention", "preserved_splicing"):
        return (kind, exon_key)
    return (kind, exon_key, junc_key)


def _merge_event_evidence(evidences: Sequence[EvidenceSummary]) -> EvidenceSummary:
    """Deduplicate evidence across multiple protein candidates for the same splice event.

    Multiple phased protein candidates sharing one exon skip must NEVER inflate
    the event's evidence tier or duplicate sources/samples.
    """
    tier_priority = {
        "rna_allele_linked": 0,
        "rna_junction_unphased": 1,
        "dna_phased": 2,
        "dna_heuristic": 3,
        "dna_deterministic": 4,
        "unresolved": 5,
    }
    best = min(evidences, key=lambda e: tier_priority.get(e.tier, 99))
    sources = tuple(dict.fromkeys(s for e in evidences for s in e.sources))
    samples = tuple(dict.fromkeys(s for e in evidences for s in e.sample_ids))
    notes = tuple(dict.fromkeys(n for e in evidences for n in e.notes))
    return EvidenceSummary(
        tier=best.tier,
        ranking_basis=best.ranking_basis,
        sources=sources,
        sample_ids=samples,
        is_coexpressed=any(e.is_coexpressed for e in evidences),
        rna_junction_observed=any(e.rna_junction_observed for e in evidences),
        rna_allele_linked=any(e.rna_allele_linked for e in evidences),
        notes=notes,
    )


def discover_splice_events(effect: "MutationEffect") -> SpliceEventCollection:
    """Discover affected splice sites and dual-ranked exon-level splice events.

    Returns an empty :class:`SpliceEventCollection` when ``effect`` has no
    splice-site disruption, non-normal splice mechanism, or novel splice
    junction.
    """
    from .effect_summary import infer_uncertainty_axes, summarize_effect

    uncertainty_axes = infer_uncertainty_axes(effect)
    source, release, assembly = _genome_annotation_meta(effect)
    tx_id = effect.transcript_id
    tx_name = effect.transcript_name

    exon_refs, by_ordinal, by_id = _build_exon_refs(effect)
    _, canonical_j_map = _build_canonical_junctions(exon_refs)
    affected_sites = _infer_affected_sites(effect, exon_refs, by_ordinal, by_id)

    has_novel_j = any(
        bool(_extract_novel_junction_tuples(c.effect)) for c in effect.candidates
    ) or bool(_extract_novel_junction_tuples(effect))

    if "splicing" not in uncertainty_axes and not affected_sites and not has_novel_j:
        return SpliceEventCollection(
            affected_sites=(),
            events=(),
            transcript_id=tx_id,
            transcript_name=tx_name,
            annotation_source=source,
            annotation_release=release,
            assembly=assembly,
        )

    candidates = effect.candidates
    if not candidates:
        return SpliceEventCollection(
            affected_sites=affected_sites,
            events=(),
            transcript_id=tx_id,
            transcript_name=tx_name,
            annotation_source=source,
            annotation_release=release,
            assembly=assembly,
        )

    # Pull normalized per-candidate evidence & protein previews from EffectSummary
    full_summary = summarize_effect(effect, max_outcomes=max(len(candidates), 1))
    outcome_by_effect_id = {id(o.effect): o for o in full_summary.outcomes}

    # Group candidates into deduplicated splice events (preserving first-seen order)
    grouped: dict[tuple[Any, ...], dict[str, Any]] = {}
    order_keys: list[tuple[Any, ...]] = []

    for cand_idx, cand in enumerate(candidates):
        kind, exons, orig_j, pred_j, dna_ord_rank = _classify_candidate_event(
            cand, exon_refs, by_ordinal, by_id, canonical_j_map, affected_sites
        )
        dedup_key = _event_dedup_key(kind, exons, pred_j)
        outcome_view = outcome_by_effect_id.get(id(cand.effect))
        if outcome_view is None:
            single_s = summarize_effect(cand.effect, max_outcomes=1)
            ev_sum = single_s.evidence
            prot_prev = single_s.outcomes[0].protein
        else:
            ev_sum = outcome_view.evidence
            prot_prev = outcome_view.protein

        if dedup_key not in grouped:
            order_keys.append(dedup_key)
            grouped[dedup_key] = {
                "kind": kind,
                "exons": exons,
                "original_junctions": list(orig_j),
                "predicted_junctions": list(pred_j),
                "candidates": [cand],
                "evidences": [ev_sum],
                "previews": [prot_prev],
                "mechanisms": list(getattr(cand, "mechanisms", ()) or ()),
                "first_index": cand_idx,
                "dna_ordinal_rank": dna_ord_rank,
            }
        else:
            bucket = grouped[dedup_key]
            bucket["candidates"].append(cand)
            bucket["evidences"].append(ev_sum)
            if prot_prev not in bucket["previews"]:
                bucket["previews"].append(prot_prev)
            for m in getattr(cand, "mechanisms", ()) or ():
                if m not in bucket["mechanisms"]:
                    bucket["mechanisms"].append(m)
            for j in orig_j:
                if j not in bucket["original_junctions"]:
                    bucket["original_junctions"].append(j)
            for j in pred_j:
                if j not in bucket["predicted_junctions"]:
                    bucket["predicted_junctions"].append(j)
            if dna_ord_rank is not None:
                prev_r = bucket["dna_ordinal_rank"]
                if prev_r is None or dna_ord_rank < prev_r:
                    bucket["dna_ordinal_rank"] = dna_ord_rank

    # Build event comparison key for ranking & tie detection:
    # RNA allele-linked < RNA unphased < DNA (ordered by DNA ordinal rank / producer order)
    def _rank_key(bucket: Mapping[str, Any], merged_ev: EvidenceSummary) -> tuple[Any, ...]:
        if merged_ev.tier == "rna_allele_linked":
            ev_band = 0
        elif merged_ev.tier == "rna_junction_unphased":
            ev_band = 1
        else:
            ev_band = 2
        dna_r = bucket["dna_ordinal_rank"]
        # Use explicit DNA ordinal rank when present so equal-rank events tie honestly!
        if dna_r is not None:
            return (ev_band, dna_r)
        # Fallback for legacy SpliceOutcomeSet / synthetic candidates: preserve producer order,
        # but tie two events with identical (ev_band, kind, explicit evidence rank).
        explicit_rank = None
        for c in bucket["candidates"]:
            c_ev = getattr(c, "evidence", None) or {}
            if "rank" in c_ev:
                explicit_rank = c_ev["rank"]
                break
        if explicit_rank is not None:
            return (ev_band, explicit_rank)
        return (ev_band, bucket["first_index"])

    prepared: list[tuple[tuple[Any, ...], dict[str, Any], EvidenceSummary]] = []
    for k in order_keys:
        b = grouped[k]
        ev_merged = _merge_event_evidence(b["evidences"])
        prepared.append((_rank_key(b, ev_merged), b, ev_merged))

    prepared.sort(key=lambda item: (item[0], item[1]["first_index"]))

    # Compute overall ranks & ties
    overall_ranks: list[tuple[int, bool]] = []
    cur_rank = 1
    for i, (rkey, _, _) in enumerate(prepared):
        if i > 0 and rkey != prepared[i - 1][0]:
            cur_rank = i + 1
        tied = (i > 0 and rkey == prepared[i - 1][0]) or (
            i + 1 < len(prepared) and rkey == prepared[i + 1][0]
        )
        overall_ranks.append((cur_rank, tied))

    # Compute within-mechanism ranks & ties (grouped by kind)
    within_ranks: dict[int, tuple[int, bool]] = {}
    by_kind: dict[SpliceEventKind, list[int]] = {}
    for i, (_, b, _) in enumerate(prepared):
        by_kind.setdefault(b["kind"], []).append(i)
    for indices in by_kind.values():
        k_rank = 1
        for pos, idx in enumerate(indices):
            rkey = prepared[idx][0]
            if pos > 0 and rkey != prepared[indices[pos - 1]][0]:
                k_rank = pos + 1
            tied = (pos > 0 and rkey == prepared[indices[pos - 1]][0]) or (
                pos + 1 < len(indices) and rkey == prepared[indices[pos + 1]][0]
            )
            within_ranks[idx] = (k_rank, tied)

    rel_default = (
        affected_sites[0].relationship_to_variant
        if affected_sites
        else "associated with input variant"
    )

    events: list[SpliceEvent] = []
    for i, (_, b, ev_merged) in enumerate(prepared):
        o_rank, o_tied = overall_ranks[i]
        w_rank, w_tied = within_ranks[i]
        events.append(
            SpliceEvent(
                kind=b["kind"],
                exons=b["exons"],
                original_junctions=tuple(b["original_junctions"]),
                predicted_junctions=tuple(b["predicted_junctions"]),
                affected_sites=affected_sites,
                relationship_to_variant=rel_default,
                within_mechanism_rank=w_rank,
                within_mechanism_tied=w_tied,
                overall_rank=o_rank,
                overall_tied=o_tied,
                ranking_basis=ev_merged.ranking_basis,
                evidence=ev_merged,
                protein_candidates=tuple(b["candidates"]),
                protein_previews=tuple(b["previews"]),
                mechanisms=tuple(b["mechanisms"]),
                transcript_id=tx_id,
                transcript_name=tx_name,
                annotation_source=source,
                annotation_release=release,
                assembly=assembly,
            )
        )

    return SpliceEventCollection(
        affected_sites=affected_sites,
        events=tuple(events),
        transcript_id=tx_id,
        transcript_name=tx_name,
        annotation_source=source,
        annotation_release=release,
        assembly=assembly,
    )


__all__ = [
    "AffectedSpliceSite",
    "ExonRef",
    "SpliceEvent",
    "SpliceEventCollection",
    "SpliceJunctionRef",
    "discover_splice_events",
]
