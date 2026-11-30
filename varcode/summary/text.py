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

"""Plain-text multi-resolution renderers for :class:`~varcode.EffectSummary` and collections."""

from __future__ import annotations

from typing import TYPE_CHECKING

from .models import EffectSummary, OutcomeSummary

if TYPE_CHECKING:
    from ..effects.effect_collection import EffectCollection


def _compact_outcome_piece(o: OutcomeSummary) -> str:
    if "exon_skip" in o.mechanisms:
        ex_part = o.mechanism_label.split("(")[0].strip().replace("exon ", "ex")
        if o.protein.length_delta:
            return "%s (%+daa)" % (ex_part, o.protein.length_delta)
        return "%s (%s)" % (ex_part, o.label)
    if o.effect_type == "Unresolved":
        return o.mechanism_label + "?"
    return o.label


def _format_outcome_desc(o: OutcomeSummary) -> str:
    if o.effect_type == "Unresolved" and o.label.startswith("unresolved-"):
        return "Unresolved (%s)" % o.label[len("unresolved-") :]
    if o.label.lower() != o.effect_type.lower():
        return "%s %s" % (o.effect_type, o.label)
    return o.effect_type


def render_compact(s: EffectSummary) -> str:
    """Level 0: Micro / cell (~15–50 chars) surfacing uncertainty compactly."""
    if not s.outcomes:
        return "unresolved"
    top = s.outcomes[0]

    if s.status == "resolved":
        return top.label

    if s.status == "unresolved":
        if s.search_status == "capped" and s.reference is not None:
            return "%s [capped: %s]" % (
                s.reference.short_description,
                ",".join(s.uncertainty_axes) or "limit",
            )
        reason = top.protein.unavailable_reason or top.label
        return "unresolved (%s)" % reason

    if "phasing" in s.uncertainty_axes and "splicing" not in s.uncertainty_axes:
        tied = [o.label for o in s.outcomes if o.rank == 1]
        if len(tied) >= 2:
            sep = ", " if s.coexpressed_outcomes else " | "
            extra = " +%d" % (s.total_outcomes - len(tied)) if s.total_outcomes > len(tied) else ""
            tag = "RNA-cis" if s.evidence.tier == "rna_allele_linked" else "phase?"
            return "%s%s [%s]" % (sep.join(tied[:2]), extra, tag)
        return "%s [phase? +%d]" % (top.label, s.total_outcomes - 1)

    if "splicing" in s.uncertainty_axes:
        site_tag = s.feature_context.short_label.split("(")[0].strip()
        if top.mechanisms == ("normal",):
            alt_skip = next((o for o in s.outcomes[1:] if "exon_skip" in o.mechanisms), None)
            if alt_skip is not None:
                return "%s [splice?: %s]" % (top.label, _compact_outcome_piece(alt_skip))
            return "%s [splice?: +%d]" % (top.label, s.total_outcomes - 1)
        lead = _compact_outcome_piece(top)
        if s.evidence.tier in ("rna_allele_linked", "rna_junction_unphased"):
            return "%s: %s [%s]" % (site_tag, lead, s.evidence.short_tag)
        rem = s.total_outcomes - 1
        suffix = " [+%d splice?]" % rem if rem > 0 else " [splice?]"
        return "%s: %s%s" % (site_tag, lead, suffix)

    rem = s.total_outcomes - 1
    axes = ",".join(s.uncertainty_axes) if s.uncertainty_axes else "uncertain"
    if rem > 0:
        return "%s [%s? +%d]" % (top.label, axes, rem)
    return "%s [%s?]" % (top.label, axes)


def render_oneline(s: EffectSummary) -> str:
    """Level 1: One-line summary (~70–120 chars) for CLI, loops, and tables."""
    head_parts: list[str] = []
    if s.gene_name:
        if s.transcript_id:
            head_parts.append("%s (%s)" % (s.gene_name, s.transcript_id))
        else:
            head_parts.append(s.gene_name)
    elif s.transcript_id:
        head_parts.append(s.transcript_id)
    head_parts.append(s.variant_description)
    prefix = " · ".join(head_parts)

    top = s.outcomes[0]
    ev_tag = s.evidence.short_tag

    if s.status == "resolved":
        prot = " (%d aa)" % top.protein.length if top.protein.length is not None else ""
        desc = _format_outcome_desc(top)
        return "%s · %s%s [%s]" % (prefix, desc, prot, ev_tag)

    if s.status == "unresolved":
        ref_part = "ref %s; " % s.reference.short_description if s.reference is not None else ""
        return "%s · %s%s [%s]" % (prefix, ref_part, s.feature_context.label, ev_tag)

    if "phasing" in s.uncertainty_axes and "splicing" not in s.uncertainty_axes:
        inv_part = s.invariant.description.split(" across")[0] if s.invariant else top.effect_type
        sep = ", " if s.coexpressed_outcomes else " | "
        choices = sep.join(
            "%s (%s)" % (o.label, o.mechanism_label) for o in s.outcomes[:2]
        )
        if s.total_outcomes > 2:
            choices += " +%d" % (s.total_outcomes - 2)
        return "%s · %s [phase?]: %s [%s]" % (prefix, inv_part, choices, ev_tag)

    if "splicing" in s.uncertainty_axes:
        feat = s.feature_context.short_label
        if top.mechanisms == ("normal",):
            alt_parts = [_compact_outcome_piece(o) for o in s.outcomes[1:3]]
            if s.total_outcomes > 3:
                alt_parts.append("+%d" % (s.total_outcomes - 3))
            alt_txt = "; or " + ", ".join(alt_parts) if alt_parts else ""
            return "%s · %s · %s if spliced%s [%s]" % (
                prefix, feat, top.label, alt_txt, ev_tag
            )
        lead = _compact_outcome_piece(top)
        if top.protein.length is not None:
            lead += ", %d aa" % top.protein.length
        others = [
            "normal" if o.mechanisms == ("normal",) else _compact_outcome_piece(o)
            for o in s.outcomes[1:3]
        ]
        if s.omitted_outcomes:
            others.append("+%d" % s.omitted_outcomes)
        other_txt = "; also " + ", ".join(others) if others else ""
        coex = " (co-expressed)" if s.coexpressed_outcomes else ""
        return "%s · %s · %s %s%s [%s%s]" % (
            prefix, feat, top.rank_label, lead, other_txt, ev_tag, coex
        )

    return "%s · %s · %s [%s]" % (prefix, s.feature_context.short_label, render_compact(s), ev_tag)


def render_detailed(s: EffectSummary) -> str:
    """Level 2: Uniform 4-band plain-text card for any variant effect."""
    lines: list[str] = []

    title_parts = [p for p in (s.gene_name, s.variant_description, s.genome_label) if p]
    header_left = " · ".join(title_parts)

    if s.status == "resolved":
        badge = "[RESOLVED]"
    elif s.status == "unresolved":
        badge = "[UNRESOLVED: %s]" % (", ".join(s.uncertainty_axes) or s.search_status)
    else:
        badge = "[UNCERTAIN: %s]" % (", ".join(s.uncertainty_axes) or "multiple outcomes")
    lines.append("%s  %s" % (header_left, badge))

    if s.transcript_id:
        tx_line = "Transcript  %s" % s.transcript_id
        if s.transcript_name and s.transcript_name != s.transcript_id:
            tx_line += " (%s)" % s.transcript_name
        if s.orf_id:
            tx_line += " · ORF %s" % s.orf_id
        lines.append(tx_line)

    if s.status == "resolved" and len(s.outcomes) == 1:
        top = s.outcomes[0]
        lines.append(
            "Outcome     %s · %s · %s · %s"
            % (_format_outcome_desc(top), s.feature_context.label, top.protein.format_compact(), s.evidence.short_tag)
        )
        if top.protein.junction_flank:
            lines.append("Flank       %s" % top.protein.junction_flank)
        if s.feature_context.so_consequence:
            lines.append("SO          %s" % s.feature_context.so_consequence)
        return "\n".join(lines)

    lines.append("Feature     %s" % s.feature_context.label)
    if s.feature_context.so_consequence:
        lines.append("SO          %s" % s.feature_context.so_consequence)
    if s.reference is not None:
        lines.append("Reference   %s" % s.reference.format_line())
    if s.invariant is not None:
        lines.append("Invariant   %s" % s.invariant.description)

    basis_note = s.evidence.notes[0] if s.evidence.notes else s.evidence.short_tag
    search_note = "" if s.search_status == "exhaustive" else "; search=%s" % s.search_status
    coex_note = "; co-expressed isoforms" if s.coexpressed_outcomes else ""
    lines.append(
        "Outcomes    (%s; %d total%s%s):"
        % (basis_note, s.total_outcomes, coex_note, search_note)
    )
    for o in s.outcomes:
        desc = _format_outcome_desc(o)
        prot = o.protein.format_compact()
        flank = "  %s" % o.protein.junction_flank if o.protein.junction_flank else ""
        lines.append(
            "  %-4s %-28s %-28s %-22s [%s]%s"
            % (o.rank_label, desc, o.mechanism_label, prot, o.evidence.short_tag, flank)
        )
    if s.omitted_outcomes:
        lines.append("  +%d more outcome%s (inspect effect.candidates)" % (
            s.omitted_outcomes, "" if s.omitted_outcomes == 1 else "s"
        ))

    hints: list[str] = ["effect.candidates"]
    if "splicing" in s.uncertainty_axes:
        hints.insert(0, "effect.splice_events.exon_skips()")
        if s.omitted_outcomes:
            hints.insert(1, "effect.summary(max_outcomes=%d)" % s.total_outcomes)
    if s.search_status == "capped":
        hints.insert(0, "effect.query_outcomes()")
    elif "phasing" in s.uncertainty_axes:
        hints.insert(0, "effect.phase_summary")
    lines.append("Inspect     %s" % " · ".join(hints))

    return "\n".join(lines)


def summarize_effect_collection(
    collection: "EffectCollection",
    *,
    max_rows: int = 50,
) -> str:
    """Render a compact, scannable plain-text table for an :class:`EffectCollection`."""
    from .builder import summarize_effect

    if isinstance(max_rows, bool) or not isinstance(max_rows, int) or max_rows < 1:
        raise ValueError("max_rows must be a positive integer, got %r" % (max_rows,))
    total = len(collection)
    if total == 0:
        return "EffectCollection (0 effects)"

    shown = list(collection[:max_rows])
    summaries = [summarize_effect(e) for e in shown]
    n_uncertain = sum(1 for s in summaries if s.status != "resolved")

    headers = ("Variant", "Gene", "Transcript", "Effect (compact)", "Uncertainty", "Evidence")
    rows = [
        (
            s.variant_description,
            s.gene_name or "-",
            s.transcript_id or "-",
            render_compact(s),
            ",".join(s.uncertainty_axes) if s.uncertainty_axes else "-",
            s.evidence.short_tag,
        )
        for s in summaries
    ]

    widths = [
        max(len(h), *(len(r[i]) for r in rows))
        for i, h in enumerate(headers)
    ]
    fmt = "  ".join("%%-%ds" % w for w in widths)

    lines = [
        "EffectCollection (%d effect%s; %d shown, %d uncertain/unresolved)"
        % (total, "" if total == 1 else "s", len(shown), n_uncertain),
        fmt % headers,
        "  ".join("-" * w for w in widths),
    ]
    for r in rows:
        lines.append(fmt % r)
    if total > len(shown):
        lines.append("... +%d more effects (pass max_rows=%d to show all)" % (total - len(shown), total))
    return "\n".join(lines)


__all__ = [
    "render_compact",
    "render_detailed",
    "render_oneline",
    "summarize_effect_collection",
]
