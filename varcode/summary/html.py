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

"""XSS-safe Jupyter notebook HTML renderers for :class:`~varcode.EffectSummary` and collections."""

from __future__ import annotations

import html as _html
from typing import TYPE_CHECKING

from .models import EffectSummary, EvidenceTier, OutcomeSummary, SummaryStatus

if TYPE_CHECKING:
    from ..effects.effect_collection import EffectCollection


def _badge_colors(status: SummaryStatus, tier: EvidenceTier) -> tuple[str, str]:
    if tier == "rna_allele_linked":
        return "#0f5132", "#d1e7dd"
    if tier == "rna_junction_unphased":
        return "#055160", "#cff4fc"
    if status == "resolved":
        return "#1b4332", "#d8f3dc"
    if status == "unresolved":
        return "#842029", "#f8d7da"
    return "#664d03", "#fff3cd"


def _outcome_desc(o: OutcomeSummary) -> str:
    if o.effect_type == "Unresolved" and o.label.startswith("unresolved-"):
        return "Unresolved (%s)" % o.label[len("unresolved-") :]
    if o.label.lower() != o.effect_type.lower():
        return "%s %s" % (o.effect_type, o.label)
    return o.effect_type


def render_effect_html(s: EffectSummary) -> str:
    """Self-contained, XSS-safe Jupyter HTML card for an :class:`EffectSummary`."""
    esc = _html.escape
    fg, bg = _badge_colors(s.status, s.evidence.tier)
    if s.status == "resolved":
        badge_text = "Resolved"
    elif s.status == "unresolved":
        badge_text = "Unresolved: %s" % (", ".join(s.uncertainty_axes) or s.search_status)
    else:
        badge_text = "Uncertain: %s" % (", ".join(s.uncertainty_axes) or "multiple")

    title_parts = [p for p in (s.gene_name, s.variant_description, s.genome_label) if p]
    title_html = esc(" · ".join(title_parts))

    meta_rows: list[tuple[str, str]] = []
    if s.transcript_id:
        tx_val = esc(s.transcript_id)
        if s.transcript_name and s.transcript_name != s.transcript_id:
            tx_val += " (%s)" % esc(s.transcript_name)
        if s.orf_id:
            tx_val += " · ORF %s" % esc(s.orf_id)
        meta_rows.append(("Transcript", tx_val))
    meta_rows.append(("Feature", esc(s.feature_context.label)))
    if s.feature_context.so_consequence:
        meta_rows.append(("SO", "<code>%s</code>" % esc(s.feature_context.so_consequence)))
    if s.reference is not None:
        meta_rows.append(("Reference", esc(s.reference.format_line())))
    if s.invariant is not None:
        meta_rows.append(("Invariant", "<strong>%s</strong>" % esc(s.invariant.description)))

    meta_html = "".join(
        "<tr><th style='text-align:left;padding:2px 10px 2px 0;color:#555;font-weight:600;white-space:nowrap;'>%s</th>"
        "<td style='padding:2px 0;'>%s</td></tr>" % (esc(k), v)
        for k, v in meta_rows
    )

    outcome_rows: list[str] = []
    for o in s.outcomes:
        desc = _outcome_desc(o)
        prot_cell = esc(o.protein.format_compact())
        if o.protein.junction_flank:
            prot_cell += "<br><code style='font-size:11px;'>%s</code>" % esc(o.protein.junction_flank)
        if o.novel_junctions:
            j_str = ", ".join("%s:%d-%d(%s)" % j for j in o.novel_junctions[:2])
            prot_cell += "<br><span style='font-size:11px;color:#555;'>junction %s</span>" % esc(j_str)
        outcome_rows.append(
            "<tr style='border-top:1px solid #e9ecef;'>"
            "<td style='padding:4px 8px;font-weight:600;'>%s</td>"
            "<td style='padding:4px 8px;'><code>%s</code></td>"
            "<td style='padding:4px 8px;'>%s</td>"
            "<td style='padding:4px 8px;'>%s</td>"
            "<td style='padding:4px 8px;'><span style='font-size:11px;padding:1px 6px;border-radius:3px;background:#f1f3f5;'>%s</span></td>"
            "</tr>"
            % (
                esc(o.rank_label),
                esc(desc),
                esc(o.mechanism_label),
                prot_cell,
                esc(o.evidence.short_tag),
            )
        )

    omitted_html = ""
    if s.omitted_outcomes:
        omitted_html = (
            "<div style='margin-top:6px;font-size:12px;color:#555;'>+%d more outcome%s not shown "
            "(call <code>effect.summary(max_outcomes=%d)</code> or inspect <code>effect.candidates</code>).</div>"
            % (s.omitted_outcomes, "" if s.omitted_outcomes == 1 else "s", s.total_outcomes)
        )

    note_txt = s.evidence.notes[0] if s.evidence.notes else s.evidence.short_tag
    return (
        "<div class='varcode-effect-summary' style='font-family:system-ui,-apple-system,sans-serif;"
        "border:1px solid #dee2e6;border-radius:6px;padding:10px 14px;max-width:860px;line-height:1.4;font-size:13px;'>"
        "<div style='display:flex;justify-content:space-between;align-items:center;gap:8px;margin-bottom:6px;'>"
        "<strong style='font-size:14px;'>%s</strong>"
        "<span style='font-size:11px;font-weight:600;padding:2px 8px;border-radius:10px;color:%s;background:%s;'>%s</span>"
        "</div>"
        "<table style='border-collapse:collapse;margin-bottom:8px;font-size:12.5px;'>%s</table>"
        "<div style='font-size:12px;color:#555;margin-bottom:4px;'>Outcomes (%s · %d total)</div>"
        "<table style='border-collapse:collapse;width:100%%;font-size:12.5px;'>"
        "<thead><tr style='text-align:left;color:#555;border-bottom:1px solid #ced4da;'>"
        "<th style='padding:4px 8px;'>Rank</th>"
        "<th style='padding:4px 8px;'>Outcome</th>"
        "<th style='padding:4px 8px;'>Mechanism / Phase</th>"
        "<th style='padding:4px 8px;'>Protein</th>"
        "<th style='padding:4px 8px;'>Evidence</th>"
        "</tr></thead><tbody>%s</tbody></table>"
        "%s</div>"
        % (
            title_html,
            fg,
            bg,
            esc(badge_text),
            meta_html,
            esc(note_txt),
            s.total_outcomes,
            "".join(outcome_rows),
            omitted_html,
        )
    )


def render_effect_collection_html(
    collection: "EffectCollection",
    *,
    max_rows: int = 50,
) -> str:
    """Self-contained Jupyter HTML table for an :class:`EffectCollection`."""
    from .builder import summarize_effect
    from .text import render_compact

    esc = _html.escape
    total = len(collection)
    if total == 0:
        return "<div class='varcode-effect-collection'><em>Empty EffectCollection (0 effects)</em></div>"

    shown = list(collection[:max_rows])
    summaries = [summarize_effect(e) for e in shown]
    rows_html: list[str] = []
    for s in summaries:
        fg, bg = _badge_colors(s.status, s.evidence.tier)
        unc_cell = (
            "<span style='font-size:11px;font-weight:600;padding:1px 6px;border-radius:8px;color:%s;background:%s;'>%s</span>"
            % (fg, bg, esc(", ".join(s.uncertainty_axes)))
            if s.uncertainty_axes
            else "<span style='color:#6c757d;'>resolved</span>"
        )
        rows_html.append(
            "<tr style='border-top:1px solid #e9ecef;'>"
            "<td style='padding:4px 8px;'><code>%s</code></td>"
            "<td style='padding:4px 8px;'>%s</td>"
            "<td style='padding:4px 8px;'><code>%s</code></td>"
            "<td style='padding:4px 8px;'><code>%s</code></td>"
            "<td style='padding:4px 8px;'>%s</td>"
            "<td style='padding:4px 8px;'>%s</td>"
            "</tr>"
            % (
                esc(s.variant_description),
                esc(s.gene_name or "-"),
                esc(s.transcript_id or "-"),
                esc(render_compact(s)),
                unc_cell,
                esc(s.evidence.short_tag),
            )
        )
    footer = ""
    if total > len(shown):
        footer = (
            "<div style='margin-top:6px;font-size:12px;color:#555;'>Showing %d of %d effects.</div>"
            % (len(shown), total)
        )
    return (
        "<div class='varcode-effect-collection' style='font-family:system-ui,-apple-system,sans-serif;font-size:12.5px;'>"
        "<div style='font-weight:600;margin-bottom:4px;'>EffectCollection (%d effect%s)</div>"
        "<table style='border-collapse:collapse;width:100%%;'>"
        "<thead><tr style='text-align:left;color:#555;border-bottom:1px solid #ced4da;'>"
        "<th style='padding:4px 8px;'>Variant</th>"
        "<th style='padding:4px 8px;'>Gene</th>"
        "<th style='padding:4px 8px;'>Transcript</th>"
        "<th style='padding:4px 8px;'>Effect (compact)</th>"
        "<th style='padding:4px 8px;'>Status / Uncertainty</th>"
        "<th style='padding:4px 8px;'>Evidence</th>"
        "</tr></thead><tbody>%s</tbody></table>%s</div>"
        % (total, "" if total == 1 else "s", "".join(rows_html), footer)
    )


__all__ = [
    "render_effect_collection_html",
    "render_effect_html",
]
