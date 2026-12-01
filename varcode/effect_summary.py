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

"""Structured, multi-resolution summaries and notebook displays for variant effects.

Every :class:`~varcode.MutationEffect` — coding, splice-adjacent, germline-phased,
structural, extra-ORF, or unresolved — can be inspected through one uniform
:class:`EffectSummary` record rendered at four zoom levels:

* ``"compact"`` — micro cell / badge (~15–50 chars) for tables, CSVs, and logs.
* ``"oneline"`` — scannable single-line summary (~70–120 chars) for CLI loops.
* ``"detailed"`` — structured multi-line card with feature context, reference
  anchor, invariants, ranked outcomes, protein previews, and drilldown hints.
* ``_repr_html_()`` — self-contained HTML card for Jupyter notebooks.

Formatting follows established genomics conventions without altering existing
``short_description`` or ``__str__`` behavior:

* **HGVS**: range notation for multi-residue deletions (``p.E92_K163del``),
  comma-separated co-expressed RNA isoforms vs mutually exclusive alternatives,
  unknown-phase notation ``(;)``, and strict separation of predicted/translated
  protein sequences from experimentally observed proteins.
* **Sequence Ontology / VEP**: compound ``&``-joined consequence terms (such as
  ``synonymous_variant&splice_region_variant``) so splice-adjacent silent or
  intronic calls visibly carry their splice trigger.
* **ClinGen SVI (Walker et al., AJHG 2023)**: explicit frame/length deltas,
  co-expressed isoform preservation, and separation of ordinal DNA preferences,
  unphased sample RNA junctions, and allele-linked RNA support.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
import html as _html
from typing import TYPE_CHECKING, Any, Literal

if TYPE_CHECKING:
    from .effects.base import MutationEffect
    from .effects.effect_collection import EffectCollection
    from .prediction_refinement import OutcomeQueryResult, PhaseSummary
    from .splice_events import SpliceEventCollection

SummaryStyle = Literal["compact", "oneline", "detailed"]
EquivalenceUnit = Literal["effect", "protein", "transcript"]
SummaryStatus = Literal["resolved", "uncertain", "unresolved"]
SearchStatus = Literal["exhaustive", "certified_top_k", "certified_local", "best_so_far", "capped"]
EvidenceTier = Literal[
    "dna_deterministic",
    "dna_heuristic",
    "dna_phased",
    "rna_junction_unphased",
    "rna_allele_linked",
    "unresolved",
]
SequenceSource = Literal["dna_predicted", "rna_translated", "unavailable"]
FeatureKind = Literal[
    "splice_site",
    "phase_overlap",
    "structural",
    "coding",
    "noncoding",
    "unresolved",
]

_VALID_STYLES = ("compact", "oneline", "detailed")
_VALID_EQUIVALENCE = ("effect", "protein", "transcript")
_DNA_SOURCES = frozenset({"varcode", "varcode.dna", "transcript_model", "fast", "protein_diff"})


# ---------------------------------------------------------------------------
# Structured data records
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ProteinPreview:
    """Human-readable summary of a predicted or RNA-translated protein product.

    ``sequence_source`` never asserts an experimentally observed protein; RNA
    models translate sequence in silico and are labeled ``"rna_translated"``.
    """

    length: int | None
    reference_length: int | None
    length_delta: int | None
    range_notation: str | None
    junction_flank: str | None
    unavailable_reason: str | None
    sequence_source: SequenceSource

    def format_compact(self) -> str:
        """Compact protein length/delta or unavailability string."""
        if self.length is None:
            if self.unavailable_reason:
                return "unavailable (%s)" % self.unavailable_reason
            return "unavailable"
        if self.length_delta:
            sign = "+" if self.length_delta > 0 else ""
            return "%d aa (%s%d aa)" % (self.length, sign, self.length_delta)
        if self.reference_length is not None and self.length == self.reference_length:
            return "%d aa" % self.length
        return "%d aa" % self.length

    def to_dict(self) -> dict[str, Any]:
        return {
            "length": self.length,
            "reference_length": self.reference_length,
            "length_delta": self.length_delta,
            "range_notation": self.range_notation,
            "junction_flank": self.junction_flank,
            "unavailable_reason": self.unavailable_reason,
            "sequence_source": self.sequence_source,
        }


@dataclass(frozen=True)
class EvidenceSummary:
    """Normalized epistemic provenance and ranking basis for an effect or outcome."""

    tier: EvidenceTier
    ranking_basis: str
    sources: tuple[str, ...] = ()
    sample_ids: tuple[str, ...] = ()
    is_coexpressed: bool = False
    rna_junction_observed: bool = False
    rna_allele_linked: bool = False
    notes: tuple[str, ...] = ()

    @property
    def short_tag(self) -> str:
        """Short human badge naming the evidence tier."""
        tags = {
            "dna_deterministic": "DNA",
            "dna_heuristic": "DNA heuristic",
            "dna_phased": "DNA phased",
            "rna_junction_unphased": "RNA junction",
            "rna_allele_linked": "RNA-cis",
            "unresolved": "unresolved",
        }
        if self.ranking_basis == "unphased_tie":
            return "DNA unphased"
        return tags[self.tier]

    def to_dict(self) -> dict[str, Any]:
        return {
            "tier": self.tier,
            "ranking_basis": self.ranking_basis,
            "short_tag": self.short_tag,
            "sources": list(self.sources),
            "sample_ids": list(self.sample_ids),
            "is_coexpressed": self.is_coexpressed,
            "rna_junction_observed": self.rna_junction_observed,
            "rna_allele_linked": self.rna_allele_linked,
            "notes": list(self.notes),
        }


@dataclass(frozen=True)
class ReferenceAnchor:
    """Single-variant, reference-relative annotation kept visible alongside sample outcomes."""

    effect: "MutationEffect | None"
    effect_type: str
    short_description: str
    protein_length: int | None
    conditional_on: str | None = None
    in_sample_shortlist: bool = True

    def format_line(self) -> str:
        parts = [self.effect_type]
        if self.short_description and self.short_description.lower() != self.effect_type.lower():
            parts.append(self.short_description)
        base = " ".join(parts)
        if self.conditional_on == "preserved_splicing":
            base += " (if splicing preserved)"
        elif self.conditional_on:
            base += " (%s)" % self.conditional_on.replace("_", " ")
        if self.protein_length is not None:
            base += " · %d aa" % self.protein_length
        if not self.in_sample_shortlist:
            base += " [not in top shortlist]"
        return base

    def to_dict(self) -> dict[str, Any]:
        return {
            "effect_type": self.effect_type,
            "short_description": self.short_description,
            "protein_length": self.protein_length,
            "conditional_on": self.conditional_on,
            "in_sample_shortlist": self.in_sample_shortlist,
        }


@dataclass(frozen=True)
class FeatureContext:
    """What genomic or transcript feature triggered this effect or its uncertainty."""

    kind: FeatureKind
    label: str
    short_label: str
    so_terms: tuple[str, ...] = ()
    details: Mapping[str, Any] = field(default_factory=dict)

    @property
    def so_consequence(self) -> str:
        """Sequence Ontology / VEP style ``&``-joined consequence string."""
        return "&".join(self.so_terms)

    def to_dict(self) -> dict[str, Any]:
        return {
            "kind": self.kind,
            "label": self.label,
            "short_label": self.short_label,
            "so_terms": list(self.so_terms),
            "so_consequence": self.so_consequence,
            "details": dict(self.details),
        }


@dataclass(frozen=True)
class InvariantSummary:
    """Consequence property that holds across every compatible outcome."""

    description: str
    kind: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "description": self.description,
            "kind": self.kind,
        }


@dataclass(frozen=True)
class OutcomeSummary:
    """One ranked, deduplicated sample outcome inside an :class:`EffectSummary`."""

    rank: int
    tied: bool
    effect: "MutationEffect"
    effect_type: str
    label: str
    mechanisms: tuple[str, ...]
    mechanism_label: str
    phase_states: tuple[tuple[str, str], ...]
    protein: ProteinPreview
    evidence: EvidenceSummary
    novel_junctions: tuple[tuple[str, int, int, str], ...] = ()
    n_merged_outcomes: int = 1

    @property
    def rank_label(self) -> str:
        return "#%d=" % self.rank if self.tied else "#%d" % self.rank

    def to_dict(self) -> dict[str, Any]:
        return {
            "rank": self.rank,
            "tied": self.tied,
            "rank_label": self.rank_label,
            "effect_type": self.effect_type,
            "label": self.label,
            "mechanisms": list(self.mechanisms),
            "mechanism_label": self.mechanism_label,
            "phase_states": [list(item) for item in self.phase_states],
            "protein": self.protein.to_dict(),
            "evidence": self.evidence.to_dict(),
            "novel_junctions": [list(j) for j in self.novel_junctions],
            "n_merged_outcomes": self.n_merged_outcomes,
        }


@dataclass(frozen=True)
class EffectSummary:
    """Unified, multi-resolution summary of a :class:`~varcode.MutationEffect`.

    Use :meth:`format` with ``"compact"``, ``"oneline"``, or ``"detailed"``,
    convert to ``str()`` for the detailed card, display directly in Jupyter
    notebooks via ``_repr_html_()``, or inspect structured fields programmatically.
    """

    effect: "MutationEffect"
    gene_name: str | None
    gene_id: str | None
    variant_description: str
    genome_label: str | None
    transcript_id: str | None
    transcript_name: str | None
    orf_id: str | None
    status: SummaryStatus
    uncertainty_axes: tuple[str, ...]
    search_status: SearchStatus
    equivalence: EquivalenceUnit
    feature_context: FeatureContext
    reference: ReferenceAnchor | None
    invariant: InvariantSummary | None
    outcomes: tuple[OutcomeSummary, ...]
    total_outcomes: int
    omitted_outcomes: int
    coexpressed_outcomes: bool
    evidence: EvidenceSummary

    def format(self, style: SummaryStyle = "detailed") -> str:
        """Render this summary at ``"compact"``, ``"oneline"``, or ``"detailed"`` density."""
        if style not in _VALID_STYLES:
            raise ValueError(
                "style must be one of %r, got %r" % (_VALID_STYLES, style)
            )
        if style == "compact":
            return _render_compact(self)
        if style == "oneline":
            return _render_oneline(self)
        return _render_detailed(self)

    def __str__(self) -> str:
        return self.format("detailed")

    def _repr_html_(self) -> str:
        return _render_effect_html(self)

    def to_dict(self) -> dict[str, Any]:
        """Serialize this summary view into JSON-friendly Python primitives."""
        return {
            "gene_name": self.gene_name,
            "gene_id": self.gene_id,
            "variant": self.variant_description,
            "genome": self.genome_label,
            "transcript_id": self.transcript_id,
            "transcript_name": self.transcript_name,
            "orf_id": self.orf_id,
            "status": self.status,
            "uncertainty_axes": list(self.uncertainty_axes),
            "search_status": self.search_status,
            "equivalence": self.equivalence,
            "feature_context": self.feature_context.to_dict(),
            "reference": None if self.reference is None else self.reference.to_dict(),
            "invariant": None if self.invariant is None else self.invariant.to_dict(),
            "outcomes": [o.to_dict() for o in self.outcomes],
            "total_outcomes": self.total_outcomes,
            "omitted_outcomes": self.omitted_outcomes,
            "coexpressed_outcomes": self.coexpressed_outcomes,
            "evidence": self.evidence.to_dict(),
            "compact": self.format("compact"),
            "oneline": self.format("oneline"),
        }


# ---------------------------------------------------------------------------
# Introspection helpers
# ---------------------------------------------------------------------------


def _safe_short_label(effect: "MutationEffect") -> str:
    """Human-readable effect description using range notation for long deletions."""
    try:
        return effect.format_short_description(deletion_notation="range")
    except Exception:
        return effect.short_description


def _genome_label(effect: "MutationEffect") -> str | None:
    genome = getattr(effect.variant, "genome", None) or getattr(
        effect.reference_transcript, "genome", None
    )
    if genome is None:
        return None
    ref_name = getattr(genome, "reference_name", None)
    release = getattr(genome, "release", None)
    species = getattr(genome, "species", None)
    if ref_name and release is not None:
        return "%s · Ensembl %s" % (ref_name, release)
    if ref_name:
        return str(ref_name)
    if release is not None:
        return "Ensembl %s" % release
    if species is not None:
        return str(getattr(species, "latin_name", species))
    return None


def _variant_label(effect: "MutationEffect") -> str:
    variant = getattr(effect, "variant", None)
    if variant is None:
        return "unknown-variant"
    if getattr(variant, "is_structural", False):
        return getattr(variant, "short_description", str(variant))
    contig = getattr(variant, "contig", None)
    start = getattr(variant, "start", None)
    ref = getattr(variant, "ref", None)
    alt = getattr(variant, "alt", None)
    if contig is not None and start is not None and ref is not None and alt is not None:
        ref_s = ref if ref else "-"
        alt_s = alt if alt else "-"
        if len(ref_s) > 12:
            ref_s = ref_s[:5] + "..." + ("(%dbp)" % len(ref))
        if len(alt_s) > 12:
            alt_s = alt_s[:5] + "..." + ("(%dbp)" % len(alt))
        return "%s:%s %s>%s" % (contig, start, ref_s, alt_s)
    return getattr(variant, "short_description", str(variant))


def _exon_ordinal_and_ref(
    transcript: Any,
    exon: Any = None,
    exon_number: int | None = None,
) -> tuple[int | None, Any]:
    exons = tuple(getattr(transcript, "exons", ()) or ())
    if exon is not None:
        exon_id = getattr(exon, "exon_id", None)
        for idx, ex in enumerate(exons, start=1):
            if ex is exon or (exon_id is not None and getattr(ex, "exon_id", None) == exon_id):
                return idx, ex
            if (
                getattr(ex, "start", None) == getattr(exon, "start", None)
                and getattr(ex, "end", None) == getattr(exon, "end", None)
            ):
                return idx, ex
        return exon_number, exon
    if exon_number is not None and 1 <= exon_number <= len(exons):
        return exon_number, exons[exon_number - 1]
    return exon_number, None


def _format_exon_interval(exon: Any) -> str | None:
    if exon is None:
        return None
    contig = getattr(exon, "contig", None)
    start = getattr(exon, "start", None)
    end = getattr(exon, "end", None)
    strand = getattr(exon, "strand", None)
    if contig is None or start is None or end is None:
        return None
    prefix = str(contig) if str(contig).startswith("chr") else "chr%s" % contig
    strand_s = " (%s)" % strand if strand else ""
    return "%s:%d–%d%s, 1-based inclusive" % (prefix, int(start), int(end), strand_s)


def _detect_splice_geometry(effect: "MutationEffect") -> dict[str, Any]:
    """Identify disrupted splice donor/acceptor and annotated exon geometry if applicable."""
    from .effects.splice_effects import (
        ExonicSpliceSite,
        IntronicSpliceSite,
        SpliceAcceptor,
        SpliceDonor,
        SpliceSite,
    )

    transcript = effect.reference_transcript
    variant = getattr(effect, "variant", None)
    details: dict[str, Any] = {}

    # 1. Inspect explicit SpliceSite / SplicePlan keys on candidates.
    splice_signal = getattr(effect, "splice_signal", None)
    if splice_signal is None and isinstance(effect, SpliceSite):
        splice_signal = effect

    plan_side: str | None = None
    plan_exon_num: int | None = None
    skipped_exons: list[int] = []
    retained_exons: list[int] = []

    for cand in effect.candidates:
        if splice_signal is None:
            cand_sig = getattr(cand.effect, "splice_signal", None)
            if cand_sig is not None:
                splice_signal = cand_sig
        for outcome in getattr(cand, "outcomes", ()) or ():
            splan = getattr(outcome.hypothesis, "splice_plan", None)
            if splan is None:
                continue
            for site_key, opt in getattr(splan, "choices", ()) or ():
                if plan_side is None:
                    plan_side = getattr(site_key, "side", None)
                    plan_exon_num = getattr(site_key, "exon_number", None)
                if getattr(opt, "mechanism", None) == "exon_skip":
                    for run in getattr(opt, "skipped_runs", ()) or ():
                        ex_num = run[0] if isinstance(run, tuple) and run else getattr(run, "exon_number", None)
                        if isinstance(ex_num, int) and ex_num not in skipped_exons:
                            skipped_exons.append(ex_num)
                elif getattr(opt, "mechanism", None) == "intron_retention":
                    ex_num = getattr(site_key, "exon_number", None)
                    if isinstance(ex_num, int) and ex_num not in retained_exons:
                        retained_exons.append(ex_num)

    nearest_exon = getattr(splice_signal, "nearest_exon", None) or getattr(effect, "nearest_exon", None)
    distance = getattr(splice_signal, "distance_to_exon", None)
    if distance is None:
        distance = getattr(effect, "distance_to_exon", None)

    exon_ordinal, exon_obj = _exon_ordinal_and_ref(
        transcript, exon=nearest_exon, exon_number=plan_exon_num
    )

    # 2. Compute exact signed offset from exon boundary on the transcript strand.
    side = plan_side
    offset_bp: int | None = None
    region: str | None = None
    if exon_obj is not None and variant is not None and not getattr(variant, "is_structural", False):
        strand = "-" if getattr(transcript, "on_backward_strand", False) else "+"
        v_start = int(getattr(variant, "trimmed_base1_start", getattr(variant, "start", 0)))
        v_end = int(getattr(variant, "trimmed_base1_end", getattr(variant, "end", v_start)))
        ex_start = int(exon_obj.start)
        ex_end = int(exon_obj.end)
        donor_base = ex_end if strand == "+" else ex_start
        acceptor_base = ex_start if strand == "+" else ex_end
        direction = 1 if strand == "+" else -1

        d_donor = (v_start - donor_base) * direction
        d_acceptor = (v_start - acceptor_base) * direction

        # Infer side if SplicePlan didn't already give us one.
        if side is None:
            if isinstance(splice_signal, SpliceDonor):
                side = "donor"
            elif isinstance(splice_signal, SpliceAcceptor):
                side = "acceptor"
            elif abs(d_donor) <= abs(d_acceptor):
                side = "donor"
            else:
                side = "acceptor"

        if side == "donor":
            # +1/+2...+6 are intronic downstream of donor_base; 0, -1, -2 are last 3 exonic bases.
            raw = (v_start - donor_base) * direction
            if raw > 0:
                offset_bp = raw
                region = "canonical_donor" if raw <= 2 else "intronic_splice_region"
            else:
                # 1-based negative exonic offset: last base = -1, second-to-last = -2, etc.
                ex_pos = (v_end - donor_base) * direction
                offset_bp = ex_pos - 1
                region = "exonic_splice_region"
        elif side == "acceptor":
            # -2/-1/-3 are intronic upstream of acceptor_base; 0 is first exonic base (+1 exonic).
            raw = (v_start - acceptor_base) * direction
            if raw < 0:
                offset_bp = raw
                region = "canonical_acceptor" if raw >= -2 else "intronic_splice_region"
            else:
                offset_bp = raw + 1
                region = "exonic_splice_region"

    if region is None and splice_signal is not None:
        if isinstance(splice_signal, SpliceDonor):
            region = "canonical_donor"
            side = side or "donor"
        elif isinstance(splice_signal, SpliceAcceptor):
            region = "canonical_acceptor"
            side = side or "acceptor"
        elif isinstance(splice_signal, ExonicSpliceSite):
            region = "exonic_splice_region"
        elif isinstance(splice_signal, IntronicSpliceSite):
            region = "intronic_splice_region"

    if exon_obj is not None or side is not None or skipped_exons:
        details = {
            "side": side,
            "offset_bp": offset_bp,
            "region": region,
            "exon_id": getattr(exon_obj, "exon_id", None) if exon_obj is not None else None,
            "exon_ordinal": exon_ordinal,
            "exon_interval": _format_exon_interval(exon_obj),
            "exon_contig": str(getattr(exon_obj, "contig", "")) if exon_obj is not None else None,
            "exon_start": int(exon_obj.start) if exon_obj is not None else None,
            "exon_end": int(exon_obj.end) if exon_obj is not None else None,
            "exon_strand": getattr(exon_obj, "strand", None) if exon_obj is not None else None,
            "coordinate_system": "1-based inclusive",
            "skipped_exons": tuple(skipped_exons),
            "retained_exons": tuple(retained_exons),
            "distance_to_exon": distance,
        }
    return details


def infer_uncertainty_axes(effect: "MutationEffect") -> tuple[str, ...]:
    """Compute sorted uncertainty axes for any MutationEffect."""
    from .effects.base import Unresolved
    from .effects.splice_effects import SpliceSite

    axes: set[str] = set()
    candidates = effect.candidates
    for cand in candidates:
        for ax in getattr(cand, "uncertainty", ()) or ():
            axes.add(str(ax))

    if len(candidates) > 1:
        mechs = {tuple(getattr(c, "mechanisms", ()) or ()) for c in candidates}
        phases = {
            tuple((str(v), s) for v, s in (getattr(c, "phase", ()) or ()))
            for c in candidates
        }
        if any(m != "normal" for mtuple in mechs for m in mtuple) or len(mechs) > 1:
            axes.add("splicing")
        if len(phases) > 1:
            axes.add("phasing")
        if getattr(effect.variant, "is_structural", False):
            axes.add("structural")
        if getattr(effect, "disrupted_signal_class", None) is not None:
            axes.add("splicing")
    elif isinstance(effect, SpliceSite):
        axes.add("splicing")

    if isinstance(effect, Unresolved):
        mech = getattr(effect, "mechanism", "") or ""
        if mech == "hypothesis_limit":
            axes.add("capped")
            phase: Any = (getattr(effect, "details", None) or {}).get("phase")
            if phase is not None and bool(getattr(phase, "unphased", None)):
                axes.add("phasing")
        elif "structural" in mech or getattr(effect.variant, "is_structural", False):
            axes.add("structural")
        elif "splice" in mech or "intron" in mech or "cryptic" in mech:
            axes.add("splicing")
        elif "germline" in mech or "phase" in mech:
            axes.add("phasing")

    # Preserve residual open phase blocks if attached (Wave 3 forward-compat).
    if getattr(effect, "open_phase_blocks", None):
        axes.add("phasing")

    return tuple(sorted(axes))


def _is_rna_source(source: str | None) -> bool:
    if not source:
        return False
    low = source.lower()
    if low in _DNA_SOURCES:
        return False
    return any(tok in low for tok in ("rna", "isovar", "exacto", "isoform", "longread", "transcript"))


def _classify_candidate_evidence(
    cand: Any,
    *,
    is_uncertain: bool,
    is_phase_tied: bool,
    has_known_phase: bool,
) -> EvidenceSummary:
    from .effects.base import Unresolved

    effect = cand.effect
    source = str(getattr(cand, "source", "varcode") or "varcode")
    ev = getattr(cand, "evidence", None) or {}
    mt = getattr(effect, "mutant_transcript", None)
    mt_ev = (getattr(mt, "evidence", None) or {}) if mt is not None else {}

    sources: list[str] = [source]
    sample_ids: list[str] = []
    notes: list[str] = []

    rna_records: list[Mapping[str, Any]] = []
    for key in ("rna_support", "rna_observation"):
        val = ev.get(key) or mt_ev.get(key)
        if isinstance(val, Mapping):
            rna_records.append(val)
        elif isinstance(val, (tuple, list)):
            for item in val:
                if isinstance(item, Mapping):
                    rna_records.append(item)

    for rec in rna_records:
        src = rec.get("source")
        if src and str(src) not in sources:
            sources.append(str(src))
        for skey in ("sample", "sample_id"):
            sval = rec.get(skey)
            if sval and str(sval) not in sample_ids:
                sample_ids.append(str(sval))
    for skey in ("sample", "sample_id"):
        sval = ev.get(skey) or mt_ev.get(skey)
        if sval and str(sval) not in sample_ids:
            sample_ids.append(str(sval))

    has_rna = bool(rna_records) or _is_rna_source(source)
    allele_linked = False
    if has_rna:
        for rec in (ev, mt_ev, *rna_records):
            if rec.get("allele_linked") is True or rec.get("haplotype_linked") is True:
                allele_linked = True
            elif rec.get("haplotype") not in (None, "", "unknown"):
                allele_linked = True
            elif rec.get("phase_state") in ("phased", "cis", "allele_linked"):
                allele_linked = True

    if has_rna:
        if allele_linked:
            notes.append("RNA supports this transcript on the mutant haplotype (not direct protein assay)")
            return EvidenceSummary(
                tier="rna_allele_linked",
                ranking_basis="rna_allele_linked_support",
                sources=tuple(sources),
                sample_ids=tuple(sample_ids),
                rna_junction_observed=True,
                rna_allele_linked=True,
                notes=tuple(notes),
            )
        notes.append("Observed in sample RNA without allele/haplotype linkage")
        return EvidenceSummary(
            tier="rna_junction_unphased",
            ranking_basis="rna_junction_support",
            sources=tuple(sources),
            sample_ids=tuple(sample_ids),
            rna_junction_observed=True,
            rna_allele_linked=False,
            notes=tuple(notes),
        )

    if isinstance(effect, Unresolved):
        reason = getattr(effect, "reason", None)
        if reason:
            notes.append(str(reason))
        return EvidenceSummary(
            tier="unresolved",
            ranking_basis="unresolved",
            sources=tuple(sources),
            sample_ids=tuple(sample_ids),
            notes=tuple(notes),
        )

    mechs = tuple(getattr(cand, "mechanisms", ()) or ())
    if is_phase_tied and not any(m != "normal" for m in mechs):
        notes.append("Phase unresolved; cis and trans states are tied")
        return EvidenceSummary(
            tier="dna_heuristic",
            ranking_basis="unphased_tie",
            sources=tuple(sources),
            sample_ids=tuple(sample_ids),
            notes=tuple(notes),
        )
    if is_uncertain or any(m != "normal" for m in mechs):
        notes.append("DNA ordinal preference only (not a calibrated probability)")
        return EvidenceSummary(
            tier="dna_heuristic",
            ranking_basis="dna_ordinal_preference",
            sources=tuple(sources),
            sample_ids=tuple(sample_ids),
            notes=tuple(notes),
        )
    if has_known_phase:
        return EvidenceSummary(
            tier="dna_phased",
            ranking_basis="dna_phased",
            sources=tuple(sources),
            sample_ids=tuple(sample_ids),
        )
    return EvidenceSummary(
        tier="dna_deterministic",
        ranking_basis="deterministic",
        sources=tuple(sources),
        sample_ids=tuple(sample_ids),
    )


def _unavailable_reason(effect: "MutationEffect", mechanisms: tuple[str, ...]) -> str | None:
    from .effects.base import (
        Failure,
        FivePrimeUTR,
        GermlineAlleleOverlap,
        IncompleteTranscript,
        Intergenic,
        Intragenic,
        Intronic,
        NoncodingTranscript,
        ThreePrimeUTR,
        Unresolved,
    )
    from .effects.coding_effects import StartLoss

    if effect.mutant_protein_sequence is not None:
        return None
    if isinstance(effect, Unresolved):
        mech = getattr(effect, "mechanism", "") or ""
        reason = getattr(effect, "reason", None)
        if mech == "intron_retention" or "intron_retention" in mechanisms:
            return "needs intron sequence"
        if mech in ("cryptic", "cryptic_donor", "cryptic_acceptor") or "cryptic" in mechanisms:
            return "needs genomic sequence"
        if mech == "hypothesis_limit":
            return "hypothesis limit reached"
        if reason:
            short = str(reason).strip()
            return short if len(short) <= 48 else short[:45] + "..."
        return mech.replace("_", " ") or "unresolved"
    if isinstance(effect, StartLoss):
        return "start codon lost"
    if isinstance(effect, NoncodingTranscript):
        return "noncoding transcript"
    if isinstance(effect, IncompleteTranscript):
        return "incomplete transcript annotation"
    if isinstance(effect, (Intergenic, Intragenic)):
        return "outside coding transcript"
    if isinstance(effect, (FivePrimeUTR, ThreePrimeUTR)):
        return "untranslated region"
    if isinstance(effect, Intronic):
        return "intronic (no protein change)"
    if isinstance(effect, GermlineAlleleOverlap):
        return "already present in germline"
    if isinstance(effect, Failure):
        return "annotation error"
    if getattr(effect.variant, "is_structural", False):
        return "needs alt assembly or RNA"
    if "intron_retention" in mechanisms:
        return "needs intron sequence"
    if "cryptic" in mechanisms:
        return "needs genomic sequence"
    return "protein sequence unavailable"


def _compute_junction_flank(
    ref_prot: str | None,
    mut_prot: str | None,
    effect: "MutationEffect",
    flank: int = 5,
) -> str | None:
    """Compact amino-acid flank around the protein edit site."""
    if not mut_prot or not ref_prot:
        return None
    if mut_prot == ref_prot:
        return None
    start = getattr(effect, "aa_mutation_start_offset", None)
    if start is None:
        # Compute first differing index directly.
        limit = min(len(ref_prot), len(mut_prot))
        start = 0
        while start < limit and ref_prot[start] == mut_prot[start]:
            start += 1
    if start < 0 or start > len(mut_prot):
        return None
    left = mut_prot[max(0, start - flank) : start]
    end = getattr(effect, "aa_mutation_end_offset", None)
    aa_ref = getattr(effect, "aa_ref", None) or ""
    aa_alt = getattr(effect, "aa_alt", None) or ""

    if len(aa_ref) == 1 and len(aa_alt) == 1:
        right = mut_prot[start + 1 : start + 1 + flank]
        return "...%s[%s→%s]%s..." % (left, aa_ref, aa_alt, right)
    if aa_ref and not aa_alt:
        right = mut_prot[start : start + flank]
        return "...%s|%s..." % (left, right)
    if aa_alt and not aa_ref:
        shown = aa_alt if len(aa_alt) <= 6 else aa_alt[:4] + "…"
        right_idx = start + len(aa_alt)
        right = mut_prot[right_idx : right_idx + flank]
        return "...%s[+%s]%s..." % (left, shown, right)
    if end is not None and end > start:
        right = mut_prot[start : min(len(mut_prot), start + flank + 2)]
        return "...%s|%s..." % (left, right)
    right = mut_prot[start : start + flank]
    return "...%s|%s..." % (left, right)


def _build_protein_preview(
    effect: "MutationEffect",
    mechanisms: tuple[str, ...],
    evidence: EvidenceSummary,
) -> ProteinPreview:
    mut_seq = effect.mutant_protein_sequence
    ref_seq = effect.original_protein_sequence
    ref_len = len(ref_seq) if ref_seq is not None else None
    mut_len = len(mut_seq) if mut_seq is not None else None
    delta = (mut_len - ref_len) if (mut_len is not None and ref_len is not None) else None
    if mut_seq is None:
        seq_src: SequenceSource = "unavailable"
    elif evidence.tier in ("rna_junction_unphased", "rna_allele_linked"):
        seq_src = "rna_translated"
    else:
        seq_src = "dna_predicted"
    return ProteinPreview(
        length=mut_len,
        reference_length=ref_len,
        length_delta=delta,
        range_notation=_safe_short_label(effect),
        junction_flank=_compute_junction_flank(ref_seq, mut_seq, effect),
        unavailable_reason=_unavailable_reason(effect, mechanisms),
        sequence_source=seq_src,
    )


def _mechanism_label(
    cand: Any,
    splice_geom: Mapping[str, Any],
    transcript: Any,
) -> str:
    """Plain-language explanation of the splice/phase mechanism for one candidate."""
    from .effects.splice_effects import (
        CrypticAcceptor,
        CrypticDonor,
        ExonSkipping,
        IntronRetention,
        NormalSplicing,
    )

    effect = cand.effect
    mechs = tuple(getattr(cand, "mechanisms", ()) or ())
    phase = tuple(getattr(cand, "phase", ()) or ())

    parts: list[str] = []

    # 1. Splice mechanism description
    if isinstance(effect, ExonSkipping) or "exon_skip" in mechs:
        # Try to identify the specific skipped exon(s)
        skipped_nums: list[int] = []
        for outcome in getattr(cand, "outcomes", ()) or ():
            splan = getattr(outcome.hypothesis, "splice_plan", None)
            if splan is None:
                continue
            for _, opt in getattr(splan, "choices", ()) or ():
                if getattr(opt, "mechanism", None) == "exon_skip":
                    for run in getattr(opt, "skipped_runs", ()) or ():
                        ex_num = run[0] if isinstance(run, tuple) and run else None
                        if isinstance(ex_num, int) and ex_num not in skipped_nums:
                            skipped_nums.append(ex_num)
        if not skipped_nums and isinstance(effect, ExonSkipping):
            ord_num, _ = _exon_ordinal_and_ref(
                transcript, exon=getattr(effect, "affected_exon", None)
            )
            if ord_num is not None:
                skipped_nums.append(ord_num)
        if not skipped_nums and splice_geom.get("exon_ordinal") is not None:
            skipped_nums.append(int(splice_geom["exon_ordinal"]))

        if len(skipped_nums) == 1:
            num = skipped_nums[0]
            _, ex_obj = _exon_ordinal_and_ref(transcript, exon_number=num)
            ex_id = getattr(ex_obj, "exon_id", None)
            if ex_id:
                parts.append("skip exon %d (%s)" % (num, ex_id))
            else:
                parts.append("skip exon %d" % num)
        elif len(skipped_nums) > 1:
            parts.append("skip exons %s" % ",".join(str(n) for n in skipped_nums))
        else:
            parts.append("exon skip")
    elif isinstance(effect, IntronRetention) or "intron_retention" in mechs:
        ex_ord = splice_geom.get("exon_ordinal")
        if ex_ord is not None:
            parts.append("intron %d retention" % ex_ord)
        else:
            parts.append("intron retention")
    elif isinstance(effect, CrypticDonor) or (
        "cryptic" in mechs and splice_geom.get("side") == "donor"
    ):
        parts.append("cryptic donor")
    elif isinstance(effect, CrypticAcceptor) or (
        "cryptic" in mechs and splice_geom.get("side") == "acceptor"
    ):
        parts.append("cryptic acceptor")
    elif "cryptic" in mechs:
        parts.append("cryptic splice site")
    elif isinstance(effect, NormalSplicing) or (mechs == ("normal",) and splice_geom):
        parts.append("preserved splicing")

    # 2. Phase assignment description
    if phase:
        cis = [v for v, st in phase if st == "cis"]
        trans = [v for v, st in phase if st == "trans"]
        if cis and not trans:
            labels = ", ".join(_short_variant(v) for v in cis[:2])
            if len(cis) > 2:
                labels += " +%d" % (len(cis) - 2)
            parts.append("cis w/ %s" % labels)
        elif trans and not cis:
            labels = ", ".join(_short_variant(v) for v in trans[:2])
            if len(trans) > 2:
                labels += " +%d" % (len(trans) - 2)
            parts.append("trans w/ %s" % labels)
        elif cis and trans:
            parts.append("cis(%d) / trans(%d)" % (len(cis), len(trans)))

    if not parts:
        return "canonical"
    return "; ".join(parts)


def _short_variant(variant: Any) -> str:
    contig = getattr(variant, "contig", None)
    start = getattr(variant, "start", None)
    ref = getattr(variant, "ref", None)
    alt = getattr(variant, "alt", None)
    if contig is not None and start is not None and ref is not None and alt is not None:
        return "%s:%s %s>%s" % (contig, start, ref or "-", alt or "-")
    return getattr(variant, "short_description", str(variant))


def _so_terms_for_effect(
    effect: "MutationEffect",
    uncertainty_axes: tuple[str, ...],
    splice_geom: Mapping[str, Any],
) -> tuple[str, ...]:
    """Sequence Ontology (SO) / VEP-style consequence terms."""
    from .effects.base import (
        FivePrimeUTR,
        IncompleteTranscript,
        Intergenic,
        Intragenic,
        Intronic,
        NoncodingTranscript,
        ThreePrimeUTR,
    )
    from .effects.coding_effects import (
        ComplexSubstitution,
        Deletion,
        FrameShift,
        FrameShiftTruncation,
        Insertion,
        PrematureStop,
        Silent,
        StartLoss,
        StopLoss,
        Substitution,
    )

    terms: list[str] = []

    def _add(term: str) -> None:
        if term not in terms:
            terms.append(term)

    region = splice_geom.get("region")
    side = splice_geom.get("side")

    # Primary consequence term (use normal/preserved effect for splice-adjacent exonic variants)
    anchor = effect
    if "splicing" in uncertainty_axes:
        for cand in effect.candidates:
            if tuple(getattr(cand, "mechanisms", ()) or ()) == ("normal",):
                anchor = cand.effect
                break

    if isinstance(anchor, Silent):
        _add("synonymous_variant")
    elif isinstance(anchor, Substitution):
        _add("missense_variant")
    elif isinstance(anchor, PrematureStop):
        _add("stop_gained")
    elif isinstance(anchor, StopLoss):
        _add("stop_lost")
    elif isinstance(anchor, StartLoss):
        _add("start_lost")
    elif isinstance(anchor, (FrameShift, FrameShiftTruncation)):
        _add("frameshift_variant")
    elif isinstance(anchor, Deletion):
        _add("inframe_deletion")
    elif isinstance(anchor, Insertion):
        _add("inframe_insertion")
    elif isinstance(anchor, ComplexSubstitution):
        _add("protein_altering_variant")
    elif isinstance(anchor, FivePrimeUTR):
        _add("5_prime_UTR_variant")
    elif isinstance(anchor, ThreePrimeUTR):
        _add("3_prime_UTR_variant")
    elif isinstance(anchor, Intronic):
        if region not in ("canonical_donor", "canonical_acceptor"):
            _add("intron_variant")
    elif isinstance(anchor, NoncodingTranscript):
        _add("non_coding_transcript_variant")
    elif isinstance(anchor, Intergenic):
        _add("intergenic_variant")
    elif isinstance(anchor, Intragenic):
        _add("transcript_ablation" if getattr(effect.variant, "is_structural", False) else "intragenic_variant")
    elif isinstance(anchor, IncompleteTranscript):
        _add("incomplete_terminal_codon_variant")

    # Splice SO terms (VEP `&` compound convention)
    if region == "canonical_donor":
        _add("splice_donor_variant")
    elif region == "canonical_acceptor":
        _add("splice_acceptor_variant")
    elif region in ("intronic_splice_region", "exonic_splice_region"):
        _add("splice_region_variant")
    elif "splicing" in uncertainty_axes:
        if side == "donor":
            _add("splice_donor_region_variant")
        elif side == "acceptor":
            _add("splice_acceptor_region_variant")
        else:
            _add("splice_region_variant")

    if "structural" in uncertainty_axes and not terms:
        _add("structural_variant")

    return tuple(terms)


def _build_feature_context(
    effect: "MutationEffect",
    uncertainty_axes: tuple[str, ...],
    splice_geom: Mapping[str, Any],
) -> FeatureContext:
    from .effects.base import Intergenic, Intragenic, NoncodingTranscript, Unresolved

    so_terms = _so_terms_for_effect(effect, uncertainty_axes, splice_geom)

    if "splicing" in uncertainty_axes and splice_geom:
        side = splice_geom.get("side") or "splice"
        offset = splice_geom.get("offset_bp")
        ex_ord = splice_geom.get("exon_ordinal")
        ex_id = splice_geom.get("exon_id")
        interval = splice_geom.get("exon_interval")
        region = splice_geom.get("region")

        offset_str = ""
        if offset is not None:
            offset_str = "+%d" % offset if offset > 0 else str(offset)

        if region == "exonic_splice_region":
            prefix = "Exonic %s %s" % (side, offset_str) if offset_str else "Exonic %s region" % side
            short_prefix = "exonic %s%s" % (side, offset_str)
        elif region in ("canonical_donor", "canonical_acceptor"):
            prefix = "%s %s" % (side.capitalize(), offset_str) if offset_str else "Canonical %s" % side
            short_prefix = "%s%s" % (side, offset_str)
        else:
            prefix = "Intronic %s %s" % (side, offset_str) if offset_str else "Intronic %s region" % side
            short_prefix = "%s%s" % (side, offset_str)

        exon_parts: list[str] = []
        if ex_id:
            exon_parts.append(str(ex_id))
        if ex_ord is not None:
            exon_parts.append("exon %d" % ex_ord)
        if interval:
            exon_parts.append(str(interval))
        exon_desc = " · ".join(exon_parts)
        prep = "of" if region == "exonic_splice_region" else ("after" if side == "donor" else "before")
        label = "%s %s %s" % (prefix, prep, exon_desc) if exon_desc else prefix
        short_label = "%s (ex%d)" % (short_prefix, ex_ord) if ex_ord is not None else short_prefix

        return FeatureContext(
            kind="splice_site",
            label=label,
            short_label=short_label,
            so_terms=so_terms,
            details=dict(splice_geom),
        )

    if "phasing" in uncertainty_axes:
        partners: list[str] = []
        for cand in effect.candidates:
            for pv, _ in getattr(cand, "phase", ()) or ():
                lbl = _short_variant(pv)
                if lbl not in partners:
                    partners.append(lbl)
        open_blocks = getattr(effect, "open_phase_blocks", None)
        n_open = len(open_blocks) if open_blocks else 0
        if isinstance(effect, Unresolved) and getattr(effect, "mechanism", None) == "hypothesis_limit":
            phase_part = (getattr(effect, "details", None) or {}).get("phase")
            n_unphased = len(getattr(phase_part, "unphased", ())) if phase_part is not None else 0
            label = "Unresolved phase (%d unphased germline variants; cap reached)" % n_unphased
            return FeatureContext(
                kind="phase_overlap",
                label=label,
                short_label="phase? (capped)",
                so_terms=so_terms,
                details={"n_unphased": n_unphased, "capped": True},
            )
        partner_txt = ", ".join(partners[:3])
        if len(partners) > 3:
            partner_txt += " +%d more" % (len(partners) - 3)
        label = "Unphased with %d germline partner%s (%s)" % (
            len(partners),
            "" if len(partners) == 1 else "s",
            partner_txt,
        )
        if n_open:
            label += "; %d distant open block%s" % (n_open, "" if n_open == 1 else "s")
        return FeatureContext(
            kind="phase_overlap",
            label=label,
            short_label="phase?",
            so_terms=so_terms,
            details={"phase_partners": tuple(partners), "open_phase_blocks": n_open},
        )

    if "structural" in uncertainty_axes or getattr(effect.variant, "is_structural", False):
        sv_type = getattr(effect.variant, "sv_type", None) or "SV"
        return FeatureContext(
            kind="structural",
            label="Structural variant (%s)" % sv_type,
            short_label="SV-%s" % sv_type,
            so_terms=so_terms,
            details={"sv_type": sv_type},
        )

    if isinstance(effect, Unresolved):
        mech = getattr(effect, "mechanism", "unresolved")
        reason = getattr(effect, "reason", None)
        label = "Unresolved (%s)" % (reason or mech.replace("_", " "))
        return FeatureContext(
            kind="unresolved",
            label=label,
            short_label="unresolved",
            so_terms=so_terms,
            details={"mechanism": mech, "reason": reason},
        )

    if type(effect) in (Intergenic, Intragenic) or isinstance(effect, NoncodingTranscript):
        return FeatureContext(
            kind="noncoding",
            label=effect.short_description,
            short_label=effect.short_description,
            so_terms=so_terms,
        )

    # Ordinary coding/transcript variant: locate exon ordinal when quick & available.
    transcript = effect.reference_transcript
    variant = getattr(effect, "variant", None)
    coding_ex_ord: int | None = None
    if transcript is not None and variant is not None and not getattr(variant, "is_structural", False):
        v_start = getattr(variant, "trimmed_base1_start", getattr(variant, "start", None))
        if v_start is not None:
            for idx, ex in enumerate(getattr(transcript, "exons", ()) or (), start=1):
                if ex.start <= v_start <= ex.end:
                    coding_ex_ord = idx
                    break
    if coding_ex_ord is not None:
        return FeatureContext(
            kind="coding",
            label="Exon %d" % coding_ex_ord,
            short_label="ex%d" % coding_ex_ord,
            so_terms=so_terms,
            details={"exon_ordinal": coding_ex_ord},
        )
    return FeatureContext(
        kind="coding",
        label=type(effect).__name__,
        short_label=type(effect).__name__.lower(),
        so_terms=so_terms,
    )


def _detect_invariant(outcomes: Sequence[OutcomeSummary]) -> InvariantSummary | None:
    """Detect a consequence property holding across ALL compatible outcomes."""
    from .effects.base import Unresolved
    from .effects.coding_effects import Substitution

    if len(outcomes) <= 1:
        return None
    effects = [o.effect for o in outcomes]
    if any(isinstance(e, Unresolved) for e in effects):
        return None

    # 1. All Substitution at the same 1-based residue offset (e.g. CFTR p.L159M vs p.S159T)
    if all(isinstance(e, Substitution) for e in effects):
        positions = {getattr(e, "aa_mutation_start_offset", None) for e in effects}
        if len(positions) == 1:
            pos = next(iter(positions))
            if pos is not None:
                return InvariantSummary(
                    description="Missense at residue %d across all compatible states" % (pos + 1),
                    kind="same_position_missense",
                )
        return InvariantSummary(
            description="Missense substitution across all compatible states",
            kind="same_effect_class",
        )

    # 2. All same effect class (e.g. all FrameShift, all PrematureStop)
    classes = {type(e).__name__ for e in effects}
    if len(classes) == 1:
        cls_name = next(iter(classes))
        return InvariantSummary(
            description="%s across all compatible outcomes" % cls_name,
            kind="same_effect_class",
        )

    # 3. All modify protein sequence
    if all(e.modifies_protein_sequence is True for e in effects):
        return InvariantSummary(
            description="Modifies protein sequence across all compatible outcomes",
            kind="always_modifies_protein",
        )

    # 4. All modify coding sequence
    if all(e.modifies_coding_sequence is True for e in effects):
        return InvariantSummary(
            description="Modifies coding sequence across all compatible outcomes",
            kind="always_modifies_coding",
        )

    return None


def _equivalence_key(
    cand: Any,
    equivalence: EquivalenceUnit,
    label: str,
    phase_states: tuple[tuple[str, str], ...],
) -> Any:
    effect = cand.effect
    if equivalence == "protein":
        seq = effect.mutant_protein_sequence
        if seq is not None:
            return ("protein", seq)
        return ("protein_none", type(effect).__name__, label, tuple(getattr(cand, "mechanisms", ()) or ()))
    if equivalence == "transcript":
        mt = getattr(effect, "mutant_transcript", None)
        cdna = getattr(mt, "cdna_sequence", None) if mt is not None else None
        if cdna is not None:
            return ("transcript", cdna)
        return ("transcript_none", type(effect).__name__, label, tuple(getattr(cand, "mechanisms", ()) or ()))
    return (
        "effect",
        type(effect).__name__,
        label,
        tuple(getattr(cand, "mechanisms", ()) or ()),
        phase_states,
    )


def _novel_junctions_for(effect: "MutationEffect") -> tuple[tuple[str, int, int, str], ...]:
    mt = getattr(effect, "mutant_transcript", None)
    if mt is None:
        return ()
    ev = getattr(mt, "evidence", None) or {}
    raw = ev.get("novel_junctions") or ()
    result: list[tuple[str, int, int, str]] = []
    for item in raw:
        if isinstance(item, (tuple, list)) and len(item) == 4:
            result.append((str(item[0]), int(item[1]), int(item[2]), str(item[3])))
    return tuple(result)


def summarize_effect(
    effect: "MutationEffect",
    *,
    max_outcomes: int = 3,
    equivalence: EquivalenceUnit = "effect",
) -> EffectSummary:
    """Build a structured, multi-resolution :class:`EffectSummary` for any effect.

    Parameters
    ----------
    effect : MutationEffect
        Any Varcode effect (ordinary coding, splice-adjacent, germline-phased,
        structural, extra-ORF, or unresolved).
    max_outcomes : int, default 3
        Maximum number of ranked sample outcomes retained in ``summary.outcomes``.
        Must be a positive integer.
    equivalence : {"effect", "protein", "transcript"}, default "effect"
        Unit of deduplication when collapsing compatible candidates into ranked
        outcomes.

    Returns
    -------
    EffectSummary
    """
    from .effect_candidates import EffectCandidate
    from .effects.base import Unresolved

    if isinstance(max_outcomes, bool) or not isinstance(max_outcomes, int) or max_outcomes < 1:
        raise ValueError("max_outcomes must be a positive integer, got %r" % (max_outcomes,))
    if equivalence not in _VALID_EQUIVALENCE:
        raise ValueError(
            "equivalence must be one of %r, got %r" % (_VALID_EQUIVALENCE, equivalence)
        )

    uncertainty_axes = infer_uncertainty_axes(effect)
    splice_geom = _detect_splice_geometry(effect)
    transcript = effect.reference_transcript

    raw_candidates = effect.candidates
    if not raw_candidates:
        raw_candidates = (
            EffectCandidate(
                effect=effect,
                source="varcode",
                mechanisms=("normal",),
                uncertainty=uncertainty_axes,
            ),
        )

    # Detect phase ties (same mechanism, different phase assignments, equal phase_mass)
    has_phase_uncertainty = "phasing" in uncertainty_axes
    has_known_phase = any(
        bool(getattr(c, "phase", ())) for c in raw_candidates
    ) and not has_phase_uncertainty

    # Build deduplicated outcomes in ranked order
    dedup_entries: list[tuple[Any, Any, list[Any]]] = []
    key_index: dict[Any, int] = {}
    for cand in raw_candidates:
        ceff = cand.effect
        lbl = _safe_short_label(ceff)
        pstates = tuple((_short_variant(v), str(st)) for v, st in (getattr(cand, "phase", ()) or ()))
        ekey = _equivalence_key(cand, equivalence, lbl, pstates)
        if ekey in key_index:
            dedup_entries[key_index[ekey]][2].append(cand)
        else:
            key_index[ekey] = len(dedup_entries)
            dedup_entries.append((ekey, cand, [cand]))

    # Assign ranks and detect ties cleanly
    # Two entries tie when both are DNA-only with identical mechanisms and equal phase_mass
    # (or no phase_mass difference and neither has RNA support).
    def _tie_signature(cand: Any) -> tuple[Any, ...]:
        ev = getattr(cand, "evidence", None) or {}
        mt = getattr(cand.effect, "mutant_transcript", None)
        mt_ev = (getattr(mt, "evidence", None) or {}) if mt is not None else {}
        has_rna = bool(ev.get("rna_support") or ev.get("rna_observation") or mt_ev.get("rna_support"))
        mechs = tuple(getattr(cand, "mechanisms", ()) or ())
        pmass = ev.get("phase_mass")
        pmass_key = round(float(pmass), 9) if isinstance(pmass, (int, float)) else None
        return (has_rna, mechs, pmass_key)

    tie_sigs = [_tie_signature(cand) for _, cand, _ in dedup_entries]
    sig_counts: dict[tuple[Any, ...], int] = {}
    for s in tie_sigs:
        sig_counts[s] = sig_counts.get(s, 0) + 1

    all_outcomes: list[OutcomeSummary] = []
    current_rank = 1
    for idx, ((_, cand, group), sig) in enumerate(zip(dedup_entries, tie_sigs)):
        if idx > 0 and sig != tie_sigs[idx - 1]:
            current_rank = idx + 1
        is_tied = sig_counts[sig] > 1 and (
            has_phase_uncertainty or len(dedup_entries) > 1
        )
        # Only call it a tie when consecutive entries share the tie signature
        # (prevents non-adjacent identical mechanisms from sharing rank).
        prev_same = idx > 0 and sig == tie_sigs[idx - 1]
        next_same = idx + 1 < len(tie_sigs) and sig == tie_sigs[idx + 1]
        is_tied = prev_same or next_same

        ceff = cand.effect
        mechs = tuple(getattr(cand, "mechanisms", ()) or ())
        pstates = tuple((_short_variant(v), str(st)) for v, st in (getattr(cand, "phase", ()) or ()))
        ev_summary = _classify_candidate_evidence(
            cand,
            is_uncertain=bool(uncertainty_axes),
            is_phase_tied=is_tied and has_phase_uncertainty,
            has_known_phase=has_known_phase,
        )
        protein = _build_protein_preview(ceff, mechs, ev_summary)
        merged_count = sum(
            int((getattr(g, "evidence", None) or {}).get("n_merged_outcomes", 1))
            for g in group
        )
        all_outcomes.append(
            OutcomeSummary(
                rank=current_rank,
                tied=is_tied,
                effect=ceff,
                effect_type=type(ceff).__name__,
                label=_safe_short_label(ceff),
                mechanisms=mechs,
                mechanism_label=_mechanism_label(cand, splice_geom, transcript),
                phase_states=pstates,
                protein=protein,
                evidence=ev_summary,
                novel_junctions=_novel_junctions_for(ceff),
                n_merged_outcomes=merged_count,
            )
        )

    shortlist = tuple(all_outcomes[:max_outcomes])
    total_outcomes = len(all_outcomes)
    omitted_outcomes = max(0, total_outcomes - len(shortlist))

    # Co-expressed RNA isoforms: >= 2 distinct outcomes carry RNA support
    rna_supported_count = sum(
        1 for o in all_outcomes if o.evidence.tier in ("rna_junction_unphased", "rna_allele_linked")
    )
    coexpressed = rna_supported_count >= 2

    # Build ReferenceAnchor (always visible, even if absent from shortlist!)
    ref_effect: MutationEffect | None = None
    conditional_on: str | None = None
    if isinstance(effect, Unresolved) and getattr(effect, "reference_effect", None) is not None:
        ref_effect = effect.reference_effect
    elif "splicing" in uncertainty_axes:
        conditional_on = "preserved_splicing"
        for o in all_outcomes:
            if o.mechanisms == ("normal",):
                ref_effect = o.effect
                break
        if ref_effect is None:
            from .effects.splice_effects import NormalSplicing

            for o in all_outcomes:
                if isinstance(o.effect, NormalSplicing):
                    ref_effect = o.effect.coding_effect or o.effect
                    break
        if ref_effect is None:
            ref_effect = effect
    elif has_phase_uncertainty:
        # Reference-relative = no cis germline alleles when present
        for o in all_outcomes:
            if not any(st == "cis" for _, st in o.phase_states):
                ref_effect = o.effect
                break
        if ref_effect is None:
            ref_effect = effect
    else:
        ref_effect = effect

    ref_anchor: ReferenceAnchor | None = None
    if ref_effect is not None:
        ref_label = _safe_short_label(ref_effect)
        ref_in_shortlist = any(
            (o.effect is ref_effect)
            or (type(o.effect) is type(ref_effect) and o.label == ref_label)
            for o in shortlist
        )
        ref_prot = ref_effect.mutant_protein_sequence
        if ref_prot is None:
            ref_prot = ref_effect.original_protein_sequence
        ref_anchor = ReferenceAnchor(
            effect=ref_effect,
            effect_type=type(ref_effect).__name__,
            short_description=ref_label,
            protein_length=len(ref_prot) if ref_prot is not None else None,
            conditional_on=conditional_on,
            in_sample_shortlist=ref_in_shortlist,
        )

    # Top-level status & search_status
    search_status_attr = getattr(effect, "search_status", None)
    if search_status_attr in ("exhaustive", "certified_top_k", "certified_local", "best_so_far", "capped"):
        search_status: SearchStatus = search_status_attr
    elif isinstance(effect, Unresolved) and getattr(effect, "mechanism", None) == "hypothesis_limit":
        search_status = "capped"
    elif getattr(effect, "open_phase_blocks", None):
        search_status = "certified_local"
    else:
        search_status = "exhaustive"

    if isinstance(effect, Unresolved):
        status: SummaryStatus = "unresolved"
    elif uncertainty_axes or total_outcomes > 1:
        status = "uncertain"
    else:
        status = "resolved"

    # Aggregate evidence summary across outcomes
    top_ev = all_outcomes[0].evidence
    all_sources = tuple(dict.fromkeys(s for o in all_outcomes for s in o.evidence.sources))
    all_samples = tuple(dict.fromkeys(s for o in all_outcomes for s in o.evidence.sample_ids))
    agg_notes: list[str] = list(top_ev.notes)
    if coexpressed:
        agg_notes.append("Multiple co-expressed RNA isoforms observed")
    overall_evidence = EvidenceSummary(
        tier=top_ev.tier,
        ranking_basis=top_ev.ranking_basis,
        sources=all_sources,
        sample_ids=all_samples,
        is_coexpressed=coexpressed,
        rna_junction_observed=any(o.evidence.rna_junction_observed for o in all_outcomes),
        rna_allele_linked=any(o.evidence.rna_allele_linked for o in all_outcomes),
        notes=tuple(dict.fromkeys(agg_notes)),
    )

    feature_context = _build_feature_context(effect, uncertainty_axes, splice_geom)
    invariant = _detect_invariant(all_outcomes) if search_status != "capped" else None

    orf = getattr(effect, "orf", None)
    orf_id = getattr(orf, "orf_id", None) if orf is not None else None

    return EffectSummary(
        effect=effect,
        gene_name=effect.gene_name,
        gene_id=effect.gene_id,
        variant_description=_variant_label(effect),
        genome_label=_genome_label(effect),
        transcript_id=effect.transcript_id,
        transcript_name=effect.transcript_name,
        orf_id=orf_id,
        status=status,
        uncertainty_axes=uncertainty_axes,
        search_status=search_status,
        equivalence=equivalence,
        feature_context=feature_context,
        reference=ref_anchor,
        invariant=invariant,
        outcomes=shortlist,
        total_outcomes=total_outcomes,
        omitted_outcomes=omitted_outcomes,
        coexpressed_outcomes=coexpressed,
        evidence=overall_evidence,
    )


# ---------------------------------------------------------------------------
# Multi-resolution text & HTML renderers
# ---------------------------------------------------------------------------


def _compact_outcome_piece(o: OutcomeSummary) -> str:
    if "exon_skip" in o.mechanisms:
        ex_part = o.mechanism_label.split("(")[0].strip().replace("exon ", "ex")
        if o.protein.length_delta:
            return "%s (%+daa)" % (ex_part, o.protein.length_delta)
        return "%s (%s)" % (ex_part, o.label)
    if o.effect_type == "Unresolved":
        return o.mechanism_label + "?"
    return o.label


def _render_compact(s: EffectSummary) -> str:
    """Level 0: Micro / cell (~15–50 chars) surfacing uncertainty compactly."""
    if not s.outcomes:
        return "unresolved"
    top = s.outcomes[0]

    # Simple resolved case: clean, minimal label (e.g. "p.L159M", "p.K163=", "intergenic")
    if s.status == "resolved":
        return top.label

    # Unresolved / capped
    if s.status == "unresolved":
        if s.search_status == "capped" and s.reference is not None:
            return "%s [capped: %s]" % (
                s.reference.short_description,
                ",".join(s.uncertainty_axes) or "limit",
            )
        reason = top.protein.unavailable_reason or top.label
        return "unresolved (%s)" % reason

    # Tied phase outcomes (e.g. "p.L159M | p.S159T [phase?]")
    if "phasing" in s.uncertainty_axes and "splicing" not in s.uncertainty_axes:
        tied = [o.label for o in s.outcomes if o.rank == 1]
        if len(tied) >= 2:
            sep = ", " if s.coexpressed_outcomes else " | "
            extra = " +%d" % (s.total_outcomes - len(tied)) if s.total_outcomes > len(tied) else ""
            tag = "RNA-cis" if s.evidence.tier == "rna_allele_linked" else "phase?"
            return "%s%s [%s]" % (sep.join(tied[:2]), extra, tag)
        return "%s [phase? +%d]" % (top.label, s.total_outcomes - 1)

    # Splicing uncertainty
    if "splicing" in s.uncertainty_axes:
        site_tag = s.feature_context.short_label.split("(")[0].strip()
        # Case 1: top outcome is preserved splicing (e.g. Silent or Intronic) — surface strongest splice alt!
        if top.mechanisms == ("normal",):
            alt_skip = next((o for o in s.outcomes[1:] if "exon_skip" in o.mechanisms), None)
            if alt_skip is not None:
                alt_txt = _compact_outcome_piece(alt_skip)
                return "%s [splice?: %s]" % (top.label, alt_txt)
            return "%s [splice?: +%d]" % (top.label, s.total_outcomes - 1)
        # Case 2: top outcome IS an aberrant splice event (e.g. donor +1 -> exon skip)
        lead = _compact_outcome_piece(top)
        if s.evidence.tier in ("rna_allele_linked", "rna_junction_unphased"):
            return "%s: %s [%s]" % (site_tag, lead, s.evidence.short_tag)
        rem = s.total_outcomes - 1
        suffix = " [+%d splice?]" % rem if rem > 0 else " [splice?]"
        return "%s: %s%s" % (site_tag, lead, suffix)

    # Structural or other multi-outcome uncertainty
    rem = s.total_outcomes - 1
    axes = ",".join(s.uncertainty_axes) if s.uncertainty_axes else "uncertain"
    if rem > 0:
        return "%s [%s? +%d]" % (top.label, axes, rem)
    return "%s [%s?]" % (top.label, axes)


def _render_oneline(s: EffectSummary) -> str:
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
        desc = (
            "%s %s" % (top.effect_type, top.label)
            if top.label.lower() != top.effect_type.lower()
            else top.effect_type
        )
        return "%s · %s%s [%s]" % (prefix, desc, prot, ev_tag)

    if s.status == "unresolved":
        ref_part = ""
        if s.reference is not None:
            ref_part = "ref %s; " % s.reference.short_description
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

    return "%s · %s · %s [%s]" % (prefix, s.feature_context.short_label, _render_compact(s), ev_tag)


def _format_outcome_desc(o: OutcomeSummary) -> str:
    if o.effect_type == "Unresolved" and o.label.startswith("unresolved-"):
        return "Unresolved (%s)" % o.label[len("unresolved-") :]
    if o.label.lower() != o.effect_type.lower():
        return "%s %s" % (o.effect_type, o.label)
    return o.effect_type


def _render_detailed(s: EffectSummary) -> str:
    """Level 2: Uniform 4-band plain-text card for any variant effect."""
    lines: list[str] = []

    # Band 1: Header + status badge
    title_parts: list[str] = []
    if s.gene_name:
        title_parts.append(s.gene_name)
    title_parts.append(s.variant_description)
    if s.genome_label:
        title_parts.append(s.genome_label)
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

    # Compact fast card for trivial resolved interior variants
    if s.status == "resolved" and len(s.outcomes) == 1:
        top = s.outcomes[0]
        outcome_str = (
            "%s %s" % (top.effect_type, top.label)
            if top.label.lower() != top.effect_type.lower()
            else top.effect_type
        )
        lines.append(
            "Outcome     %s · %s · %s · %s"
            % (outcome_str, s.feature_context.label, top.protein.format_compact(), s.evidence.short_tag)
        )
        if top.protein.junction_flank:
            lines.append("Flank       %s" % top.protein.junction_flank)
        if s.feature_context.so_consequence:
            lines.append("SO          %s" % s.feature_context.so_consequence)
        return "\n".join(lines)

    # Band 2: Feature context, SO terms, reference anchor, invariant
    lines.append("Feature     %s" % s.feature_context.label)
    if s.feature_context.so_consequence:
        lines.append("SO          %s" % s.feature_context.so_consequence)
    if s.reference is not None:
        lines.append("Reference   %s" % s.reference.format_line())
    if s.invariant is not None:
        lines.append("Invariant   %s" % s.invariant.description)

    # Band 3: Ranked sample outcomes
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

    # Band 4: Drilldown hints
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


def _render_effect_html(s: EffectSummary) -> str:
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
        desc = _format_outcome_desc(o)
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


# ---------------------------------------------------------------------------
# Collection-level summary & HTML renderers
# ---------------------------------------------------------------------------


def summarize_effect_collection(
    collection: "EffectCollection",
    *,
    max_rows: int = 50,
) -> str:
    """Render a compact, scannable plain-text table for an :class:`EffectCollection`."""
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
            s.format("compact"),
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


def render_effect_collection_html(
    collection: "EffectCollection",
    *,
    max_rows: int = 50,
) -> str:
    """Self-contained Jupyter HTML table for an :class:`EffectCollection`."""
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
                esc(s.format("compact")),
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


class EffectSummaryMixin:
    """Inspection and multi-resolution summary methods mixed onto :class:`~varcode.MutationEffect`."""

    @property
    def uncertainty_axes(self) -> tuple[str, ...]:
        """Sorted axes of unresolved uncertainty for this effect."""
        return infer_uncertainty_axes(self)  # type: ignore[arg-type]

    def summary(
        self,
        *,
        max_outcomes: int = 3,
        equivalence: EquivalenceUnit = "effect",
    ) -> EffectSummary:
        """Return a structured, multi-resolution :class:`~varcode.EffectSummary`."""
        return summarize_effect(
            self, max_outcomes=max_outcomes, equivalence=equivalence  # type: ignore[arg-type]
        )

    def format_summary(
        self,
        style: SummaryStyle = "oneline",
        *,
        max_outcomes: int = 3,
        equivalence: EquivalenceUnit = "effect",
    ) -> str:
        """Render a human-readable summary at ``"compact"``, ``"oneline"``, or ``"detailed"`` density."""
        return self.summary(
            max_outcomes=max_outcomes, equivalence=equivalence
        ).format(style)

    def _repr_html_(self) -> str:
        """Jupyter notebook HTML representation of this effect and its alternatives."""
        return self.summary()._repr_html_()

    @property
    def splice_events(self) -> SpliceEventCollection:
        """Discoverable exon-level splice sites and dual-ranked splice events."""
        from .splice_events import discover_splice_events

        return discover_splice_events(self)  # type: ignore[arg-type]

    @property
    def phase_summary(self) -> PhaseSummary:
        """Structured summary of resolved, locally unphased, and open distant phase blocks."""
        from .prediction_refinement import summarize_phase

        return summarize_phase(self)  # type: ignore[arg-type]

    def query_outcomes(
        self,
        *,
        max_outcomes: int = 3,
        max_work: int = 64,
        equivalence: EquivalenceUnit = "effect",
    ) -> OutcomeQueryResult:
        """Request bounded ranked outcomes without exhaustive enumeration of distant blocks."""
        from .prediction_refinement import query_effect_outcomes

        return query_effect_outcomes(
            self,  # type: ignore[arg-type]
            max_outcomes=max_outcomes,
            max_work=max_work,
            equivalence=equivalence,
        )

    def refine(
        self,
        *,
        phase_resolver: Any = None,
        rna_resolver: Any = None,
        germline: Any = None,
        max_work: int = 64,
    ) -> MutationEffect:
        """Return a fresh, serializable effect refined with phased DNA or RNA evidence."""
        from .prediction_refinement import refine_effect

        return refine_effect(
            self,  # type: ignore[arg-type]
            phase_resolver=phase_resolver,
            rna_resolver=rna_resolver,
            germline=germline,
            max_work=max_work,
        )


__all__ = [
    "EffectSummary",
    "EffectSummaryMixin",
    "EvidenceSummary",
    "FeatureContext",
    "InvariantSummary",
    "OutcomeSummary",
    "ProteinPreview",
    "ReferenceAnchor",
    "infer_uncertainty_axes",
    "render_effect_collection_html",
    "summarize_effect",
    "summarize_effect_collection",
]
