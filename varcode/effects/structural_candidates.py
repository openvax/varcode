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

"""Breakpoint splice-window and cryptic-exon candidate attachment for SVs."""

from ..circular_origin import TranscriptFrame
from ..structural_variant import affected_span
from .structural_models import cached_variant_lookup, event_evidence


def breakpoint_splice_window(transcript, breakpoint_pos):
    """Return ``(side, nearest_exon, distance)`` when ``breakpoint_pos`` hits an intronic splice window (#341).

    Splice windows (intronic, matching the unified splice-graph rules):

    * <= 2 bp on the acceptor side -> ``("acceptor", exon, distance)``
    * <= 2 bp on the donor side -> ``("donor", exon, distance)``
    * 3-6 bp on the donor side -> ``("donor", exon, distance)``
    * 3 bp on the acceptor side -> ``("acceptor", exon, distance)``
    """
    best_exon = None
    best_distance = None
    best_before = True
    for exon in transcript.exons:
        if exon.start <= breakpoint_pos <= exon.end:
            return None
        dist_start = exon.start - breakpoint_pos
        dist_end = breakpoint_pos - exon.end
        distance = dist_start if dist_start > 0 else dist_end
        if best_distance is None or distance < best_distance:
            best_distance = distance
            best_exon = exon
            if exon.strand == "+":
                best_before = breakpoint_pos < exon.start
            else:
                best_before = breakpoint_pos > exon.end
    if best_exon is None or best_distance is None:
        return None
    if best_distance <= 2:
        return ("acceptor" if best_before else "donor", best_exon, best_distance)
    if not best_before and best_distance <= 6:
        return ("donor", best_exon, best_distance)
    if best_before and best_distance <= 3:
        return ("acceptor", best_exon, best_distance)
    return None


def cryptic_exon_candidate(cryptic, *, base_evidence=None):
    """Wrap a :class:`~varcode.effects.CrypticExonCandidate` as a ``varcode_motif`` candidate."""
    from ..effect_candidates import EffectCandidate

    donor = cryptic.donor_score or 0.0
    acceptor = cryptic.acceptor_score or 0.0
    evidence = {
        **(dict(base_evidence) if base_evidence else {}),
        "donor_score": cryptic.donor_score,
        "acceptor_score": cryptic.acceptor_score,
        "motif_score": (donor + acceptor) / 2.0,
        "interval_start": cryptic.interval_start,
        "interval_end": cryptic.interval_end,
    }
    return EffectCandidate(
        effect=cryptic,
        source="varcode_motif",
        evidence=evidence,
    )


def enumerate_and_attach_splice_outcomes(event, transcript, effect):
    """Synthesize and attach ``varcode_splice`` candidates when SV breakpoints hit splice windows (#341)."""
    from ..effect_candidates import EffectCandidate
    from ..effect_hypotheses import SplicePlan, SpliceSiteKey, enumerate_splice_plans
    from ..genomic_layout import GenomicLayout
    from ..product_coordinates import PositionCache
    from ..splice_graph import SpliceSiteStatus, splice_axes
    from ..transcript_layout import build_exon_runs, classify_products, realize_splice_plan
    from ..transcript_model import provider_for_genome
    from .effect_classes import StructuralVariantEffect
    from .transcript_helpers import has_complete_coding_sequence

    if not isinstance(effect, StructuralVariantEffect):
        return
    if (
        not getattr(transcript, "is_protein_coding", False)
        or not has_complete_coding_sequence(transcript)
    ):
        return
    affected_start, affected_end = affected_span(event)
    tx_contig = str(transcript.contig)
    if (
        event.sv_type == "BND"
        or (affected_start, affected_end) != (event.start, event.end)
    ):
        bp_positions = {
            position
            for contig, position in event.breakpoints
            if str(contig) == tx_contig and position is not None
        }
    elif str(event.contig) == tx_contig:
        bp_positions = {
            position for position in (event.start, event.end) if position is not None
        }
    else:
        bp_positions = set()
    sv_evidence = event_evidence(event)
    attached = []
    seen_exons = set()
    frame = TranscriptFrame(transcript)
    genomic = frame.genomic
    layout = None
    runs = None
    run_keys = None
    baseline = None
    position_cache = PositionCache()
    exon_numbers = {
        exon.exon_id: idx + 1 for idx, exon in enumerate(transcript.exons)
    }
    for bp in sorted(bp_positions):
        window = breakpoint_splice_window(transcript, genomic(bp))
        if window is None:
            continue
        side, exon, distance = window
        if exon.exon_id in seen_exons:
            continue
        seen_exons.add(exon.exon_id)
        exon_number = exon_numbers.get(exon.exon_id)
        if exon_number is None:
            continue
        if layout is None:
            provider = provider_for_genome(event.variant.genome, transcript)
            layout = GenomicLayout.from_transcript(
                transcript, sequence_provider=provider
            )
            runs = build_exon_runs(transcript, layout)
            run_keys = tuple(run.key for run in runs)
            baseline, _ = realize_splice_plan(
                transcript,
                layout,
                SplicePlan(choices=(), kept_runs=run_keys),
                (),
                runs=runs, position_cache=position_cache,
            )
        assert runs is not None and run_keys is not None and baseline is not None
        status = SpliceSiteStatus(
            key=SpliceSiteKey(side, exon_number, 1),
            run_key=(exon_number, 1),
            strength="lost" if distance <= 2 else "weak_intronic",
            reason="sv_breakpoint_splice_window",
        )
        axes = splice_axes(
            transcript, (status,), run_keys, layout=layout, runs=runs
        )
        plans = enumerate_splice_plans(axes, run_keys, max_plans=16)
        for plan in plans:
            mechs = tuple(
                opt.mechanism for _, opt in plan.choices if opt.mechanism != "normal"
            )
            if not mechs:
                continue
            mutant, _ = realize_splice_plan(
                transcript, layout, plan, (status,), runs=runs, position_cache=position_cache
            )
            classified = classify_products(
                event.variant, transcript, baseline, mutant, position_cache=position_cache
            )
            attached.append(
                EffectCandidate(
                    effect=classified,
                    source="varcode_splice",
                    mechanisms=mechs,
                    uncertainty=("splicing",),
                    evidence={
                        **sv_evidence,
                        "splice_side": side,
                        "exon_number": exon_number,
                        "distance": distance,
                        "strength": status.strength,
                    },
                )
            )
    if attached:
        effect.add_candidates(attached)


def enumerate_and_attach_cryptics(variant, effect):
    """Enumerate cryptic-exon candidates around ``variant`` and attach them to ``effect`` (#337)."""
    from ..cryptic_exons import enumerate_from_structural_variant
    from .effect_classes import StructuralVariantEffect

    if not isinstance(effect, StructuralVariantEffect):
        return

    def enumerate_candidates():
        try:
            return enumerate_from_structural_variant(variant)
        except (AttributeError, KeyError, ValueError, OSError):
            return []

    candidates = cached_variant_lookup(
        variant, "cryptic_candidates", enumerate_candidates)
    if candidates:
        base_evidence = dict(effect.candidate_evidence or {})
        sv_type = getattr(variant, "sv_type", None)
        if sv_type is not None:
            base_evidence["sv_type"] = sv_type
        effect.add_candidates(
            cryptic_exon_candidate(c, base_evidence=base_evidence)
            for c in candidates
        )
