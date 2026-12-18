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

"""Fusion partner discovery and breakend mate classification helpers."""

from dataclasses import replace
import warnings

from ..circular_origin import transcript_exons, transcripts_at_locus
from .effect_classes import GeneFusion, TranslocationToIntergenic, TranslocationToUnannotatedContig
from .effect_helpers import exon_length
from .structural_fusion_models import build_multi_segment_fusion_model
from .structural_models import (
    build_fusion_mutant_transcript,
    build_translocation_mutant_transcript,
    cached_variant_lookup,
    feature_contains_breakend,
    retains_five_prime_end,
)
from .transcript_helpers import is_coding_eligible

# How far past a junction end a sense-oriented coding transcript may start and
# still be a 3' fusion partner: LINX's limit for fusions other than known pairs
# and high-impact promiscuous partners (#550).
MAX_UPSTREAM_PARTNER_DISTANCE = 10_000


def warn_on_unknown_breakend_orientation(variant):
    """Warn when a breakend with a mate lacks readable kept-side orientation."""
    warnings.warn(
        "Structural prediction can't read the breakend orientation "
        "of %s from ALT %r; treating the annotated transcript as the "
        "5' fusion partner. Use a VCF breakend ALT such as N[17:100[ "
        "or pass StructuralVariant.alt_assembly." % (
            variant.short_description, variant.symbolic_alt),
        stacklevel=3,
    )


def junction_ends(variant, transcript):
    """Return ``(near, far)`` pairs where ``transcript`` spans ``near`` and its gene omits ``far``."""
    gene = transcript.gene
    return [
        (near, far)
        for junction in getattr(variant, "junctions", ())
        for near, far in (junction, junction[::-1])
        if feature_contains_breakend(transcript, near)
        and not feature_contains_breakend(gene, far)
    ]


def unannotated_partner_contig(variant, transcript):
    """Return the first unannotated mate contig leaving ``transcript``'s gene, or ``None`` (#709)."""
    annotated = variant.genome.contigs()
    for _, far in junction_ends(variant, transcript):
        if str(far.contig) not in annotated:
            return str(far.contig)
    return None


def coding_transcripts_at(
        variant, contig, position, *, annotate_noncanonical_coding=False):
    """Return coding-eligible transcripts overlapping ``contig:position`` (cached per variant)."""
    def lookup():
        try:
            transcripts = transcripts_at_locus(
                variant.genome, str(contig), int(position), int(position))
        except ValueError:
            return []
        return [
            t for t in transcripts
            if is_coding_eligible(t, annotate_noncanonical_coding)
        ]

    return cached_variant_lookup(
        variant,
        ("coding_transcripts", str(contig), int(position), bool(annotate_noncanonical_coding)),
        lookup,
    )


def fusion_partners(
        variant, transcript, near, far, transcript_is_five_prime,
        *, annotate_noncanonical_coding=False):
    """Yield compatible sense-to-sense coding fusion partners at ``far``."""
    candidates = (
        coding_transcripts_at(
            variant, far.contig, far.position,
            annotate_noncanonical_coding=True,
        )
        if annotate_noncanonical_coding
        else coding_transcripts_at(variant, far.contig, far.position)
    )
    for candidate in candidates:
        if candidate.gene_id == transcript.gene_id:
            continue
        if feature_contains_breakend(candidate.gene, near):
            continue
        if far.keeps is None or (
                retains_five_prime_end(candidate, far.keeps) != transcript_is_five_prime):
            yield candidate


def _downstream_in_transcript(transcript, earlier_pos, later_pos):
    """Return True when ``later_pos`` lies strictly 3' of ``earlier_pos`` on ``transcript``."""
    if transcript.on_backward_strand:
        return int(later_pos) < int(earlier_pos)
    return int(later_pos) > int(earlier_pos)


def trace_fusion_chains(
        structural_variants,
        transcript,
        *,
        annotate_noncanonical_coding=False):
    """Trace ordered 2- or multi-gene fusion chains consuming all ``structural_variants``.

    Returns tuples of ``(segment_specs, junctions_metadata)`` where
    ``segment_specs`` is ``((tx, start_pos, end_pos, label, inserted_after), ...)``.
    For a single SV, this matches :func:`fusion_across_junction` (both 5' and 3'
    roles of ``transcript``). For multiple cis SVs (e.g. ``A -> B`` and
    ``B -> C``), traces every sense-oriented path starting at ``transcript`` as
    the 5' anchor through all supplied SVs without revisiting a gene.
    """
    svs = tuple(structural_variants)
    if not svs:
        return ()

    if len(svs) == 1:
        sv = svs[0]

        def keeps_five_prime(breakend):
            return breakend.keeps is None or retains_five_prime_end(transcript, breakend.keeps)

        chains = []
        seen = set()
        for near, far in sorted(
            junction_ends(sv, transcript),
            key=lambda pair: not keeps_five_prime(pair[0]),
        ):
            five_prime = keeps_five_prime(near)
            for partner in fusion_partners(
                sv, transcript, near, far, five_prime,
                annotate_noncanonical_coding=annotate_noncanonical_coding,
            ):
                key = (near, far, partner.id)
                if key in seen:
                    continue
                seen.add(key)
                if five_prime:
                    five, five_pos = transcript, near.position
                    three, three_pos = partner, far.position
                    ordered_j = (near, far)
                else:
                    five, five_pos = partner, far.position
                    three, three_pos = transcript, near.position
                    ordered_j = (far, near)
                inserted = (
                    sv.junction_inserted_sequence(ordered_j)
                    if hasattr(sv, "junction_inserted_sequence")
                    else ""
                )
                specs = (
                    (five, None, five_pos, "5p_partner", inserted),
                    (three, three_pos, None, "3p_partner", ""),
                )
                jmeta = ((
                    str(ordered_j[0].contig), int(ordered_j[0].position), ordered_j[0].keeps,
                    str(ordered_j[1].contig), int(ordered_j[1].position), ordered_j[1].keeps,
                ),)
                chains.append((specs, jmeta))
        return tuple(chains)

    # Multi-SV ordered chain: transcript is the 5' anchor; consume every SV once.
    results = []
    seen_chains = set()

    def _dfs(current_tx, entry_pos, remaining_indices, acc_specs, acc_jmeta, visited_genes):
        for sv_idx in remaining_indices:
            sv = svs[sv_idx]
            rest = tuple(i for i in remaining_indices if i != sv_idx)
            for near, far in junction_ends(sv, current_tx):
                if near.keeps is not None and not retains_five_prime_end(current_tx, near.keeps):
                    continue
                if entry_pos is not None and not _downstream_in_transcript(
                    current_tx, entry_pos, near.position
                ):
                    continue
                inserted = (
                    sv.junction_inserted_sequence((near, far))
                    if hasattr(sv, "junction_inserted_sequence")
                    else ""
                )
                j_entry = (
                    str(near.contig), int(near.position), near.keeps,
                    str(far.contig), int(far.position), far.keeps,
                )
                seg_label = "5p_partner" if not acc_specs else "internal_partner"
                next_specs = acc_specs + (
                    (current_tx, entry_pos, near.position, seg_label, inserted),
                )
                next_jmeta = acc_jmeta + (j_entry,)
                for partner in fusion_partners(
                    sv, current_tx, near, far, True,
                    annotate_noncanonical_coding=annotate_noncanonical_coding,
                ):
                    if partner.gene_id in visited_genes:
                        continue
                    if not rest:
                        final_specs = next_specs + (
                            (partner, far.position, None, "3p_partner", ""),
                        )
                        sig = (
                            tuple((s[0].id, s[1], s[2]) for s in final_specs),
                            next_jmeta,
                        )
                        if sig not in seen_chains:
                            seen_chains.add(sig)
                            results.append((final_specs, next_jmeta))
                    else:
                        _dfs(
                            partner,
                            far.position,
                            rest,
                            next_specs,
                            next_jmeta,
                            visited_genes | {partner.gene_id},
                        )

    _dfs(transcript, None, tuple(range(len(svs))), (), (), {transcript.gene_id})
    return tuple(results)


def build_phased_fusion_effect(
        variants,
        structural_somatic,
        point_somatic,
        transcript,
        germline_variants=(),
        phase_resolver=None,
        homozygous_germline=(),
        max_phase_hypotheses=64,
        sequence_provider=None,
        annotate_noncanonical_coding=False):
    """Realize a 2- or multi-gene fusion haplotype with cis/unphased point variants."""
    from ..effect_candidates import EffectCandidate
    from ..germline import partition_germline_by_phase

    chains = trace_fusion_chains(
        structural_somatic,
        transcript,
        annotate_noncanonical_coding=annotate_noncanonical_coding,
    )
    if not chains:
        return None

    primary_sv = structural_somatic[0]
    phase = partition_germline_by_phase(
        primary_sv,
        germline_variants,
        phase_resolver,
        homozygous=homozygous_germline,
        cis_variants=variants,
    )
    phase_hypotheses = phase.hypotheses(max_phase_hypotheses)
    phase_source = getattr(phase_resolver, "phase_source", None)

    fusion_effects = []
    candidates = []
    for specs, jmeta in chains:
        five_tx = specs[0][0]
        three_tx = specs[-1][0]
        partner_tx = three_tx if transcript.id == five_tx.id else five_tx
        for hyp in phase_hypotheses:
            baseline_points = tuple(hyp.cis)
            mutant_points = (*baseline_points, *point_somatic)
            model = build_multi_segment_fusion_model(
                transcript,
                specs,
                point_variants=mutant_points,
                baseline_point_variants=baseline_points,
                junctions_metadata=jmeta,
                sequence_provider=sequence_provider,
            )
            if model is None:
                continue
            fusion = GeneFusion(
                variant=primary_sv,
                transcript=transcript,
                partner_transcript=partner_tx,
                five_prime_transcript=five_tx,
                three_prime_transcript=three_tx,
                mutant_transcript=model,
            )
            fusion.variants = tuple(variants)
            fusion_effects.append(fusion)
            phase_items = tuple(
                [(v, "cis") for v in hyp.cis] + [(v, "trans") for v in hyp.trans]
            )
            ev = {
                "sv_type": primary_sv.sv_type,
                "phase_state": hyp.phase_state,
                "phase_source": phase_source,
                "fusion_path_transcript_ids": tuple(s[0].id for s in specs),
            }
            candidates.append(
                EffectCandidate(
                    effect=fusion,
                    source="varcode",
                    evidence=ev,
                    mechanisms=("fusion",),
                    phase=phase_items,
                    uncertainty=() if hyp.phase_state in ("phased", "implicit") else ("phasing",),
                )
            )
    if not fusion_effects:
        return None
    primary = fusion_effects[0]
    primary.variants = tuple(variants)
    primary.candidates = tuple(candidates)
    if germline_variants:
        phase_states = {h.phase_state for h in phase_hypotheses}
        setattr(
            primary,
            "germline_phase_state",
            next(iter(phase_states)) if len(phase_states) == 1 else "unknown",
        )
        setattr(primary, "germline_variants_in_window", tuple(germline_variants))
    return primary


def annotate_breakend(variant, transcript, assembly=None):
    """Classify a breakend whose junction leaves ``transcript``'s gene."""
    if variant.junctions:
        if assembly is None and any(
                end.keeps is None
                for junction in variant.junctions
                for end in junction):
            warn_on_unknown_breakend_orientation(variant)
        fusion = fusion_across_junction(variant, transcript, assembly)
        if fusion is not None:
            return fusion
    model = assembly or build_translocation_mutant_transcript(variant, transcript)
    partner_contig = unannotated_partner_contig(variant, transcript)
    if partner_contig is not None:
        return TranslocationToUnannotatedContig(
            variant=variant,
            transcript=transcript,
            partner_contig=partner_contig,
            mutant_transcript=model,
        )
    return TranslocationToIntergenic(
        variant=variant, transcript=transcript, mutant_transcript=model)


def fusion_across_junction(variant, transcript, assembly):
    """Build primary :class:`GeneFusion` candidates across compatible junctions and isoforms."""
    def keeps_five_prime(breakend):
        return breakend.keeps is None or retains_five_prime_end(transcript, breakend.keeps)

    fusions = []
    seen = set()
    for near, far in sorted(
            junction_ends(variant, transcript),
            key=lambda pair: not keeps_five_prime(pair[0])):
        five_prime = keeps_five_prime(near)
        for partner in fusion_partners(variant, transcript, near, far, five_prime):
            key = (near, far, partner.id)
            if key in seen:
                continue
            seen.add(key)
            if five_prime:
                five, five_position = transcript, near.position
                three, three_position = partner, far.position
            else:
                five, five_position = partner, far.position
                three, three_position = transcript, near.position
            junction = (near, far) if five_prime else (far, near)
            inserted = (variant.junction_inserted_sequence(junction)
                        if hasattr(variant, "junction_inserted_sequence") else None)
            fusions.append(GeneFusion(
                variant=variant,
                transcript=transcript,
                partner_transcript=partner,
                five_prime_transcript=five,
                three_prime_transcript=three,
                mutant_transcript=assembly or build_fusion_mutant_transcript(
                    transcript, five, five_position, three, three_position,
                    inserted_sequence=inserted),
            ))
    if not fusions:
        return None
    primary = fusions[0]
    primary.add_primary_effects(fusions[1:])
    return primary


def upstream_partners(variant, far):
    """Return ``(transcript, distance)`` 3' partners starting within :data:`MAX_UPSTREAM_PARTNER_DISTANCE`."""
    def lookup():
        position = int(far.position)
        forward = far.keeps == "right"
        low, high = (
            (position + 1, position + MAX_UPSTREAM_PARTNER_DISTANCE)
            if forward else
            (max(1, position - MAX_UPSTREAM_PARTNER_DISTANCE), position - 1)
        )
        try:
            transcripts = transcripts_at_locus(
                variant.genome, str(far.contig), low, high)
        except ValueError:
            return []
        partners = []
        for transcript in transcripts:
            first = transcript_exons(transcript)[0]
            distance = first.start - position if forward else position - first.end
            if (transcript.is_protein_coding and len(transcript.exons) > 1
                    and transcript.strand == ("+" if forward else "-")
                    and 0 < distance <= MAX_UPSTREAM_PARTNER_DISTANCE):
                partners.append((transcript, distance))
        return partners

    return cached_variant_lookup(
        variant,
        ("upstream_partners", str(far.contig), int(far.position), far.keeps),
        lookup,
    )


def upstream_fusions(variant, transcript, assembly):
    """Return :class:`GeneFusion` candidates with 3' partners starting just past ``far`` (#550)."""
    fusions = []
    for near, far in junction_ends(variant, transcript):
        if (near.keeps is None or far.keeps is None
                or not retains_five_prime_end(transcript, near.keeps)):
            continue
        inserted = (variant.junction_inserted_sequence((near, far))
                    if hasattr(variant, "junction_inserted_sequence") else None)
        for partner, distance in upstream_partners(variant, far):
            if (partner.gene_id == transcript.gene_id
                    or feature_contains_breakend(partner.gene, near)):
                continue
            model = assembly or build_fusion_mutant_transcript(
                transcript, transcript, near.position, partner, far.position,
                inserted_sequence=inserted,
                three_prime_start=exon_length(transcript_exons(partner)[0]),
            )
            if model is not None and not assembly:
                model = replace(model, evidence={
                    **dict(model.evidence or {}),
                    "three_prime_breakend": "upstream",
                    "three_prime_upstream_distance": distance,
                })
            fusions.append(GeneFusion(
                variant=variant,
                transcript=transcript,
                partner_transcript=partner,
                five_prime_transcript=transcript,
                three_prime_transcript=partner,
                mutant_transcript=model,
            ))
    return fusions
