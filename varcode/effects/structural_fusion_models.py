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

"""Multi-segment and phased fusion ``MutantTranscript`` builder via ``GenomicLayout``."""

from dataclasses import replace
from typing import Any, cast

from ..circular_origin import TranscriptFrame
from ..mutant_transcript import MutantTranscript, ReferenceSegment
from ..protein_completeness import ProteinCompleteness, translated_completeness
from .selenocysteine import segment_selenocysteine
from .structural_models import cdna_cut, junction_insertion
from .transcript_helpers import has_complete_coding_sequence, poly_a_completion


def realize_partner_segment(
        transcript,
        start_position,
        end_position,
        point_variants=(),
        sequence_provider=None):
    """Realize one retained partner transcript slice with phased cis point edits.

    Uses :class:`~varcode.genomic_layout.GenomicLayout` so edits on discarded
    sides of a breakend are dropped while edits on retained exons are realized
    at Tier 0 (cDNA-only) or Tier 1 (with FASTA).
    """
    from ..genomic_layout import GenomicLayout
    from ..transcript_layout import realize_exon_path
    from ..transcript_model import provider_for_genome

    provider = sequence_provider or provider_for_genome(transcript.genome, transcript)
    layout = GenomicLayout.from_transcript(
        transcript, flank=0, sequence_provider=provider
    )
    frame = TranscriptFrame(transcript)
    relevant = [
        v for v in point_variants
        if not getattr(v, "is_structural", False)
        and str(v.contig) == str(transcript.contig)
        and any(
            frame.start <= im_e and im_s <= frame.end
            for im_s, im_e in frame.images(v.trimmed_base1_start, v.trimmed_base1_end)
        )
    ]
    if relevant:
        layout = layout.apply_variants(relevant)
    if start_position is not None:
        keeps_after = "left" if transcript.on_backward_strand else "right"
        layout = layout.retain_genomic_side(
            transcript.contig, int(start_position), keeps_after
        )
    if end_position is not None:
        keeps_before = "right" if transcript.on_backward_strand else "left"
        layout = layout.retain_genomic_side(
            transcript.contig, int(end_position), keeps_before
        )
    if not layout.segments:
        return None
    return realize_exon_path(transcript, layout)


def build_multi_segment_fusion_model(
        reference_transcript,
        segment_specs,
        *,
        point_variants=(),
        baseline_point_variants=(),
        junctions_metadata=(),
        sequence_provider=None):
    """Build a :class:`MutantTranscript` for a 2- or multi-partner fusion path.

    Composes ordered transcript segments through :class:`GenomicLayout` with
    optional cis germline/somatic point variants on any partner transcript and
    optional exonic junction insertions.
    """
    from .codon_tables import codon_table_for_transcript, initiator_as_met, translate_sequence

    if len(segment_specs) < 2:
        return None

    ref_segments = []
    cdna_parts = []
    origin_parts = []
    inserted_offsets = []
    evidence: dict[str, Any] = {
        "fusion_path_transcript_ids": tuple(spec[0].id for spec in segment_specs),
        "fusion_path_gene_names": tuple(
            getattr(spec[0], "gene_name", None) or getattr(spec[0], "gene_id", None)
            for spec in segment_specs
        ),
    }
    if junctions_metadata:
        evidence["fusion_junctions"] = tuple(junctions_metadata)
    if point_variants:
        evidence["phased_point_variants"] = tuple(
            v.short_description for v in point_variants
        )

    five_tx = segment_specs[0][0]
    three_tx = segment_specs[-1][0]
    five_cdna_len = 0
    three_cdna_offset = 0
    three_ref_start = 0
    unresolved_status = None

    for idx, (partner_tx, start_pos, end_pos, label, inserted_after) in enumerate(segment_specs):
        partner_cdna = partner_tx.sequence
        if not partner_cdna:
            return None
        partner_cdna_str = str(partner_cdna)
        ref_start = (
            0 if start_pos is None else cdna_cut(partner_tx, int(start_pos), False)
        )
        ref_end = (
            len(partner_cdna_str)
            if end_pos is None
            else cdna_cut(partner_tx, int(end_pos), True)
        )
        if ref_end < ref_start:
            return None
        ref_segments.append(
            ReferenceSegment(
                source=partner_tx,
                start=ref_start,
                end=ref_end,
                strand="+",
                label=label,
            )
        )
        product = realize_partner_segment(
            partner_tx,
            start_pos,
            end_pos,
            point_variants=point_variants,
            sequence_provider=sequence_provider,
        )
        if product is None or product.cdna_sequence is None:
            return None
        if idx == len(segment_specs) - 1:
            three_cdna_offset = sum(len(p) for p in cdna_parts)
            three_ref_start = ref_start
        if point_variants:
            inserted_offsets.extend(len(origin_parts) + i for i in product.evidence.get("inserted_base_offsets", ()))
        cdna_parts.append(product.cdna_sequence)
        origin_parts.extend(product.evidence.get("genomic_positions", ()))
        if idx == 0:
            five_cdna_len = len(product.cdna_sequence)

        if idx + 1 < len(segment_specs) and inserted_after is not None and inserted_after != "":
            next_tx, next_start, _, _, _ = segment_specs[idx + 1]
            ins_segs, ins_ev = junction_insertion(
                inserted_after,
                ((partner_tx, int(end_pos)), (next_tx, int(next_start))),
            )
            if "sequence_status" in ins_ev:
                unresolved_status = ins_ev["sequence_status"]
                evidence.update(ins_ev)
            else:
                evidence.update(ins_ev)
                for seg in ins_segs:
                    ref_segments.append(seg)
                    ins_str = str(cast(Any, seg.source).sequence[seg.start:seg.end])
                    cdna_parts.append(ins_str)
                    if point_variants:
                        inserted_offsets.extend(range(len(origin_parts), len(origin_parts) + len(ins_str)))
                    origin_parts.extend([None] * len(ins_str))
        elif idx + 1 < len(segment_specs) and inserted_after is None:
            unresolved_status = "unresolved_junction_insertion"
            evidence["sequence_status"] = unresolved_status

    segments_tuple = tuple(ref_segments)
    if unresolved_status is not None:
        return MutantTranscript(
            reference_transcript=reference_transcript,
            reference_segments=segments_tuple,
            evidence=evidence,
            annotator_name="structural_variant",
        )

    fused_cdna = "".join(cdna_parts)
    model = MutantTranscript(
        reference_transcript=reference_transcript,
        reference_segments=segments_tuple,
        cdna_sequence=fused_cdna,
        evidence=evidence,
        annotator_name="structural_variant",
    )

    # Locate the 5' partner's start codon on the realized (possibly indel-shifted)
    # 5' segment via genomic origins so 5'-UTR cis indels preserve the true CDS start.
    cds_start = None
    if has_complete_coding_sequence(five_tx):
        positions = tuple(five_tx.start_codon_positions)
        if positions:
            target_pos = max(positions) if five_tx.on_backward_strand else min(positions)
            five_origins = origin_parts[:five_cdna_len]
            cds_start = next(
                (i for i, p in enumerate(five_origins) if p == target_pos), None
            )

    protein = None
    completeness = ProteinCompleteness.UNKNOWN
    if cds_start is not None and cds_start + 3 <= five_cdna_len:
        table = codon_table_for_transcript(five_tx)
        coding = fused_cdna[cds_start:]
        start_codon = coding[:3].upper()
        if start_codon in table.start_codons:
            coding_with_polya = coding + poly_a_completion(three_tx, coding)
            truncated = coding_with_polya[: (len(coding_with_polya) // 3) * 3]
            decoded, uncertain, _ = segment_selenocysteine(model) or (set(), set(), set())
            try:
                raw_protein = translate_sequence(
                    truncated,
                    codon_table=table,
                    to_stop=True,
                    selenocysteine={pos - cds_start for pos in (decoded | uncertain)},
                )
            except ValueError:
                raw_protein = None
            if raw_protein is not None:
                protein = initiator_as_met(raw_protein, start_codon, table)
                completeness = translated_completeness(coding_with_polya, protein, table)

    evidence = {
        **evidence,
        "protein_completeness": completeness.value,
        "genomic_positions": tuple(origin_parts),
    }
    if point_variants:
        # Edited partner slices can differ in length from the original
        # reference segments. Preserve contig and strand at the actual join.
        evidence["realized_segment_lengths"] = tuple(map(len, cdna_parts))
        evidence["inserted_base_offsets"] = tuple(inserted_offsets)
    if cds_start is not None:
        evidence["start_codon_offset"] = cds_start
    if protein is not None and completeness is ProteinCompleteness.PARTIAL_END and cds_start is not None:
        evidence.update(cds_start=cds_start, cds_end=cds_start + 3 * len(protein))

    # Record baseline partner proteins so altered_protein_intervals excludes
    # unchanged wild-type / germline-baseline spans on 5' and 3' partners.
    if protein is not None and cds_start is not None and has_complete_coding_sequence(five_tx):
        five_base_prod = realize_partner_segment(
            five_tx, None, None,
            point_variants=baseline_point_variants,
            sequence_provider=sequence_provider,
        )
        five_base_prot = (
            five_base_prod.protein_sequence
            if five_base_prod is not None and five_base_prod.protein_sequence
            else (str(five_tx.protein_sequence) if five_tx.protein_sequence else None)
        )
        three_base_prot = None
        three_shift = None
        if has_complete_coding_sequence(three_tx):
            three_base_prod = realize_partner_segment(
                three_tx, None, None,
                point_variants=baseline_point_variants,
                sequence_provider=sequence_provider,
            )
            three_base_prot = (
                three_base_prod.protein_sequence
                if three_base_prod is not None and three_base_prod.protein_sequence
                else (str(three_tx.protein_sequence) if three_tx.protein_sequence else None)
            )
            if (
                three_base_prod is not None
                and three_base_prod.protein_sequence
                and three_tx.start_codon_positions
            ):
                three_base_origins = three_base_prod.evidence.get("genomic_positions", ())
                three_start_positions = tuple(three_tx.start_codon_positions)
                three_target_pos = (
                    max(three_start_positions)
                    if three_tx.on_backward_strand
                    else min(three_start_positions)
                )
                three_base_cds_start = next(
                    (i for i, p in enumerate(three_base_origins) if p == three_target_pos),
                    None,
                )
                if three_base_cds_start is not None:
                    three_base_pos_index = {
                        p: i for i, p in enumerate(three_base_origins) if p is not None
                    }
                    for fused_i in range(three_cdna_offset, len(origin_parts)):
                        pos = origin_parts[fused_i]
                        if pos is not None and pos in three_base_pos_index:
                            base_i = three_base_pos_index[pos]
                            three_shift = (
                                base_i - fused_i + cds_start - three_base_cds_start
                            )
                            break
            if three_shift is None and three_tx.start_codon_spliced_offsets:
                three_cds_start = min(three_tx.start_codon_spliced_offsets)
                three_shift = (
                    three_ref_start - three_cdna_offset + cds_start - three_cds_start
                )
        if five_base_prot is not None:
            evidence["fusion_partner_baselines"] = {
                "five_prime_protein": five_base_prot,
                "three_prime_protein": three_base_prot,
                "cds_start": cds_start,
                "five_prime_cdna_len": five_cdna_len,
                "three_prime_cdna_offset": three_cdna_offset,
                "three_prime_codon_shift": three_shift,
            }

    return replace(model, mutant_protein_sequence=protein, evidence=evidence)
