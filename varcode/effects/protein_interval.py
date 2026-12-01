"""Locate altered residues on one candidate protein, in translation order."""

from ..protein_completeness import ProteinCompleteness
from ..string_helpers import trim_shared_flanking_strings
from .coding_effects import FrameShift, KnownAminoAcidChange
from .structural_effects import GeneFusion


def _fusion_interval(effect, protein):
    """Map both retained partners into the translated ORF using their cDNA cuts."""
    model = effect.mutant_transcript
    if model is None:
        return None
    segments = model.reference_segments
    if (
        segments is None
        or len(segments) < 2
        or model.edits
        or model.cdna_sequence is None
    ):
        return None
    left, right = segments[0], segments[-1]
    five, three = effect.five_prime_transcript, effect.three_prime_transcript
    if (
        left.source != five
        or right.source != three
        or left.start != 0
        or left.strand != "+"
        or right.strand != "+"
        or sum(s.length for s in segments) != len(model.cdna_sequence)
    ):
        return None
    if not five.start_codon_spliced_offsets or not five.protein_sequence:
        return None
    cds_start = min(five.start_codon_spliced_offsets)
    if cds_start + 3 > left.end:
        return None
    # Whole codons before the first cut belong to the 5' partner. At the
    # other end, only remove residues encoded by native in-frame partner codons.
    prefix_limit = min(
        (left.end - cds_start) // 3, len(protein), len(five.protein_sequence)
    )
    start = 0
    while start < prefix_limit and protein[start] == five.protein_sequence[start]:
        start += 1
    end = len(protein)
    coding_end = cds_start + 3 * end
    if coding_end + 3 <= left.end and start == end:
        # The entire stop codon lies on the intact 5' partner. A stop codon
        # that straddles the cut is a junction-associated truncation.
        return None
    right_offset = len(model.cdna_sequence) - right.length
    if right_offset >= coding_end:
        return start, end
    if not three.start_codon_spliced_offsets or three.protein_sequence is None:
        if not getattr(three, "is_protein_coding", True):
            return start, end
        return None
    shift = (
        right.start - right_offset + cds_start - min(three.start_codon_spliced_offsets)
    )
    partner = three.protein_sequence
    if shift % 3:
        return start, end
    first_whole_codon = (right_offset - cds_start + 2) // 3
    while end > max(start, first_whole_codon):
        partner_index = end - 1 + shift // 3
        if (
            not 0 <= partner_index < len(partner)
            or protein[end - 1] != partner[partner_index]
        ):
            break
        end -= 1
    return start, end


def altered_protein_interval(effect) -> tuple[int, int] | None:
    protein = effect.mutant_protein_sequence
    if protein is None or effect.local_modifies_protein_sequence is not True:
        return None
    if isinstance(effect, GeneFusion):
        return _fusion_interval(effect, protein)
    reference = effect.original_protein_sequence
    if reference is None or reference == protein:
        return None
    if isinstance(effect, KnownAminoAcidChange):
        start, end = effect.aa_mutation_start_offset, effect.aa_mutation_end_offset
        if start is not None and end is not None and 0 <= start <= end <= len(protein):
            return start, len(protein) if isinstance(effect, FrameShift) else end
    model = effect.mutant_transcript
    if model is not None:
        completeness = model.protein_completeness
        if completeness in (
            ProteinCompleteness.PARTIAL_START,
            ProteinCompleteness.PARTIAL_BOTH,
        ):
            return None
        if (
            completeness is ProteinCompleteness.PARTIAL_END
            and model.annotator_name != "structural_variant"
        ):
            return None
    _, changed, prefix, _ = trim_shared_flanking_strings(reference, protein)
    return len(prefix), len(prefix) + len(changed)
