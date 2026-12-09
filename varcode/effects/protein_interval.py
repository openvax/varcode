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


def _coalesce_altered_indices(indices: list[int]) -> tuple[tuple[int, int], ...]:
    if not indices:
        return ()
    intervals: list[tuple[int, int]] = []
    start = prev = indices[0]
    for idx in indices[1:]:
        if idx == prev + 1:
            prev = idx
        else:
            intervals.append((start, prev + 1))
            start = prev = idx
    intervals.append((start, prev + 1))
    return tuple(intervals)


def _coalesce_intervals(
    intervals: list[tuple[int, int]],
) -> tuple[tuple[int, int], ...]:
    if not intervals:
        return ()
    ordered = sorted(intervals)
    merged: list[tuple[int, int]] = [ordered[0]]
    for start, end in ordered[1:]:
        prev_start, prev_end = merged[-1]
        if start <= prev_end:
            merged[-1] = (prev_start, max(prev_end, end))
        else:
            merged.append((start, end))
    return tuple(merged)


def _origin_mapped_intervals(
    effect,
    reference: str,
    protein: str,
) -> tuple[tuple[int, int], ...] | None:
    """Compute exact disjoint mutant-protein intervals using codon genomic origins."""
    baseline = getattr(effect, "baseline_transcript", None)
    mutant = getattr(effect, "mutant_transcript", None)
    if baseline is None or mutant is None:
        return None
    base_ev = getattr(baseline, "evidence", None) or {}
    mut_ev = getattr(mutant, "evidence", None) or {}
    base_start = base_ev.get("start_codon_offset")
    mut_start = mut_ev.get("start_codon_offset")
    base_origins = base_ev.get("genomic_positions")
    mut_origins = mut_ev.get("genomic_positions")
    if (
        not isinstance(base_start, int)
        or not isinstance(mut_start, int)
        or not base_origins
        or not mut_origins
    ):
        return None
    if (
        base_start + 3 * len(reference) > len(base_origins)
        or mut_start + 3 * len(protein) > len(mut_origins)
    ):
        return None

    # Map each unique baseline codon's 3-base genomic origin tuple to its
    # baseline amino-acid index. Ambiguous (repeated) origins are excluded.
    base_codon_map: dict[tuple[int, int, int], int | None] = {}
    for j in range(len(reference)):
        codon = base_origins[base_start + 3 * j : base_start + 3 * j + 3]
        if len(codon) == 3 and all(p is not None for p in codon):
            key = (codon[0], codon[1], codon[2])
            if key in base_codon_map:
                base_codon_map[key] = None
            else:
                base_codon_map[key] = j

    intervals: list[tuple[int, int]] = []
    prev_j = -1
    in_altered = False
    run_start = 0

    for k in range(len(protein)):
        codon = mut_origins[mut_start + 3 * k : mut_start + 3 * k + 3]
        j: int | None = None
        if len(codon) == 3 and all(p is not None for p in codon):
            mapped = base_codon_map.get((codon[0], codon[1], codon[2]))
            if mapped is not None and mapped > prev_j:
                j = mapped

        if j is not None and protein[k] == reference[j]:
            if in_altered:
                intervals.append((run_start, k))
                in_altered = False
            elif j > prev_j + 1:
                intervals.append((k, k))
            prev_j = j
        else:
            if not in_altered:
                run_start = k
                in_altered = True

    if in_altered:
        intervals.append((run_start, len(protein)))
    elif prev_j < len(reference) - 1:
        intervals.append((len(protein), len(protein)))

    return _coalesce_intervals(intervals)


def _fusion_intervals(effect, protein: str) -> tuple[tuple[int, int], ...]:
    """Return disjoint altered intervals on a GeneFusion, including cis partner edits."""
    model = effect.mutant_transcript
    if model is None:
        return ()
    ev = getattr(model, "evidence", None) or {}
    partner_baselines = ev.get("fusion_partner_baselines")
    if isinstance(partner_baselines, dict) and model.reference_segments:
        five_base = partner_baselines.get("five_prime_protein")
        three_base = partner_baselines.get("three_prime_protein")
        cds_start = partner_baselines.get("cds_start")
        five_len = partner_baselines.get("five_prime_cdna_len")
        three_offset = partner_baselines.get("three_prime_cdna_offset")
        three_shift = partner_baselines.get("three_prime_codon_shift")
        if (
            isinstance(cds_start, int)
            and isinstance(five_len, int)
            and isinstance(five_base, str)
            and cds_start + 3 <= five_len
        ):
            intervals: list[tuple[int, int]] = []
            prefix_limit = min((five_len - cds_start) // 3, len(protein), len(five_base))
            five_diffs = [
                i for i in range(prefix_limit) if protein[i] != five_base[i]
            ]
            intervals.extend(_coalesce_altered_indices(five_diffs))

            junction_start = prefix_limit
            coding_end = cds_start + 3 * len(protein)
            if (
                isinstance(three_offset, int)
                and isinstance(three_shift, int)
                and isinstance(three_base, str)
                and three_offset < coding_end
                and three_shift % 3 == 0
            ):
                first_whole = max(
                    junction_start, (three_offset - cds_start + 2) // 3
                )
                if first_whole > junction_start or (
                    len(model.reference_segments) >= 2 and first_whole <= len(protein)
                ):
                    intervals.append((junction_start, min(first_whole, len(protein))))
                three_diffs = []
                for k in range(first_whole, len(protein)):
                    p_idx = k + three_shift // 3
                    if not (0 <= p_idx < len(three_base)) or protein[k] != three_base[p_idx]:
                        three_diffs.append(k)
                intervals.extend(_coalesce_altered_indices(three_diffs))
            else:
                if coding_end + 3 <= five_len and not intervals:
                    return ()
                intervals.append((junction_start, len(protein)))
            return _coalesce_intervals(intervals)

    interval = _fusion_interval(effect, protein)
    return (interval,) if interval is not None else ()


def altered_protein_intervals(effect) -> tuple[tuple[int, int], ...]:
    """Return ordered disjoint 0-based half-open altered spans in the mutant protein.

    Unlike :func:`altered_protein_interval`, unchanged wild-type residues
    separating distant cis mutations (e.g. two missenses, a missense plus a
    downstream frameshift/indel/splice change, or a fusion with a cis partner
    mutation) are excluded so callers do not score unchanged interior peptides.
    Returns an empty tuple when the product is unchanged, unresolved, or
    unmappable.
    """
    protein = effect.mutant_protein_sequence
    if protein is None or effect.local_modifies_protein_sequence is not True:
        return ()
    if isinstance(effect, GeneFusion):
        return _fusion_intervals(effect, protein)
    bounding = altered_protein_interval(effect)
    if bounding is None:
        return ()
    reference = effect.original_protein_sequence
    if reference is None or reference == protein:
        return ()

    mapped = _origin_mapped_intervals(effect, reference, protein)
    if mapped is not None:
        if len(mapped) >= 2:
            return mapped
        if len(mapped) == 1:
            return (bounding,)
        return ()

    if len(reference) == len(protein) and not isinstance(effect, FrameShift):
        diffs = [i for i, (r, m) in enumerate(zip(reference, protein)) if r != m]
        coalesced = _coalesce_altered_indices(diffs)
        if coalesced:
            return coalesced
    return (bounding,)


def altered_protein_interval(effect) -> tuple[int, int] | None:
    protein = effect.mutant_protein_sequence
    if protein is None or effect.local_modifies_protein_sequence is not True:
        return None
    if isinstance(effect, GeneFusion):
        fusion_spans = _fusion_intervals(effect, protein)
        if fusion_spans:
            return fusion_spans[0][0], fusion_spans[-1][1]
        return None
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
