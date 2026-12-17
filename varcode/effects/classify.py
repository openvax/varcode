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

"""Classify a MutationEffect from a reference/mutant protein pair.

Shared classifier used by the unified transcript-model / ``dna`` pipeline
and structural-variant consequence builders. Reduces the protein pair to
its differing region (shared prefix only for frameshifts, shared prefix
and suffix otherwise) and dispatches to the standard Effect classes.

This module deliberately does NOT handle:

* Non-coding / incomplete transcripts — caller gates those before
  reaching the classifier.
* Splice-boundary enumeration — handled upstream by the coordinate-aware
  transcript model and splice graph before protein diffing.
* ``AlternateStartCodon`` — requires inspecting the mutant cDNA's
  first codon, not just the protein strings. The caller (the
  annotator) special-cases that before calling this function.
"""

from ..string_helpers import (
    trim_shared_flanking_strings,
    trim_shared_prefix,
)
from .effect_classes import (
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


def attach_transcript_models(
        effect, mutant_transcript, baseline_transcript=None, ref_protein=None):
    """Attach baseline and mutant ``MutantTranscript`` models onto ``effect``.

    Parameters
    ----------
    effect : MutationEffect
        Classified mutation effect.
    mutant_transcript : MutantTranscript or None
        Mutant product model, attached if ``effect.mutant_transcript`` is unset.
    baseline_transcript : MutantTranscript or None, optional
        Pre-somatic patient baseline model.
    ref_protein : str or None, optional
        Initiator-normalized baseline protein sequence.

    Returns
    -------
    MutationEffect
        The mutated ``effect`` instance.
    """
    effect.baseline_transcript = baseline_transcript
    if mutant_transcript is not None and effect.mutant_transcript is None:
        effect.mutant_transcript = mutant_transcript
    if ref_protein is not None:
        effect.original_protein_sequence = ref_protein
    return effect


def _pure_insertion_offset(*, mutant_transcript, baseline_transcript):
    """Locate a pure cDNA insertion from edits or the actual paired products."""
    if mutant_transcript is None:
        return None
    if len(mutant_transcript.edits) == 1:
        edit = mutant_transcript.edits[0]
        return edit.cdna_start if edit.is_insertion else None
    if baseline_transcript is not None:
        baseline = baseline_transcript.cdna_sequence
        mutant = mutant_transcript.cdna_sequence
        if baseline is not None and mutant is not None:
            ref, alt, prefix, _ = trim_shared_flanking_strings(baseline, mutant)
            if not ref and alt:
                before = baseline_transcript.evidence.get("genomic_positions", ())
                after = mutant_transcript.evidence.get("genomic_positions", ())
                if len(before) == len(baseline) and len(after) == len(mutant):
                    offset = next((i for i, pair in enumerate(zip(before, after))
                                   if pair[0] != pair[1] or baseline[i] != mutant[i]),
                                  len(baseline))
                    # Equal bases must not shift a mapped codon-aligned insert
                    # into the next reference codon during string trimming.
                    if baseline == mutant[:offset] + mutant[offset + len(alt):]:
                        return offset
                return len(prefix)
    return None


def _same_mapped_stop(*, baseline, mutant, ref_protein, mut_protein):
    """Whether both products terminate at the same retained reference codon."""
    stops = []
    for model, protein in ((baseline, ref_protein), (mutant, mut_protein)):
        evidence = getattr(model, "evidence", None) or {}
        start = evidence.get("start_codon_offset")
        if start is None or model.cdna_sequence is None:
            return False
        offset = start + 3 * len(protein)
        origins = evidence.get("genomic_positions", ())[offset:offset + 3]
        if len(origins) != 3 or any(position is None for position in origins):
            return False
        stops.append((origins, model.cdna_sequence[offset:offset + 3]))
    return stops[0] == stops[1]


def _classify_start_loss(*, variant, transcript, mutant_transcript, baseline_transcript):
    """Build a `StartLoss` effect, preserving baseline start-codon context."""
    reference = {}
    if baseline_transcript is not None:
        from .start_loss import start_loss_details
        baseline = start_loss_details(None, transcript, baseline_transcript)
        reference = dict(ref_codon=baseline["alt_codon"],
                         ref_codon_offset=baseline["alt_codon_offset"])
    return StartLoss(
        variant=variant,
        transcript=transcript,
        mutant_transcript=mutant_transcript,
        **reference,
    )


def _classify_frameshift(
        *,
        variant,
        transcript,
        ref_protein,
        mut_protein,
        frame_change_aa_offset,
        stop_complete,
        stop_observed):
    """Classify an out-of-frame protein diff using prefix-only trimming."""
    # A reading-frame change produces a NOVEL C-terminus that runs to a new stop
    # codon, so a residue it coincidentally shares with the reference protein's own
    # C-terminus must be kept. Derive the novel tail by trimming the shared PREFIX
    # only -- not `alt_delta`, which also had the shared *suffix* trimmed off and so
    # drops real novel residues (e.g. ATM p.F61fs loses its terminal V because the
    # reference ATM protein also ends in V). See openvax/varcode#397.
    _, fs_shifted, fs_prefix = trim_shared_prefix(ref_protein, mut_protein)
    fs_offset = len(fs_prefix)
    # Guard: if the mutation offset is past the end of the reference protein, the
    # edit is in the stop-codon / 3'UTR region. That's a StopLoss, not a FrameShift.
    if stop_complete and (fs_offset if frame_change_aa_offset is None else frame_change_aa_offset) >= len(ref_protein):
        return StopLoss(
            variant=variant,
            transcript=transcript,
            aa_ref="",
            aa_alt=fs_shifted,
            original_protein_sequence=ref_protein,
        )
    # The DNA frame-change coordinate distinguishes stop loss above;
    # protein notation starts at the first changed amino acid, even when
    # the first shifted codon happens to encode the same residue.
    if (frame_change_aa_offset is not None and (
            fs_offset >= len(ref_protein) or (stop_observed is False and not fs_shifted))):
        # A coding frameshift can preserve every reference residue before
        # extending past its stop. Anchor that case to its mapped coding
        # change; there is no changed reference residue to index. A
        # partial product running out of sequence likewise proves no stop.
        fs_offset = min(fs_offset, frame_change_aa_offset)
        fs_shifted = mut_protein[fs_offset:]
    # No novel residues after the shared prefix -> an immediate stop (true truncation).
    if len(fs_shifted) == 0:
        return FrameShiftTruncation(
            variant=variant,
            transcript=transcript,
            stop_codon_offset=fs_offset,
            original_protein_sequence=ref_protein,
        )
    return FrameShift(
        variant=variant,
        transcript=transcript,
        aa_mutation_start_offset=fs_offset,
        shifted_sequence=fs_shifted,
        original_protein_sequence=ref_protein,
    )


def _translation_ran_off_end(
        *, transcript, mut_protein, mutant_transcript, coding_start, stop_observed):
    """Return True if translation reached the end of available cDNA without a stop codon."""
    if stop_observed is False:
        return True
    if (stop_observed is None and mutant_transcript is not None
            and mutant_transcript.cdna_sequence is not None):
        cds_start = min(transcript.start_codon_spliced_offsets) if coding_start is None else coding_start
        n_mutant_codons = (len(mutant_transcript.cdna_sequence) - cds_start) // 3
        # translate() stops *before* the stop codon, so a protein that
        # consumed every available codon never encountered one.
        return len(mut_protein) >= n_mutant_codons
    return False


def _classify_premature_stop(
        *,
        variant,
        transcript,
        ref_protein,
        aa_offset,
        ref_delta,
        alt_delta,
        mutant_transcript,
        baseline_transcript,
        coding_start):
    """Build a `PrematureStop`, preserving codon-aligned insertion `aa_ref` semantics."""
    aa_ref = ref_protein[aa_offset] if aa_offset < len(ref_protein) else ref_delta
    # Whole-protein trimming can't distinguish a codon-aligned insertion that
    # introduces an early stop from a substitution of the next reference residue
    # followed by truncation. Use edit provenance when available so pure
    # insertions keep aa_ref="" (matching historical #174/#175 behavior).
    insertion_offset = _pure_insertion_offset(
        mutant_transcript=mutant_transcript,
        baseline_transcript=baseline_transcript,
    )
    if insertion_offset is not None:
        cds_start = min(transcript.start_codon_spliced_offsets) if coding_start is None else coding_start
        if insertion_offset >= cds_start and (insertion_offset - cds_start) % 3 == 0:
            aa_ref = ""
    return PrematureStop(
        variant=variant,
        transcript=transcript,
        aa_mutation_start_offset=aa_offset,
        aa_ref=aa_ref,
        aa_alt=alt_delta,
        original_protein_sequence=ref_protein,
    )


def _classify_in_frame_diff(
        *,
        variant,
        transcript,
        ref_protein,
        mut_protein,
        mutant_transcript,
        baseline_transcript,
        stop_complete,
        coding_start,
        stop_observed,
        same_mapped_stop=None):
    """Classify an in-frame protein diff into PrematureStop, StopLoss, Silent, or indel/sub."""
    ref_delta, alt_delta, prefix, suffix = trim_shared_flanking_strings(
        ref_protein, mut_protein)
    aa_offset = len(prefix)
    n_ref = len(ref_delta)
    n_alt = len(alt_delta)

    # A mutant protein shorter than the reference at the tail is only a
    # PrematureStop if translation actually encountered a stop codon rather
    # than running off the end of a transcript lacking a 3' UTR (#394).
    mutant_translation_ran_off_end = _translation_ran_off_end(
        transcript=transcript,
        mut_protein=mut_protein,
        mutant_transcript=mutant_transcript,
        coding_start=coding_start,
        stop_observed=stop_observed,
    )
    is_same_stop = (
        bool(same_mapped_stop)
        if same_mapped_stop is not None
        else _same_mapped_stop(
            baseline=baseline_transcript,
            mutant=mutant_transcript,
            ref_protein=ref_protein,
            mut_protein=mut_protein,
        )
    )

    if (len(mut_protein) < len(ref_protein)
            and aa_offset + n_alt == len(mut_protein)
            and not mutant_translation_ran_off_end
            and not is_same_stop):
        return _classify_premature_stop(
            variant=variant,
            transcript=transcript,
            ref_protein=ref_protein,
            aa_offset=aa_offset,
            ref_delta=ref_delta,
            alt_delta=alt_delta,
            mutant_transcript=mutant_transcript,
            baseline_transcript=baseline_transcript,
            coding_start=coding_start,
        )

    # Stop loss: mutant protein longer than reference, extending past the
    # original stop. Distinguish stop-codon mutation (StopLoss) from an
    # in-frame insertion or last-codon delins that keeps the reference stop
    # intact (#319).
    is_cdna_pure_insertion = _pure_insertion_offset(
        mutant_transcript=mutant_transcript,
        baseline_transcript=baseline_transcript,
    ) is not None
    if (stop_complete and not is_same_stop
            and len(mut_protein) > len(ref_protein)
            and aa_offset + n_ref >= len(ref_protein)
            and (n_ref > 0 or not is_cdna_pure_insertion)):
        return StopLoss(
            variant=variant,
            transcript=transcript,
            aa_ref=ref_delta,
            aa_alt=alt_delta,
            original_protein_sequence=ref_protein,
        )

    if n_ref == 0 and n_alt == 0:
        return Silent(
            variant=variant,
            transcript=transcript,
            aa_pos=aa_offset,
            aa_ref=prefix + suffix,
        )
    if n_alt == 0:
        return Deletion(
            variant=variant,
            transcript=transcript,
            aa_mutation_start_offset=aa_offset,
            aa_ref=ref_delta,
        )
    if n_ref == 0:
        return Insertion(
            variant=variant,
            transcript=transcript,
            aa_mutation_start_offset=aa_offset,
            aa_alt=alt_delta,
        )
    if n_ref == 1 and n_alt == 1:
        return Substitution(
            variant=variant,
            transcript=transcript,
            aa_mutation_start_offset=aa_offset,
            aa_ref=ref_delta,
            aa_alt=alt_delta,
        )
    return ComplexSubstitution(
        variant=variant,
        transcript=transcript,
        aa_mutation_start_offset=aa_offset,
        aa_ref=ref_delta,
        aa_alt=alt_delta,
    )


def classify_from_protein_diff(
        variant,
        transcript,
        ref_protein,
        mut_protein,
        length_delta=0,
        mutant_transcript=None,
        frame_change_aa_offset=None,
        baseline_transcript=None,
        start_complete=True,
        stop_complete=True,
        coding_start=None,
        stop_observed=None,
        same_mapped_stop=None):
    """Classify a :class:`MutationEffect` by diffing translated
    proteins.

    Parameters
    ----------
    variant : Variant
    transcript : pyensembl.Transcript
    ref_protein : str
        Baseline protein sequence: the reference or the patient's inherited
        product. Returned sequence accessors retain this actual comparison.
    mut_protein : str
        Mutant protein sequence (translated from the mutated cDNA,
        stopping at the first stop codon).
    length_delta : int
        Net nucleotide-level length change of the cDNA edit
        (positive for net insertion, negative for net deletion, zero
        for substitution). Used to detect frameshifts: when
        ``length_delta % 3 != 0`` AND the protein diff shows a
        changed tail, the effect is a :class:`FrameShift`.
    mutant_transcript : MutantTranscript or None
        Optional edit-level context for the already-materialized
        mutant transcript, retained on every returned effect. When present,
        the classifier can preserve
        insertion semantics for premature-stop calls that would
        otherwise look like a substitution-plus-truncation in a
        whole-protein diff.

    frame_change_aa_offset : int or None
        First affected coding codon when a realized path supplies nucleotide
        coordinates. Used for classification, not protein-change numbering.
        Distinguishes a coding frameshift whose amino acids
        coincidentally match the reference from a stop-codon extension.
    baseline_transcript : MutantTranscript or None
        Patient baseline, when the comparison includes cis germline edits.
        Keeps start-loss reference codons and offsets in that baseline.

    start_complete, stop_complete : bool
        Whether the reference establishes these boundaries. A coding fragment
        cannot imply start loss from a changed leading methionine or stop loss
        from a longer translated window.
    coding_start : int or None
        Explicit codon origin for a partial coding product; may precede zero
        when the source protein retains a leading unknown partial residue.
    stop_observed : bool or None
        Whether translation found a stop within the supplied coding interval.
        None preserves the established complete-transcript inference.
    same_mapped_stop : bool or None
        Optional explicit assertion that baseline and mutant terminate at the
        exact same retained reference stop codon (used when the caller proves
        the reference stop codon is untouched without materializing full
        ``MutantTranscript`` models). When ``None``, inferred from
        ``baseline_transcript`` and ``mutant_transcript``.

    Returns
    -------
    MutationEffect subclass instance
    """
    def finish(effect):
        return attach_transcript_models(
            effect, mutant_transcript, baseline_transcript, ref_protein)

    if ref_protein == mut_protein:
        return finish(Silent(
            variant=variant,
            transcript=transcript,
            aa_pos=0,
            aa_ref=ref_protein[:1] if ref_protein else ""))

    # Start loss: mutant protein doesn't begin with M.
    if start_complete and (not mut_protein or (mut_protein[0] != "M" and ref_protein and ref_protein[0] == "M")):
        return finish(_classify_start_loss(
            variant=variant,
            transcript=transcript,
            mutant_transcript=mutant_transcript,
            baseline_transcript=baseline_transcript,
        ))

    if length_delta % 3 != 0:
        return finish(_classify_frameshift(
            variant=variant,
            transcript=transcript,
            ref_protein=ref_protein,
            mut_protein=mut_protein,
            frame_change_aa_offset=frame_change_aa_offset,
            stop_complete=stop_complete,
            stop_observed=stop_observed,
        ))

    return finish(_classify_in_frame_diff(
        variant=variant,
        transcript=transcript,
        ref_protein=ref_protein,
        mut_protein=mut_protein,
        mutant_transcript=mutant_transcript,
        baseline_transcript=baseline_transcript,
        stop_complete=stop_complete,
        coding_start=coding_start,
        stop_observed=stop_observed,
        same_mapped_stop=same_mapped_stop,
    ))
