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

"""
Effect annotation for variants which modify the coding sequence without
changing the reading frame.
"""

from ..string_helpers import trim_shared_flanking_strings
from .effect_classes import (
    Silent,
    Insertion,
    Deletion,
    Substitution,
    ComplexSubstitution,
    PrematureStop,
    AlternateStartCodon,
    StartLoss,
    StopLoss,
)
from .codon_tables import codon_table_for_transcript
from .fast_path import try_fast_path_snv
from .translate import translate_in_frame_mutation


def get_codons(
        variant,
        trimmed_cdna_ref,
        trimmed_cdna_alt,
        sequence_from_start_codon,
        cds_offset):
    """
    Returns indices of first and last reference codons affected by the variant,
    as well as the actual sequence of the mutated codons which replace those
    reference codons.

    Parameters
    ----------
    variant : Variant

    trimmed_cdna_ref : str
        Trimmed reference cDNA nucleotides affected by the variant

    trimmed_cdna_alt : str
        Trimmed alternate cDNA nucleotides which replace the reference

    sequence_from_start_codon : str
        cDNA nucleotide coding sequence

    cds_offset : int
        Integer offset into the coding sequence where ref is replace with alt
    """
    # index (starting from 0) of first affected reference codon
    ref_codon_start_offset = cds_offset // 3
    # which nucleotide of the first codon got changed?
    nucleotide_offset_into_first_ref_codon = cds_offset % 3

    n_ref_nucleotides = len(trimmed_cdna_ref)
    if n_ref_nucleotides == 0:
        if nucleotide_offset_into_first_ref_codon == 2:
            # if we're inserting between codons
            ref_codon_end_offset = ref_codon_start_offset
        else:
            # inserting inside a reference codon
            ref_codon_end_offset = ref_codon_start_offset + 1
        ref_codons = sequence_from_start_codon[
            ref_codon_start_offset * 3:ref_codon_end_offset * 3]
        # split the reference codon into nucleotides before/after insertion
        prefix = ref_codons[:nucleotide_offset_into_first_ref_codon + 1]
        suffix = ref_codons[nucleotide_offset_into_first_ref_codon + 1:]
    else:
        ref_codon_end_offset = (cds_offset + n_ref_nucleotides - 1) // 3 + 1
        # codons in the reference sequence
        ref_codons = sequence_from_start_codon[
            ref_codon_start_offset * 3:ref_codon_end_offset * 3]

        # We construct the new codons by taking the unmodified prefix
        # of the first ref codon, the unmodified suffix of the last ref codon
        # and sticking the alt nucleotides in between.
        # Since this is supposed to be an in-frame mutation, the concatenated
        # nucleotide string is expected to have a length that is a multiple of
        # three.
        prefix = ref_codons[:nucleotide_offset_into_first_ref_codon]

        offset_in_last_ref_codon = (cds_offset + n_ref_nucleotides - 1) % 3

        if offset_in_last_ref_codon == 0:
            suffix = ref_codons[-2:]
        elif offset_in_last_ref_codon == 1:
            suffix = ref_codons[-1:]
        else:
            suffix = ""
    mutant_codons = prefix + trimmed_cdna_alt + suffix
    assert len(mutant_codons) % 3 == 0, \
        "Expected in-frame mutation but got %s (length = %d)" % (
            mutant_codons, len(mutant_codons))
    return ref_codon_start_offset, ref_codon_end_offset, mutant_codons


def _apply_three_prime_shift(
        protein_seq, aa_mutation_start_offset, aa_ref, aa_alt, mutant_codons_contain_stop):
    """Apply the HGVS 3'-rule to ambiguous in-frame deletions and insertions.

    When deleted or inserted residues can slide C-terminally along a repeat run
    without changing the mutant protein, shift `aa_mutation_start_offset` and
    rotate `aa_ref`/`aa_alt` to the most 3' equivalent representation
    (#321, #538).
    """
    n_aa_ref = len(aa_ref)
    n_aa_alt = len(aa_alt)
    # HGVS 3'-rule for ambiguous in-frame deletions: when the deleted
    # residues can slide forward (i.e. the residue immediately after
    # the deletion equals the first deleted residue), report the most
    # 3' (C-terminal) equivalent representation. Example: deleting one
    # L from PLLL (L residues at positions 100–102) is canonically
    # p.L102del, not p.L100del. Closes #321.
    if n_aa_ref > 0 and n_aa_alt == 0:
        while (aa_mutation_start_offset + n_aa_ref < len(protein_seq)
                and protein_seq[aa_mutation_start_offset]
                    == protein_seq[aa_mutation_start_offset + n_aa_ref]):
            aa_mutation_start_offset += 1
        aa_ref = protein_seq[
            aa_mutation_start_offset:
            aa_mutation_start_offset + n_aa_ref]
    # The same rule for in-frame insertions: while the next reference
    # residue equals the first inserted one, the insertion can slide one
    # residue C-terminal with its residues rotated. Example: inserting AA
    # after M1 of MAAAAAAAT is canonically p.8insAA. Closes #538.
    elif n_aa_ref == 0 and n_aa_alt > 0 and not mutant_codons_contain_stop:
        while (aa_mutation_start_offset < len(protein_seq)
                and protein_seq[aa_mutation_start_offset] == aa_alt[0]):
            aa_alt = aa_alt[1:] + aa_alt[0]
            aa_mutation_start_offset += 1
    return aa_mutation_start_offset, aa_ref, aa_alt


def _classify_stop_containing_in_frame(
        variant,
        transcript,
        aa_mutation_start_offset,
        aa_ref,
        aa_alt,
        shared_prefix,
        shared_suffix,
        reference_protein_length):
    """Classify an in-frame edit whose mutant codons contain a stop codon, or return ``None``."""
    n_aa_alt = len(aa_alt)
    n_ref_amino_acids_after_mutated_site = (
        reference_protein_length - aa_mutation_start_offset - 1)

    if n_aa_alt <= n_ref_amino_acids_after_mutated_site:
        # New stop codon decreases the length of the protein.
        return PrematureStop(
            variant=variant,
            transcript=transcript,
            aa_mutation_start_offset=aa_mutation_start_offset,
            aa_ref=aa_ref,
            aa_alt=aa_alt)

    # If the new amino acids preceding the stop replicate the tail of the
    # reference protein exactly, the protein is unchanged (Silent).
    mutant_protein_length = aa_mutation_start_offset + n_aa_alt
    ref_tail = transcript.protein_sequence[
        aa_mutation_start_offset:reference_protein_length]
    if mutant_protein_length == reference_protein_length and aa_alt == ref_tail:
        return Silent(
            variant=variant,
            transcript=transcript,
            aa_pos=aa_mutation_start_offset,
            aa_ref=shared_prefix + aa_alt + shared_suffix)
    return None


def _classify_in_frame_residue_change(
        variant,
        transcript,
        aa_mutation_start_offset,
        aa_ref,
        aa_alt,
        shared_prefix,
        shared_suffix,
        reference_protein_length,
        using_three_prime_utr):
    """Classify an in-frame residue diff into Silent, StopLoss, indel, or substitution."""
    n_aa_ref = len(aa_ref)
    n_aa_alt = len(aa_alt)
    n_aa_shared = len(shared_prefix)

    if (aa_mutation_start_offset > reference_protein_length) or (
            n_aa_ref == n_aa_alt == 0):
        # Inserted nucleotides after original stop or no amino acid change.
        # Report the first affected codon before shared-prefix trimming.
        return Silent(
            variant=variant,
            transcript=transcript,
            aa_pos=aa_mutation_start_offset - n_aa_shared,
            aa_ref=shared_prefix + shared_suffix)
    if using_three_prime_utr and n_aa_alt > 0:
        return StopLoss(
            variant,
            transcript,
            aa_ref=aa_ref,
            aa_alt=aa_alt)
    if n_aa_alt == 0:
        # A mutation can disrupt the original stop codon (so
        # using_three_prime_utr is True) yet add no new amino acids when the
        # transcript has no 3' UTR sequence to translate into — e.g. MAPK3-006
        # / ENST00000395199, whose three_prime_utr_sequence is "". With no
        # readthrough sequence we can't predict an extended protein, so the
        # honest classification is an in-frame deletion of the C-terminal
        # residues rather than a StopLoss with an empty aa_alt (which the
        # StopLoss constructor rejects). Closes #394; the earlier #246 fix
        # only covered transcripts with a non-empty 3' UTR.
        #
        # This is a deliberate choice over a dedicated StopLossDeletion class:
        # the readthrough peptide is unknowable here, so a Deletion carries
        # all the predictable consequence. The trade-off is that it ranks at
        # in-frame-deletion priority rather than stop-loss priority; in
        # practice a sibling transcript with a real 3' UTR surfaces the
        # StopLoss for top_priority_effect. See #394 discussion.
        return Deletion(
            variant,
            transcript,
            aa_mutation_start_offset=aa_mutation_start_offset,
            aa_ref=aa_ref)
    if n_aa_ref == 0:
        return Insertion(
            variant,
            transcript,
            aa_mutation_start_offset=aa_mutation_start_offset,
            aa_alt=aa_alt)
    if n_aa_ref == n_aa_alt == 1:
        return Substitution(
            variant,
            transcript,
            aa_mutation_start_offset=aa_mutation_start_offset,
            aa_ref=aa_ref,
            aa_alt=aa_alt)
    return ComplexSubstitution(
        variant,
        transcript,
        aa_mutation_start_offset=aa_mutation_start_offset,
        aa_ref=aa_ref,
        aa_alt=aa_alt)


def predict_in_frame_coding_effect(
        variant,
        transcript,
        trimmed_cdna_ref,
        trimmed_cdna_alt,
        sequence_from_start_codon,
        cds_offset):
    """Coding effect of an in-frame nucleotide change

    Parameters
    ----------
    variant : Variant

    transcript : Transcript

    trimmed_cdna_ref : str
        Reference nucleotides from the coding sequence of the transcript

    trimmed_cdna_alt : str
        Nucleotides to insert in place of the reference nucleotides

    sequence_from_start_codon : str
        Transcript sequence from the CDS start codon (including the 3' UTR).
        This sequence includes the 3' UTR since a mutation may delete the stop
        codon and we'll have to translate past the normal end of the CDS to
        determine the new protein sequence.

    cds_offset : int
        Index of first ref nucleotide, starting from 0 = beginning of coding
        sequence. If variant is a pure insertion (no ref nucleotides) then this
        argument indicates the offset *after* which to insert the alt
        nucleotides.
    """
    # Fast path for trivial single-codon SNVs.
    # Returns None for any variant that would need the full in-frame
    # pipeline below (indels, MNVs, start-/stop-adjacent subs).
    fast_path_effect = try_fast_path_snv(
        variant=variant,
        transcript=transcript,
        trimmed_cdna_ref=trimmed_cdna_ref,
        trimmed_cdna_alt=trimmed_cdna_alt,
        sequence_from_start_codon=sequence_from_start_codon,
        cds_offset=cds_offset)
    if fast_path_effect is not None:
        return fast_path_effect

    ref_codon_start_offset, ref_codon_end_offset, mutant_codons = get_codons(
        variant=variant,
        trimmed_cdna_ref=trimmed_cdna_ref,
        trimmed_cdna_alt=trimmed_cdna_alt,
        sequence_from_start_codon=sequence_from_start_codon,
        cds_offset=cds_offset)

    mutation_affects_start_codon = (ref_codon_start_offset == 0)
    codon_table = codon_table_for_transcript(transcript)

    if mutation_affects_start_codon and mutant_codons[:3] not in codon_table.start_codons:
        # Note: Varcode does not scan downstream for a Kozak consensus or
        # alternative start site when the annotated start codon is lost.
        return StartLoss(
            variant=variant,
            transcript=transcript)

    # Rely on Ensembl's annotation of the protein sequence since initiation
    # amino acid (methionine vs non-AUG leucine) is already resolved there.
    aa_ref = transcript.protein_sequence[ref_codon_start_offset:ref_codon_end_offset]
    reference_protein_length = len(transcript.protein_sequence)

    aa_alt, mutant_stop_codon_index, using_three_prime_utr = (
        translate_in_frame_mutation(
            transcript=transcript,
            ref_codon_start_offset=ref_codon_start_offset,
            ref_codon_end_offset=ref_codon_end_offset,
            mutant_codons=mutant_codons))

    mutant_codons_contain_stop = mutant_stop_codon_index != -1

    aa_ref, aa_alt, shared_prefix, shared_suffix = trim_shared_flanking_strings(
        aa_ref, aa_alt)

    n_aa_shared = len(shared_prefix)
    is_insertion = (ref_codon_start_offset == ref_codon_end_offset)
    aa_mutation_start_offset = (
        ref_codon_start_offset + n_aa_shared + is_insertion)

    aa_mutation_start_offset, aa_ref, aa_alt = _apply_three_prime_shift(
        transcript.protein_sequence,
        aa_mutation_start_offset,
        aa_ref,
        aa_alt,
        mutant_codons_contain_stop)

    if mutation_affects_start_codon and (aa_ref == aa_alt):
        # Substitution between valid start codons gets special treatment.
        cds_start = transcript.first_start_codon_spliced_offset
        return AlternateStartCodon(
            variant=variant,
            transcript=transcript,
            ref_codon=str(transcript.sequence)[cds_start:cds_start + 3],
            alt_codon=mutant_codons[:3])

    if mutant_codons_contain_stop:
        stop_effect = _classify_stop_containing_in_frame(
            variant=variant,
            transcript=transcript,
            aa_mutation_start_offset=aa_mutation_start_offset,
            aa_ref=aa_ref,
            aa_alt=aa_alt,
            shared_prefix=shared_prefix,
            shared_suffix=shared_suffix,
            reference_protein_length=reference_protein_length)
        if stop_effect is not None:
            return stop_effect

    return _classify_in_frame_residue_change(
        variant=variant,
        transcript=transcript,
        aa_mutation_start_offset=aa_mutation_start_offset,
        aa_ref=aa_ref,
        aa_alt=aa_alt,
        shared_prefix=shared_prefix,
        shared_suffix=shared_suffix,
        reference_protein_length=reference_protein_length,
        using_three_prime_utr=using_three_prime_utr)
