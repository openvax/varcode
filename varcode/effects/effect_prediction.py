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

"""Transcript-level variant effect prediction entrypoints and intronic/exonic dispatch."""

import logging
from datetime import datetime, timezone

from ..nucleotides import reverse_complement
from pyensembl import Transcript

from ..common import groupby_field
from ..errors import ReferenceMismatchError

from .transcript_helpers import (
    has_complete_coding_sequence, interval_offset_on_transcript, three_prime_utr_offset)
from .effect_helpers import changes_exonic_splice_site
from .effect_collection import EffectCollection
from .effect_prediction_coding import predict_variant_coding_effect_on_transcript
from .effect_classes import (
    MutationEffect,
    Failure,
    Unresolved,
    Intergenic,
    Intragenic,
    NoncodingTranscript,
    IncompleteTranscript,
    FivePrimeUTR,
    ThreePrimeUTR,
    Intronic,
    SpliceSite,
    IntronicSpliceSite,
    SpliceAcceptor,
    SpliceDonor,
    StartLoss,
    ExonLoss,
    ExonicSpliceSite,
)


logger = logging.getLogger(__name__)


def validate_transcript_filter(transcript_filter):
    """Validate that ``transcript_filter`` is callable or ``None``.

    Parameters
    ----------
    transcript_filter : callable or None
        Optional transcript selection predicate.

    Raises
    ------
    TypeError
        If ``transcript_filter`` is neither ``None`` nor callable.
    """
    if transcript_filter is not None and not callable(transcript_filter):
        raise TypeError("transcript_filter must be callable or None")


def _annotate_transcript(
        annotator, variant, transcript, germline=None, phase_resolver=None):
    """Apply the return-value contract without hiding errors or falling back."""
    if germline:
        annotate = getattr(annotator, "annotate_with_context", None)
        result = NotImplemented if annotate is None else annotate(
            variant, transcript, germline_ctx=germline,
            phase_resolver=phase_resolver)
    else:
        result = annotator.annotate_on_transcript(variant, transcript)
    if result is NotImplemented:
        name = getattr(annotator, "name", type(annotator).__name__)
        return Unresolved(
            variant, transcript, mechanism="unsupported_annotation",
            reason="Annotator %r does not implement this input%s" % (
                name, " with germline context" if germline else ""))
    if not isinstance(result, MutationEffect):
        raise TypeError(
            "Annotators must return a MutationEffect or NotImplemented, got %r"
            % (result,))
    return result


def predict_variant_effects(
        variant,
        raise_on_error=False,
        annotator=None,
        germline=None,
        phase_resolver=None,
        transcript_filter=None):
    """Determine the effects of a variant on any transcripts it overlaps.
    Returns an EffectCollection object.

    The default returns classified baseline/mutant comparisons with their
    alternatives in ``candidates``. Legacy splice-signal effects returned by
    explicitly selected annotators retain their SpliceOutcomeSet wrapper.

    Parameters
    ----------
    variant : Variant

    raise_on_error : bool
        Raise an exception if we encounter an error while trying to
        determine the effect of this variant on a transcript, or simply
        log the error and continue. If the initial gene/transcript lookup
        fails, return a transcript-free Failure with annotator provenance.

    annotator : str, EffectAnnotator, or None
        Which registered :class:`EffectAnnotator` to use per-transcript.
        ``None`` (default) picks up whatever is currently set via
        :func:`set_default_annotator` / :func:`use_annotator` — today
        that's ``"dna"``. A string is looked up in the registry;
        an instance is used directly. See openvax/varcode#271.

    germline : GermlineContext or None
        Optional supplied patient alleles. The default considers the full
        transcript span and retains phase/splice alternatives in its candidate
        comparisons. Omission uses the annotation reference. Identical inherited
        alleles are reported without inferring LOH.

    phase_resolver : PhaseResolver or None
        Optional phase-evidence source. Consumed two ways: by
        germline-aware annotation to resolve cis/trans for
        somatic-vs-germline pairs (collapses possibility sets when
        phase is known), and by the post-annotation walk to attach
        contig-derived ``mutant_transcript`` to per-variant effects.
        See openvax/varcode#269.

    transcript_filter : callable or None
        Optional predicate accepting the original reference transcript.
        Annotate only transcripts for which it returns a truthy value.
        Selection runs before annotation and does not change coding-biotype
        or completeness rules. Rejected overlaps do not become intragenic
        or intergenic effects. Predicate errors follow ``raise_on_error``.
    """
    validate_transcript_filter(transcript_filter)
    # Lazy import — varcode.annotators depends on varcode.effects at
    # load time, so we defer to break the cycle.
    from ..annotators.registry import resolve_annotator
    annotator_instance = resolve_annotator(annotator)
    annotator_name = getattr(annotator_instance, "name", None)
    annotator_version = getattr(annotator_instance, "version", None)
    # Note: variants outside all genes are classified as Intergenic rather
    # than Upstream/Downstream of nearby genes.
    try:
        gene_ids = variant.gene_ids
        if not gene_ids:
            transcripts = ()
        elif getattr(variant, "_transcripts", None) is not None:
            transcripts = variant.transcripts
        else:
            from ..circular_origin import transcripts_for_gene_ids_at_locus
            from ..variant import Variant

            if (isinstance(variant, Variant)
                    and type(variant).transcripts is Variant.transcripts):
                transcripts = transcripts_for_gene_ids_at_locus(
                    variant.genome, variant.contig, variant.start, variant.end,
                    gene_ids)
            else:
                transcripts = variant.transcripts
    except Exception as error:
        if raise_on_error:
            raise
        else:
            logger.warning("Encountered error looking up %s: %s", variant, error)
            return EffectCollection(
                [Failure(variant, error=str(error))],
                annotator=annotator_name,
                annotator_version=annotator_version,
                annotated_at=datetime.now(timezone.utc).isoformat(timespec="seconds"),
            )

    if len(gene_ids) == 0:
        effects = [Intergenic(variant)]
    else:
        # list of all MutationEffects for all genes & transcripts
        effects = []

        # group transcripts by their gene ID
        transcripts_grouped_by_gene = \
            groupby_field(transcripts, 'gene_id')

        # want effects in the list grouped by the gene they come from
        for gene_id in sorted(gene_ids):
            if gene_id not in transcripts_grouped_by_gene:
                # intragenic variant overlaps a gene but not any transcripts
                gene = variant.genome.gene_by_id(gene_id)
                effects.append(Intragenic(variant, gene))
            else:
                # gene ID  has transcripts overlapped by this variant
                for transcript in transcripts_grouped_by_gene[gene_id]:
                    try:
                        if transcript_filter is not None and not transcript_filter(transcript):
                            continue
                        effect = _annotate_transcript(
                            annotator_instance, variant, transcript, germline=germline,
                            phase_resolver=phase_resolver)
                    except Exception as error:
                        if raise_on_error:
                            raise
                        logger.warning(
                            "Encountered error annotating %s for %s: %s",
                            variant, transcript, error)
                        effect = Failure(variant, transcript, error=str(error))
                    effects.append(effect)
    # Preserve the wrapper contract for legacy splice-signal effects before
    # constructing and sorting the EffectCollection once.
    if any(isinstance(effect, SpliceSite) for effect in effects):
        from ..splice_outcomes import enumerate_splice_outcomes
        effects = [enumerate_splice_outcomes(effect) for effect in effects]
    annotated_at = datetime.now(timezone.utc).isoformat(timespec="seconds")
    return EffectCollection(
        effects,
        annotator=annotator_name,
        annotator_version=annotator_version,
        annotated_at=annotated_at,
    )


def predict_variant_effect_on_transcript_or_failure(variant, transcript):
    """
    Try predicting the effect of a variant on a particular transcript but
    suppress raised exceptions by converting them into `Failure` effect
    values.
    """
    try:
        return predict_variant_effect_on_transcript(
            variant=variant,
            transcript=transcript)
    except (AssertionError, ValueError) as error:
        logger.warning(
            "Encountered error annotating %s for %s: %s",
            variant,
            transcript,
            error)
        return Failure(variant, transcript, error=str(error))


def predict_variant_effect_on_transcript(
        variant, transcript, annotator=None, germline=None, phase_resolver=None):
        """Return the transcript effect (such as FrameShift) that results from
        applying this genomic variant to a particular transcript.

        Uses the same selected annotator and candidate contract as effects().
        Explicit legacy annotators keep their splice-signal wrappers.

        Parameters
        ----------
        transcript :  Transcript
            Transcript we're going to apply mutation to.
        annotator : str, EffectAnnotator, or None
            Registered name or instance; None uses the current default.
        germline : GermlineContext or None
            Optional patient context, passed to annotate_with_context.
        phase_resolver : PhaseResolver or None
            Optional evidence for germline phase.
        """
        from ..annotators.registry import resolve_annotator
        from ..splice_outcomes import enumerate_splice_outcomes
        raw_effect = _annotate_transcript(
            resolve_annotator(annotator), variant, transcript,
            germline=germline, phase_resolver=phase_resolver)
        return enumerate_splice_outcomes(raw_effect)


def predict_variant_effect_on_transcript_raw(variant, transcript):
        """Return the unwrapped per-transcript consequence for ``variant``.

        Parameters
        ----------
        variant : Variant
            Point variant or indel.
        transcript : pyensembl.Transcript
            Target reference transcript.

        Returns
        -------
        MutationEffect
            Raw consequence (e.g. ``ExonicSpliceSite`` or ``SpliceDonor`` prior
            to ``SpliceOutcomeSet`` wrapping).
        """

        if transcript.__class__ is not Transcript:
            raise TypeError(
                "Expected %s : %s to have type Transcript" % (
                    transcript, type(transcript)))

        # check for non-coding transcripts first, since
        # every non-coding transcript is "incomplete".
        if not transcript.is_protein_coding:
            return NoncodingTranscript(variant, transcript)

        if not has_complete_coding_sequence(transcript):
            return IncompleteTranscript(variant, transcript)

        # since we're using inclusive base-1 coordinates,
        # checking for overlap requires special logic for insertions
        is_insertion = variant.is_insertion

        # determine if any exons are deleted, and if not,
        # what is the closest exon and how far is this variant
        # from that exon (overlapping the exon = 0 distance)
        completely_lost_exons = []

        # list of which (exon #, Exon) pairs this mutation overlaps
        overlapping_exon_numbers_and_exons = []

        distance_to_nearest_exon = float("inf")

        start_in_exon = False
        end_in_exon = False

        nearest_exon = None

        variant_start = variant.trimmed_base1_start
        variant_end = variant.trimmed_base1_end

        for i, exon in enumerate(transcript.exons):
            if variant_start <= exon.start and variant_end >= exon.end:
                completely_lost_exons.append(exon)

            if is_insertion and exon.strand == "+" and variant_end == exon.end:
                # insertions after an exon don't overlap the exon
                distance = 1
            elif is_insertion and exon.strand == "-" and variant_start == exon.start:
                distance = 1
            else:
                distance = exon.distance_to_interval(variant_start, variant_end)

            if distance == 0:
                overlapping_exon_numbers_and_exons.append((i + 1, exon))
                # start is contained in current exon
                if exon.start <= variant_start <= exon.end:
                    start_in_exon = True
                # end is contained in current exon
                if exon.end >= variant_end >= exon.start:
                    end_in_exon = True
            elif distance < distance_to_nearest_exon:
                    distance_to_nearest_exon = distance
                    nearest_exon = exon

        if len(overlapping_exon_numbers_and_exons) == 0:
            intronic_effect_class = choose_intronic_effect_class(
                variant=variant,
                nearest_exon=nearest_exon,
                distance_to_exon=distance_to_nearest_exon)
            return intronic_effect_class(
                variant=variant,
                transcript=transcript,
                nearest_exon=nearest_exon,
                distance_to_exon=distance_to_nearest_exon)
        elif len(completely_lost_exons) > 0 or (
                len(overlapping_exon_numbers_and_exons) > 1):
            # if spanning multiple exons, or completely deleted an exon
            # then consider that an ExonLoss mutation
            exons = [exon for (_, exon) in overlapping_exon_numbers_and_exons]
            return ExonLoss(variant, transcript, exons)

        assert len(overlapping_exon_numbers_and_exons) == 1

        exon_number, exon = overlapping_exon_numbers_and_exons[0]

        exonic_effect_annotation = exonic_transcript_effect(
            variant, exon, exon_number, transcript)

        # simple case: both start and end are in the same
        if start_in_exon and end_in_exon:
            return exonic_effect_annotation
        elif isinstance(exonic_effect_annotation, ExonicSpliceSite):
            # if mutation bleeds over into intro but even just
            # the exonic portion got annotated as an exonic splice site
            # then return it
            return exonic_effect_annotation

        return ExonicSpliceSite(
            variant=variant,
            transcript=transcript,
            exon=exon,
            alternate_effect=exonic_effect_annotation)


def _canonical_splice_base(strand, before_exon, distance_to_exon):
    """Return the expected reference base (on the + strand) at a canonical
    splice site position, or None if no canonical expectation.

    Canonical splice signals in the pre-mRNA:
        5' donor:   ...exon | GU...   (GT on DNA)
        3' acceptor: ...AG | exon...

    On the + strand these appear as GT/AG directly. On the - strand, the
    complement is used (GT → AC, AG → CT) and the positions are mirrored
    relative to the exon boundary.

    Parameters
    ----------
    strand : str
        '+' or '-'
    before_exon : bool
        True if the variant is upstream of the exon in transcript order
        (acceptor side), False if downstream (donor side).
    distance_to_exon : int
        1 or 2 (positions within the canonical splice dinucleotide).
    """
    if distance_to_exon not in (1, 2):
        return None
    if strand == "+":
        if before_exon:
            # Acceptor AG: -2=A, -1=G (genomic + strand)
            return "A" if distance_to_exon == 2 else "G"
        else:
            # Donor GT: +1=G, +2=T (genomic + strand)
            return "G" if distance_to_exon == 1 else "T"
    else:
        if before_exon:
            # Reverse-strand acceptor: AG on the - strand pre-mRNA
            # appears as CT on the + strand. Positions are at exon.end+1
            # and exon.end+2 (higher genomic coordinates).
            # +1 = complement(G) = C, +2 = complement(A) = T
            return "C" if distance_to_exon == 1 else "T"
        else:
            # Reverse-strand donor: GT on the - strand pre-mRNA
            # appears as AC on the + strand. Positions are at exon.start-1
            # and exon.start-2 (lower genomic coordinates).
            # -1 = complement(G) = C, -2 = complement(T) = A
            return "C" if distance_to_exon == 1 else "A"


def choose_intronic_effect_class(
        variant,
        nearest_exon,
        distance_to_exon):
    """
    Infer effect of variant which does not overlap any exon of
    the given transcript.
    """
    assert distance_to_exon > 0, \
        "Expected intronic effect to have distance_to_exon > 0, got %d" % (
            distance_to_exon,)

    if nearest_exon.strand == "+":
        # if exon on positive strand
        start_before = variant.trimmed_base1_start < nearest_exon.start
        start_same = variant.trimmed_base1_start == nearest_exon.start
        before_exon = start_before or (variant.is_insertion and start_same)
    else:
        # if exon on negative strand
        end_after = variant.trimmed_base1_end > nearest_exon.end
        end_same = variant.trimmed_base1_end == nearest_exon.end
        before_exon = end_after or (variant.is_insertion and end_same)

    # distance cutoffs based on consensus splice sequences from
    # http://www.ncbi.nlm.nih.gov/pmc/articles/PMC2947103/
    # 5' splice site: MAG|GURAGU consensus
    #   M is A or C; R is purine; | is the exon-intron boundary
    # 3' splice site: YAG|R
    if distance_to_exon <= 2:
        # For SNVs at the canonical splice dinucleotide positions,
        # check whether the reference base matches the expected canonical
        # signal. If the reference is non-canonical, the splice site was
        # already unusual, so downgrade to IntronicSpliceSite.
        canonical = _canonical_splice_base(
            nearest_exon.strand, before_exon, distance_to_exon)
        ref = variant.trimmed_ref
        if canonical and len(ref) == 1 and ref != canonical:
            # Reference doesn't match canonical splice signal at this
            # position — this is a non-canonical splice site.
            return IntronicSpliceSite

        if before_exon:
            # 2 last nucleotides of intron before exon are the splice
            # acceptor site, typically "AG"
            return SpliceAcceptor
        else:
            # 2 first nucleotides of intron after exon are the splice donor
            # site, typically "GT"
            return SpliceDonor
    elif not before_exon and distance_to_exon <= 6:
        # variants in nucleotides 3-6 at start of intron aren't as certain
        # to cause problems as nucleotides 1-2 but still implicated in
        # alternative splicing
        return IntronicSpliceSite
    elif before_exon and distance_to_exon <= 3:
        # nucleotide -3 before exon is part of the 3' splicing
        # motif but allows for more degeneracy than the -2, -1 nucleotides
        return IntronicSpliceSite
    else:
        # intronic mutation unrelated to splicing
        return Intronic


def exonic_transcript_effect(variant, exon, exon_number, transcript):
    """Effect of this variant on a Transcript, assuming we already know
    that this variant overlaps some exon of the transcript.

    Parameters
    ----------
    variant : Variant

    exon : pyensembl.Exon
        Exon which this variant overlaps

    exon_number : int
        Index (starting from 1) of the given exon in the transcript's
        sequence of exons.

    transcript : pyensembl.Transcript
    """

    genome_ref = variant.trimmed_ref
    genome_alt = variant.trimmed_alt
    variant_start = variant.trimmed_base1_start
    variant_end = variant.trimmed_base1_end

    # clip mutation to only affect the current exon
    if variant_start < exon.start:
        # if mutation starts before current exon then only look
        # at nucleotides which overlap the exon
        logger.info('Mutation in variant %s starts before exon %s', variant, exon)
        assert len(genome_ref) > 0, "Unexpected insertion into intron"
        n_skip_start = exon.start - variant_start
        genome_ref = genome_ref[n_skip_start:]
        genome_alt = genome_alt[n_skip_start:]
        genome_start = exon.start
    else:
        genome_start = variant_start

    if variant_end > exon.end:
        # if mutation goes past exon end then only look at nucleotides
        # which overlap the exon
        logger.info('Mutation in variant %s ends after exon %s', variant, exon)
        n_skip_end = variant_end - exon.end
        genome_ref = genome_ref[:-n_skip_end]
        genome_alt = genome_alt[:len(genome_ref)]
        genome_end = exon.end
    else:
        genome_end = variant_end

    transcript_offset = interval_offset_on_transcript(
        genome_start, genome_end, transcript)

    if transcript.on_backward_strand:
        cdna_ref = reverse_complement(genome_ref)
        cdna_alt = reverse_complement(genome_alt)
    else:
        cdna_ref = genome_ref
        cdna_alt = genome_alt

    n_ref = len(cdna_ref)

    expected_ref = str(
        transcript.sequence[transcript_offset:transcript_offset + n_ref])

    if cdna_ref != expected_ref:
        raise ReferenceMismatchError(
            variant=variant,
            transcript=transcript,
            expected_ref=expected_ref,
            observed_ref=cdna_ref,
            transcript_offset=transcript_offset,
            genome_start=genome_start,
            genome_end=genome_end,
        )

    utr5_length = min(transcript.start_codon_spliced_offsets)

    # A reverse-strand insertion goes before its anchor base. An anchor
    # on the first CDS base therefore still places the insertion in the UTR.
    if (utr5_length > transcript_offset
            or (n_ref == 0 and transcript.on_backward_strand
                and utr5_length == transcript_offset)):
        # does the variant end after the 5' UTR, within the coding region?
        if utr5_length < transcript_offset + n_ref:
            # Note: variants spanning the 5' UTR into the coding start are
            # conservatively classified as StartLoss without modeling Kozak
            # context or alternative initiation sites.
            return StartLoss(variant, transcript)
        else:
            # if variant contained within 5' UTR
            return FivePrimeUTR(variant, transcript)

    utr3_offset = three_prime_utr_offset(transcript)

    if transcript_offset >= utr3_offset:
        return ThreePrimeUTR(variant, transcript)

    exon_start_offset = interval_offset_on_transcript(
        exon.start, exon.end, transcript)
    exon_end_offset = exon_start_offset + len(exon) - 1

    # Further below we're going to try to predict exonic splice site
    # modifications, which will take this effect_annotation as their
    # alternative hypothesis for what happens if splicing doesn't change.
    # If the mutation doesn't affect an exonic splice site, then
    # we'll just return this effect.
    coding_effect_annotation = predict_variant_coding_effect_on_transcript(
        variant=variant,
        transcript=transcript,
        trimmed_cdna_ref=cdna_ref,
        trimmed_cdna_alt=cdna_alt,
        transcript_offset=transcript_offset)

    if changes_exonic_splice_site(
            transcript=transcript,
            transcript_ref=cdna_ref,
            transcript_alt=cdna_alt,
            transcript_offset=transcript_offset,
            exon_start_offset=exon_start_offset,
            exon_end_offset=exon_end_offset,
            exon_number=exon_number):
        return ExonicSpliceSite(
            variant=variant,
            transcript=transcript,
            exon=exon,
            alternate_effect=coding_effect_annotation)
    return coding_effect_annotation
