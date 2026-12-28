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

"""Transcript-level variant effect prediction entrypoints."""

import logging
from datetime import datetime, timezone

from ..common import groupby_field
from .effect_classes import (
    Failure,
    Intergenic,
    Intragenic,
    MutationEffect,
    Unresolved,
)
from .effect_collection import EffectCollection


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

    Returns an :class:`EffectCollection` of flat :class:`MutationEffect`
    predictions with retained alternatives in ``.candidates``.

    Parameters
    ----------
    variant : Variant
        Variant to annotate.
    raise_on_error : bool, default False
        Raise exceptions encountered during annotation instead of converting
        them into :class:`Failure` entries.
    annotator : str, EffectAnnotator, or None
        Registered annotator name or instance; ``None`` uses the current
        default (``"dna"``).
    germline : GermlineContext or None
        Optional patient germline context.
    phase_resolver : PhaseResolver or None
        Optional phase-evidence source.
    transcript_filter : callable or None
        Optional predicate accepting each overlapping reference transcript.

    Returns
    -------
    EffectCollection
    """
    validate_transcript_filter(transcript_filter)
    from ..annotators.registry import resolve_annotator
    annotator_instance = resolve_annotator(annotator)
    annotator_name = getattr(annotator_instance, "name", None)
    annotator_version = getattr(annotator_instance, "version", None)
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
        from ..circular_origin import transcript_locus_sort_key

        effects = []
        transcripts_grouped_by_gene = groupby_field(transcripts, "gene_id")
        for gene_id in sorted(gene_ids):
            if gene_id not in transcripts_grouped_by_gene:
                gene = variant.genome.gene_by_id(gene_id)
                effects.append(Intragenic(variant, gene))
            else:
                ordered_transcripts = sorted(
                    transcripts_grouped_by_gene[gene_id],
                    key=transcript_locus_sort_key,
                )
                for transcript in ordered_transcripts:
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
    annotated_at = datetime.now(timezone.utc).isoformat(timespec="seconds")
    return EffectCollection(
        effects,
        annotator=annotator_name,
        annotator_version=annotator_version,
        annotated_at=annotated_at,
    )


def predict_variant_effect_on_transcript_or_failure(variant, transcript):
    """Predict the effect of ``variant`` on ``transcript``, converting ValueError/AssertionError into ``Failure``."""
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
    """Return the transcript effect of applying ``variant`` to ``transcript``.

    Parameters
    ----------
    variant : Variant
        Variant to annotate.
    transcript : Transcript
        Target reference transcript.
    annotator : str, EffectAnnotator, or None
        Registered name or instance; ``None`` uses the current default (``"dna"``).
    germline : GermlineContext or None
        Optional patient germline context.
    phase_resolver : PhaseResolver or None
        Optional phase-evidence source.

    Returns
    -------
    MutationEffect
    """
    from ..annotators.registry import resolve_annotator
    return _annotate_transcript(
        resolve_annotator(annotator), variant, transcript,
        germline=germline, phase_resolver=phase_resolver)
