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

"""Severity ranking and priority heuristics for selecting representative mutation effects."""

from .effect_classes import (
    MutationEffect,
    AlternateStartCodon,
    ComplexSubstitution,
    CrypticExonCandidate,
    Deletion,
    ExonLoss,
    ExonicSpliceSite,
    Failure,
    FivePrimeUTR,
    FrameShift,
    FrameShiftTruncation,
    GeneFusion,
    GermlineAlleleOverlap,
    CrypticAcceptor,
    CrypticDonor,
    ExonSkipping,
    HaplotypeEffect,
    IncompleteTranscript,
    Insertion,
    Intergenic,
    Intragenic,
    Intronic,
    IntronicSpliceSite,
    IntronRetention,
    Inversion,
    LargeDeletion,
    LargeDuplication,
    NoncodingTranscript,
    NormalSplicing,
    PrematureStop,
    Silent,
    SpliceAcceptor,
    SpliceDonor,
    StartLoss,
    StartGain,
    StopLoss,
    Substitution,
    ThreePrimeUTR,
    TranslocationToIntergenic,
    TranslocationToUnannotatedContig,
    Unresolved,
)
from ..common import apply_groupby
from .transcript_helpers import has_complete_coding_sequence

transcript_effect_priority_list = [
    Failure,
    IncompleteTranscript,
    Intergenic,
    GermlineAlleleOverlap,
    Intragenic,
    NoncodingTranscript,
    Intronic,
    Unresolved,
    # speculative intron-retention / cryptic-splice / cryptic-exon
    # candidates — surface above plain Intronic but below any
    # characterized coding effect, since they're placeholder outcomes
    # that downstream scoring (SpliceAI, RNA evidence) refines (#340).
    CrypticExonCandidate,
    # Splice-mechanism mechanisms (#382). NormalSplicing sits below
    # because it's the "no splice transformation" branch; the
    # transformative mechanisms (skipping / retention / cryptic
    # donor or acceptor) rank above plain Intronic but below
    # characterized coding effects since their protein math is
    # often unresolved without genomic flanking sequence.
    NormalSplicing,
    IntronRetention,
    CrypticDonor,
    CrypticAcceptor,
    ExonSkipping,
    ThreePrimeUTR,
    # mutations to the upstream 5' UTR may change the ORF (reading frame),
    # so give 5' UTR mutations higher prioriry
    FivePrimeUTR,
    StartGain,
    Silent,
    # intronic variants near the splice boundaries but which aren't
    # the two nucleotides closest to the exon
    IntronicSpliceSite,
    # exonic variants near a splice boundary
    ExonicSpliceSite,
    # mutation in the two nucleotides immediately following an exon/intron
    # boundary
    SpliceDonor,
    # mutation in the two nucleotides immediately preceding an intron/exon
    # boundary
    SpliceAcceptor,
    Substitution,
    Insertion,
    Deletion,
    ComplexSubstitution,
    # BND whose mate lands in intergenic space — disruptive but
    # without a characterized fusion partner; sort above
    # ComplexSubstitution and below stop-codon / frame-shifting
    # coding effects (#340).
    TranslocationToIntergenic,
    # A mate on a contig the annotation lacks could still fuse with an
    # unknown gene there, so rank it just above an intergenic mate (#709).
    TranslocationToUnannotatedContig,
    # mutation which changes the start codon from e.g. ATG > TTG that can
    # be interpreted as silent but also has some chance of causing an
    # alternative ORF
    AlternateStartCodon,
    # modification or deletion of stop codon
    StopLoss,
    # creation of a new stop codon within the coding sequence
    PrematureStop,
    # frame-shift which creates immediate stop codon, same as PrematureStop
    FrameShiftTruncation,
    # modification or deletion of a start codon
    StartLoss,
    # out-of-frame insertion or deletion
    FrameShift,
    # large tandem duplication of one or more exons — similar
    # disruption profile as FrameShift at protein level (#340).
    LargeDuplication,
    # inversion of one or more exons — strand flip always disrupts
    # the affected reading frame (#340).
    Inversion,
    # single-exon ExonLoss (from point variants or SV-like edits
    # within a single transcript); below LargeDeletion because the
    # multi-exon SV has broader impact.
    ExonLoss,
    # large structural deletion covering one or more whole exons —
    # ranks above point-level ExonLoss because it typically removes
    # more of the coding sequence.
    LargeDeletion,
    # novel fused protein — highest transcript-level impact, since
    # the product is a new chimera with no reference analog (#340).
    GeneFusion,
    # joint cis-variant effect on a single transcript (#269).
    # Sits at the top because the haplotype IS the biological
    # product; per-variant effects that motivated it coexist on the
    # collection and take their own priorities individually.
    HaplotypeEffect,
]

transcript_effect_priority_dict: dict[type[MutationEffect], int] = {
    transcript_effect_class: priority
    for (priority, transcript_effect_class)
    in enumerate(transcript_effect_priority_list)
}

# Splice-disruption strengths whose primary outcome is still normal splicing
# (see ``varcode.splice_graph._MECHANISM_ORDER``). Unconfirmed non-normal
# alternatives arising only from these weak/low-confidence signals remain
# preserved in ``.candidates`` and ``drop_silent_and_noncoding()`` but must not
# inflate ``effect_priority()`` above the primary consequence across transcripts.
SPECULATIVE_SPLICE_STRENGTHS: frozenset[str] = frozenset({
    "weak_exonic",
    "weak_intronic",
    "predicted_loss",
    "predicted_gain",
})


def is_speculative_splice_candidate(candidate) -> bool:
    """Return True when ``candidate`` relies solely on unconfirmed weak splice disruption.

    Parameters
    ----------
    candidate : EffectCandidate
        Candidate wrapper produced by transcript-model or splice annotation.

    Returns
    -------
    bool
        ``True`` if every enumerated outcome in ``candidate.outcomes`` uses at
        least one non-``normal`` splice choice whose strength is in
        :data:`SPECULATIVE_SPLICE_STRENGTHS` and lacks RNA support. Returns
        ``False`` for primary normal-splicing candidates, canonical dinucleotide
        losses (``"lost"``), high-confidence predicted splice disruptions
        (``"predicted_loss_high"``, ``"predicted_gain_high"``), RNA-supported
        alternatives, phase-only candidate sets, and non-transcript-model
        candidates without enumerated outcomes.
    """
    evidence = getattr(candidate, "evidence", None) or {}
    if evidence.get("rna_support"):
        return False
    outcomes = getattr(candidate, "outcomes", None) or ()
    if not outcomes:
        return False
    for outcome in outcomes:
        mutant = getattr(outcome, "mutant", None)
        if mutant is not None and (getattr(mutant, "evidence", None) or {}).get("rna_support"):
            return False
        hypothesis = getattr(outcome, "hypothesis", None)
        splice_plan = getattr(hypothesis, "splice_plan", None) if hypothesis is not None else None
        choices = getattr(splice_plan, "choices", ()) if splice_plan is not None else ()
        outcome_is_speculative = any(
            option.mechanism != "normal"
            and (getattr(option, "evidence", None) or {}).get("strength")
            in SPECULATIVE_SPLICE_STRENGTHS
            for _, option in choices
        )
        if not outcome_is_speculative:
            return False
    return True


def effect_priority(effect):
    """
    Returns the integer priority for a given transcript effect.

    Effects may opt out of class-based priority lookup by exposing a
    ``priority_class`` attribute — used by wrapper classes like
    :class:`varcode.splice_outcomes.SpliceOutcomeSet` to delegate to
    the wrapped effect's class.

    Shared transcript comparisons rank by their most severe non-speculative
    retained candidate (the primary consequence plus canonical/high-confidence
    splice disruptions, RNA-supported alternatives, and phase hypotheses).
    Unconfirmed weak splice-region hypotheses (``weak_exonic``,
    ``weak_intronic``, low-confidence ``predicted_loss`` / ``predicted_gain``)
    remain attached in ``.candidates`` and are preserved by
    :meth:`~varcode.EffectCollection.drop_silent_and_noncoding`, but do not
    inflate cross-transcript priority above a primary coding consequence.
    """
    # Inspect already-attached candidates in __dict__ so we never trigger lazy
    # SpliceOutcomeSet.candidates materialization during priority ranking.
    effect_dict = getattr(effect, "__dict__", None)
    if effect_dict is None:
        return classification_priority(effect)
    attached_candidates = (
        effect_dict.get("candidates")
        or effect_dict.get("_candidates")
        or ()
    )
    has_realized = bool(effect_dict.get("realized_candidates"))
    if not has_realized:
        if not attached_candidates:
            return classification_priority(effect)
        # Single self-referencing candidate (e.g. deterministic dna fast-path
        # effects) always terminates on effect itself.
        if (len(attached_candidates) == 1
                and getattr(attached_candidates[0], "effect", None) is effect):
            return classification_priority(effect)

    from ..effect_candidates import EffectCandidate
    from ..effect_traversal import iter_candidate_paths

    if has_realized or any(
        isinstance(c, EffectCandidate)
        and (c.source == "varcode.dna" or c.uncertainty or c.outcomes)
        for c in attached_candidates
    ):
        return max(
            (
                classification_priority(terminal)
                for terminal, path in iter_candidate_paths(effect)
                if terminal is not None
                and (
                    terminal is effect
                    or not any(
                        is_speculative_splice_candidate(step) for step in path
                    )
                )
            ),
            default=classification_priority(effect),
        )
    return classification_priority(effect)


def classification_priority(effect: MutationEffect) -> int:
    """Rank this classification alone, independent of attached alternatives.

    Use this for selecting among concrete candidate effects. In contrast,
    :func:`effect_priority` ranks transcript-model results by their most severe
    alternative. Legacy wrappers retain their declared ``priority_class``.
    Neither ranking is a probability or evidence of translation.
    """
    cls = getattr(effect, "priority_class", None) or effect.__class__
    return transcript_effect_priority_dict.get(cls, -1)


def apply_to_field_if_exists(effect, field_name, fn, default):
    """
    Apply function to specified field of effect if it is not None,
    otherwise return default.
    """
    value = getattr(effect, field_name, None)
    if value is None:
        return default
    else:
        return fn(value)


def apply_to_transcript_if_exists(effect, fn, default):
    """
    Apply function to transcript associated with effect,
    if it exists, otherwise return default.
    """
    return apply_to_field_if_exists(
        effect=effect,
        field_name="transcript",
        fn=fn,
        default=default)


def apply_to_gene_if_exists(effect, fn, default):
    return apply_to_field_if_exists(
        effect=effect,
        field_name="gene",
        fn=fn,
        default=default)


def number_exons_in_associated_transcript(effect):
    """
    Number of exons on transcript associated with effect,
    if there is one (otherwise return 0).
    """
    return apply_to_transcript_if_exists(
        effect=effect,
        fn=lambda t: len(t.exons) if getattr(t, "exons", None) is not None else 0,
        default=0)


def cds_length_of_associated_transcript(effect):
    """
    Length of coding sequence of transcript associated with effect,
    if there is one (otherwise return 0).
    """
    return apply_to_transcript_if_exists(
        effect=effect,
        fn=lambda t: (
            len(t.coding_sequence)
            if (has_complete_coding_sequence(t) and getattr(t, "coding_sequence", None))
            else 0),
        default=0)


def length_of_associated_transcript(effect):
    """
    Length of spliced mRNA sequence of transcript associated with effect,
    if there is one (otherwise return 0).
    """
    return apply_to_transcript_if_exists(
        effect=effect,
        fn=lambda t: len(t.sequence) if getattr(t, "sequence", None) is not None else 0,
        default=0)


def name_of_associated_transcript(effect):
    """
    Name of transcript associated with effect, or "" when there is no
    transcript or it has no name (#727).
    """
    return apply_to_transcript_if_exists(
        effect=effect,
        fn=lambda t: t.name or "",
        default="")


def gene_id_of_associated_transcript(effect):
    """
    Ensembl gene ID of transcript associated with effect, returns
    None if effect does not have transcript.
    """
    return apply_to_transcript_if_exists(
        effect=effect,
        fn=lambda t: t.gene_id,
        default=None)


def effect_has_complete_transcript(effect):
    """
    Parameters
    ----------
    effect : subclass of MutationEffect

    Returns True if effect has transcript and that transcript has complete CDS
    """
    return apply_to_transcript_if_exists(
        effect=effect,
        fn=has_complete_coding_sequence,
        default=False)


def effect_associated_with_protein_coding_gene(effect):
    """
    Parameters
    ----------
    effect : subclass of MutationEffect

    Returns True if effect is associated with a gene and that gene
    has a protein_coding biotype.
    """
    return apply_to_gene_if_exists(
        effect=effect,
        fn=lambda g: g.biotype == "protein_coding",
        default=False)


def effect_associated_with_protein_coding_transcript(effect):
    """
    Parameters
    ----------
    effect : subclass of MutationEffect

    Returns True if effect is associated with a transcript and that transcript
    has a protein_coding biotype.
    """
    return apply_to_transcript_if_exists(
        effect=effect,
        fn=lambda t: getattr(t, "biotype", None) == "protein_coding",
        default=False)


def transcript_tags(transcript) -> frozenset[str]:
    """Return normalized annotation tags exposed on ``transcript``, if any.

    Parameters
    ----------
    transcript : TranscriptLike
        Reference transcript or duck-typed transcript view.

    Returns
    -------
    frozenset of str
        Tag names such as ``"MANE_Select"``, ``"MANE_Plus_Clinical"``,
        ``"Ensembl_canonical"``, or ``"CCDS"``; empty when the transcript
        exposes no ``tags`` attribute.
    """
    raw_tags = getattr(transcript, "tags", None)
    if not raw_tags:
        return frozenset()
    if isinstance(raw_tags, str):
        return frozenset({raw_tags})
    return frozenset(str(tag) for tag in raw_tags if tag)


def effect_associated_with_mane_select_transcript(effect) -> bool:
    """Return True if the associated transcript is marked MANE Select."""
    return apply_to_transcript_if_exists(
        effect=effect,
        fn=lambda t: (
            bool(getattr(t, "is_mane_select", False))
            or "MANE_Select" in transcript_tags(t)
        ),
        default=False,
    )


def effect_associated_with_mane_plus_clinical_transcript(effect) -> bool:
    """Return True if the associated transcript is marked MANE Plus Clinical."""
    return apply_to_transcript_if_exists(
        effect=effect,
        fn=lambda t: (
            bool(getattr(t, "is_mane_plus_clinical", False))
            or "MANE_Plus_Clinical" in transcript_tags(t)
        ),
        default=False,
    )


def effect_associated_with_ensembl_canonical_transcript(effect) -> bool:
    """Return True if the associated transcript is marked Ensembl canonical."""
    return apply_to_transcript_if_exists(
        effect=effect,
        fn=lambda t: (
            bool(getattr(t, "is_ensembl_canonical", False))
            or bool(getattr(t, "is_canonical", False))
            or "Ensembl_canonical" in transcript_tags(t)
        ),
        default=False,
    )


def effect_associated_with_ccds_transcript(effect) -> bool:
    """Return True if the associated transcript carries a CCDS annotation."""
    return apply_to_transcript_if_exists(
        effect=effect,
        fn=lambda t: (
            bool(getattr(t, "ccds_id", None))
            or "CCDS" in transcript_tags(t)
        ),
        default=False,
    )


def transcript_support_level_priority(effect) -> int:
    """Return a higher-is-better priority derived from GENCODE/Ensembl TSL.

    Parameters
    ----------
    effect : MutationEffect
        Effect whose associated transcript may expose ``support_level``.

    Returns
    -------
    int
        ``5`` for TSL 1 (highest evidence), down to ``1`` for TSL 5, and ``0``
        when ``support_level`` is ``None``, ``"NA"``, or absent.
    """
    def parse_tsl(transcript) -> int:
        raw = getattr(transcript, "support_level", None)
        if raw is None or isinstance(raw, bool):
            return 0
        if isinstance(raw, int):
            return (6 - raw) if 1 <= raw <= 5 else 0
        head = str(raw).strip().split()[0] if str(raw).strip() else ""
        if head.isdigit():
            tsl_value = int(head)
            return (6 - tsl_value) if 1 <= tsl_value <= 5 else 0
        return 0

    return apply_to_transcript_if_exists(
        effect=effect,
        fn=parse_tsl,
        default=0,
    )


def transcript_name_ends_with_01(effect):
    """
    Often the canonical transcript seems to be named something like
    "TP53-001" or "TP53-201", so as a last-ditch tie breaker we're
    using whether the name ends in "01".

    Parameters
    ----------
    effect : subclass of MutationEffect

    Returns bool
    """
    return name_of_associated_transcript(effect).endswith("01")


def parse_transcript_number(effect):
    """
    Try to parse the number at the end of a transcript name associated with
    an effect.

    e.g. TP53-001 returns the integer 1.

    Parameters
    ----------
    effect : subclass of MutationEffect

    Returns int
    """
    name = name_of_associated_transcript(effect)
    if "-" not in name:
        return 0
    parts = name.split("-")
    last_part = parts[-1]
    if last_part.isdigit():
        return int(last_part)
    else:
        return 0


def multi_gene_effect_sort_key(effect):
    """
    This function acts as a sort key for choosing the highest priority
    effect across multiple genes (so does not assume that effects might
    involve the same start/stop codons).

    Returns tuple with the following elements:
        1) Integer priority of the effect type.
        2) Does the associated gene have a "protein_coding" biotype?
            False if no gene is associated with effect.
        3) Does the associated transcript have a "protein_coding" biotype?
            False if no transcript is associated with effect.
        4) Is the associated transcript complete?
            False if no transcript is associated with effect.
        5) Canonical / transcript-support / length tie-breakers from
           :func:`tie_breaking_sort_key_for_single_gene_effects`:
           ``MANE_Select`` -> ``MANE_Plus_Clinical`` -> ``Ensembl_canonical`` ->
           ``CCDS`` -> ``TSL`` (1 best to 5, ``None`` last) -> CDS length ->
           total transcript length -> exon count -> name ends with ``"01"`` ->
           lowest numeric transcript suffix.
    """

    return (
        effect_priority(effect),
        effect_associated_with_protein_coding_gene(effect),
        effect_associated_with_protein_coding_transcript(effect),
        effect_has_complete_transcript(effect),
        *tie_breaking_sort_key_for_single_gene_effects(effect),
    )


def select_between_exonic_splice_site_and_alternate_effect(effect):
    """
    Select the higher-priority consequence of a bare ExonicSpliceSite.

    ExonicSpliceSite objects with enumerated splice candidates remain intact
    so their splice alternatives are preserved; their ``priority_class``
    already accounts for the coding consequence conditional on normal splicing.
    """
    if effect.__class__ is not ExonicSpliceSite:
        return effect
    if effect._has_splice_candidates():
        return effect
    if effect.alternate_effect is None:
        return effect
    splice_priority = effect_priority(effect)
    alternate_priority = effect_priority(effect.alternate_effect)
    if splice_priority > alternate_priority:
        return effect
    else:
        return effect.alternate_effect


def keep_max_priority_effects(effects):
    """
    Given a list of effects, only keep the ones with the maximum priority
    effect type.

    Parameters
    ----------
    effects : list of MutationEffect subclasses

    Returns list of same length or shorter
    """
    priority_values = tuple(map(effect_priority, effects))
    max_priority = max(priority_values)
    return [e for (e, p) in zip(effects, priority_values) if p == max_priority]


def keep_effects_on_protein_coding_transcripts(effects):
    """
    Given a list of effects, only keep the ones associated with genes
    of a protein coding biotype.

    Parameters
    ----------
    effects : list of MutationEffect subclasses

    Returns list of same length or shorter
    """
    return [
        e for e in effects if effect_associated_with_protein_coding_transcript(e)
    ]


def keep_effects_on_protein_coding_genes(effects):
    """
    Given a list of effects, only keep the ones associated with genes
    of a protein coding biotype.

    Parameters
    ----------
    effects : list of MutationEffect subclasses

    Returns list of same length or shorter
    """
    return [e for e in effects if effect_associated_with_protein_coding_gene(e)]


def keep_effects_on_complete_transcripts(effects):
    """
    Given a list of effects, only keep the ones associated with complete
    transcripts (which have annotated start and stop codons).

    Parameters
    ----------
    effects : list of MutationEffect subclasses

    Returns list of same length or shorter
    """
    return [e for e in effects if effect_has_complete_transcript(e)]


def filter_pipeline(effects, filters):
    """
    Apply each filter to the effect list sequentially. If any filter
    returns zero values then ignore it. As soon as only one effect is left,
    return it.

    Parameters
    ----------
    effects : list of MutationEffect subclass instances

    filters : list of functions
        Each function takes a list of effects and returns a list of effects

    Returns list of effects
    """
    for filter_fn in filters:
        if len(effects) == 1:
            return effects
        filtered_effects = filter_fn(effects)
        if len(filtered_effects) == 0:
            return effects
        effects = filtered_effects
    return effects


def tie_breaking_sort_key_for_single_gene_effects(effect):
    """
    Canonical and support-aware tie-breaking sort key for effects that have
    already been filtered by consequence priority, protein-coding biotype,
    and CDS completeness.

    Returns a tuple ordered highest-to-lowest priority:
        1) ``MANE_Select`` transcript tag/flag
        2) ``MANE_Plus_Clinical`` transcript tag/flag
        3) ``Ensembl_canonical`` transcript tag/flag
        4) ``CCDS`` annotation (``ccds_id`` or ``"CCDS"`` tag)
        5) Transcript support level (TSL 1 best down to 5; ``None``/NA last)
        6) Coding sequence (CDS) length
        7) Total spliced transcript length
        8) Number of exons
        9) Transcript name ending with ``"01"``
        10) Lowest number in transcript name (e.g. ``TP53-202`` over ``TP53-203``)

    Returns
    -------
    tuple
        Lexicographic sort key (higher is preferred).
    """

    return (
        effect_associated_with_mane_select_transcript(effect),
        effect_associated_with_mane_plus_clinical_transcript(effect),
        effect_associated_with_ensembl_canonical_transcript(effect),
        effect_associated_with_ccds_transcript(effect),
        transcript_support_level_priority(effect),
        cds_length_of_associated_transcript(effect),
        length_of_associated_transcript(effect),
        number_exons_in_associated_transcript(effect),
        transcript_name_ends_with_01(effect),
        -parse_transcript_number(effect),
    )


def top_priority_effect_for_single_gene(effects):
    """
    Select the representative effect among effects from the same gene.

    Filters sequentially by maximum effect priority, protein-coding gene,
    protein-coding transcript, and complete CDS, then ranks remaining
    candidates via :func:`tie_breaking_sort_key_for_single_gene_effects`
    (``MANE_Select`` -> ``MANE_Plus_Clinical`` -> ``Ensembl_canonical`` ->
    ``CCDS`` -> ``TSL`` -> CDS length -> transcript length -> exon count ->
    transcript name).

    Parameters
    ----------
    effects : list of MutationEffect subclass instances

    Returns
    -------
    MutationEffect
        Single highest-priority effect for the gene.
    """

    # first filter effects to keep those on
    # 1) maximum priority effects
    # 2) protein coding genes
    # 3) protein coding transcripts
    # 4) complete transcripts
    #
    # If any of these filters drop all the effects then we keep the prior set
    # and rank them by transcript quality and length tie-breakers.
    effects = filter_pipeline(
        effects=effects,
        filters=[
            keep_max_priority_effects,
            keep_effects_on_protein_coding_genes,
            keep_effects_on_protein_coding_transcripts,
            keep_effects_on_complete_transcripts,
        ],
    )

    if len(effects) == 1:
        return effects[0]

    return max(
        effects,
        key=tie_breaking_sort_key_for_single_gene_effects,
    )


def top_priority_effect(effects):
    """
    Given a collection of variant transcript effects,
    return the top priority object, retaining complete splice outcome sets.
    Raw ExonicSpliceSite effects select their higher-priority consequence.
    In cases where multiple transcripts give rise to multiple
    effects, use a variety of filtering and sorting heuristics to pick
    the canonical transcript.
    """
    if len(effects) == 0:
        raise ValueError("List of effects cannot be empty")

    effects = map(
        select_between_exonic_splice_site_and_alternate_effect,
        effects)

    effects_grouped_by_gene = apply_groupby(
        effects, fn=gene_id_of_associated_transcript, skip_none=False)

    if None in effects_grouped_by_gene:
        effects_without_genes = effects_grouped_by_gene.pop(None)
    else:
        effects_without_genes = []

    # if we had any effects associated with genes then choose one of those
    if len(effects_grouped_by_gene) > 0:
        effects_with_genes = [
            top_priority_effect_for_single_gene(gene_effects)
            for gene_effects in effects_grouped_by_gene.values()
        ]
        return max(effects_with_genes, key=multi_gene_effect_sort_key)
    else:
        # if all effects were without genes then choose the best among those
        assert len(effects_without_genes) > 0
        return max(effects_without_genes, key=multi_gene_effect_sort_key)
