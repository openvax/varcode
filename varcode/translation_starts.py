"""Project ORFdata's competing starts onto DNA-predicted transcript products."""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from typing import NamedTuple

from orfdata import genetic_code
try:
    from orfdata.translation_initiation import (
        CoordinateMap,
        InitiationComparison,
        ScoreDelta,
        SiteScorer,
        TranscriptInput,
        compare_start_sites as compare_sequences,
    )
except ImportError:  # orfdata < 0.89
    from orfdata.models import (
        CoordinateMap,
        InitiationComparison,
        ScoreDelta,
        SiteScorer,
        TranscriptInput,
        compare_initiation as compare_sequences,
    )

from .effect_hypotheses import RealizedTranscriptProduct
from .effects.codon_tables import codon_table_for_transcript
from .effects.effect_classes import MutationEffect
from .genomic_layout import SequenceUnavailable
from .product_comparison import iter_transcript_outcomes, product_coordinate_map


def transcript_input(product: RealizedTranscriptProduct, *, baseline: bool) -> TranscriptInput:
    """Use the normal coding annotation as the anchor, even after a frameshift."""
    tx, sequence = product.transcript, product.cdna_sequence
    if tx is None or sequence is None:
        raise SequenceUnavailable("missing_transcript_sequence")
    if not sequence:
        raise SequenceUnavailable("empty_baseline_sequence" if baseline else "empty_mutant_sequence")
    if "U" in (getattr(tx, "protein_sequence", None) or ""):
        raise SequenceUnavailable("recoding_requires_explicit_model")
    try:
        table = codon_table_for_transcript(tx)
        genetic_code(table.ncbi_id)
    except ValueError as error:
        raise SequenceUnavailable("unsupported_genetic_code") from error

    evidence = product.evidence
    start = evidence.get("start_codon_offset") if baseline else None
    end = None
    if (start is not None and product.start_codon_present is not False
            and product.protein_sequence and evidence.get("protein_completeness") == "start_to_stop"):
        stop = start + 3 * len(product.protein_sequence)
        # An incomplete mitochondrial stop may need polyadenylation outside
        # the supplied sequence. Only pass boundaries present on this molecule.
        if sequence[stop:stop + 3].upper() in table.stop_codons:
            end = stop + 3
    return TranscriptInput(
        sequence, transcript_id=tx.id, gene_name=getattr(tx, "gene_name", None),
        cds_start=start, cds_end=end, translation_table=table.ncbi_id,
        five_prime_complete=evidence.get("five_prime_complete"),
        three_prime_complete=evidence.get("three_prime_complete"),
        junction_offsets=evidence.get("junction_offsets", ()),
        provenance="varcode.rna" if evidence.get("rna_observation") else "varcode.dna",
    )


def compare_translation_start_sites(
    baseline: RealizedTranscriptProduct, mutant: RealizedTranscriptProduct,
    *, extra_scorers: Sequence[SiteScorer] = (),
) -> InitiationComparison:
    """Compare competing starts on a pair of oriented transcript products.

    Parameters
    ----------
    baseline, mutant : RealizedTranscriptProduct
        Compatible normal and alternate products from one hypothesis.
        Use the patient's normal copy when known. The baseline supplies
        the coding annotation. The alternate supplies its entire cDNA,
        including the leader and sequence beyond a premature stop.
    extra_scorers : sequence of orfdata.translation_initiation.SiteScorer, optional
        Additional models for both products. For TITER, pass a reusable
        `(orfdata.translation_initiation.titer_site_scorer(),)`. ORFdata batches sites on
        each product and reports model conflicts in `leading_initiation`.

    Returns
    -------
    orfdata.translation_initiation.InitiationComparison
        ORFdata's paired sites, leading start, frame-preserving
        selection and predicted canonical output. Start and stop offsets
        are zero-based on each product. No protein is selected for the
        original effect. A predicted change in output is not a measurement.

    Raises
    ------
    ValueError
        Missing sequence, unsupported genetic code or recoding, inconsistent
        references, or an unknown or ambiguous baseline location. A known
        insertion or sequence absent from the baseline remains comparable.
    """
    before = transcript_input(baseline, baseline=True)
    after = transcript_input(mutant, baseline=False)
    if before.translation_table != after.translation_table:
        raise ValueError("Products must share a genetic code")
    # ORFdata permits several alternate copies of a reference base. In the
    # opposite direction it can represent only one offset or known absence.
    offsets: list[int | None] = []
    for matches in product_coordinate_map(baseline, mutant):
        if matches is None or len(matches) > 1:
            raise SequenceUnavailable("ambiguous_base_origin")
        offsets.append(matches[0] if matches else None)
    coordinates = CoordinateMap.from_alt_to_ref(before.length, offsets)
    return compare_sequences(before, after, coordinates, extra_scorers=extra_scorers)


class TranslationStartSite(NamedTuple):
    """One paired site or an explicit no-site result for one transcript path.

    Coordinates count from zero in spliced sequence. Genomic triplets list
    one-based contig positions and strands in transcript order. Each dot
    represents an inserted base. A missing field has value None.
    `score_deltas` contains ORFdata's paired values, units and reasons for
    missing scores. `model_conflicts` records disagreements about which
    site leads on this path. Both tuples are empty on unavailable paths.
    """

    path_index: int
    transcript_id: str | None
    partner_id: str | None
    effect: str
    phase: str
    status: str
    reason: str | None = None
    ref_start: int | None = None
    alt_start: int | None = None
    ref_codon: str | None = None
    alt_codon: str | None = None
    ref_stop: int | None = None
    alt_stop: int | None = None
    ref_aa_length: int | None = None
    alt_aa_length: int | None = None
    ref_start_bases: str | None = None
    alt_start_bases: str | None = None
    ref_stop_bases: str | None = None
    alt_stop_bases: str | None = None
    start_gained: bool | None = None
    start_lost: bool | None = None
    stop_changed: bool | None = None
    kozak_changed: bool | None = None
    coding_flank_changed: bool | None = None
    route_changed: bool | None = None
    noderer_delta: float | None = None
    preserves_frame: bool | None = None
    leading_start: int | None = None
    selection_status: str | None = None
    frame_start: int | None = None
    canonical_output: str | None = None
    access_uncertain: bool | None = None
    score_deltas: tuple[ScoreDelta, ...] = ()
    model_conflicts: tuple[str, ...] = ()

    def score_delta(self, model: str) -> ScoreDelta | None:
        """Look up one paired model score, including unscored sites.

        Parameters
        ----------
        model : str
            ORFdata model name, e.g. `noderer2014` or `titer_context`.

        Returns
        -------
        orfdata.translation_initiation.ScoreDelta or None
            None when the model has no record for this pair. A record
            with an unavailable delta retains any observed allele score.
        """
        return next((score for score in self.score_deltas if score.model == model), None)


def codon_origins(origins: tuple, offset: int | None) -> str | None:
    """Render the three bases separately so a codon can span a join."""
    if offset is None:
        return None
    return "|".join("." if base is None else "%s:%d:%s" % base for base in origins[offset:offset + 3])


def translation_start_sites(
    effect: MutationEffect, *, extra_scorers: Sequence[SiteScorer] = (),
) -> Iterator[TranslationStartSite]:
    """Stream changes to translation start sites for each predicted transcript path.

    Parameters
    ----------
    effect : MutationEffect
        One annotated effect, including any phase, splice or fusion alternatives.
    extra_scorers : sequence of orfdata.translation_initiation.SiteScorer, optional
        Additional models to reuse for all paths, as in `compare_translation_start_sites`.

    Yields
    ------
    TranslationStartSite
        One row per paired site. The zero-based path index follows
        `iter_transcript_outcomes`. An unavailable comparison gives one
        `unavailable` row with a reason. A resolved comparison with no
        candidates gives one `no_sites` row. Rows contain no transcript
        or protein strings. Fusion comparisons are relative to the host.

    Raises
    ------
    ValueError
        Invalid coordinate evidence or incompatible references.
    """
    for index, (outcome, path) in enumerate(iter_transcript_outcomes(effect)):
        node = outcome.effect if outcome else (path[-1].effect if path else effect)
        phase = outcome.hypothesis.phase if outcome else next((c.phase for c in path if c.phase), ())
        record = TranslationStartSite(
            status="unavailable",
            path_index=index, transcript_id=getattr(node, "transcript_id", None),
            partner_id=getattr(getattr(node, "partner_transcript", None), "id", None),
            effect=type(node).__name__,
            phase="|".join(f"{v.short_description}={state}" for v, state in phase))
        if outcome is None:
            yield record._replace(reason="missing_product_pair")
            continue
        try:
            changes = compare_translation_start_sites(outcome.baseline, outcome.mutant, extra_scorers=extra_scorers)
        except SequenceUnavailable as error:
            yield record._replace(reason=str(error))
            continue
        record = record._replace(
            leading_start=changes.leading_initiation.primary_offset,
            model_conflicts=changes.leading_initiation.model_conflicts,
            selection_status=changes.leading_initiation.status,
            frame_start=changes.frame_preserving.best_offset,
            canonical_output=changes.canonical_output.direction,
            access_uncertain=changes.leading_initiation.uncertain_access)
        if not changes.paired_candidates:
            yield record._replace(status="no_sites")
            continue
        ref = outcome.baseline.base_origins or ()
        alt = outcome.mutant.base_origins or ()
        for site in changes.paired_candidates:
            a, b = site.ref_candidate, site.alt_candidate
            ref_stop = a.stop_offset if a else None
            alt_stop = b.stop_offset if b else None
            score = site.noderer_delta
            yield record._replace(
                status=site.status,
                ref_start=site.ref_offset, alt_start=site.alt_offset,
                ref_codon=site.ref_codon, alt_codon=site.alt_codon,
                ref_stop=ref_stop, alt_stop=alt_stop,
                ref_aa_length=a.aa_length if a else None, alt_aa_length=b.aa_length if b else None,
                ref_start_bases=codon_origins(ref, site.ref_offset),
                alt_start_bases=codon_origins(alt, site.alt_offset),
                ref_stop_bases=codon_origins(ref, ref_stop),
                alt_stop_bases=codon_origins(alt, alt_stop),
                start_gained=site.start_gained, start_lost=site.start_lost, stop_changed=site.stop_changed,
                kozak_changed=site.kozak_changed, coding_flank_changed=site.coding_flank_changed,
                route_changed=site.route_changed, noderer_delta=score.delta if score else None,
                preserves_frame=site.preserves_reference_frame, score_deltas=site.score_deltas)
