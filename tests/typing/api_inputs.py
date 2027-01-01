"""Static consumer checks; checked by ty, never executed as tests."""

from collections import OrderedDict
from collections.abc import Mapping, Sequence
from pathlib import Path
from types import NotImplementedType
from typing import Any, assert_type

from orfdata import InitiationEfficiency, ORFRecord, TranscriptORF
from orfdata.translation_initiation import InitiationComparison, ScoreDelta, titer_site_scorer
from pyensembl import Exon, Transcript

from varcode import (
    AssembledAllele, ExonBoundary, ExonContext,
    Candidate, CandidatePath, classification_priority, get_effect_candidates,
    iter_candidate_effects, iter_candidate_paths, iter_transcript_outcomes,
    ClassifiedOutcome, product_coordinate_map, compare_translation_start_sites, translation_start_sites, TranslationStartSite,
    ContigResolution, ContigResolver, CrypticSplicePolicy,
    DNAEffectAnnotator, EffectAnnotator, EffectCandidate, EffectCollection, EffectReference,
    EffectSummary, EvidenceSummary, FeatureContext, InvariantSummary, OutcomeSummary,
    ProteinCompleteness, candidate_provenance, ProteinPreview, ReferenceAnchor,
    Genome, LiftoverBatch, LiftoverResult,
    GeneLike, Genotype, GermlineContext, InvalidContigError, MutationEffect, MutantTranscript,
    ORFAnnotation, ReferenceSegment, SpanningDeletionRecord, StructuralVariant,
    TranscriptLike,
    Unresolved, Variant, VariantCollection, VCFPhaseResolver, Zygosity,
    bind_orf_reference, combine_cis_snvs,
    allele_junctions, AlleleJunction, as_literal_variant,
    allele_key, local_edit, LocalEdit, compare_junction_sequences, compare_variant_sequences, SequenceComparison,
    compare_transcript_products, transcript_product, transcript_consequence, germline_transcript_products,
    RealizedTranscriptProduct,
    ProductComparison, ProductDifference, PeptideWindow,
    effect_collection_from_json,
    effect_collection_to_json, effect_from_json,
    effect_serialization_classes, effect_to_json,
    get_annotator, get_default_annotator, register_annotator, registered_annotators,
    resolve_annotator, set_default_annotator, use_annotator,
    load_maf, load_maf_dataframe, load_vcf, make_fusion_outcome,
    normalize_contig_name, resolve_contig_name, variants_to_vcf, vcf_alleles,
)
from varcode.effect_summary import summarize_effect
from varcode.effects import (
    effect_collection_from_serializable_repr,
    effect_from_serializable_repr,
)
from varcode.germline_phasing import PhasePartition, partition_local_phase_blocks
from varcode.nucleotides import normalize_nucleotide_string
from varcode.transcript_model import annotate_transcript_with_context
from varcode.vcf import read_vcf_into_dataframe


def check_candidate_traversal(effect: MutationEffect) -> None:
    assert_type(get_effect_candidates(effect), tuple[Candidate, ...])
    assert_type(effect.uncertainty_axes, tuple[str, ...])
    assert_type(effect.local_modifies_protein_sequence, bool | None)
    assert_type(effect.altered_protein_interval, tuple[int, int] | None)
    assert_type(effect.altered_protein_intervals, tuple[tuple[int, int], ...])
    if effect.mutant_transcript is not None:
        assert_type(effect.mutant_transcript.protein_completeness, ProteinCompleteness)
    for candidate in get_effect_candidates(effect):
        assert_type(candidate.has_enumerated_outcomes, bool)
        assert_type(candidate_provenance(candidate), dict[str, Any])
    assert_type(effect_serialization_classes(effect_graph_only=True), Mapping[tuple[str, str], type])
    summary = effect.summary()
    assert_type(summary, EffectSummary)
    assert_type(summarize_effect(effect, max_outcomes=2, equivalence="protein"), EffectSummary)
    assert_type(summary.format("compact"), str)
    assert_type(effect.format_summary("oneline"), str)
    assert_type(effect._repr_html_(), str)
    assert_type(summary.feature_context, FeatureContext)
    assert_type(summary.reference, ReferenceAnchor | None)
    assert_type(summary.invariant, InvariantSummary | None)
    assert_type(summary.evidence, EvidenceSummary)
    assert_type(summary.outcomes, tuple[OutcomeSummary, ...])
    if summary.outcomes:
        assert_type(summary.outcomes[0].protein, ProteinPreview)
    effect.format_summary("bogus")  # ty: ignore[invalid-argument-type]
    effect.summary(equivalence="bogus")  # ty: ignore[invalid-argument-type]
    for terminal, path in iter_candidate_paths(effect):
        assert_type(terminal, MutationEffect | None)
        assert_type(path, CandidatePath)
        if terminal is not None:
            assert_type(classification_priority(terminal), int)
    for terminal in iter_candidate_effects(effect):
        assert_type(terminal, MutationEffect | None)
    iter_candidate_paths("not an effect")  # ty: ignore[invalid-argument-type]


def check_liftover(variant: Variant, variants: VariantCollection, genome: Genome) -> None:
    assert_type(variant.liftover(genome), LiftoverResult)
    assert_type(variant.liftover(genome).variant, Variant | None)
    assert_type(variants.liftover(genome), LiftoverBatch)
    assert_type(variants.liftover(genome).mapped, VariantCollection)
    variant.liftover("hg38")  # ty: ignore[invalid-argument-type]


def check_product_inputs(tx: Transcript, path: ClassifiedOutcome, germline: GermlineContext) -> None:
    normals = germline_transcript_products(tx, germline)
    assert_type(normals, tuple[RealizedTranscriptProduct, ...])
    germline_transcript_products(tx, path)  # ty: ignore[invalid-argument-type]
    ref = transcript_product(tx)
    model = MutantTranscript.from_segments([ReferenceSegment(tx, 0, 30)])
    assert_type(model, MutantTranscript)
    assert_type(transcript_consequence(model), ProductComparison)
    assert_type(transcript_consequence(tx, skip_exons=[2]), ProductComparison)
    assert_type(transcript_consequence(path).paths[0].altered_protein_intervals, tuple[tuple[int, int], ...])
    transcript_consequence(path, variants=["A>C"])  # ty: ignore[invalid-argument-type]
    assert_type(ref, RealizedTranscriptProduct)
    assert_type(ref.base_origins, tuple[tuple[str, int, str] | None, ...] | None)
    assert_type(compare_translation_start_sites(path.baseline, path.mutant), InitiationComparison)
    assert_type(next(translation_start_sites(path.effect)), TranslationStartSite)
    scorers = (titer_site_scorer(),)
    assert_type(compare_translation_start_sites(path.baseline, path.mutant, extra_scorers=scorers), InitiationComparison)
    site = next(translation_start_sites(path.effect, extra_scorers=scorers))
    assert_type(site.score_delta("titer_context"), ScoreDelta | None)
    assert_type(site.model_conflicts, tuple[str, ...])
    translation_start_sites(path.effect, extra_scorers=("titer",))  # ty: ignore[invalid-argument-type]
    compare_translation_start_sites(path.effect, ref)  # ty: ignore[invalid-argument-type]
    for outcome, candidates in iter_transcript_outcomes(path.effect):
        assert_type(candidates, CandidatePath)
        assert_type(outcome, ClassifiedOutcome | None)
        if outcome is not None:
            assert_type(product_coordinate_map(outcome.baseline, outcome.mutant), tuple[tuple[int, ...] | None, ...])
            assert_type(outcome.mutant.translate_from(0), RealizedTranscriptProduct)
    ref.translate_from("ATG")  # ty: ignore[invalid-argument-type]
    result = compare_transcript_products([path, transcript_product(tx, skip_exons=(3,))], normals=[ref])
    assert_type(result, ProductComparison)
    assert_type(result.paths[0], ProductDifference)
    assert_type(result.paths[0].peptides, tuple[PeptideWindow, ...])
    peptide = result.paths[0].peptides[0]
    assert_type(peptide.cdna_interval, tuple[int, int] | None)
    assert_type(peptide.possible_encodings, tuple[tuple[int, int], ...])
    assert_type(result.groups("cdna"), tuple[tuple[int, ...], ...])
    result.groups("dna")  # ty: ignore[invalid-argument-type]


def check_inputs(variant: Variant, other: object, path: Path) -> None:
    assert_type(allele_junctions(variant), tuple[AlleleJunction, ...])
    assert_type(as_literal_variant(variant, max_ref_bases=100), Variant | None)
    as_literal_variant(variant)  # ty: ignore[missing-argument]
    assert_type(local_edit(variant), LocalEdit | None)
    assert_type(allele_key(variant), tuple[object, ...])
    allele_key(other)  # ty: ignore[invalid-argument-type]
    match = compare_variant_sequences(variant, [variant], sequence_provider=lambda c, a, b: "T")
    assert_type(match, SequenceComparison)
    assert_type(match.left_sequence, str | None)
    compare_variant_sequences(variant, other)  # ty: ignore[invalid-argument-type]
    assert_type(vcf_alleles(variant), tuple[int, str, str])
    assert_type(variants_to_vcf([variant], {variant: {}}), None)
    assert_type(load_vcf(path), VariantCollection)
    sites = load_vcf(path).on_annotated_contigs()
    assert_type(sites, VariantCollection)
    assert_type(sites.excluding_records([variant], key=allele_key), VariantCollection)
    assert_type(load_vcf(path, near_variants=sites, window_bp=10), VariantCollection)
    normal = GermlineContext.from_germline_vcf(path, sample="normal", somatic_variants=sites, overlap_policy="drop")
    assert_type(normal.resolve_overlaps(sites, "error"), GermlineContext)
    normal.resolve_overlaps(sites, "ignore")  # ty: ignore[invalid-argument-type]
    assert_type(load_maf(path), VariantCollection)
    load_maf_dataframe(path)
    read_vcf_into_dataframe(path)
    assert_type(normalize_nucleotide_string("ACGT"), str)
    assert_type(variant.exon_contexts(), tuple[ExonContext, ...])
    for context in variant.exon_contexts():
        assert_type(context.overlapping_exons, tuple[Exon, ...])
        assert_type(context.upstream_exon, Exon | None)
        assert_type(context.upstream_boundaries, tuple[ExonBoundary, ...])
        for edge in context.downstream_boundaries:
            assert_type(edge.exon, Exon)
            assert_type(edge.position, int)
            assert_type(edge.exon_number, int)
        assert_type(context.intronic_intervals, tuple[tuple[int, int], ...])
    variant.exon_contexts("exon")  # ty: ignore[too-many-positional-arguments]
    assert_type(variant == other, bool)
    assert_type(variant < other, bool)
    assert_type(normalize_contig_name("chr1"), str)
    assert_type(resolve_contig_name("chr1", ["1"]), ContigResolution)
    assert_type(ContigResolver(["chrM"]).resolve("MT").resolved_name, str | None)
    assert_type(
        ContigResolver(["chrM"], contig_lengths={"chrM": 16569}).resolve("MT").resolved_name,
        str | None)

    # These ignores must remain necessary (warn_unused_ignores is enabled),
    # proving the public exports reject incompatible arguments statically.
    load_vcf(b"variants.vcf")  # ty: ignore[invalid-argument-type]
    load_maf(42)  # ty: ignore[invalid-argument-type]
    load_maf_dataframe(b"variants.maf")  # ty: ignore[invalid-argument-type]
    read_vcf_into_dataframe(42)  # ty: ignore[invalid-argument-type]
    normalize_nucleotide_string(None)  # ty: ignore[invalid-argument-type]
    normalize_contig_name(None)  # ty: ignore[invalid-argument-type]
    resolve_contig_name("chr1", [1])  # ty: ignore[invalid-argument-type]


class DecliningAnnotator:
    name = "declines"

    def annotate_on_transcript(
            self, variant: Variant, transcript: Transcript,
    ) -> NotImplementedType:
        return NotImplemented


class InvalidAnnotator:
    name = "invalid"

    def annotate_on_transcript(self, variant: Variant, transcript: Transcript) -> None:
        return None


def check_annotation_workflow(
        variant: Variant, variants: VariantCollection, transcript: Transcript,
) -> None:
    assert_type(variant.effects(), EffectCollection)
    assert_type(variants.effects(), EffectCollection)
    assert_type(next(iter(variants)), Variant)
    assert_type(variants[0], Variant)
    assert_type(variants[:1], Sequence[Variant])
    assert_type(variants.filter(lambda v: v.start > 0), VariantCollection)
    assert_type(variants.groupby(lambda v: v.contig), dict[str, VariantCollection])
    assert_type(variants.spanning_deletion_records, tuple[SpanningDeletionRecord, ...])
    assert_type(combine_cis_snvs(variants, sample="tumor"), VariantCollection)
    vcf_resolver = VCFPhaseResolver(variants, sample="tumor")
    assert_type(vcf_resolver.cis_groups(list(variants)), tuple[tuple[Any, ...], ...])
    effects = variant.effects(annotator="dna", raise_on_error=False)
    assert_type(next(iter(effects)), MutationEffect)
    assert_type(effects[0], MutationEffect)
    assert_type(effects[:1], Sequence[MutationEffect])
    assert_type(effects.filter(lambda e: e.modifies_protein_sequence is True), EffectCollection)
    assert_type(effects.groupby(lambda e: e.transcript_id), dict[str | None, EffectCollection])
    assert_type(effects.clone_with_new_elements([]), EffectCollection)
    assert_type(effects.with_uncertainty(), EffectCollection)
    assert_type(effects.with_uncertainty("splicing"), EffectCollection)
    assert_type(effects.summary(), str)
    assert_type(effects._repr_html_(), str)
    effects[0].not_a_real_field  # ty: ignore[missing-attribute]
    assert_type(effects.drop_silent_and_noncoding(), EffectCollection)
    assert_type(effects.collapse_cis_haplotypes(), EffectCollection)
    assert_type(variants.effects(collapse_cis=True), EffectCollection)
    assert_type(effects.top_priority_effect(), MutationEffect)
    assert_type(variant.effect_on_transcript(transcript), MutationEffect)
    effect = variant.effect_on_transcript(transcript)
    assert_type(effect.mutant_protein_sequence, str | None)
    assert_type(effect.original_protein_sequence, str | None)
    assert_type(effect.modifies_protein_sequence, bool | None)
    assert_type(effect.modifies_coding_sequence, bool | None)
    assert_type(effect.aa_mutation_start_offset, int | None)
    assert_type(effect.aa_mutation_end_offset, int | None)
    assert_type(effect.mutant_transcript, MutantTranscript | None)
    assert_type(effect.baseline_transcript, MutantTranscript | None)
    assert_type(effect.orf_annotation, ORFAnnotation | None)
    assert_type(effect.gene_id, str | None)
    assert_type(effect.transcript_id, str | None)
    assert_type(effect.short_description, str)
    assert_type(effect.format_short_description(deletion_notation="range"), str)
    assert_type(effect.candidates, tuple[Candidate, ...])
    assert_type(effect.effects, tuple[MutationEffect, ...])
    assert_type(effect.most_likely_candidate, Candidate | None)
    assert_type(effect.most_likely_effect, MutationEffect | None)
    assert_type(effect.highest_priority_candidate, Candidate | None)
    assert_type(effect.highest_priority_effect, MutationEffect | None)
    effect.add_candidates((EffectCandidate(effect=effect),))
    if effect.mutant_protein_sequence is not None:
        assert_type(effect.mutant_protein_sequence, str)
    assert_type(InvalidContigError("missing"), InvalidContigError)
    unresolved = Unresolved(
        variant, transcript, "germline_composition", reference_effect=effect)
    assert_type(unresolved.reference_effect, MutationEffect | None)
    assert_type(unresolved.priority_class, type[MutationEffect])
    Unresolved(variant, transcript, "missing", reference_effect="missense")  # ty: ignore[invalid-argument-type]

    plugin = DecliningAnnotator()
    assert_type(register_annotator(plugin), DecliningAnnotator)
    assert_type(registered_annotators(), tuple[str, ...])
    assert_type(get_annotator(plugin.name), EffectAnnotator)
    assert_type(get_default_annotator(), EffectAnnotator)
    assert_type(resolve_annotator(None), EffectAnnotator)
    assert_type(resolve_annotator(plugin), EffectAnnotator)
    assert_type(set_default_annotator("dna"), None)
    with use_annotator(plugin) as bound:
        assert_type(bound, None)
        assert_type(plugin.annotate_on_transcript(variant, transcript), NotImplementedType)

    assert_type(effect_serialization_classes(), Mapping[tuple[str, str], type])
    assert_type(EffectReference(0), EffectReference)
    assert_type(AssembledAllele("ATG"), AssembledAllele)
    assert_type(effect_to_json(effect), str)
    assert_type(effect_from_json("{}"), MutationEffect)
    assert_type(effect_from_serializable_repr({}), MutationEffect)
    assert_type(effect_collection_to_json(effects), str)
    assert_type(effect_collection_from_json("{}"), EffectCollection)
    assert_type(effect_collection_from_serializable_repr({}), EffectCollection)
    assert_type(CrypticSplicePolicy(scan_flank=100, max_sites_per_junction=4), CrypticSplicePolicy)
    ml_policy = CrypticSplicePolicy(min_splice_delta=0.3, splice_scorer=lambda v, t, l: ())
    assert_type(ml_policy, CrypticSplicePolicy)
    dna_ann = DNAEffectAnnotator(cryptic_policy=ml_policy, annotate_noncanonical_coding=True)
    assert_type(register_annotator(dna_ann), DNAEffectAnnotator)
    sv = StructuralVariant("1", 100, "BND", alt="N[2:200[")
    assert_type(compare_junction_sequences(sv, sv, max_shift_bp=3), SequenceComparison)
    compare_junction_sequences(sv, sv)  # ty: ignore[missing-argument]
    seg = ReferenceSegment(source=transcript, start=0, end=10)
    assert_type(
        make_fusion_outcome(
            sv,
            transcript,
            sequence="ATGAAACCC",
            transcript_model_id="m1",
            reference_segments=(seg,),
        ),
        EffectCandidate,
    )
    cand = EffectCandidate(
        effect=effect,
        source="varcode.dna",
        mechanisms=("exon_skip",),
        uncertainty=("splicing",),
    )
    assert_type(cand.short_description, str)
    assert_type(cand.mechanisms, tuple[str, ...])
    assert_type(cand.uncertainty, tuple[str, ...])
    assert_type(cand.outcomes, tuple[ClassifiedOutcome, ...])
    if effect.mutant_transcript is not None:
        assert_type(effect.mutant_transcript.is_complete, bool)
        assert_type(effect.mutant_transcript.novel_junctions, tuple[tuple[str, int, int, str], ...])
        assert_type(effect.mutant_transcript.back_junctions, tuple[tuple[str, int, int, str], ...])
        assert_type(effect.mutant_transcript.wildtype_junctions, tuple[tuple[str, int, int, str], ...])
        assert_type(effect.mutant_transcript.mate_region, tuple[str, int, int, str] | None)
        assert_type(effect.mutant_transcript.exit_frame, int | None)

    gctx = GermlineContext.empty()
    assert_type(
        annotate_transcript_with_context(variant, transcript, gctx),
        MutationEffect | NotImplementedType,
    )
    assert_type(
        annotate_transcript_with_context(
            (variant,), transcript, gctx, local_aa_flank=None, max_phase_hypotheses=8,
            annotate_noncanonical_coding=True,
        ),
        MutationEffect | NotImplementedType,
    )
    annotate_transcript_with_context(variant, transcript, gctx, local_aa_flank="50")  # ty: ignore[invalid-argument-type]
    DNAEffectAnnotator(cryptic_policy="bad")  # ty: ignore[invalid-argument-type]

    variant.effects(raise_on_error="no")  # ty: ignore[invalid-argument-type]
    variants.effects(validate_reference="no")  # ty: ignore[invalid-argument-type]
    get_annotator(42)  # ty: ignore[invalid-argument-type]
    use_annotator(None)  # ty: ignore[invalid-argument-type]
    phase = PhasePartition((), (), (), ())
    assert_type(
        partition_local_phase_blocks([variant], transcript, phase),
        tuple[PhasePartition, tuple[tuple[tuple[Any, ...], tuple[Any, ...]], ...]],
    )
    register_annotator(InvalidAnnotator())  # ty: ignore[invalid-argument-type]
    variant.effects(annotator=InvalidAnnotator())  # ty: ignore[invalid-argument-type]
    effect.mutant_protein_sequence.upper()  # ty: ignore[missing-union-attribute]
    effect.format_short_description(deletion_notation="invalid")  # ty: ignore[invalid-argument-type]
    effect_to_json("not an effect")  # ty: ignore[invalid-argument-type]
    effect_from_json(42)  # ty: ignore[invalid-argument-type]
    effect_collection_to_json(effect)  # ty: ignore[invalid-argument-type]
    effect_collection_from_json(42)  # ty: ignore[invalid-argument-type]


class _CustomGeneAdapter:
    id: str = "ENSG_CUSTOM"
    name: str = "CUSTOM"
    contig: str = "1"
    start: int = 100
    end: int = 500
    strand: str = "+"


class _CustomTranscriptAdapter:
    id: str = "ENST_CUSTOM"
    name: str = "CUSTOM-001"
    contig: str = "1"
    start: int = 100
    end: int = 500
    strand: str = "+"
    gene_id: str = "ENSG_CUSTOM"
    protein_sequence: str | None = "MKL"
    complete: bool = True
    is_protein_coding: bool = True
    gene: GeneLike | None = _CustomGeneAdapter()


class _CustomVariantCollection(VariantCollection):
    pass


class _CustomEffectCollection(EffectCollection):
    pass


def check_typed_traversal_and_protocols(
        path: Path,
        custom_vc: _CustomVariantCollection,
        custom_ec: _CustomEffectCollection,
) -> None:
    loaded = load_vcf(path)
    assert_type(loaded, VariantCollection)
    assert_type(loaded.union(loaded), VariantCollection)
    assert_type(loaded.intersection(loaded), VariantCollection)
    assert_type(loaded.difference(loaded), VariantCollection)
    assert_type(loaded.for_sample("tumor"), VariantCollection)
    assert_type(loaded.heterozygous_in("tumor"), VariantCollection)
    assert_type(loaded.homozygous_alt_in("tumor"), VariantCollection)
    assert_type(loaded.samples, list[str])
    assert_type(loaded.has_sample_data(), bool)
    assert_type(loaded.reference_names(), set[str])
    assert_type(loaded.original_reference_names(), set[str])
    assert_type(loaded.gene_counts(), dict[str, int])
    assert_type(loaded.groupby_gene_name(), dict[str, VariantCollection])
    assert_type(loaded.groupby_gene_id(), dict[str, VariantCollection])
    assert_type(loaded.groupby_gene(), dict[GeneLike, VariantCollection])
    assert_type(loaded.filter_by_gene_expression({"ENSG1": 2.0}), VariantCollection)
    assert_type(loaded.filter_by_transcript_expression({"ENST1": 2.0}), VariantCollection)
    assert_type(loaded.clone_without_ucsc_data(), VariantCollection)
    assert_type(loaded.genotype(loaded[0], "tumor"), Genotype | None)
    assert_type(loaded.genotype_calls(loaded[0], "tumor"), dict[str, tuple[Genotype, int]])
    assert_type(loaded.zygosity(loaded[0], "tumor"), Zygosity)

    # Subclass preservation on VariantCollection and EffectCollection
    assert_type(custom_vc.union(loaded), _CustomVariantCollection)
    assert_type(custom_vc.for_sample("tumor"), _CustomVariantCollection)
    assert_type(custom_vc.groupby_gene_name(), dict[str, _CustomVariantCollection])
    assert_type(custom_ec.drop_silent_and_noncoding(), _CustomEffectCollection)
    assert_type(custom_ec.groupby_gene_id(), dict[str | None, _CustomEffectCollection])
    assert_type(custom_ec.effects_for_variant(loaded[0]), _CustomEffectCollection)
    assert_type(custom_ec.groupby_variant(include_haplotype_members=True), dict[Variant, _CustomEffectCollection])

    # End-to-end typed load_vcf -> VariantCollection -> effects -> EffectCollection traversal
    effects = loaded.effects()
    assert_type(effects.effects_for_variant(loaded[0]), EffectCollection)
    assert_type(effects.effects_for_variant(loaded[0], include_haplotype_members=False), EffectCollection)
    assert_type(effects.groupby_variant(), dict[Variant, EffectCollection])
    assert_type(effects.groupby_variant(include_haplotype_members=True), dict[Variant, EffectCollection])
    assert_type(effects.groupby_transcript(), dict[TranscriptLike | None, EffectCollection])
    assert_type(effects.groupby_transcript_id(), dict[str | None, EffectCollection])
    assert_type(effects.groupby_transcript_name(), dict[str | None, EffectCollection])
    assert_type(effects.groupby_gene(), dict[GeneLike | None, EffectCollection])
    assert_type(effects.groupby_gene_id(), dict[str | None, EffectCollection])
    assert_type(effects.groupby_gene_name(), dict[str | None, EffectCollection])
    assert_type(effects.gene_counts(), dict[str | None, int])
    assert_type(effects.top_priority_effect_per_variant(), OrderedDict[Variant, MutationEffect])
    assert_type(
        effects.top_priority_effect_per_variant(include_haplotype_members=True),
        OrderedDict[Variant, MutationEffect],
    )
    assert_type(effects.top_priority_effect_per_transcript_id(), OrderedDict[str | None, MutationEffect])
    assert_type(effects.top_priority_effect_per_gene_id(), OrderedDict[str | None, MutationEffect])
    assert_type(effects.effect_expression({"ENST1": 1.5}), OrderedDict[MutationEffect, float])
    top_expr = effects.top_expression_effect({"ENST1": 1.5})
    assert_type(top_expr, MutationEffect | None)
    assert_type(effects.filter_by_gene_expression({"ENSG1": 1.0}), EffectCollection)
    assert_type(effects.filter_by_transcript_expression({"ENST1": 1.0}), EffectCollection)
    assert_type(effects.orf_annotations, tuple[ORFAnnotation, ...])

    # Structural TranscriptLike / GeneLike adapters without inheriting pyensembl
    tx_adapter: TranscriptLike = _CustomTranscriptAdapter()
    gene_adapter: GeneLike = _CustomGeneAdapter()
    assert_type(tx_adapter.id, str)
    assert_type(gene_adapter.name, str)
    custom_effect = loaded[0].effect_on_transcript(tx_adapter)
    assert_type(custom_effect, MutationEffect)
    assert_type(custom_effect.transcript, TranscriptLike | None)
    assert_type(custom_effect.reference_transcript, TranscriptLike | None)
    assert_type(custom_effect.gene, GeneLike | None)
    if custom_effect.transcript is not None:
        assert_type(custom_effect.transcript.id, str)
    if custom_effect.gene is not None:
        assert_type(custom_effect.gene.name, str)

    # Negative checks: unchecked None / wrong types must be rejected statically
    custom_effect.transcript.id  # ty: ignore[missing-union-attribute]
    custom_effect.gene.name  # ty: ignore[missing-union-attribute]
    top_expr.short_description  # ty: ignore[missing-union-attribute]
    loaded.for_sample(123)  # ty: ignore[invalid-argument-type]
    loaded[0].effect_on_transcript("not a transcript")  # ty: ignore[invalid-argument-type]
    effects.effect_expression("not a mapping")  # ty: ignore[invalid-argument-type]
    effects.effects_for_variant("not a variant")  # ty: ignore[invalid-argument-type]
    effects.effects_for_variant(loaded[0], include_haplotype_members="yes")  # ty: ignore[invalid-argument-type]
    effects.groupby_variant(include_haplotype_members="yes")  # ty: ignore[invalid-argument-type]
    effects.top_priority_effect_per_variant(include_haplotype_members="yes")  # ty: ignore[invalid-argument-type]


def check_orf_predictions(annotation: ORFAnnotation) -> None:
    for outcome in annotation.outcomes:
        assert_type(outcome.baseline.initiation_efficiency, InitiationEfficiency | None)
        assert_type(outcome.initiation_efficiency_delta, int | None)


def check_bind_orf_reference(record: ORFRecord, transcript: Transcript) -> None:
    bound = bind_orf_reference(record, transcript, "GRCh38")
    assert_type(bound, TranscriptORF)
    assert_type(
        bind_orf_reference(
            record,
            transcript,
            any_transcript=True,
            allow_annotation_release_mismatch=False,
        ),
        TranscriptORF,
    )
    bind_orf_reference(record, transcript, 123)  # ty: ignore[invalid-argument-type]
    bind_orf_reference(record, transcript, allow_annotation_release_mismatch="yes")  # ty: ignore[invalid-argument-type]


def check_capture_and_ranking(calls: VariantCollection, effects: EffectCollection, path: Path) -> None:
    from varcode import CaptureIntervals, protein_change_priority

    targets = CaptureIntervals.from_interval_list(path, "GRCh38")
    assert_type(targets.matches(calls[0]), bool)
    assert_type(calls.filter_by_interval_list(path, mode="contained"), VariantCollection)
    assert_type(protein_change_priority(effects[0]), int)
    assert_type(effects.top_priority_effect(policy="protein"), MutationEffect)


def check_dna_archive(calls: VariantCollection) -> None:
    from varcode import DNAAnnotation, annotate_variants

    from varcode import VCFPhaseResolver

    resolver = VCFPhaseResolver(calls, sample="T")
    assert_type(resolver.sample, str)
    assert_type(resolver.sources, frozenset[str])
    result = assert_type(annotate_variants(calls, phase_resolver=resolver), DNAAnnotation)
    assert_type(result.select(one_per_variant=True), EffectCollection)
    assert_type(DNAAnnotation.from_json(result.to_json()), DNAAnnotation)


def check_external_annotation(variant: Variant, line: str) -> None:
    from varcode import import_vep_json

    assert_type(import_vep_json(variant, line, release=81), EffectCollection)


def check_backsplice(row: str) -> None:
    from varcode import import_circexplorer

    assert_type(import_circexplorer(row, genome=81), tuple[MutantTranscript, ...])
