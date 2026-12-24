#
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

"""Predict variant consequences with explicit transcript and evidence context.

Start with :class:`Variant`, :func:`load_vcf`, and :meth:`Variant.effects`.
The unified built-in annotator is ``dna`` (:class:`DNAEffectAnnotator`).
"""

from __future__ import annotations

import importlib as _importlib
from typing import TYPE_CHECKING as _TYPE_CHECKING, Any as _Any

from .version import __version__

if _TYPE_CHECKING:
    from .circexplorer import import_circexplorer as import_circexplorer
    from .vep import import_vep_json as import_vep_json
    from .annotation import DNAAnnotation as DNAAnnotation, annotate_variants as annotate_variants
    from .capture import CaptureIntervals as CaptureIntervals
    from .effects.effect_ordering import protein_change_priority as protein_change_priority
    from .defaults import (
        DEFAULT_ONLY_PASSING as DEFAULT_ONLY_PASSING,
        DEFAULT_GERMLINE_WINDOW_BP as DEFAULT_GERMLINE_WINDOW_BP,
        DEFAULT_GERMLINE_OVERLAP as DEFAULT_GERMLINE_OVERLAP,
        DEFAULT_RAISE_ON_ERROR as DEFAULT_RAISE_ON_ERROR,
    )
    from .provenance import candidate_provenance as candidate_provenance
    from .protein_completeness import ProteinCompleteness as ProteinCompleteness
    from .annotators import (
        EffectAnnotator as EffectAnnotator,
        get_annotator as get_annotator,
        get_default_annotator as get_default_annotator,
        register_annotator as register_annotator,
        registered_annotators as registered_annotators,
        resolve_annotator as resolve_annotator,
        set_default_annotator as set_default_annotator,
        use_annotator as use_annotator,
    )
    from .contigs import (
        ContigResolution as ContigResolution,
        ContigResolver as ContigResolver,
        normalize_contig_name as normalize_contig_name,
        resolve_contig_name as resolve_contig_name,
    )
    from .effect_candidates import (
        EffectCandidate as EffectCandidate,
    )
    from .effect_summary import (
        EffectSummary as EffectSummary,
        EvidenceSummary as EvidenceSummary,
        FeatureContext as FeatureContext,
        InvariantSummary as InvariantSummary,
        OutcomeSummary as OutcomeSummary,
        ProteinPreview as ProteinPreview,
        ReferenceAnchor as ReferenceAnchor,
    )
    from .effect_traversal import (
        Candidate as Candidate,
        CandidatePath as CandidatePath,
        get_effect_candidates as get_effect_candidates,
        iter_candidate_effects as iter_candidate_effects,
        iter_candidate_paths as iter_candidate_paths,
    )
    from .effects import (
        EffectCollection as EffectCollection,
        EffectReference as EffectReference,
        GermlineAlleleOverlap as GermlineAlleleOverlap,
        MutationEffect as MutationEffect,
        NonsilentCodingMutation as NonsilentCodingMutation,
        Unresolved as Unresolved,
        classification_priority as classification_priority,
        effect_collection_from_json as effect_collection_from_json,
        effect_collection_to_json as effect_collection_to_json,
        effect_from_json as effect_from_json,
        effect_serialization_classes as effect_serialization_classes,
        effect_to_json as effect_to_json,
    )
    from .errors import (
        HypothesisLimitError as HypothesisLimitError,
        InvalidContigError as InvalidContigError,
        ReferenceMismatchError as ReferenceMismatchError,
        GenotypeConflictError as GenotypeConflictError,
        SampleNotFoundError as SampleNotFoundError,
    )
    from .genome import Genome as Genome
    from .genotype import (
        Genotype as Genotype,
        Zygosity as Zygosity,
    )
    from .germline import (
        Completeness as Completeness,
        GenomeBuildMismatchError as GenomeBuildMismatchError,
        GermlineContext as GermlineContext,
    )
    from .maf import (
        load_maf as load_maf,
        load_maf_dataframe as load_maf_dataframe,
    )
    from .mutant_transcript import (
        AssembledAllele as AssembledAllele,
        MutantTranscript as MutantTranscript,
        ReferenceSegment as ReferenceSegment,
        TranscriptEdit as TranscriptEdit,
    )
    from .orf import (
        ORFAnnotation as ORFAnnotation,
        ORFOutcome as ORFOutcome,
        ORFProduct as ORFProduct,
        ORFProductAnnotation as ORFProductAnnotation,
        annotate_orf_product as annotate_orf_product,
        annotate_orf_rna_product as annotate_orf_rna_product,
        annotate_orf_variants as annotate_orf_variants,
        bind_orf_reference as bind_orf_reference,
        load_orf_catalog as load_orf_catalog,
        predict_orf_effects as predict_orf_effects,
    )
    from .translation_starts import (
        TranslationStartSite as TranslationStartSite,
        compare_translation_start_sites as compare_translation_start_sites,
        translation_start_sites as translation_start_sites,
    )
    from .orf_discovery import (
        DiscoveredORF as DiscoveredORF,
        ORFDiscovery as ORFDiscovery,
        ORFDiscoveryAssessment as ORFDiscoveryAssessment,
        ORFDiscoveryPolicy as ORFDiscoveryPolicy,
        discover_created_orfs as discover_created_orfs,
        discover_created_orfs_in_products as discover_created_orfs_in_products,
    )
    from .phasing import (
        MolecularPhaseResolver as MolecularPhaseResolver,
        MutantTranscriptSource as MutantTranscriptSource,
        ReadPhaseResolver as ReadPhaseResolver,
        ReadPhasingSource as ReadPhasingSource,
        VCFPhaseResolver as VCFPhaseResolver,
        apply_phase_resolver_to_effects as apply_phase_resolver_to_effects,
    )
    from .proteome import to_proteome as to_proteome
    from .protocols import (
        GeneLike as GeneLike,
        TranscriptLike as TranscriptLike,
    )
    from .rna_evidence import (
        NullRNAEvidenceResolver as NullRNAEvidenceResolver,
        RNAEvidence as RNAEvidence,
        RNAEvidenceResolver as RNAEvidenceResolver,
        apply_rna_evidence_to_effects as apply_rna_evidence_to_effects,
        make_fusion_outcome as make_fusion_outcome,
        make_rna_outcome as make_rna_outcome,
    )
    from .exon_context import ExonBoundary as ExonBoundary
    from .exon_context import ExonContext as ExonContext
    from .liftover import LiftoverBatch as LiftoverBatch, LiftoverResult as LiftoverResult
    from .effect_hypotheses import ClassifiedOutcome as ClassifiedOutcome
    from .effect_hypotheses import RealizedTranscriptProduct as RealizedTranscriptProduct
    from .path_consequence import transcript_consequence as transcript_consequence
    from .product_comparison import (
        PeptideWindow as PeptideWindow,
        ProductComparison as ProductComparison,
        ProductDifference as ProductDifference,
        iter_transcript_outcomes as iter_transcript_outcomes,
        product_coordinate_map as product_coordinate_map,
        transcript_product as transcript_product,
        germline_transcript_products as germline_transcript_products,
        compare_transcript_products as compare_transcript_products,
    )
    from .sequence_equivalence import (
        SequenceComparison as SequenceComparison,
        AlleleJunction as AlleleJunction,
        allele_junctions as allele_junctions,
        as_literal_variant as as_literal_variant,
        allele_key as allele_key,
        LocalEdit as LocalEdit,
        local_edit as local_edit,
        compare_junction_sequences as compare_junction_sequences,
        compare_variant_sequences as compare_variant_sequences,
    )
    from .structural_variant import (
        SV_TYPES as SV_TYPES,
        StructuralVariant as StructuralVariant,
    )
    from .transcript_layout import CrypticSplicePolicy as CrypticSplicePolicy
    from .transforms import (
        combine_cis_snvs as combine_cis_snvs,
    )
    from .dna_annotator import DNAEffectAnnotator as DNAEffectAnnotator
    from .variant import Variant as Variant
    from .variant_collection import (
        SpanningDeletionRecord as SpanningDeletionRecord,
        VariantCollection as VariantCollection,
    )
    from .vcf_output import variants_to_vcf as variants_to_vcf, vcf_alleles as vcf_alleles
    from .vcf import (
        load_vcf as load_vcf,
    )


# The insertion order is also the public import order. Keep the typed
# imports above in sync with this table (checked in test_private_imports).
_PUBLIC_MODULES = {
    "import_circexplorer": ".circexplorer",
    "import_vep_json": ".vep",
    "DNAAnnotation": ".annotation",
    "annotate_variants": ".annotation",
    "CaptureIntervals": ".capture",
    "protein_change_priority": ".effects.effect_ordering",
    "DEFAULT_ONLY_PASSING": ".defaults",
    "DEFAULT_GERMLINE_WINDOW_BP": ".defaults",
    "DEFAULT_GERMLINE_OVERLAP": ".defaults",
    "DEFAULT_RAISE_ON_ERROR": ".defaults",
    "ORFAnnotation": ".orf",
    "ORFOutcome": ".orf",
    "ORFProduct": ".orf",
    "ORFProductAnnotation": ".orf",
    "annotate_orf_variants": ".orf",
    "annotate_orf_rna_product": ".orf",
    "annotate_orf_product": ".orf",
    "bind_orf_reference": ".orf",
    "predict_orf_effects": ".orf",
    "load_orf_catalog": ".orf",
    "__version__": ".version",
    "to_proteome": ".proteome",
    "Candidate": ".effect_traversal",
    "CandidatePath": ".effect_traversal",
    "get_effect_candidates": ".effect_traversal",
    "iter_candidate_paths": ".effect_traversal",
    "iter_candidate_effects": ".effect_traversal",
    "Variant": ".variant",
    "ExonBoundary": ".exon_context",
    "ExonContext": ".exon_context",
    "EffectCollection": ".effects",
    "GeneLike": ".protocols",
    "SpanningDeletionRecord": ".variant_collection",
    "TranscriptLike": ".protocols",
    "VariantCollection": ".variant_collection",
    "combine_cis_snvs": ".transforms",
    "Genotype": ".genotype",
    "Zygosity": ".genotype",
    "AssembledAllele": ".mutant_transcript",
    "MutantTranscript": ".mutant_transcript",
    "ProteinCompleteness": ".protein_completeness",
    "candidate_provenance": ".provenance",
    "ReferenceSegment": ".mutant_transcript",
    "TranscriptEdit": ".mutant_transcript",
    "EffectCandidate": ".effect_candidates",
    "CrypticSplicePolicy": ".transcript_layout",
    "StructuralVariant": ".structural_variant",
    "SV_TYPES": ".structural_variant",
    "LiftoverBatch": ".liftover",
    "LiftoverResult": ".liftover",
    "SequenceComparison": ".sequence_equivalence",
    "ClassifiedOutcome": ".effect_hypotheses",
    "RealizedTranscriptProduct": ".effect_hypotheses",
    "iter_transcript_outcomes": ".product_comparison",
    "product_coordinate_map": ".product_comparison",
    "PeptideWindow": ".product_comparison",
    "ProductComparison": ".product_comparison",
    "ProductDifference": ".product_comparison",
    "transcript_product": ".product_comparison",
    "transcript_consequence": ".path_consequence",
    "germline_transcript_products": ".product_comparison",
    "compare_transcript_products": ".product_comparison",
    "AlleleJunction": ".sequence_equivalence",
    "allele_junctions": ".sequence_equivalence",
    "as_literal_variant": ".sequence_equivalence",
    "allele_key": ".sequence_equivalence",
    "LocalEdit": ".sequence_equivalence",
    "local_edit": ".sequence_equivalence",
    "compare_junction_sequences": ".sequence_equivalence",
    "compare_variant_sequences": ".sequence_equivalence",
    "MolecularPhaseResolver": ".phasing",
    "MutantTranscriptSource": ".phasing",
    "ReadPhaseResolver": ".phasing",
    "ReadPhasingSource": ".phasing",
    "VCFPhaseResolver": ".phasing",
    "apply_phase_resolver_to_effects": ".phasing",
    "RNAEvidenceResolver": ".rna_evidence",
    "RNAEvidence": ".rna_evidence",
    "NullRNAEvidenceResolver": ".rna_evidence",
    "apply_rna_evidence_to_effects": ".rna_evidence",
    "make_rna_outcome": ".rna_evidence",
    "make_fusion_outcome": ".rna_evidence",
    "EffectAnnotator": ".annotators",
    "get_annotator": ".annotators",
    "get_default_annotator": ".annotators",
    "register_annotator": ".annotators",
    "registered_annotators": ".annotators",
    "resolve_annotator": ".annotators",
    "set_default_annotator": ".annotators",
    "use_annotator": ".annotators",
    "EffectReference": ".effects",
    "effect_collection_from_json": ".effects",
    "effect_collection_to_json": ".effects",
    "effect_from_json": ".effects",
    "effect_serialization_classes": ".effects",
    "effect_to_json": ".effects",
    "classification_priority": ".effects",
    "MutationEffect": ".effects",
    "Unresolved": ".effects",
    "NonsilentCodingMutation": ".effects",
    "InvalidContigError": ".errors",
    "ReferenceMismatchError": ".errors",
    "GenotypeConflictError": ".errors",
    "SampleNotFoundError": ".errors",
    "GenomeBuildMismatchError": ".germline",
    "HypothesisLimitError": ".errors",
    "GermlineContext": ".germline",
    "Completeness": ".germline",
    "GermlineAlleleOverlap": ".effects",
    "Genome": ".genome",
    "ContigResolution": ".contigs",
    "ContigResolver": ".contigs",
    "normalize_contig_name": ".contigs",
    "resolve_contig_name": ".contigs",
    "load_maf": ".maf",
    "load_maf_dataframe": ".maf",
    "load_vcf": ".vcf",
    "vcf_alleles": ".vcf_output",
    "variants_to_vcf": ".vcf_output",
    "DiscoveredORF": ".orf_discovery",
    "ORFDiscovery": ".orf_discovery",
    "ORFDiscoveryAssessment": ".orf_discovery",
    "ORFDiscoveryPolicy": ".orf_discovery",
    "discover_created_orfs": ".orf_discovery",
    "discover_created_orfs_in_products": ".orf_discovery",
    "TranslationStartSite": ".translation_starts",
    "compare_translation_start_sites": ".translation_starts",
    "translation_start_sites": ".translation_starts",
    "DNAEffectAnnotator": ".dna_annotator",
    "EffectSummary": ".effect_summary",
    "EvidenceSummary": ".effect_summary",
    "FeatureContext": ".effect_summary",
    "InvariantSummary": ".effect_summary",
    "OutcomeSummary": ".effect_summary",
    "ProteinPreview": ".effect_summary",
    "ReferenceAnchor": ".effect_summary",
}

__all__ = list(_PUBLIC_MODULES)


# Existing direct imports stay available without appearing in dir() or star imports.
_IMPORT_ONLY = {
    "InitiationSite": (".translation_starts", "TranslationStartSite"),
    "compare_initiation": (".translation_starts", "compare_translation_start_sites"),
    "initiation_sites": (".translation_starts", "translation_start_sites"),
    "reference_base": (".genome_sequence", "reference_base"),
    "reference_range": (".genome_sequence", "reference_range"),
    "apply_germline_to_transcript": (".germline", "apply_germline_to_transcript"),
    "default_germline_window": (".germline", "default_germline_window"),
    "detect_germline_overlap": (".germline", "detect_germline_overlap"),
    "enumerate_phase_hypotheses": (".germline", "enumerate_phase_hypotheses"),
    "partition_germline_by_phase": (".germline", "partition_germline_by_phase"),
    "partition_local_phase_blocks": (".germline", "partition_local_phase_blocks"),
    "apply_variant_to_transcript": (".mutant_transcript", "apply_variant_to_transcript"),
    "apply_variants_to_transcript": (".mutant_transcript", "apply_variants_to_transcript"),
    "enumerate_cryptic_exon_candidates": (".cryptic_exons", "enumerate_candidates"),
    "enumerate_from_structural_variant": (".cryptic_exons", "enumerate_from_structural_variant"),
    "score_acceptor": (".cryptic_exons", "score_acceptor"),
    "score_donor": (".cryptic_exons", "score_donor"),
    "candidates_from_effects": (".effect_candidates", "candidates_from_effects"),
    "summarize_effect": (".effect_summary", "summarize_effect"),
    "query_in_cis": (".phasing", "query_in_cis"),
    "annotate_transcript_with_context": (".transcript_model", "annotate_transcript_with_context"),
    "predict_transcript_model_effect": (".transcript_model", "predict_transcript_model_effect"),
    "parse_symbolic_alt": (".sv_allele_parser", "parse_symbolic_alt"),
    "effect_priority": (".effects", "effect_priority"),
    "top_priority_effect": (".effects", "top_priority_effect"),
    "effect_collection_from_serializable_repr": (".effects", "effect_collection_from_serializable_repr"),
    "effect_from_serializable_repr": (".effects", "effect_from_serializable_repr"),
}

_LAZY_SUBMODULES = frozenset({
    "annotators", "cli", "collection", "contigs",
    "cryptic_exons", "dna_annotator", "effect_candidates", "effect_summary",
    "effect_traversal", "effects", "errors", "exon_context",
    "extra_orfs", "genome", "genome_sequence", "genomic_layout",
    "genotype", "germline", "liftover", "maf",
    "mutant_transcript", "orf", "orf_discovery", "phasing",
    "protein_completeness", "proteome", "protocols", "provenance",
    "reference", "rna_evidence", "sequence_equivalence", "structural_variant",
    "sv_allele_parser", "transcript_layout", "transcript_model", "transforms",
    "variant", "variant_collection", "vcf",
})


def __getattr__(name: str) -> _Any:
    if name in _PUBLIC_MODULES:
        module = _importlib.import_module(_PUBLIC_MODULES[name], __name__)
        value = getattr(module, name)
        globals()[name] = value
        return value
    if name in _IMPORT_ONLY:
        module_name, attr_name = _IMPORT_ONLY[name]
        return getattr(_importlib.import_module(module_name, __name__), attr_name)
    if name in _LAZY_SUBMODULES:
        return _importlib.import_module(f".{name}", __name__)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(__all__)
