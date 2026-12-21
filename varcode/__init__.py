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
    from .exon_context import ExonContext as ExonContext
    from .liftover import LiftoverBatch as LiftoverBatch, LiftoverResult as LiftoverResult
    from .effect_hypotheses import RealizedTranscriptProduct as RealizedTranscriptProduct
    from .product_comparison import (
        PeptideWindow as PeptideWindow,
        ProductComparison as ProductComparison,
        ProductDifference as ProductDifference,
        transcript_product as transcript_product,
        germline_transcript_products as germline_transcript_products,
        compare_transcript_products as compare_transcript_products,
    )
    from .sequence_equivalence import (
        SequenceComparison as SequenceComparison,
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
    from .vcf import (
        load_vcf as load_vcf,
    )


_LAZY_EXPORTS: dict[str, tuple[str, str]] = {
    # annotators
    "EffectAnnotator": (".annotators", "EffectAnnotator"),
    "DNAEffectAnnotator": (".dna_annotator", "DNAEffectAnnotator"),
    "get_annotator": (".annotators", "get_annotator"),
    "get_default_annotator": (".annotators", "get_default_annotator"),
    "register_annotator": (".annotators", "register_annotator"),
    "registered_annotators": (".annotators", "registered_annotators"),
    "resolve_annotator": (".annotators", "resolve_annotator"),
    "set_default_annotator": (".annotators", "set_default_annotator"),
    "use_annotator": (".annotators", "use_annotator"),
    # exceptions
    "InvalidContigError": (".errors", "InvalidContigError"),
    "HypothesisLimitError": (".errors", "HypothesisLimitError"),
    "ReferenceMismatchError": (".errors", "ReferenceMismatchError"),
    "GenotypeConflictError": (".errors", "GenotypeConflictError"),
    "SampleNotFoundError": (".errors", "SampleNotFoundError"),
    # genome / contigs / reference DNA
    "Genome": (".genome", "Genome"),
    "ContigResolution": (".contigs", "ContigResolution"),
    "ContigResolver": (".contigs", "ContigResolver"),
    "normalize_contig_name": (".contigs", "normalize_contig_name"),
    "resolve_contig_name": (".contigs", "resolve_contig_name"),
    "reference_base": (".genome_sequence", "reference_base"),
    "reference_range": (".genome_sequence", "reference_range"),
    # germline
    "GenomeBuildMismatchError": (".germline", "GenomeBuildMismatchError"),
    "GermlineContext": (".germline", "GermlineContext"),
    "Completeness": (".germline", "Completeness"),
    "apply_germline_to_transcript": (".germline", "apply_germline_to_transcript"),
    "default_germline_window": (".germline", "default_germline_window"),
    "detect_germline_overlap": (".germline", "detect_germline_overlap"),
    "enumerate_phase_hypotheses": (".germline", "enumerate_phase_hypotheses"),
    "partition_germline_by_phase": (".germline", "partition_germline_by_phase"),
    "partition_local_phase_blocks": (".germline", "partition_local_phase_blocks"),
    # genotype
    "Genotype": (".genotype", "Genotype"),
    "Zygosity": (".genotype", "Zygosity"),
    # mutant_transcript
    "AssembledAllele": (".mutant_transcript", "AssembledAllele"),
    "ProteinCompleteness": (".protein_completeness", "ProteinCompleteness"),
    "candidate_provenance": (".provenance", "candidate_provenance"),
    "MutantTranscript": (".mutant_transcript", "MutantTranscript"),
    "ReferenceSegment": (".mutant_transcript", "ReferenceSegment"),
    "TranscriptEdit": (".mutant_transcript", "TranscriptEdit"),
    "apply_variant_to_transcript": (".mutant_transcript", "apply_variant_to_transcript"),
    "apply_variants_to_transcript": (".mutant_transcript", "apply_variants_to_transcript"),
    # cryptic_exons
    "enumerate_cryptic_exon_candidates": (".cryptic_exons", "enumerate_candidates"),
    "enumerate_from_structural_variant": (".cryptic_exons", "enumerate_from_structural_variant"),
    "score_acceptor": (".cryptic_exons", "score_acceptor"),
    "score_donor": (".cryptic_exons", "score_donor"),
    # effect candidates & traversal
    "EffectCandidate": (".effect_candidates", "EffectCandidate"),
    "candidates_from_effects": (".effect_candidates", "candidates_from_effects"),
    # multi-resolution effect summaries
    "EffectSummary": (".effect_summary", "EffectSummary"),
    "EvidenceSummary": (".effect_summary", "EvidenceSummary"),
    "FeatureContext": (".effect_summary", "FeatureContext"),
    "InvariantSummary": (".effect_summary", "InvariantSummary"),
    "OutcomeSummary": (".effect_summary", "OutcomeSummary"),
    "ProteinPreview": (".effect_summary", "ProteinPreview"),
    "ReferenceAnchor": (".effect_summary", "ReferenceAnchor"),
    "summarize_effect": (".effect_summary", "summarize_effect"),
    "Candidate": (".effect_traversal", "Candidate"),
    "CandidatePath": (".effect_traversal", "CandidatePath"),
    "get_effect_candidates": (".effect_traversal", "get_effect_candidates"),
    "iter_candidate_paths": (".effect_traversal", "iter_candidate_paths"),
    "iter_candidate_effects": (".effect_traversal", "iter_candidate_effects"),
    # phasing & RNA evidence
    "MolecularPhaseResolver": (".phasing", "MolecularPhaseResolver"),
    "MutantTranscriptSource": (".phasing", "MutantTranscriptSource"),
    "ReadPhaseResolver": (".phasing", "ReadPhaseResolver"),
    "ReadPhasingSource": (".phasing", "ReadPhasingSource"),
    "VCFPhaseResolver": (".phasing", "VCFPhaseResolver"),
    "apply_phase_resolver_to_effects": (".phasing", "apply_phase_resolver_to_effects"),
    "query_in_cis": (".phasing", "query_in_cis"),
    "NullRNAEvidenceResolver": (".rna_evidence", "NullRNAEvidenceResolver"),
    "RNAEvidence": (".rna_evidence", "RNAEvidence"),
    "RNAEvidenceResolver": (".rna_evidence", "RNAEvidenceResolver"),
    "apply_rna_evidence_to_effects": (".rna_evidence", "apply_rna_evidence_to_effects"),
    "make_fusion_outcome": (".rna_evidence", "make_fusion_outcome"),
    "make_rna_outcome": (".rna_evidence", "make_rna_outcome"),
    "CrypticSplicePolicy": (".transcript_layout", "CrypticSplicePolicy"),
    "annotate_transcript_with_context": (".transcript_model", "annotate_transcript_with_context"),
    "predict_transcript_model_effect": (".transcript_model", "predict_transcript_model_effect"),
    # structural variants & variants
    "ExonContext": (".exon_context", "ExonContext"),
    "LiftoverBatch": (".liftover", "LiftoverBatch"),
    "LiftoverResult": (".liftover", "LiftoverResult"),
    "SequenceComparison": (".sequence_equivalence", "SequenceComparison"),
    "RealizedTranscriptProduct": (".effect_hypotheses", "RealizedTranscriptProduct"),
    "PeptideWindow": (".product_comparison", "PeptideWindow"),
    "ProductComparison": (".product_comparison", "ProductComparison"),
    "ProductDifference": (".product_comparison", "ProductDifference"),
    "transcript_product": (".product_comparison", "transcript_product"),
    "germline_transcript_products": (".product_comparison", "germline_transcript_products"),
    "compare_transcript_products": (".product_comparison", "compare_transcript_products"),
    "compare_variant_sequences": (".sequence_equivalence", "compare_variant_sequences"),
    "SV_TYPES": (".structural_variant", "SV_TYPES"),
    "StructuralVariant": (".structural_variant", "StructuralVariant"),
    "parse_symbolic_alt": (".sv_allele_parser", "parse_symbolic_alt"),
    "Variant": (".variant", "Variant"),
    "SpanningDeletionRecord": (".variant_collection", "SpanningDeletionRecord"),
    "VariantCollection": (".variant_collection", "VariantCollection"),
    "combine_cis_snvs": (".transforms", "combine_cis_snvs"),
    # file loading
    "load_maf": (".maf", "load_maf"),
    "load_maf_dataframe": (".maf", "load_maf_dataframe"),
    "load_vcf": (".vcf", "load_vcf"),
    # effects & serialization
    "effect_priority": (".effects", "effect_priority"),
    "classification_priority": (".effects", "classification_priority"),
    "top_priority_effect": (".effects", "top_priority_effect"),
    "EffectCollection": (".effects", "EffectCollection"),
    "EffectReference": (".effects", "EffectReference"),
    "effect_collection_from_json": (".effects", "effect_collection_from_json"),
    "effect_collection_from_serializable_repr": (".effects", "effect_collection_from_serializable_repr"),
    "effect_collection_to_json": (".effects", "effect_collection_to_json"),
    "effect_from_json": (".effects", "effect_from_json"),
    "effect_from_serializable_repr": (".effects", "effect_from_serializable_repr"),
    "effect_serialization_classes": (".effects", "effect_serialization_classes"),
    "effect_to_json": (".effects", "effect_to_json"),
    "MutationEffect": (".effects", "MutationEffect"),
    "NonsilentCodingMutation": (".effects", "NonsilentCodingMutation"),
    "Unresolved": (".effects", "Unresolved"),
    "GermlineAlleleOverlap": (".effects", "GermlineAlleleOverlap"),
    # proteome & protocols
    "to_proteome": (".proteome", "to_proteome"),
    "GeneLike": (".protocols", "GeneLike"),
    "TranscriptLike": (".protocols", "TranscriptLike"),
    # ORF & discovery
    "ORFAnnotation": (".orf", "ORFAnnotation"),
    "ORFOutcome": (".orf", "ORFOutcome"),
    "ORFProduct": (".orf", "ORFProduct"),
    "ORFProductAnnotation": (".orf", "ORFProductAnnotation"),
    "annotate_orf_variants": (".orf", "annotate_orf_variants"),
    "annotate_orf_rna_product": (".orf", "annotate_orf_rna_product"),
    "annotate_orf_product": (".orf", "annotate_orf_product"),
    "bind_orf_reference": (".orf", "bind_orf_reference"),
    "predict_orf_effects": (".orf", "predict_orf_effects"),
    "load_orf_catalog": (".orf", "load_orf_catalog"),
    "DiscoveredORF": (".orf_discovery", "DiscoveredORF"),
    "ORFDiscovery": (".orf_discovery", "ORFDiscovery"),
    "ORFDiscoveryAssessment": (".orf_discovery", "ORFDiscoveryAssessment"),
    "ORFDiscoveryPolicy": (".orf_discovery", "ORFDiscoveryPolicy"),
    "discover_created_orfs": (".orf_discovery", "discover_created_orfs"),
    "discover_created_orfs_in_products": (".orf_discovery", "discover_created_orfs_in_products"),
}

_LAZY_SUBMODULES: frozenset[str] = frozenset({
    "annotators",
    "cli",
    "collection",
    "contigs",
    "cryptic_exons",
    "dna_annotator",
    "effect_candidates",
    "effect_summary",
    "effect_traversal",
    "effects",
    "errors",
    "exon_context",
    "extra_orfs",
    "genome",
    "genome_sequence",
    "genomic_layout",
    "genotype",
    "germline",
    "maf",
    "mutant_transcript",
    "orf",
    "orf_discovery",
    "phasing",
    "protein_completeness",
    "proteome",
    "protocols",
    "provenance",
    "reference",
    "rna_evidence",
    "liftover",
    "sequence_equivalence",
    "structural_variant",
    "sv_allele_parser",
    "transcript_layout",
    "transcript_model",
    "transforms",
    "variant",
    "variant_collection",
    "vcf",
})


__all__ = [
    "ORFAnnotation", "ORFOutcome", "ORFProduct", "ORFProductAnnotation",
    "annotate_orf_variants", "annotate_orf_rna_product", "annotate_orf_product",
    "bind_orf_reference", "predict_orf_effects", "load_orf_catalog",
    "__version__",
    "to_proteome",
    "Candidate", "CandidatePath", "get_effect_candidates",
    "iter_candidate_paths", "iter_candidate_effects",

    # basic classes
    "Variant",
    "ExonContext",
    "EffectCollection",
    "GeneLike",
    "SpanningDeletionRecord",
    "TranscriptLike",
    "VariantCollection",
    "combine_cis_snvs",

    # genotype / zygosity
    "Genotype",
    "Zygosity",

    # MutantTranscript data model + pluggable annotators (openvax/varcode#271)
    "AssembledAllele",
    "MutantTranscript", "ProteinCompleteness", "candidate_provenance",
    "ReferenceSegment",
    "TranscriptEdit",

    # Unified multi-outcome type (openvax/varcode#299)
    "EffectCandidate",
    "CrypticSplicePolicy",

    # Structural variants (openvax/varcode#252 / #264)
    "StructuralVariant",
    "SV_TYPES",
    "LiftoverBatch",
    "LiftoverResult",
    "SequenceComparison",
    "RealizedTranscriptProduct",
    "PeptideWindow",
    "ProductComparison",
    "ProductDifference",
    "transcript_product",
    "germline_transcript_products",
    "compare_transcript_products",
    "compare_variant_sequences",

    # Phase resolvers (openvax/varcode#269)
    "MolecularPhaseResolver",
    "MutantTranscriptSource",
    "ReadPhaseResolver",
    "ReadPhasingSource",
    "VCFPhaseResolver",
    "apply_phase_resolver_to_effects",

    # RNA-evidence resolver (openvax/varcode#259)
    "RNAEvidenceResolver",
    "RNAEvidence",
    "NullRNAEvidenceResolver",
    "apply_rna_evidence_to_effects",
    "make_rna_outcome",
    "make_fusion_outcome",

    "EffectAnnotator",
    "get_annotator",
    "get_default_annotator",
    "register_annotator",
    "registered_annotators",
    "resolve_annotator",
    "set_default_annotator",
    "use_annotator",

    # effects
    "EffectReference",
    "effect_collection_from_json",
    "effect_collection_to_json",
    "effect_from_json",
    "effect_serialization_classes",
    "effect_to_json",
    "classification_priority",
    "MutationEffect",
    "Unresolved",
    "NonsilentCodingMutation",

    # exceptions
    "InvalidContigError",
    "ReferenceMismatchError",
    "GenotypeConflictError",
    "SampleNotFoundError",
    "GenomeBuildMismatchError",
    "HypothesisLimitError",

    # Germline-aware annotation (openvax/varcode#268)
    "GermlineContext",
    "Completeness",
    "GermlineAlleleOverlap",

    # Genome wrapper + reference-vocabulary name resolution
    "Genome",
    "ContigResolution",
    "ContigResolver",
    "normalize_contig_name",
    "resolve_contig_name",

    # file loading
    "load_maf",
    "load_maf_dataframe",
    "load_vcf",

    # created-ORF discovery
    "DiscoveredORF",
    "ORFDiscovery",
    "ORFDiscoveryAssessment",
    "ORFDiscoveryPolicy",
    "discover_created_orfs",
    "discover_created_orfs_in_products",

    # default DNA annotator
    "DNAEffectAnnotator",

    # multi-resolution effect summaries
    "EffectSummary",
    "EvidenceSummary",
    "FeatureContext",
    "InvariantSummary",
    "OutcomeSummary",
    "ProteinPreview",
    "ReferenceAnchor",
]


_ALL_SET: frozenset[str] = frozenset(__all__)


def __getattr__(name: str) -> _Any:
    target = _LAZY_EXPORTS.get(name)
    if target is not None:
        module_name, attr_name = target
        module = _importlib.import_module(module_name, __name__)
        value = getattr(module, attr_name)
        if name in _ALL_SET:
            globals()[name] = value
        return value
    if name in _LAZY_SUBMODULES:
        module = _importlib.import_module(f".{name}", __name__)
        globals()[name] = module
        return module
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(__all__)
