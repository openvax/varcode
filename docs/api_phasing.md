# Phasing and germline API

Signatures for phase resolvers and germline context.
See [Phasing](phasing.md) and [Germline-aware annotation](germline.md)
for input requirements and examples.

## Phasing

::: varcode.ReadPhasingSource

::: varcode.MutantTranscriptSource

::: varcode.MolecularPhaseResolver

::: varcode.ReadPhaseResolver

::: varcode.VCFPhaseResolver

::: varcode.apply_phase_resolver_to_effects

::: varcode.phasing.query_in_cis

## Germline-aware annotation

::: varcode.GermlineContext

::: varcode.Completeness

::: varcode.germline.predict_germline_aware_effect

::: varcode.germline.apply_germline_to_transcript

::: varcode.germline.partition_germline_by_phase

::: varcode.germline.enumerate_phase_hypotheses

::: varcode.germline.detect_germline_overlap

::: varcode.GermlineAlleleOverlap

::: varcode.germline.default_germline_window

## Bounded local queries and iterative refinement

::: varcode.PhaseSummary

::: varcode.OutcomeQueryResult

::: varcode.prediction_refinement.partition_local_phase_blocks

::: varcode.prediction_refinement.summarize_phase

::: varcode.prediction_refinement.query_effect_outcomes

::: varcode.prediction_refinement.refine_effect
