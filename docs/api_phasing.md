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

::: varcode.query_in_cis

## Germline-aware annotation

::: varcode.GermlineContext

::: varcode.Completeness

::: varcode.predict_germline_aware_effect

::: varcode.apply_germline_to_transcript

::: varcode.partition_germline_by_phase

::: varcode.PhasePartition

::: varcode.PhaseHypothesis

::: varcode.enumerate_phase_hypotheses

::: varcode.detect_germline_overlap

::: varcode.GermlineAlleleOverlap

::: varcode.default_germline_window

## Bounded local queries and iterative refinement

::: varcode.LocalPhaseSplit

::: varcode.PhaseSummary

::: varcode.OutcomeQueryResult

::: varcode.partition_local_phase_blocks

::: varcode.summarize_phase

::: varcode.query_effect_outcomes

::: varcode.refine_effect
