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

::: varcode.germline.apply_germline_to_transcript

::: varcode.germline.partition_germline_by_phase

::: varcode.germline.enumerate_phase_hypotheses

::: varcode.germline.detect_germline_overlap

::: varcode.GermlineAlleleOverlap

::: varcode.germline.default_germline_window

## Local phase partitioning

::: varcode.germline_phasing.partition_local_phase_blocks
