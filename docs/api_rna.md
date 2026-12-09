# RNA and transcripts API

Signatures for mutant transcripts and RNA evidence.
See [Transcript models](transcript_models.md) for sequence access.

## Mutant transcripts

Read `model.protein_completeness` to check the translated boundaries.
`START_TO_STOP` identifies a product with established initiation and
termination. A partial product names the missing end or ends. An older
model without a recognized declaration returns `UNKNOWN`. The separate
`model.is_complete` property describes cDNA availability.

::: varcode.ProteinCompleteness

::: varcode.MutantTranscript

::: varcode.ReferenceSegment

::: varcode.TranscriptEdit

::: varcode.mutant_transcript.apply_variant_to_transcript

::: varcode.mutant_transcript.apply_variants_to_transcript

## RNA evidence

::: varcode.make_fusion_outcome

::: varcode.RNAEvidence

::: varcode.RNAEvidenceResolver

::: varcode.NullRNAEvidenceResolver

::: varcode.apply_rna_evidence_to_effects

::: varcode.make_rna_outcome
