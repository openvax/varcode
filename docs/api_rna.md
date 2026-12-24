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

## Back-spliced RNA

::: varcode.import_circexplorer

Pass each exonic row from [CIRCexplorer2 annotate](https://circexplorer2.readthedocs.io/en/latest/modules/annotate/)
with the annotation that produced it. The adapter checks the named isoform
and the [BED block coordinates](https://genome.ucsc.edu/FAQ/FAQformat.html#format1).
Use the standard 18-column file. Intronic circles and low-confidence rows
require different models and raise an error here.

Each model spells one proposed lap from reference exons. Its `backsplice`
evidence holds contig, donor base, acceptor base and strand in one-based
coordinates. Keep the original record and `reported_transcript` alongside
each compatible interpretation. The same reads can support several paths.
A zero count cannot establish absence. The junction does not establish
abundance, full-length sequence, genomic origin or translation.

Pass each model independently to `transcript_consequence` with any known
cis alleles. Read the source model from `product.evidence["source_path"]`.
For an associated DNA call, attach a separate RNA candidate using
`make_rna_outcome` and preserve the complete graph with `effect_to_json`.
A model can also stand alone without an associated DNA event.
