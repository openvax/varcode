# Annotators API

Varcode ships one built-in annotator, `dna` (`DNAEffectAnnotator`), and an
extensible `EffectAnnotator` registry for custom third-party implementations.
See [annotation pipeline](experimental_annotators.md) for architecture details
and [Writing an annotator](annotator_contract.md) for extensions.

## Built-in annotator and protocol

`annotator="dna"` (the default) combines a guarded fast-path for noncoding,
incomplete, UTR, deep-intronic, and interior-exon variants with the full
coordinate-aware transcript/splice/phase model, returning standard
`MutationEffect`, `EffectCandidate`, and `MutantTranscript` objects across
point, splice, germline/phase, and structural variants.

::: varcode.EffectAnnotator

::: varcode.DNAEffectAnnotator

## Registry

::: varcode.register_annotator

::: varcode.registered_annotators

::: varcode.get_annotator

::: varcode.get_default_annotator

::: varcode.resolve_annotator

::: varcode.set_default_annotator

::: varcode.use_annotator

<a id="experimental-transcript-model"></a>

## Shared transcript model

Call `predict_transcript_model_effect` or `annotate_transcript_with_context`
directly when you need direct access to the lower-level transcript-model engine
with custom `sequence_provider`, `max_hypotheses`, or `local_aa_flank` settings.
See [supported inputs and results](experimental_annotators.md).

::: varcode.transcript_model.annotate_transcript_with_context

::: varcode.transcript_model.predict_transcript_model_effect
