# API conventions and return values

Use `Variant.effects()` for all overlapping transcripts,
`Variant.effect_on_transcript()` for one selected transcript, and
`VariantCollection.effects()` for a batch. They share annotator selection
rules. The sole built-in annotator is `dna` (`DNAEffectAnnotator`); registered
custom annotators do not silently fall back to it for unsupported inputs.

## Return shapes

| Operation | Result | Empty or unavailable case |
|---|---|---|
| `Variant.effects()` or `VariantCollection.effects()` | EffectCollection | May be empty after selection; handled errors remain Failure effects |
| `Variant.effect_on_transcript()` | MutationEffect | Unsupported annotation becomes Unresolved; annotation errors propagate |
| `EffectCollection.top_priority_effect()` | MutationEffect | Raises ValueError on an empty collection |
| `predict_orf_effects(...)` | Tuple of ORFAnnotation objects | Empty tuple if no catalogue model is selected |
| `annotate_orf_variants(...)` | ORFAnnotation | Inspect unresolved reason and candidate outcomes |
| `annotate_orf_rna_product(...)` | ORFProductAnnotation | Retains mapped observations and unresolved comparisons |
| `annotate_orf_product(...)` | Dictionary | Compatibility JSON export of the observed-product annotation |
| `resolve_contig_name(...)` | ContigResolution | Inspect status; unresolved results have `resolved_name=None` |

An effect can itself contain multiple candidate outcomes. Selecting one
highest-priority effect does not choose the expressed outcome within it.
An unavailable protein sequence (`None`) is different from an empty sequence
or an unchanged protein. See [reading effects](effect_annotation.md) and
[ORF results](api_orfs.md).

Check whether a collection is nonempty before asking for its top effect:

```python
from varcode import EffectCollection

effects = EffectCollection([])
summary = effects.top_priority_effect() if effects else None
assert summary is None
```

## Error defaults

| Entry point | Default | Explicit alternatives |
|---|---|---|
| `Variant.effects()` | `raise_on_error=True`: annotation errors raise | False retains per-transcript failures |
| `VariantCollection.effects()` | `raise_on_error=None`: retain missing-contig failures and raise other annotation errors | True is strict; False retains annotation failures |
| `Variant.effect_on_transcript()` | Errors propagate | Use the collection-returning workflow when failures must be collected |

These policies apply to annotation; invalid configuration and file parsing can
still raise before annotation begins. Missing reference data does not establish
an intergenic or reference-identical result. See [troubleshooting](errors.md).

## Names, coordinates, and compatibility

Use documented root imports for common operations. Topic modules expose
additional specialized APIs. Names beginning with an underscore are internal;
their signatures are not extension contracts.

`genome=` is the canonical reference argument.

### Removed compatibility names (12.0)

The following legacy names were deprecated in 11.x and removed in 12.0 (#693):

| Removed in 12.0 | Use instead |
|---|---|
| `ensembl=` on `Variant`, `StructuralVariant` and `varcode.util.random_variants`, and the `"ensembl"` key of `variant_kwargs` in `varcode.vcf.dataframes_to_variant_collection` | `genome=` |
| `Variant.ensembl` | `Variant.genome` |
| `StopLoss.extended_protein_sequence` | `aa_alt` |
| `load_vcf_fast` | `load_vcf` |
| `detect_loh` | `detect_germline_overlap` for allele matching |
| `"realized"`, `RealizedEffectAnnotator`, `predict_realized_effect` (`varcode.realized_effects`) | Default `"dna"` (`DNAEffectAnnotator`) and `predict_transcript_model_effect` |
| `varcode.uorf` (`UORFAnnotation`, `ORFTranscript`, `load_uorf_catalog`, `annotate_uorf_variants`, `annotate_uorf_product`, `predict_uorf_effects`) | `varcode.orf` (`ORFAnnotation`, `record.bind(transcript)`, `orfdata.load_uorf_catalog` / `load_orf_catalog`, `annotate_orf_variants`, `annotate_orf_rna_product`, `predict_orf_effects`) |

Saved Variant JSON that stores the genome under its old `"ensembl"` key and
saved CSV/proteome metadata referencing `"realized"` still load cleanly
without warning. Pre-14 native effect-graph JSON archives are not supported in
Varcode 14+; re-serialize archives with canonical Varcode 15 class paths.

### Consolidated core (15.0)

Version 15.0 consolidated around the single built-in `dna` annotator and flat
`EffectCandidate` model, removing the duplicate annotator stacks and legacy
wrapper hierarchies:

| Removed in 15.0 | Use instead |
|---|---|
| `annotator="fast"`, `"protein_diff"`, `"transcript_model"`, `FastEffectAnnotator`, `ProteinDiffEffectAnnotator`, `TranscriptModelEffectAnnotator` | Default `"dna"` (`DNAEffectAnnotator`), or `predict_transcript_model_effect` / `annotate_transcript_with_context` |
| `MultiOutcomeEffect` | `MutationEffect` (exposes `.candidates`, `.effects`, `.most_likely_candidate`, `.highest_priority_candidate` directly) |
| Legacy splice wrapper/mechanism classes (`SpliceSite`, `SpliceDonor`, `SpliceAcceptor`, `IntronicSpliceSite`, `ExonicSpliceSite`, `SpliceMechanismEffect`, `NormalSplicing`, `ExonSkipping`, `IntronRetention`, `CrypticDonor`, `CrypticAcceptor`) and `varcode.splice_outcomes` / `varcode.splice_events` | Concrete classified consequences (`Deletion`, `FrameShift`, `Intronic`, `Unresolved`, etc.) with splice mechanisms and junctions on `.candidates` (`EffectCandidate`) and `MutantTranscript` |
| `predict_germline_aware_effect`, `varcode.prediction_refinement` (`.refine()`, `.query_outcomes()`, `.phase_summary`) | `effects(germline=..., phase_resolver=..., rna_resolver=...)`, `annotate_transcript_with_context`, `apply_rna_evidence_to_effects`, and `partition_local_phase_blocks` |

### Removed out-of-scope modules (12.2)

Version 12.2.0 pruned five out-of-scope modules with no ecosystem callers (#754):

| Removed in 12.2 | Replacement / status |
|---|---|
| `varcode.rna_read_phasing` (`RNAReadPhasingSource`) and the `varcode[rna]` extra | [Isovar](https://github.com/openvax/isovar) (`IsovarReadPhasing` → `MolecularPhaseResolver`); see [RNA evidence](phasing.md#rna-evidence) |
| `varcode.sample_identity`, `varcode.sample_vcf`, `varcode check-samples` | Out of scope for Varcode |
| `varcode.sv_comparison`, `varcode.exacto`, `varcode.reference_completion` | Out of scope for Varcode |

Variant positions and reference lookup helpers use one-based genomic
coordinates. cDNA/protein offsets used for Python indexing are zero-based;
formatted protein descriptions use one-based residue numbers. Each API's
parameter documentation specifies its interval convention. Chromosome-name
resolution changes spelling within a supplied vocabulary; it does not convert
coordinates between assemblies.

A transcript annotated across the origin of a circular contig, such as
hepatitis B polymerase (`join(2307..3215,1..1623)`), keeps its exons in
annotated order: they step back once onto base 1. Varcode reads that step as
the origin: contiguous sequence, not a splice junction. It reads the contig's
length from the exon meeting its end, and works in the transcript's frame,
where the stretch from base 1 continues past the contig's length. Variants,
structural variants and breakends between the transcript's 3' and 5' ends are
outside it. A record crossing the origin can be written past the contig's end
or as a breakend junction. Exons in any other order are read in coordinate
order along the strand.

## Selecting an annotator

Pass `annotator=` explicitly when different calls need different implementations.
`set_default_annotator()` changes the process-wide default. `use_annotator()`
temporarily changes that same global state and restores it on exit, including
when an exception occurs. It is not isolated between threads or asynchronous
tasks. Its `with ... as ...` value is None.

An extension returns a MutationEffect or Python's `NotImplemented` singleton.
Returning None is an error. Public prediction methods convert an explicit
refusal into Unresolved. See the [annotator contract](annotator_contract.md).

## Type checking

Varcode ships a `py.typed` marker and adopts annotations gradually. File-loading
inputs, chromosome resolution, core annotation return paths, collection
iteration/indexing/filtering/cloning/grouping (`VariantCollection`,
`EffectCollection`), the effect class modules (`base.py`,
`coding_effects.py`, `structural_effects.py`), candidate traversal, and the
annotator protocol/registry are checked with static consumer examples (#653).
`register_annotator()` preserves the concrete type of the registered object.

Coverage is not yet complete. Some specialized effect subclass properties and
optional integration arguments remain gradual.
An accepted type-check is not proof that every step in a pipeline was checked.
Runtime-checkable protocols check attribute presence, not complete signatures
or biological validity.

Contributors can run `./lint.sh` to check implementation and consumer contracts.
The [maintenance guide](dev/api-quality.md) records remaining gaps and how to
extend coverage without masking them with Any.
