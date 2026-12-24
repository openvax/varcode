# Effects API

Signatures for effects, effect collections, candidate traversal, splice
candidates and priority ordering.
See [effect annotation](effect_annotation.md) for result access and the
[effect catalog](effect_types.md) for individual consequence classes.

## Effects

::: varcode.MutationEffect
    options:
      skip_local_inventory: true

::: varcode.NonsilentCodingMutation
    options:
      skip_local_inventory: true

::: varcode.EffectCollection

::: varcode.GeneLike

::: varcode.TranscriptLike

::: varcode.EffectCandidate

::: varcode.effect_candidates.candidates_from_effects

## Multi-resolution summaries

See [effect summaries](effect_annotation.md#reading-summaries) for compact,
one-line, detailed, and Jupyter notebook displays that keep uncertainty,
reference anchors, and evidence provenance visible.

::: varcode.EffectSummary

::: varcode.OutcomeSummary

::: varcode.ReferenceAnchor

::: varcode.FeatureContext

::: varcode.ProteinPreview

::: varcode.EvidenceSummary

::: varcode.InvariantSummary

::: varcode.effect_summary.summarize_effect

## Candidate traversal

See [traversing candidates](experimental_annotators.md#traversing-candidates)
for terminal comparisons, provenance paths and unresolved states.

Annotated effects expose `candidate.has_enumerated_outcomes` when a candidate
contains paired comparisons. Use `candidate.effect.local_modifies_protein_sequence`
to check that individual comparison. It returns `True`, `False`, or `None`
when evidence is insufficient. Structural effects also retain the aggregate
`modifies_protein_sequence` flag across alternatives.

`candidate.effect.altered_protein_interval` uses zero-based, half-open
coordinates on the mutant protein. A mapped in-frame fusion can have an
empty interval at the junction when both partners contribute intact residues.
An unresolved interval is `None`. Use `candidate.effect.altered_protein_intervals`
for exact ordered disjoint altered spans that omit unchanged wild-type residues
between distant cis mutations.

`candidate_provenance(candidate)["outcomes"]` contains one record per
comparison, each with a baseline, mutant, and hypothesis. A candidate without
enumerated outcomes has a single record with a null hypothesis. Product
coordinate runs store the first genomic position, signed step, and nucleotide
count in cDNA order. Unmapped runs begin with null. Pass
`include_genomic_positions=True` to export per-base vectors.

::: varcode.candidate_provenance

::: varcode.CandidatePath

::: varcode.get_effect_candidates

::: varcode.iter_candidate_paths

::: varcode.iter_candidate_effects

<a id="splice-candidates"></a>

## Splice effects and candidates

See [splice variants](splice_variants.md) for splice-disruption candidate
access, junction reporting, and bounded cryptic-site discovery. The scores
below are sequence heuristics, not probabilities that a candidate is expressed.

::: varcode.CrypticSplicePolicy

::: varcode.cryptic_exons.enumerate_candidates

::: varcode.cryptic_exons.enumerate_from_structural_variant

::: varcode.cryptic_exons.score_donor

::: varcode.cryptic_exons.score_acceptor

## Transcript product comparison

See the [VPS13B example](structural_variants.md#compare-transcript-products)
for coordinate conventions, normal selection and peptide interpretation.

::: varcode.transcript_product

::: varcode.transcript_consequence

::: varcode.germline_transcript_products

::: varcode.iter_transcript_outcomes

::: varcode.ClassifiedOutcome

::: varcode.product_coordinate_map

::: varcode.compare_transcript_products

::: varcode.RealizedTranscriptProduct

::: varcode.ProductComparison

::: varcode.ProductDifference

::: varcode.PeptideWindow

## Competing translation starts

See [comparing starts across a transcript](created_orfs.md#compare-competing-starts)
for a splice example and the site CSV. Use
[optional TITER scoring](created_orfs.md#add-titer-context-scores) to inspect
paired context scores and model disagreements.

<a id="varcode.compare_initiation"></a>
::: varcode.compare_translation_start_sites

<a id="varcode.initiation_sites"></a>
::: varcode.translation_start_sites

<a id="varcode.InitiationSite"></a>
::: varcode.TranslationStartSite

## Protein collections

See [protein collections and FASTA](proteome.md) for `varcode.to_proteome()`,
offline provenance, alternatives and reference composition.

## Priority ordering

<a id="varcode.effect_priority"></a>
::: varcode.effects.effect_priority

::: varcode.protein_change_priority

::: varcode.classification_priority

::: varcode.effects.top_priority_effect

## Effect graph serialization

Safe finite-allowlist JSON encoding and decoding for native effect and
`EffectCollection` archives (ordinary, phased, germline, structural, and ORF
graphs) without importing arbitrary classes or functions from input files.

::: varcode.effect_serialization_classes

::: varcode.EffectReference

::: varcode.AssembledAllele

::: varcode.effect_to_json

::: varcode.effect_from_json

::: varcode.effects.effect_from_serializable_repr

::: varcode.effect_collection_to_json

::: varcode.effect_collection_from_json

::: varcode.effects.effect_collection_from_serializable_repr

Use `effects.top_priority_effect(policy="protein")` to prefer established protein
changes. The same keyword works for each grouping method. All retained outcomes
changing protein outrank a mixture, followed by unresolved, unchanged and failed
calls. Partial products use their reported three-state change flag. Speculative
splice predictions alone cannot upgrade a call. The default `canonical` order
breaks ties, including custom `priority_class` values. Neither policy assigns
probabilities or weights read support. Selection returns the original prediction
with its alternatives.

## Shared DNA annotation

::: varcode.annotate_variants

::: varcode.DNAAnnotation

::: varcode.cli.add_annotation_args

::: varcode.cli.annotation_kwargs_from_args

## External interpretations

::: varcode.import_vep_json

Pass one line of [Ensembl VEP JSON](https://www.ensembl.org/info/docs/tools/vep/vep_formats.html#json)
and the producer's Ensembl cache release. Use unversioned transcript IDs,
forward genomic alleles, the exact reference contig name and one-based
closed coordinates. The importer checks all transcript rows, including
reported codons and amino acids. It rejects indels, intronic rows and
records without assembly, gene or spliced coordinates. Other feature types
remain in the original JSON only. Read `effect.candidates[0].evidence` for
the native consequence fields, source line and row index. Compare separately
to `variant.effects()`. Use `EffectCollection.from_json(imported.to_json())`
to retain producer order and duplicate interpretations.
