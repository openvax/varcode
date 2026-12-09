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

::: varcode.MultiOutcomeEffect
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

Both annotators expose `candidate.has_enumerated_outcomes` when a wrapper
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

See [splice variants](splice_variants.md) for exon-level splice discovery,
dual rankings, and the distinction between signal disruption and candidate
consequences. The scores below are sequence heuristics, not probabilities that
a candidate is expressed.

::: varcode.SpliceEventCollection

::: varcode.SpliceEvent

::: varcode.ExonRef

::: varcode.SpliceJunctionRef

::: varcode.AffectedSpliceSite

::: varcode.splice_events.discover_splice_events

::: varcode.SpliceSite
    options:
      skip_local_inventory: true

::: varcode.SpliceDonor
    options:
      skip_local_inventory: true

::: varcode.SpliceAcceptor
    options:
      skip_local_inventory: true

::: varcode.IntronicSpliceSite
    options:
      skip_local_inventory: true

::: varcode.ExonicSpliceSite
    options:
      skip_local_inventory: true

::: varcode.SpliceMechanismEffect
    options:
      skip_local_inventory: true

::: varcode.NormalSplicing
    options:
      skip_local_inventory: true

::: varcode.ExonSkipping
    options:
      skip_local_inventory: true

::: varcode.IntronRetention
    options:
      skip_local_inventory: true

::: varcode.CrypticDonor
    options:
      skip_local_inventory: true

::: varcode.CrypticAcceptor
    options:
      skip_local_inventory: true

::: varcode.CrypticSplicePolicy

::: varcode.cryptic_exons.enumerate_candidates

::: varcode.cryptic_exons.enumerate_from_structural_variant

::: varcode.cryptic_exons.score_donor

::: varcode.cryptic_exons.score_acceptor

## Protein collections

See [protein collections and FASTA](proteome.md) for `varcode.to_proteome()`,
offline provenance, alternatives and reference composition.

## Priority ordering

<a id="varcode.effect_priority"></a>
::: varcode.effects.effect_priority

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
