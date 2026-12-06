# ORFs API

For installation, reference binding, genetic codes, and evidence limitations,
see [ORF annotation](uorf_annotations.md). Ordinary transcript annotation uses
`variant.effects()`; add `extra_orfs=` to that workflow when you want an
EffectCollection containing additional ORF consequences.

## Choose an entry point

| Task | Entry point | Result |
|---|---|---|
| Load reference records | `load_orf_catalog(...)` | ORFdata catalogue |
| Bind a catalogue record to a transcript | `bind_orf_reference(record, transcript, ...)` | Bound ReferenceORF |
| Annotate a validated reference ORF | `annotate_orf_variants(variants, reference)` | ORFAnnotation |
| Annotate overlapping catalogue records | `predict_orf_effects(variants, ...)` | Tuple of ORFAnnotation objects |
| Compare a mapped observed RNA product | `annotate_orf_rna_product(reference, product)` | ORFProductAnnotation |
| Export the observed-product comparison directly | `annotate_orf_product(reference, product)` | Dictionary for JSON export |
| Discover variant-created ORF starts in paired RNA | `discover_created_orfs(effect, ...)` | ORFDiscovery |

The tuple from `predict_orf_effects` is not an EffectCollection. Empty results
mean no catalogue model was selected; they do not establish that no ORF can be
affected. Keep each annotation's unresolved reason and alternative outcomes.
The supplied reference and observed product must retain their coordinate and
reference context; a protein string alone cannot supply that mapping.

## Annotation functions

::: varcode.load_orf_catalog

::: varcode.bind_orf_reference

::: varcode.annotate_orf_variants

::: varcode.predict_orf_effects

::: varcode.annotate_orf_rna_product

::: varcode.annotate_orf_product

## Result models

::: varcode.ORFAnnotation

::: varcode.ORFOutcome

::: varcode.ORFProduct

::: varcode.ORFProductAnnotation

## Created-ORF discovery

For worked examples, search limits, and biological caveats, see
[Discovering created ORFs](created_orfs.md).

::: varcode.discover_created_orfs

::: varcode.discover_created_orfs_in_products

::: varcode.ORFDiscoveryPolicy

::: varcode.ORFDiscovery

::: varcode.ORFDiscoveryAssessment

::: varcode.DiscoveredORF
