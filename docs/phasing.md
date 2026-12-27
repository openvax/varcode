# Phasing

Two nearby variants, for example in the same codon, can have a different
combined effect than either one alone, but only if they sit on the same copy
of the chromosome (*in cis*). Variants on different copies (*in trans*) act
separately. Phasing evidence tells Varcode which is the case.

Pass `phase_resolver=` when you have that evidence, from a phased VCF or RNA
reads. Varcode then predicts combined effects for variants in cis. To classify
somatic variants against the patient's own germline sequence, also pass
[germline context](germline.md).

## Phased VCF

Load the jointly phased calls and select the sample whose phase should be used:

```python
from varcode import load_vcf, VCFPhaseResolver

phased_variants = load_vcf("merged_phased.vcf", genome=81)
phaser = VCFPhaseResolver(phased_variants, sample="TUMOR")
effects = phased_variants.effects(phase_resolver=phaser)
```

The resolver uses phased `GT` and `PS` fields from the loaded collection.
Use one resolver per sample. Phase-set tags are local to their source VCF:
matching tags in independently produced tumor and normal files do not establish
relative phase. The same rule applies when phased calls omit `PS`. To supply
external phase evidence, construct the resolver from a jointly phased VCF
containing both alleles and query it with variants from the separate files.
A fully called homozygous ALT shares a copy with any called ALT on the same
chromosome regardless of phase set.

For phased carriers in one block, `in_cis` returns `True` for a shared
called ALT and `False` only when no copy can carry both ALTs. In the
[VCF genotype field](https://samtools.github.io/hts-specs/VCFv4.5.pdf),
`.` marks a missing allele. For example, `1|0|.` and `0|1|.` leave the
third copy unknown at both sites, so `in_cis` returns `None`. A possible
overlap alone cannot create a `cis_groups` entry or contradict a definite
call from another source.

If one file calls A and B together and a second file repeats A, differing
read depths do not erase the joint evidence. Each file has its own copy
order. Reversing both slots in a second jointly phased file preserves
relative phase. If one file puts A and B together and another separates
them in a shared block, the resolver raises `GenotypeConflictError`.
[Per-source genotype calls](genotype.md#one-sample-in-several-files)
keep the measurements and phase labels available for inspection.

Individual effects remain alongside joint results. The built-in `dna` annotator
returns a classified joint effect with phase/splice candidates, composing
supplied germline and local structural edits through the same transcript path.
Unsupported groups remain `Unresolved` with their `variants` and
`phase_source`; they are never silently dropped. See the
[annotator contract](annotator_contract.md#joint-haplotypes).

For germline-aware somatic annotation, the resolver's collection should contain
both sets of alleles, but call `somatic_variants.effects(germline=...,
phase_resolver=phaser)` on the somatic variants you want to classify.

## RNA evidence

RNA-seq read and assembly phasing lives in [Isovar](https://github.com/openvax/isovar)
and integrates with Varcode through `MolecularPhaseResolver` and the
[source protocols](api_phasing.md#phasing). `ReadPhaseResolver` remains a
compatibility name for `MolecularPhaseResolver`.

<a id="rna-phase-from-isovar"></a>

### RNA phase from Isovar

Isovar's results can serve as the phasing source. Give `run_isovar` the matched
germline variants so they are recognized in the assembled RNA:

```python
from isovar import IsovarReadPhasing, run_isovar
from varcode import MolecularPhaseResolver

results = run_isovar(
    variants=somatic_variants,
    alignment_file="tumor.rna.bam",
    germline_variants=germline_ctx.variants,
)
phaser = MolecularPhaseResolver(IsovarReadPhasing(results))
effects = somatic_variants.effects(germline=germline_ctx, phase_resolver=phaser)
```

With Isovar 1.36 or later, `IsovarReadPhasing.in_cis` answers from fragments
that cover both variants. Since Isovar 1.39.7 it uses a four-combination
binomial test with `min_shared_fragments_for_phasing` fragments,
`phasing_error_rate` and `max_p_value_for_phasing`. Earlier versions
called cis or trans by majority, which could call a nested subclone's pair
trans or a read-error pattern cis.

For a matched germline variant, Isovar 1.38 or later reads the germline site
in fragments that carry the somatic alt allele: the germline alt allele there
means cis, its reference allele trans. Fragments with the somatic reference
allele are not counted, since the germline alt allele also comes from normal
cells and homozygous sites. When those fragments do not decide, a germline edit
in the somatic variant's assembled RNA is cis; when they say trans but the
assembly has the edit, the answer is unknown. Isovar 1.36 and 1.37 only give
the assembly-based cis.

Any pair Isovar cannot call stays unknown, and Varcode keeps every phase
hypothesis for it.

## Unknown phase

When a somatic and germline variant share a codon and relative phase is unknown,
the effect carries one `EffectCandidate` per haplotype hypothesis in
`.candidates` (with `germline_phase_state == "unknown"`). Read `.candidates` to
retain the alternatives. Resolved phase reduces the result to one effect, as in
the example below.

## Two variants in one codon

CFTR has a somatic at GRCh38 7:117531100 `T→A`. A neighbouring
germline at 7:117531101 `T→C` lands in the same codon.

```python
from pyensembl import cached_release
from varcode import Variant, VariantCollection, GermlineContext

g = cached_release(81)
cftr = g.transcript_by_id("ENST00000003084")

somatic = Variant("7", 117_531_100, "T", "A", genome=g)
germline = Variant("7", 117_531_101, "T", "C", genome=g)
ctx = GermlineContext.from_variants([germline], reference_name="GRCh38")
```

### Without germline context

```python
eff = somatic.effect_on_transcript(cftr)
print(type(eff).__name__, eff.short_description)
# Substitution p.L159M
```

### With germline context, phase unknown

```python
eff = somatic.effect_on_transcript(cftr, germline=ctx)
print(type(eff).__name__, eff.short_description)
# Substitution p.L159M; other comparisons remain in candidates

for candidate in eff.candidates:
    cis = [v.short_description for v, state in candidate.phase if state == "cis"]
    print(cis, candidate.effect.short_description)
# []                         p.L159M
# ['chr7 g.117531101T>C']      p.S159T
```

The top description reports the preferred comparison, not certainty about phase.
Inspect each candidate's hypotheses and products. Several equivalent hypotheses
can merge into one candidate while preserving their phase provenance.

### With known phase

A real pipeline gets the cis/trans answer from a phased VCF or an
RNA assembly. For this demo, two stub resolvers force each answer so you can
see the candidate set collapse to a single effect:

```python
class ForceCis:
    source = "demo"
    def in_cis(self, v1, v2, transcript=None): return True

class ForceTrans:
    source = "demo"
    def in_cis(self, v1, v2, transcript=None): return False

eff_cis = somatic.effect_on_transcript(
    cftr, germline=ctx, phase_resolver=ForceCis())
print("cis   ->", type(eff_cis).__name__, eff_cis.short_description)
# cis   -> Substitution p.S159T

eff_trans = somatic.effect_on_transcript(
    cftr, germline=ctx, phase_resolver=ForceTrans())
print("trans ->", type(eff_trans).__name__, eff_trans.short_description)
# trans -> Substitution p.L159M
```

For real evidence, use the [phased VCF](#phased-vcf) or [RNA](#rna-evidence)
resolvers above. The stubs implement only `in_cis(...)`, which is all the
codon-collapse path consults. Richer resolvers implement more of the
duck-typed interface, including `mutant_transcript` and `phased_partners`; the
[phasing API](api_phasing.md#phasing) documents the built-in resolvers and
source protocols. No public `PhaseResolver` base class is required.

## Combining evidence

Given a somatic `VariantCollection`, patient context, phase resolver, and RNA
resolver:

```python
effects = somatic_variants.effects(
    germline=germline_ctx,
    phase_resolver=phaser,
    rna_resolver=rna,
    collapse_cis=True,  # omit single-SNV ghosts already folded into a joint cis haplotype
)
```

The inputs apply in order:

1. Germline variants modify the patient baseline and mutant transcript.
2. Known-cis somatic variants on the same transcript are composed into joint
   haplotype effects (`len(effect.variants) > 1`). Pass `collapse_cis=True` (or
   call `effects.collapse_cis_haplotypes()`) when downstream consumers such as
   vaccine ranking or MS proteome builders want only the phased cis haplotype
   instead of both the individual unphased calls and the joint call. Use
   `effects.effects_for_variant(variant)` or pass `include_haplotype_members=True`
   to `groupby_variant()` / `top_priority_effect_per_variant()` to index every
   constituent variant in `effect.variants` after collapsing.
3. RNA evidence refines candidates via `apply_rna_evidence_to_effects`,
   matching full cDNA and observed splice junctions while keeping partial or
   reference-completed models as explicit unresolved comparisons.

`EffectCandidate.evidence["haplotype"]` links the three: an RNA observation
tagged with the same haplotype aligns with the matching germline-aware outcome.

## Local germline windowing under high phase multiplicity

When a transcript carries many unphased germline blocks, full-transcript
enumeration can exceed `max_phase_hypotheses` even when only one germline
variant shares the somatic codon. By default,
`annotate_transcript_with_context(..., local_aa_flank=50)` (used by
`effects(germline=...)`) delegates to `partition_local_phase_blocks` to isolate
locally interacting blocks from independent distant blocks, producing
certified local outcomes (`search_status="certified_local"`) while recording
unresolved distant blocks in `open_phase_blocks`. Pass `local_aa_flank=None` to
`annotate_transcript_with_context` when strict full-transcript phasing is
required, and pass a `phase_resolver` or `rna_resolver` to `effects(...)` to
resolve phase across the full transcript. Open distant blocks survive JSON
serialization (`to_json()` / `effect_from_json()`).

## Known deletion haplotypes in RNA alignments

Splice-aware aligners can encode a known deletion's RNA sequence with `N`
rather than `D`, or split the gap among mismatches and smaller deletions.
RNA-level haplotype assembly and deletion-aware phasing are handled by
[Isovar](https://github.com/openvax/isovar) and passed into Varcode through
`MolecularPhaseResolver`.

## Implementation limits

See [germline limitations](germline.md#limitations) for the phase-hypothesis
cap and normalization requirements, and the [phasing API](api_phasing.md) for
custom sources.
