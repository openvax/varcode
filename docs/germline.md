# Germline-aware annotation

By default, Varcode compares each variant with the reference genome. Pass the
patient's germline calls to classify somatic variants against the patient's
own sequence instead. This matters when an inherited variant sits nearby: if
it already changed a codon, a somatic mutation in that codon can produce a
different amino acid than the reference codon would suggest.

## Basic usage

```python
from varcode import GermlineContext, load_vcf

somatic_variants = load_vcf("tumor.vcf", genome=81)
germline_ctx = GermlineContext.from_germline_vcf("normal.vcf", genome=81)
effects = somatic_variants.effects(germline=germline_ctx)
```

Use matching genome builds. `normal.vcf` should be a germline call set, not a
sparse normal column from a somatic caller; see
[constructing a context](#constructing-a-germlinecontext) for that distinction.

Unknown relative phase can produce several candidate effects. See
[two variants in one codon](phasing.md#two-variants-in-one-codon) for a worked
example, or [phased VCF input](phasing.md#phased-vcf) to supply evidence.
With many unphased germline variants nearby, the result is unresolved instead;
see the [phase enumeration limit](#phase-enumeration-limit).
No annotator selection is needed.

The default lookup covers the full transcript span, including introns that a
splice hypothesis may retain. `effect.baseline_transcript` and
`effect.mutant_transcript` retain the actual products compared. The baseline
includes inherited alleles assigned in cis by each hypothesis. The same
`germline=`, `phase_resolver=` and `rna_resolver=` inputs compose through the
[shared transcript pipeline](experimental_annotators.md#using-the-pipeline-and-direct-transcript-model).

## Constructing a `GermlineContext`

Choose the source that matches your input:

```python
from varcode import Completeness, GermlineContext

# Route 1: full germline call set from a real germline caller.
ctx = GermlineContext.from_germline_vcf("normal.vcf", genome=81)

# Route 2: multi-sample VCF, extract one column.
ctx = GermlineContext.from_multi_sample_vcf(
    "tumor_normal.vcf",
    sample="NORMAL", genome=81,
    completeness=Completeness.SPARSE,  # required, no default
)

# Route 3: explicit no-germline fallback (== germline=None).
ctx = GermlineContext.empty()

# Route 4: direct construction from an existing collection of germline variants.
ctx = GermlineContext.from_variants(germline_variants, reference_name="GRCh38")
```

`from_germline_vcf` and `--germline-vcf` use the single sample across the
supplied files. For `ALT=C,T`, a genotype of `0|1` contributes C, `1|2`
contributes both alleles and `./2` contributes T with unknown zygosity.
The original allele indices and phase sets survive selection. A reference
call (`0/0`), a no-call (`./.`) or a sample without a genotype field
contributes no alternate allele. Only the first establishes a reference
genotype. Use `load_vcf` to inspect all source records.

Sites-only files have no sample columns. Supply one only when every listed
allele belongs in the baseline. For multiple samples, select the normal
with `GermlineContext.from_germline_vcf(path, sample="NORMAL")` or
`from_multi_sample_vcf` as above. Sample selection uses the header, even
in empty windows. The name must agree with `metadata["sample"]` when set.
The CLI rejects ambiguous inputs.

Duplicate sample names, duplicate FORMAT keys and GT indices outside
the source ALT list raise errors. If repeated records disagree about a
carried ALT's copy count, ploidy or missing copies, matched-normal loading
raises `GenotypeConflictError` before filtering. Use `distinct=False` to
retain compatible records with different depths or phase information.

`completeness=` controls how annotation interprets positions where the
baseline has no retained allele. Use `SPARSE` when missing genotypes or
limited coverage leave the normal sequence uncertain.

| Completeness | Pipeline | Absence at a position |
|---|---|---|
| `COMPLETE` | DeepVariant, HaplotypeCaller, Strelka2 germline | ⇒ ref/ref |
| `SPARSE` | Mutect2 `NORMAL`, Strelka2 somatic | ⇒ unknown |
| `HOTSPOTS_ONLY` | Panel-of-normals, ClinVar | ⇒ unknown |
| `EMPTY` | Explicit no-data | n/a |

When the context is sparse, Varcode flags `effect.germline_unknown =
True` rather than silently assuming ref/ref.

## Whole-genome matched normals

Pass the somatic calls to limit the normal VCF to nearby records. This
example also removes exact matches for consumers that require disjoint sets.

```python
from varcode import GermlineContext, load_vcf

tumor = load_vcf("tumor.vcf.gz", genome=81, parse_structural_variants=True)
normal = GermlineContext.from_germline_vcf(
    "normal.vcf.gz", genome=81, somatic_variants=tumor,
    window_bp=10_000, overlap_policy="drop",
)
effects = tumor.effects(germline=normal)
```

`varcode effects` supplies the somatic calls automatically.

```bash
varcode effects --vcf tumor.vcf.gz --germline-vcf normal.vcf.gz \
    --genome GRCh38:81 --germline-window-bp 10000 --germline-overlap drop
```

Varcode merges the 1-based inclusive somatic spans and mate loci after
adding 10,000 bases on each side by default. An overlapping deletion can
start before the window. Local BGZF files with a `.tbi` or `.csi` index use
tabix when [pysam](https://pysam.readthedocs.io/) is installed. Otherwise
the loader streams the file and selects rows before decoding sample fields.
Both paths retain the original ALT indices, genotypes and phase sets.

Bounded windows default to `Completeness.SPARSE`. They can omit relevant
alleles in distant exons. Use `window_bp=None` or `--germline-window-bp all`
for full-transcript comparisons or a patient-wide baseline. Omitting
`somatic_variants` in Python also loads the full normal. A window with no
retained calls yields an empty context and reference-relative effects.

The default `keep` policy preserves [allele overlap annotation](#loss-of-heterozygosity-loh).
`drop` warns once and removes shared alleles from the normal only.
`error` stops before annotation. Matching uses the assembly, normalized
contig, position, REF and ALT. Other ALTs at a shared site remain available.
For an existing context use `normal.resolve_overlaps(tumor, "drop")`.
Removing a call changes the baseline and does not establish somatic origin.

## Cross-VCF build mismatch

Use a `VariantCollection` for collection-level build validation. It raises
`GenomeBuildMismatchError` when its somatic variants and germline context have
different reference builds:

```python
from varcode import GenomeBuildMismatchError

try:
    effects = somatic_variants.effects(germline=germline_ctx)
except GenomeBuildMismatchError as error:
    print(error.somatic_reference, error.germline_reference)
    raise  # correct the input builds before retrying
```

The one-variant API does not provide the same collection-level preflight.
`validate_reference=False` is an option on `VariantCollection.effects()`,
not `Variant.effects()`; it suppresses that check and does not convert
coordinates. Prefer correcting mismatched inputs.

<a id="when-does-this-matter"></a>

## How germline changes predictions

Supplied germline variants can change baseline codons or splice signals used
to classify a somatic variant. This is a transcript comparison, not a complete
patient-genome reconstruction; see [limitations](#limitations).

Phase-set tags describe phase within their source VCF. Do not equate tags
from independently produced tumor and normal files. Use a resolver backed by a
jointly phased VCF or molecular evidence. Short- and long-read data can both
leave phase unknown; coverage and linked alleles determine whether a particular
pair is resolved.

## Phase enumeration limit

Each germline variant of unknown phase doubles the number of cis/trans
combinations. Homozygous germline variants are always cis, and variants phased
to each other (for example in one VCF phase set) count once, so both reduce the
count.

When the combinations exceed the cap (default eight, so more than three
independent unphased germline variants across the transcript), Varcode does not guess a phase. It
returns an `Unresolved` effect with `mechanism="hypothesis_limit"`:

- Its `details["phase"]` records which germline variants are known cis, known
  trans, or unphased, and `details["max_hypotheses"]` records the cap.
- Its `reference_effect` is the effect without germline context. The
  `Unresolved` effect is ranked like that effect.

To raise the cap, set it on the context:

```python
import dataclasses

ctx = dataclasses.replace(ctx, max_phase_hypotheses=16)
```

## When a patient comparison cannot be built

Each `EffectCandidate` retains its baseline and mutant products on
`candidate.effect`, along with `candidate.phase`, `candidate.mechanisms`, and
`candidate.uncertainty`. Missing intronic sequence, conflicting edits and
unsupported rearrangements remain explicit unresolved results rather than
reference-relative substitutes; inspect `candidate.effect.baseline_transcript`,
`candidate.effect.mutant_transcript`, and `candidate.outcomes` (which carry
explicit `baseline_splice_plan` objects when splice/phase hypotheses are
enumerated).

A germline-disrupted site retains all compatible baseline mechanisms. An
unchanged active site uses the same mechanism on both sides of the comparison;
a site deleted or changed in the tumor does not force one guessed baseline.
RNA support can select a matching predicted product without inventing phase.

When all inherited edits are in trans, the affected haplotype has the reference
baseline. Missing germline information cannot establish that the patient has
that baseline. For unavailable fields, see
[sequence availability](transcript_models.md#sequence-access).

## Loss of heterozygosity (LOH)

When a reported somatic allele matches the supplied germline, Varcode returns
`GermlineAlleleOverlap` with `is_germline_overlap=True`, `is_loh=None`, and
`loh_status="not_assessed"`. It does not apply the inherited allele a second
time or claim a new somatic protein sequence. The allele may still have a
functional effect relative to the genome reference.

LOH requires evidence about loss of an allele previously present in the normal
sample ([NCI definition](https://www.cancer.gov/publications/dictionaries/genetics-dictionary/def/loss-of-heterozygosity)).
Varcode's sequence annotation does not perform that tumor/normal allelic-state
analysis. An allele match, including unchanged heterozygous or inherited
homozygous calls, cannot establish LOH. Integrate a dedicated LOH caller's
evidence separately.

```python
for effect in effects:
    if getattr(effect, "is_germline_overlap", False):
        print("Germline-overlap flag:", effect.short_description)
```

Here `effects` is the collection annotated with germline context above.
The check requires `germline=`; annotation without that context cannot attach
the flag.

Use `detect_germline_overlap` for an allele-match query (`detect_loh` was
removed in 12.0 because allele overlap alone cannot establish LOH).

The default transcript model composes known-cis groups that mix inherited
and somatic alleles, applying each inherited allele once; see
[mixed inherited and somatic haplotypes](experimental_annotators.md#mixed-inherited-and-somatic-haplotypes).

## Limitations

- **Splice predictions remain hypotheses.** Sequence changes do not establish
  which transcript is expressed or automatically reduce splice severity.
- **Subclonal somatic and CNV dosage are not modeled.** Every
  somatic variant is treated as 100% present.
- **Hypothesis cap of 8** by default when phase is unknown across
  multiple germline variants across the transcript; above it the effect is
  [unresolved](#phase-enumeration-limit). Change it with
  `GermlineContext.max_phase_hypotheses`.
- **Normalization mismatch** between germline and somatic VCFs
  (left-alignment, MNV split) causes apparent position mismatches.
  Normalize both with the same tool first.
- **Population-frequency germline** (gnomAD/ExAC as a substitute
  for patient germline) is not supported.

## Lower-level helpers

The high-level `effects(germline=...)` path uses the shared transcript model.
`predict_transcript_model_effect` and `annotate_transcript_with_context` accept
an explicit known-cis group and supplied germline variants or context.
`apply_germline_to_transcript` remains available for callers that want the
germline-applied `MutantTranscript` directly.

## Related guides

- <a id="concrete-example-same-codon-three-scenarios"></a><a id="scenario-1-no-germline-reference-relative-the-default"></a><a id="scenario-2-germline-passed-phase-unknown-possibility-set"></a><a id="scenario-3-force-phasing-single-effect"></a>[Two variants in one codon](phasing.md#two-variants-in-one-codon).
- <a id="how-varcode-handles-unknown-phase"></a>[Phasing from VCF or RNA](phasing.md).
- <a id="composing-germline-phase-rna"></a>[Combining germline, phase, and RNA evidence](phasing.md#combining-evidence).
- <a id="known-deletion-haplotypes-in-rna-alignments"></a>[Known deletion haplotypes in RNA](phasing.md#known-deletion-haplotypes-in-rna-alignments).
- <a id="see-also"></a>[Genotypes and sample queries](genotype.md), [effect annotation](effect_annotation.md), and the [germline API](api_phasing.md#germline-aware-annotation).
- [Germline development roadmap (#268)](https://github.com/openvax/varcode/issues/268).
