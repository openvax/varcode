# Varcode

Varcode is a Python library that predicts what genomic variants do to genes,
transcripts, and proteins. For each variant on each overlapping transcript, it
reports the predicted consequence and, where it can be determined, the mutant
protein sequence.

In the OpenVax tools, Varcode reads annotations through
[PyEnsembl](https://github.com/openvax/pyensembl).
[Isovar](https://github.com/openvax/isovar) reconstructs transcript paths from
RNA reads. [Topiary](https://github.com/openvax/topiary) projects protein
changes onto fragments and predicts peptide binding.
[Vaxrank](https://github.com/openvax/vaxrank) evaluates evidence and selects
vaccine candidates. See the [shared glossary](library_roles.md).

## Install

Requires Python 3.11 or later. Install Varcode and the Ensembl release used in
the example below (Ensembl 81, GRCh38):

```bash
pip install varcode
pyensembl install --release 81 --species human
```

For your own data, select an annotation release that matches your input genome
build; see [reference setup](getting_started.md#reference-data).

## Quickstart

Predict the consequence of a single GRCh38 variant on a CFTR transcript:

```python
from varcode import Variant

variant = Variant("7", 117_531_100, "T", "A", genome=81)
transcript = variant.genome.transcript_by_id("ENST00000003084")
effect = variant.effect_on_transcript(transcript)

print(effect.gene.name, effect.short_description)
protein = effect.mutant_protein_sequence
print(protein[158])  # Python offsets start at zero
```

```text
CFTR p.L159M
M
```

Annotate every variant in a VCF on every overlapping transcript, then print the
most severe effect per variant:

```python
from varcode import load_vcf

variants = load_vcf("variants.vcf", genome=81)
effects = variants.effects()
for variant, effect in effects.top_priority_effect_per_variant().items():
    print(variant.short_description, effect.short_description)
```

Before relying on a summary, keep four rules in mind:

- Predictions are per transcript; a variant can have different consequences on
  different isoforms.
- `top_priority_effect_per_variant()` orders by Varcode's severity ranking, not
  by biological likelihood or clinical pathogenicity. For splice variants,
  structural variants, and unphased haplotypes, inspect `effect.candidates` to
  see alternative outcomes rather than keeping only the top summary.
- `None` for `mutant_protein_sequence` or `modifies_protein_sequence` means
  unknown, not unchanged.
- A predicted protein is not evidence that the transcript or protein is
  expressed.

The [getting started guide](getting_started.md) walks through reference data,
command-line usage, coordinate conventions, and saving results.

<a id="find-your-next-task"></a>

## Choose a guide

| Task | Guide |
|---|---|
| Install references, annotate a VCF, and save CSVs | [Getting started](getting_started.md) |
| Inspect protein sequences, transcripts, and alternatives | [Effect annotation](effect_annotation.md) |
| Filter multi-sample VCFs and tumor/normal genotypes | [Genotypes & sample queries](genotype.md) |
| Save and reload tables with provenance | [Saving & reloading results](csv.md) |
| Export FASTA and proteome collections | [Protein collections & FASTA](proteome.md) |
| Inspect candidate splice outcomes and RNA evidence | [Splice variants](splice_variants.md) |
| Load and filter SVs, deletions, and gene fusions | [Structural variants](structural_variants.md) |
| Include germline context or phase linked variants | [Germline-aware annotation](germline.md) and [Phasing](phasing.md) |
| Pair breakends or left-align indels | [VariantCollection transforms](transforms.md) |
| Annotate noncanonical ORFs or variant-created starts | [ncORF annotation](uorf_annotations.md) and [Created ORF starts](created_orfs.md) |
| Use native mouse, dog, or T2T references | [Native references](native_references.md) |
| Read the empirical benchmarks & preprint | [Technical report](technical-report.md) |
| Fix genome-build, allele, and sample-name errors | [Troubleshooting](errors.md) |

<a id="go-deeper"></a>

## Start here

Read [how to read results](getting_started.md#how-to-read-results) and
[transcript models](transcript_models.md) when interpreting partial or
unresolved sequences. Use [effect types](effect_types.md) and the
[API reference](api.md) for complete class and function contracts,
[annotation pipeline and compatibility](experimental_annotators.md) to compare
annotators, [writing an annotator](annotator_contract.md) for custom extensions,
and the [changelog](changelog.md) for release history.
