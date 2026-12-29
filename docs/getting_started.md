# Getting started

This guide takes you from installation to a predicted effect and protein
sequence, then shows how to annotate a file and read the results. The examples
use Python 3.11 or later.

## Install

```bash
pip install varcode
```

If you are upgrading an existing environment, see
[dependency versions](#dependency-versions).

## Reference data

Varcode uses [PyEnsembl](https://github.com/openvax/pyensembl) for gene annotations
and transcript/protein sequences. Download the release used in these examples:

```bash
pyensembl install --release 81 --species human
```

This is a one-time download. The examples pin Ensembl 81 (GRCh38) so their
coordinates and transcript IDs are reproducible; you don't need to use that
release for your own data.

For your own data, use an annotation that matches the genome build your
variants were called against. GRCh37 input, for example, needs a GRCh37
annotation such as Ensembl 75, installed separately.

To pin the annotation exactly, pass `genome=` one of:

- A release number, such as `genome=81`.
- An assembly with a release, such as `genome="GRCh38:93"` or `"GRCh38.93"`.
  A release that does not provide the assembly, such as `"GRCh38:75"`, is an
  error.
- An assembly with an annotation date, such as `genome="GRCh38:2026_04"`,
  `"GRCh37:2013_09"` or `"ROS_Cfam_1.0:2020_10"`. Use `YYYY_MM`; the requested
  assembly must match. See [dated reference setup](api_variants.md#pin-an-annotation-release).
- A PyEnsembl genome object.

An assembly name alone, such as `genome="GRCh38"`, uses the most recent
installed numbered release of that assembly, or the newest numbered release
when none is installed. A UCSC name selects its Ensembl assembly, such as
`"hg38"` for GRCh38, `"mm10"` for GRCm38 or `"mm39"` for GRCm39, and UCSC
contig names such as `chr7` become Ensembl's `7`. Selecting a reference does not
download data or convert variant coordinates; for that reason hg19's `chrM`
stays `chrM`, unless a VCF header declares it at the rCRS length (see
[annotation errors](errors.md#continuing-past-errors)).

Without `genome=`, `load_vcf` reads the build from the VCF's `##reference`
header, usually the path of the reference FASTA. It recognizes an assembly name
or alias in the file name, such as `GRCh38` or `b37`, and these common names
that contain none:

- `hs37d5`, `human_g1k_v37` (1000 Genomes) and `Homo_sapiens_assembly19`
  (Broad b37) are GRCh37, with contigs named `1` and `MT`.
- `Homo_sapiens_assembly38` (Broad) and bwa-kit's `hs38`, `hs38a` and `hs38DH`
  are GRCh38 with UCSC contig names, so they are read as `hg38`.

### Chromosome DNA for SV and splice analysis

Transcript FASTA contains exons. Supply a chromosome FASTA to also resolve
intronic sequence, SV breakpoint windows and extra-ORF splice products:

```python
from pyensembl import EnsemblRelease

genome = EnsemblRelease(81, genome_fasta="/data/GRCh38.fa")
```

Pass this same `genome` to your variants or file loader. For explicit download
setup, older PyEnsembl versions and resource ownership, see
[reference genomes](api_variants.md#reference-genomes).

## Annotate one variant

```python
from varcode import Variant

variant = Variant("7", 117_531_100, "T", "A", genome=81)
transcript = variant.genome.transcript_by_id("ENST00000003084")
effect = variant.effect_on_transcript(transcript)

print(effect.gene.name)          # CFTR
print(effect.short_description)  # p.L159M
```

This predicts a leucine-to-methionine substitution at amino acid 159 of the
selected transcript. To annotate all overlapping transcripts instead, use
`variant.effects()`. A variant may have different consequences on different
transcripts, so keep the transcript identity with each result.

## Read the predicted protein

```python
protein = effect.mutant_protein_sequence
if protein is not None:
    print(protein[158])  # M: Python offsets start at zero
```

`None` means the sequence could not be determined for that effect, not that
the protein is unchanged. Some effects contain several possible outcomes, each
with its own protein; see [alternative outcomes](effect_annotation.md#alternative-outcomes).

To see a change in its protein context, slice the reference and mutant
proteins around `aa_mutation_start_offset`, the zero-based position where the
protein first changes:

```python
offset = effect.aa_mutation_start_offset                       # 158
print(effect.original_protein_sequence[offset - 3:offset + 4])  # MFSLIYK
print(protein[offset - 3:offset + 4])                           # MFSMIYK
```

## Load a file

Replace the path with your own VCF called against GRCh38:

```python
from varcode import load_vcf

variants = load_vcf("variants.vcf", genome=81)
effects = variants.effects()
```

`load_vcf` loads passing records by default. Use `only_passing=False` if you
also want records marked by the caller's FILTER field. If your input contains
structural variants, add `parse_structural_variants=True`; otherwise symbolic
and breakend records are skipped with a warning. See the
[structural variant guide](structural_variants.md#basic-usage).

For a MAF, use `variants = varcode.load_maf("variants.maf")` after importing
`varcode`; the MAF's build information supplies the reference, and UCSC contig
names such as GDC's `chr7` and `chrM` become Ensembl's `7` and `MT`, except
hg19's `chrM` in a GRCh37 MAF. See
[file-loading parameters](api_variants.md#file-loading) for format-specific options.

Both loaders accept strings and text path objects, such as
`load_vcf(Path("variants.vcf.gz"), genome=81)` with
`from pathlib import Path`. Byte paths are rejected. `load_vcf` also accepts
HTTP/HTTPS URL strings and downloads compressed VCFs before parsing them.

## Summarize and save results

Choose one effect per variant when you need a compact report:

```python
for variant, effect in effects.top_priority_effect_per_variant().items():
    print(variant.short_description, effect.short_description)

effects.to_csv("effects.csv")
```

Keep the full `effects` collection when you need every transcript's prediction.
Selected splice effects retain their complete candidate sets. Note that
`effects.top_priority_effect()` (without
`_per_variant`) returns a single effect for the entire collection.

CSV summaries list every current splice candidate's description, with the affected
signal in `splice_signal`. Collections containing extra ORFs also carry full
graphs in `effect_json`; ordinary summary CSVs do not archive candidate objects
or their evidence. Keep your input files too. See
[saving and reloading results](csv.md) for what survives a round trip.

## How to read results

Varcode's main objects:

| Object | What it is |
|---|---|
| `Variant` | One alternate allele at a genomic position. A VCF row with two ALT alleles becomes two variants. |
| `VariantCollection` | The variants loaded from your files, with their sample genotypes and source metadata. |
| Effect | The predicted consequence of one variant on one transcript, such as `Substitution` (`p.L159M`), `FrameShift`, or `Intronic`. All effects subclass `MutationEffect`. |
| `EffectCollection` | The effects for a collection of variants. Filter, summarize, or save it. |
| Multi-outcome effect | An effect with several possible `candidates`, used for splice variants, structural variants, and unknown phase. See [alternative outcomes](effect_annotation.md#alternative-outcomes). |
| `Unresolved` | Varcode could not determine the consequence from the available sequence and annotation. |

When interpreting them:

- **Predictions are per transcript.** Keep the transcript with each result;
  the same variant can be missense on one isoform and noncoding on another.
- **Priority means severity.** `top_priority_effect_per_variant()` uses
  Varcode's consequence ordering. It is not the likeliest outcome, a
  pathogenicity score, or a clinical classification.
- **`None` means unknown.** A missing protein sequence, or a `None` answer to
  "does this change the protein?", is not the same as "unchanged".
- **Predictions are not observations.** A predicted protein is not evidence
  that the transcript or protein is expressed.

## Command line

The `varcode` command annotates files without writing Python. Its subcommands
are `effects` (the default when none is given) and `genes` (lists the genes each
variant overlaps). Use `--output` or `-o` for CSV. Existing `--output-csv` commands still work.

```bash
varcode effects --genome GRCh38 --vcf variants.vcf --output effects.csv
varcode genes --genome GRCh38 --variant chr12 25245350 C T --output genes.csv
```

For SV/splice analysis with optional noncanonical ORFs:

```bash
varcode --genome GRCh38:81 --genome-fasta /data/GRCh38.fa \
  --vcf variants.vcf --extra-orfs all --output effects.csv
```

Use `--extra-orfs ms` to select ORFs with MS evidence. ORFdata chooses the
catalogues for the reference species and assembly. If some are not installed,
Varcode uses the installed ones, or none, and warns with the `orfdata` command
that installs the rest. CSV files containing extra ORFs include an `effect_json` column
so `EffectCollection.from_csv()` can restore the complete consequences.

Add [`--translation-start-sites-csv sites.csv`](created_orfs.md#compare-competing-starts)
to compare competing translation starts for each retained transcript path.
This uses the installed transcript sequences and runs offline. To compare
two models, see [optional TITER scoring](created_orfs.md#add-titer-context-scores).

Inputs can be combined and repeated: `--vcf`, `--maf`, `--variant`, and
`--json-variants`. `--genome GRCh38:93` pins Ensembl release 93;
`--genome GRCh38:2026_04` pins the April 2026 annotation, as in Python.
The commands differ from `load_vcf` in two ways:

- They load structural variants automatically.
- They skip records whose FILTER is not `PASS` or `.`, and report how many were
  skipped. Use `--include-filtered` to keep them.

Records on contigs missing from the annotation remain visible as failures with
a summary warning. Other annotation errors stop the command. `--skip-errors` continues and records
each failure in the output; see [continuing past errors](errors.md#continuing-past-errors).

## Coordinate conventions

Genomic positions are 1-based and ranges are inclusive. Specify variant alleles
on the reference genome's forward strand, even for genes on the reverse strand.
Protein/cDNA offsets exposed for Python slicing are 0-based. Structural records
also distinguish [junction coordinates from affected spans](sv_reference.md#alleles-coordinates-and-exports).

## Dependency versions

Varcode requires pandas 3, PyEnsembl 2.32.3+, gtfparse 3.0.2+ and ORFdata
0.44+, on Python 3.11 or later.

To upgrade an existing environment, use Python 3.11 or later and run:

```bash
pip install --upgrade varcode 'pyensembl>=2.32.3' 'gtfparse>=3.0.2,<4' 'pandas>=3,<4' 'orfdata>=0.44'
```

Environments shared with Topiary require Topiary 5.94.2 or later for its
gtfparse 3 support.

## Next steps

- [Effect annotation](effect_annotation.md): inspect results, sequences, and alternatives.
- [Sample-aware queries](genotype.md): filter a multi-sample VCF.
- [Structural variants](structural_variants.md): SVs, fusions, and observed RNA.
- [Germline and phasing](germline.md): use a patient's baseline and linked variants.
- [Troubleshooting](errors.md): check genome build, alleles, and sample names.

Detailed signatures and options are in the [API reference](api.md).


When embedding Varcode, call `add_variant_args(parser, include_skip_errors=False)`
to supply your own error switch. Set its destination to `skip_errors` to use
`collection_raise_on_error_from_args`. The separate `--skip-unannotated-contigs`
option remains available.
