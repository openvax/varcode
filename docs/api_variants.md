# Variants and files API

Signatures for reference genomes, variants, genotypes, collection transforms,
file loaders and exceptions.
For examples, see [file loading](getting_started.md#load-a-file),
[sample queries](genotype.md), and [transforms](transforms.md).

## Reference genomes

### Pin an annotation release

Use the same reference string in Python's `genome=` argument and the CLI's
`--genome` option:

| Reference string | Assembly and annotation |
|---|---|
| `GRCh38:93` | Human GRCh38, numbered Ensembl release 93 |
| `GRCh38:2026_04` | Human GRCh38, annotation dated April 2026 |
| `GRCh37:2013_09` | Human GRCh37, historical annotation dated September 2013 |
| `ROS_Cfam_1.0:2020_10` | Dog ROS_Cfam_1.0, annotation dated October 2020 |

Selection is offline. Install the matching annotation before using it, for example:

```bash
pyensembl install --release 2013_09 --assembly GRCh37
varcode --genome GRCh37:2013_09 --vcf variants.vcf --output-csv effects.csv
```

Dates use `YYYY_MM`. An incompatible assembly/date combination or malformed
explicit date raises an error. An assembly name without a release selects the
most recent installed **numbered** release, or the newest numbered release
when none is installed. Selecting a release does not convert coordinates.

Historical dated datasets keep PyEnsembl's accession-based reference names
and cache directories. For example, `GRCh37:2013_09` has `genome.assembly ==
"GRCh37"` and `genome.reference_name == "GCA_000001405.14"`.

### Resolve chromosome names across readers

Use the names actually present in an annotation, BAM or FASTA. An exact match
wins; otherwise the resolver requires one unambiguous alias:

```python
from varcode import ContigResolver, resolve_contig_name, normalize_contig_name

result = resolve_contig_name("MT", ["chr1", "chrM"], reference_name="GRCh38")
assert result.status == "alias"
assert result.original_name == "MT"
assert result.resolved_name == "chrM"  # spelling to pass to the target reader

assert resolve_contig_name("MT", ["M", "chrM"]).status == "ambiguous"
assert resolve_contig_name("MT", ["MT", "chrM"]).resolved_name == "MT"
assert normalize_contig_name("chrUn_gl000216", reference_name="hg19") == "GL000216.1"
```

Under GRCh37/hg19, `chrM`/`M` (hg19's NC_001807) and `MT`/`chrMT` (the rCRS)
are different sequences, so the resolver never pairs one with the other. A BAM
or FASTA whose `chrM` is the rCRS, as in GENCODE's GRCh37, is told apart by
length: pass `contig_lengths=dict(zip(bam.references, bam.lengths))`. Without a
length a name is read by its spelling.

For many queries, build the index once with
`resolver = ContigResolver(bam.references, reference_name="GRCh38")`, then call
`resolver.resolve(variant.contig)`. For annotation lookup, supply
`genome.contigs()` and prefer `genome.assembly` as the reference name when it is
available; historical annotations can use accession-based `genome.reference_name`
values. The resolver does not open or download reference data itself.
When fetching alignments for an input variant, prefer `variant.original_contig`
so an exact source spelling wins even if another alias is also in the header.
The reference context selects spelling rules; it does not validate that the BAM
and annotation use identical sequences or coordinates.

| Status | Meaning |
| --- | --- |
| `exact` | The supplied spelling occurs in the target vocabulary. |
| `alias` | Exactly one target name shares the normalized spelling. |
| `ambiguous` | Multiple aliases match; `resolved_name` is `None`. |
| `missing` | No target name matches, including an empty target vocabulary. |
| `reference_unavailable` | Target names were supplied as `None`. |

`candidates` retains the selected name or sorted ambiguous names.
`normalized_name` is a comparison key, not necessarily a name in the target file.
Unresolved results provide `diagnostic` text without emitting warnings; aggregate
these by input source/contig when processing a cohort. Missing reference names
must not be interpreted as intergenic annotation or absence of RNA evidence.

Canonical chromosome case variants (`CHR1`, `CHRX`, `CHRM`, `CHRMT`) participate
in alias resolution. If both `1` and `CHR1` occur, querying `chr1` is ambiguous;
querying either exact name retains it. Custom/viral/decoy names remain available
as supplied, including the valid SAM reference name `0`. Accepting `0` in an
external vocabulary does not relax `Variant`/annotation validation. No `EBV` ↔
GenBank-accession synonym is inferred, and alternative loci are not mapped onto
their primary chromosomes. Genuine accession versions remain distinct.

Supported spelling rules include ordinary `chr` prefixes, `M`/`MT`/`chrM`/`chrMT`,
PyEnsembl case normalization (including yeast `Mito`), and accession-bearing
UCSC scaffold names. Explicit versions remain distinct: `KI270438.1` does not
match `KI270438.2`. Unversioned UCSC GL aliases require explicit GRCh37/hg19
context (also `b37`/`NCBI37`); the resolver never infers that context from the
available names. Unknown names remain eligible for exact matches.

These are spelling rules, **not sequence or coordinate equivalence checks**.
Callers must establish compatible references before using matched names.
The assembly-specific [UCSC hg19 alias table](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chromAlias.txt)
and [hg38 alias table](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chromAlias.txt)
even assign different sequence accessions to `chrM`, so under GRCh37 the
resolver still matches `chrM` to `MT` as a spelling while `Variant` refuses to
place a variant there unless told it is the rCRS (`chrm_is_rcrs`,
[annotation errors](errors.md#continuing-past-errors)). The
[NCBI sequence report](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/data-reports/genome-sequence/)
records names and accessions within a specific assembly. This API performs no
liftover and does not infer RefSeq/GenBank accession equivalence.

::: varcode.normalize_contig_name

::: varcode.resolve_contig_name

::: varcode.ContigResolver

::: varcode.ContigResolution

### Chromosome DNA

**Provide chromosome DNA once on your reference genome.** Varcode then uses it
for SV breakpoint windows, cryptic-exon searches, intron-retention products,
ncORF consequences and indel left alignment. Without chromosome DNA, exonic
consequences still work; outcomes needing unavailable intronic/intergenic bases
remain unresolved or unavailable.

Use the same assembly for the annotation, DNA and variant coordinates:

```python
from pyensembl import EnsemblRelease
from varcode import load_vcf

genome = EnsemblRelease(81, genome_fasta="/data/GRCh38.fa")
variants = load_vcf("variants.vcf", genome=genome, parse_structural_variants=True)
effects = variants.effects(extra_orfs="all")
```

Construction and rewrapping do not open or download native DNA. The first
read can index a local FASTA or decompress it into PyEnsembl's cache. For a
remote source, install DNA explicitly before querying:

```python
genome = EnsemblRelease(81, genome_fasta=True)
genome.download_genome_fasta()  # explicit, potentially large download
genome.index_genome_fasta()
```

Varcode requires PyEnsembl 2.30 or later. For a pre-opened FASTA reader, use
`varcode.Genome(native, fasta="/data/GRCh38.fa")`.
An explicit `Genome(native, fasta="/data/other.fa")` overrides native DNA;
the supplied reference must match the annotation assembly. Its contig names
may be the UCSC spellings of the annotation's: `hg38.fa` (`chr7`) serves
Ensembl GRCh38 (`7`). A name the FASTA lists is read as is; otherwise its one
spelling of that contig. For a genome ORFdata pins, such as T2T-CHM13v2.0,
ORFdata's contig table also pairs NCBI's accession names (`CP068277.2` is
`1`). A respelled mitochondrion is read only when it is the annotation's:
under GRCh37, a `chrM` of the rCRS length; under T2T-CHM13, only when the
file name says which mitochondrion it holds (see
[native references](native_references.md)). With `verify=True`, the default,
a FASTA that names none of the annotation's contigs triggers a warning. Such
a FASTA still serves variants on the contigs it does name. PyEnsembl's native
`genome_fasta` reads contigs by exactly the annotation's names.

Lookups behave as follows:

- Without DNA, `reference_base` and `reference_range` fall back to transcript
  cDNA and return `""` for uncovered positions.
- `sequence` reads only chromosome DNA. Configured native DNA preserves
  PyEnsembl's missing-DNA and invalid-interval errors, while unconfigured
  genomes return `""`.
- Explicit FASTA overrides retain their legacy permissive lookup behavior.
- Coordinates are 1-based inclusive, and returned bases are uppercase on the
  genomic plus strand.

When you pass a file path to `Genome`, wrappers that inherit the open reader
share ownership. You can close the original or let it go out of scope while
the other wrappers keep reading. The file closes when the last owner closes,
replaces its reader, or is collected. Varcode records relative paths when
you attach the file, so changing directories leaves copies and archive
output checks pointing to the same input.

The native PyEnsembl genome owns its reader. Calling `genome.close()` leaves
native and caller-provided readers open. Close those readers after all
wrappers that use them have finished.

The command-line equivalent is:

```bash
varcode --genome GRCh38:81 --genome-fasta /data/GRCh38.fa \
  --vcf variants.vcf --extra-orfs all --output-csv effects.csv
```

`--genome-fasta` works for VCF, MAF, individual variants and variant JSON.
All combined inputs must use one assembly. `--extra-orfs` is optional;
repeat an evidence selection (for example `--extra-orfs proteomics
--extra-orfs immunopeptidomics`) to include ORFs supported by either.

### Current dog reference

For variants called on **ROS_Cfam_1.0** (GCA_014441545.1), select the matching
dog annotation explicitly. Ensembl's current dog annotation is dated
**2020_10**, as verified on 2026-10-20; this is its build date, not the date
of the website release.

```bash
pyensembl install --release 2020_10 --species dog
varcode --genome ROS_Cfam_1.0:2020_10 --vcf ros_cfam_variants.vcf --output-csv effects.csv
```

```python
variants = load_vcf("ros_cfam_variants.vcf", genome="ROS_Cfam_1.0:2020_10")
```

For SV or intronic sequence analysis, install with `--with-genome-fasta`
and pass `EnsemblRelease("2020_10", species="dog", genome_fasta=True)` as
`genome=`, or supply a matching local FASTA. The complete genomic DNA download
requires additional disk space.

Keep CanFam3.1 calls on their original reference unless their coordinates and
alleles have been explicitly converted and validated. Selecting a new assembly
does not convert variants. Our [native dog benchmark](https://github.com/openvax/varcode/tree/main/tests/data/public_somatic)
uses published ROS_Cfam_1.0 calls; the historical CanFam3.1 comparison stays pinned.

::: varcode.Genome

### Reference sequence access

These helpers use one-based inclusive genomic coordinates and return
forward-strand sequence. An empty string means sequence is unavailable;
it does not establish that the queried region is absent.

::: varcode.genome_sequence.reference_base

::: varcode.genome_sequence.reference_range

## Variants

::: varcode.Variant

::: varcode.ExonContext

::: varcode.ExonBoundary

See [interpreting a structural call](structural_variants.md#interpret-a-structural-call)
for allele structure and breakend terminology. The
[transcript context examples](structural_variants.md#locate-a-variant-on-a-transcript)
cover small variants, mixed spans and complex calls.

::: varcode.VariantCollection

::: varcode.SpanningDeletionRecord

::: varcode.StructuralVariant

::: varcode.sv_allele_parser.parse_symbolic_alt

SV parsing raises `ValueError` for malformed consumed INFO fields, including
Boolean string fields, noninteger END values and incomplete or reversed
CIPOS/CIEND pairs. Valid signed confidence offsets are preserved on symbolic,
paired-breakend and single-breakend objects. Missing intervals remain `None`;
they are not converted to a claim of exact localization.

Direct parsing accepts the confidence pair for one ALT. The VCF loader selects
the corresponding pair from VCF 4.5 per-ALT vectors while retaining the complete
original INFO mapping and ALT indexes in metadata. Older shared two-value
intervals remain accepted. No source mapping is modified in place.

::: varcode.SV_TYPES

## Assembly liftover

Use a directed [ORFdata](https://github.com/openvax/orfdata) chain and
genomic FASTAs for both assemblies. Install a pinned chain once with
`orfdata.liftover.download_chain("GRCh37", "GRCh38")`. Loading a chain
checks the resource locally.

```python
from orfdata.liftover import load_chain
from varcode import Genome, load_vcf

calls = load_vcf("tumor.vcf", genome=Genome(75, fasta="GRCh37.fa"),
                 distinct=False, parse_structural_variants=True)
target = Genome(93, fasta="GRCh38.fa")
chain = load_chain("GRCh37", "GRCh38")
batch = calls.liftover(target, chain=chain)
for result in batch.results:
    if result.variant is None:
        print(result.original, result.status, result.reason)
target_calls = batch.mapped
```

The CLI writes a TSV with one row per allele, including failures.

```sh
varcode liftover --vcf tumor.vcf --source 75 --target 93 \
  --source-fasta GRCh37.fa --target-fasta GRCh38.fa \
  --chain GRCh37_to_GRCh38.chain.gz > placements.tsv
```

Coordinates are 1-based inclusive. Varcode trims shared flanks before
mapping. Reverse placements reverse complement both alleles. An insertion
maps the two adjacent bases flanking the cut and uses the lower target
coordinate as its anchor. Both flanks must agree with the target. Use
`left_align_indels` separately when comparing placements in repeats.

For aliases of the same assembly, omit the chain. Varcode validates the
unchanged coordinates against the target and reports `identity`. Across
assemblies, a successful `mapped` call needs one complete block placement
and matching target DNA. Inspect `unmapped`, `partial`, `ambiguous`,
`reference_unavailable`, `reference_mismatch` and `unsupported` results
before comparing callsets. Structural alleles and breakends need additional
junction and orientation checks and are unsupported. Original metadata
(including source-coordinate INFO fields) stays in the source convention.
No genotypes or annotations are rewritten for a new build.

::: varcode.LiftoverResult

::: varcode.LiftoverBatch

## Local DNA edits

Use `local_edit` to identify the replaced reference slice and the flanks that
remain on either side. A padded deletion after position 100 that removes
500 bases has the same representation as a symbolic deletion ending at 600.

```python
from varcode import (
    Variant, allele_junctions, allele_key, as_literal_variant, local_edit, parse_symbolic_alt,
)

literal = Variant("1", 100, "A" + "C" * 500, "A", genome=81)
symbolic = parse_symbolic_alt("1", 100, "N", "<DEL>", {"END": 600}, genome=81)
edit = local_edit(symbolic)
assert edit == local_edit(literal)
assert (edit.start0, edit.end0, edit.alt) == (100, 600, "")
left, right = edit.retained_flanks
assert (left.position, right.position) == (100, 601)
assert allele_key(symbolic) == allele_key(literal)
join, = allele_junctions(symbolic)
assert join.first == left and join.second == right
assert join.inserted_sequence == ""
assert as_literal_variant(symbolic, max_ref_bases=499) is None
```

`edit.alt == ""` means no inserted bases. `edit.alt is None` leaves the
replacement unknown. When `local_edit` itself returns `None`, inspect the
record's breakpoint confidence intervals and oriented junctions. No DNA
or RNA is fetched by `local_edit` or `allele_junctions`. The positions describe the declared reference. A caller
using a terminal flank must check that the base exists.

Use `allele_junctions` to include structural breakends. Each result preserves
the retained sides in traversal order. `join.reversed()` swaps the ends and
reverse-complements any intervening sequence.

Use `as_literal_variant` when you need a literal REF and ALT. With a budget
of 500 or more, the deletion above reads bases 101 through 600 from the
variant's genome. Missing or ambiguous reference DNA gives `None`. An
assembled insertion can be converted with a zero lookup budget. A converted
variant retains the original call in `source_variants`.

`EffectCollection.groupby_variant()` returns one representative record
per allele, preferring a live reference when available. Each effect retains
its own input. Query any encoding with `effects.effects_for_variant(call)`.
The DNA key assumes valid input on the named assembly. Gene and transcript
groups also use the annotation release. For a repeat-shifted edit or a
comparison involving several records, compare the realized DNA instead.

::: varcode.local_edit

::: varcode.LocalEdit

::: varcode.allele_key

::: varcode.allele_junctions

::: varcode.AlleleJunction

::: varcode.as_literal_variant

## DNA sequence equivalence

See [comparing haplotypes](structural_variants.md#compare-the-dna) for examples.

::: varcode.compare_variant_sequences

::: varcode.compare_junction_sequences

::: varcode.SequenceComparison

## Genotypes

::: varcode.Genotype

::: varcode.Zygosity

## VariantCollection transforms

::: varcode.transforms.pair_breakends

::: varcode.transforms.left_align_indels

::: varcode.transforms.combine_cis_snvs

## File loading

::: varcode.vcf.load_vcf

::: varcode.load_maf

::: varcode.load_maf_dataframe

## Writing VCF

::: varcode.vcf_alleles

::: varcode.variants_to_vcf

## Exceptions

::: varcode.InvalidContigError

::: varcode.ReferenceMismatchError

::: varcode.GenotypeConflictError

::: varcode.SampleNotFoundError

::: varcode.GenomeBuildMismatchError

::: varcode.HypothesisLimitError

## Capture targets

::: varcode.CaptureIntervals

## Shared variant defaults

Consumers can import `DEFAULT_ONLY_PASSING`, `DEFAULT_GERMLINE_WINDOW_BP`,
`DEFAULT_GERMLINE_OVERLAP` and `DEFAULT_RAISE_ON_ERROR` directly from
`varcode`. Use `varcode.cli.add_variant_args(parser, include_germline=True)`
and `varcode.cli.germline_context_from_args` to inherit CLI handling.
An omitted window is resolved when somatic loci are known. An explicit
`--germline-window-bp all` loads the entire normal. The error default
applies to `VariantCollection.effects`. Single-variant annotation remains strict.

Use `calls.filter_by_interval_list(path)` or `--interval-list panel.interval_list`
to filter primary calls. Supply a [Picard interval list](https://gatk.broadinstitute.org/hc/en-us/articles/360035531652-Intervals-and-interval-lists)
with a [SAM sequence dictionary](https://samtools.github.io/hts-specs/SAMv1.pdf)
and five tab-separated fields for contig, start, end, strand and name. Coordinates
are one-based and closed. Declare the assembly with `AS` or supply a dictionary
from the same assembly. Names within the file must match its dictionary.
Varcode resolves variant contig aliases, checks bounds and rejects missing contigs.
Known contig lengths must agree with any pinned assembly and with shared
contigs in an attached indexed FASTA. Without either source, the supplied
dictionary defines the lengths.

Coverage is the union of targets on either strand. Overlap requires at least one
affected base. Use `mode="contained"` or `--interval-mode contained` to require
all affected bases, including deletions and structural spans. Insertions test
both flanking bases. Breakends test each known anchor. A missing flank at a
contig edge or a missing mate prevents full containment. Confidence intervals
do not expand the called span. Filtering preserves source metadata.
