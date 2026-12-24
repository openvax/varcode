# VariantCollection transforms

Transforms return a new variant collection without modifying the input.
Use them when you need to pair SV records or normalize indel coordinates;
ordinary `effects()` calls do not require a preprocessing pipeline.

## Common tasks

```python
from varcode import load_vcf
from varcode.transforms import combine_cis_snvs, left_align_indels, pair_breakends

variants = load_vcf("tumor.vcf", genome=81, parse_structural_variants=True)
paired = pair_breakends(variants)
normalized = left_align_indels(variants)
merged_mnvs = combine_cis_snvs(variants, sample="tumor")
```

Choose the operation you need; these are independent examples. Pairing reduces
the number of records and can change
[which partner's transcripts are annotated](#which-partner-gets-annotated).
Left-alignment depends on available reference sequence.

## `pair_breakends`

Merges MATEID-paired BND rows into a single combined
`StructuralVariant`, reducing the number of records.

A VCF can represent the same translocation event two ways:

| Caller pattern | Input rows | After `pair_breakends` |
|---|---|---|
| Manta / DELLY / SVABA / newer GRIDSS | Two BND rows linked by `MATEID` | One combined row, `source_variants=(a, b)` |
| Legacy `PARID` pair | Reciprocal IDs and exact reciprocal ALT positions and sides | One combined row |
| BreakDancer / CREST / older DELLY | One row, `SVTYPE=TRA`, `CHR2`/`END` in INFO | Pass-through, `source_variants=()` |
| GRIDSS unresolved single-end | One BND row, no `MATEID` | Pass-through |

Recognized reciprocal pairs become one variant per junction. Unpaired or
unsupported records pass through; a complex rearrangement may still require
several variants.

### Usage

```python
from varcode import load_vcf
from varcode.transforms import pair_breakends

vc = load_vcf("manta.vcf", genome="GRCh38",
              parse_structural_variants=True)
vc = pair_breakends(vc)

# Each combined variant carries both endpoints + provenance.
for v in vc:
    if v.is_structural and v.sv_type == "BND" and v.source_variants:
        bnd_a, bnd_b = v.source_variants
        print(f"{v.contig}:{v.start} <-> {v.mate_contig}:{v.mate_start} "
              f"from {bnd_a.short_description} + {bnd_b.short_description}")

effects = vc.effects()
```

### Pairing rules

Match reciprocal `MATEID` pointers within each file. Each ID must identify
one record and have one incoming pointer. Both records must describe the
same retained sides and compatible coordinates on the same assembly.
A missing mate, conflicting orientation or ambiguous match produces a
warning and leaves the calls separate. Pair each file before taking a
union that could discard duplicate records.

[VCF 4.5](https://samtools.github.io/hts-specs/VCFv4.5.pdf) uses `PARID`
for the partner across the original cut. Varcode preserves that label
separately. Legacy pairs using only `PARID` must have reciprocal IDs and
match both ends exactly.

When microhomology permits offset anchors, the reported confidence
intervals must support the offset. The combined `ci_start` and `ci_end`
span the reported offsets at their respective anchors. Inspect
`source_variants` for the input coordinates and intervals.

### Metadata merge

The combined variant's per-source metadata entry is built fresh:

| Field | Rule |
|---|---|
| `id` | A's ID (lex-earlier of the two). |
| `qual` | `min(A.qual, B.qual)` when both present. |
| `filter` | Union of FILTER tokens; `PASS` drops out if any non-PASS label appears. |
| `info` | A's values; `MATEID`/`PARID` removed (no longer meaningful); `paired_with` added pointing at B's ID. |
| `sample_info` | Per-sample: GT must match across A and B (raises on disagreement); other FORMAT fields taken from A. |
| `alt_assembly` | One populated -> use it. Both equal -> use shared. Both differ -> A's wins with warning. |

The strict-GT rule is intentional: both halves of a legitimate paired
BND describe the same biological event, so disagreement indicates
either a caller bug (asymmetric filtering, separate re-genotyping per
half) or a real analytical concern. The transform raises with both
row IDs and both GT values so the problem surfaces.

<a id="trade-off-one-partners-transcripts-post-collapse"></a>

### Which partner gets annotated

A VCF half-record owns its local locus. A paired BND uses the first
record in VCF ID order as its primary locus and includes gene and
transcript annotations at both ends. The combined variant keeps both
original records in `source_variants`, including after a collection JSON
round trip. A second derivative junction requires its own pair.

See [comparing DNA junctions](structural_variants.md#compare-dna-junctions)
for matching across caller IDs and shifted breakpoints.

## `left_align_indels`

On reference `CAAAAAG`, deleting an A at position 3 or 5 leaves the
same DNA. Both representations shift to position 2. To keep each
caller's metadata when they converge, load with `distinct=False`.

The transform checks the original REF, including VCF padding. A known
mismatch raises `ReferenceMismatchError`. Missing or ambiguous reference
coverage over the reported allele leaves the record in place.

### Usage

```python
from varcode import load_vcf, Genome
from varcode.transforms import left_align_indels

# Without installed reference DNA — exonic indels normalize,
# intronic/intergenic pass through unchanged.
vc = load_vcf("tumor.vcf", genome="GRCh38")
vc = left_align_indels(vc)

# Full coverage — every indel normalizes.
g = Genome(81, fasta="/path/to/GRCh38.fa")
vc = load_vcf("tumor.vcf", genome=g)
vc = left_align_indels(vc)
```

There is no `reference` parameter: `left_align_indels` reads bases via the
genome the variants already carry (see
[varcode.Genome](api_variants.md#varcode.Genome)). Coverage depends on which
genome shape was passed.
Native PyEnsembl reference DNA is also inherited when wrapping a configured
genome; see [reference genomes](api_variants.md#reference-genomes) for setup.

### Behavior

| Variant kind | Result |
|---|---|
| Pure SNV / MNV / complex (`ATG→GCC`) | Pass-through, `source_variants=()` |
| Already-canonical indel (no equivalent leftward position) | Pass-through, `source_variants=()` |
| Indel inside an exon, no FASTA | Shifts via transcript cDNA |
| Indel in homopolymer / STR repeat | Shifts to leftmost equivalent position |
| Indel in intron / intergenic, no FASTA | Pass-through (no reference coverage) |
| Indel in intron / intergenic, FASTA attached | Shifts via FASTA |
| Indel that starts exonic but would shift past the exon boundary, no FASTA | **Partial shift** — moves left until the boundary, sets `info["left_align_partial"] = True` |
| Indel at chromosome start | Shift bounded by `start > 1` |

### Metadata

Shifted variants carry:

- `source_variants = (original,)` — the pre-shift variant.
- Source-path metadata re-keyed under the shifted variant; the
  original key is removed.
- `info["original_start"]` — the pre-shift start position, for
  round-trip diagnostics.
- `info["left_align_partial"] = True` — set only when the shift was
  bounded by reference coverage (not by the reference disagreeing).
  Tells downstream tools that a chromosome FASTA might have shifted
  the variant further.

### Exporting shifted calls

JSON preserves the original record in `source_variants`, including its
input padding. To write the current placement of biallelic calls, use
`vcf_alleles(variant)` for a one-based `(POS, REF, ALT)` tuple or write a
complete VCF with the collection's metadata.

```python
from varcode import load_vcf, variants_to_vcf
from varcode.transforms import left_align_indels

calls = load_vcf("tumor.vcf", genome=g, distinct=False)
aligned = left_align_indels(calls)
with open("aligned.vcf", "w") as out:
    variants_to_vcf(aligned, aligned.metadata, out)
```

Keep `distinct=False` to preserve repeated rows. If a deletion starts at
base one, the writer pads with the following reference base. An unavailable
or ambiguous anchor, an incomplete ALT list or a multiallelic row requiring
independent shifts raises `ValueError` before any lines are written.

### Idempotence

Running `left_align_indels` twice produces the same result on the
second call — every variant is already at its canonical leftmost
position after the first call. Composes cleanly with `pair_breakends`
in either order; SVs and BNDs are not indels and pass through.

## `combine_cis_snvs`

Combines 2 or 3 pure SNVs that lie in the same CDS codon within a single exon
and are mutually in cis into one combined MNV `Variant`, reducing the number
of records while preserving full provenance (`source_variants`, `source_ids`,
`original_starts`, and `source_metadata`).

### Usage

```python
from varcode import VCFPhaseResolver, load_vcf
from varcode.transforms import combine_cis_snvs

vc = load_vcf("phased_tumor.vcf", genome=81)
merged = combine_cis_snvs(vc, sample="tumor")

# Or pass an explicit phase resolver (VCFPhaseResolver or MolecularPhaseResolver)
resolver = VCFPhaseResolver(vc, "tumor")
merged = combine_cis_snvs(vc, phase_resolver=resolver)
```

### Rules and safety guarantees

- **Explicit phase/sample scope**: Pass either `sample=` or `phase_resolver=`
  (never both, never neither). Phasing uses the resolver's allele- and
  sample-aware `in_cis` result, never raw `PS` equality alone.
- **CDS-relative codon frame**: Codon membership is computed from
  `spliced_offset - transcript.first_start_codon_spliced_offset` on each
  complete coding transcript, handling both strands and nonzero 5' UTRs.
- **No cross-intron MNV collapse**: Split codons spanning an exon-exon junction
  are left as separate SNVs rather than absorbing the intervening intron.
- **No lex-first transcript tie-breaking**: When overlapping complete coding
  transcripts disagree on codon membership (for example, dual-reading-frame
  loci such as `CDKN2A` p16INK4a vs p14ARF), the reduction is declined with a
  warning and all source SNVs pass through unchanged.
- **Reference-validated gap bases**: Codon positions 1+3 fill the intervening
  base via `reference_range` and verify every source SNV's `ref` against the
  reference. Missing or ambiguous (`N`) bases decline the merge.
- **Multi-sample and haplotype preservation**: Combinations that would drop an
  uncombined haplotype (e.g. `1/1` + `1|0`) or conflict with another sample's
  genotypes/phase in a multi-sample VCF are declined with a warning.
- **Same-position alternatives & idempotence**: Multi-allelic SNVs at the same
  position pass through unchanged; running `combine_cis_snvs` twice is
  idempotent.

<a id="the-contract"></a>
<a id="roadmap"></a>

## Extending transforms

For implementation rules and planned transforms, see
[Contributing](https://github.com/openvax/varcode/blob/main/CONTRIBUTING.md#writing-transforms).
See the [transform API](api_variants.md#variantcollection-transforms) for parameters.
