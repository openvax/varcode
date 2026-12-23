# Shared glossary for Varcode, Isovar, Topiary and Vaxrank

A **path-specific consequence** describes what changes given a transcript
path, a chromosome copy and a baseline. A single DNA call can have several
possible paths. Several edits can contribute to one path. An RNA assembly
can establish a path without identifying a DNA cause.

| Term | Meaning | Responsible library and API |
|---|---|---|
| Genomic variant | DNA allele or rearrangement with its reference, source records, oriented breakends and genotype where available | Varcode `Variant`, `StructuralVariant`, `VariantCollection` and `GermlineContext` |
| Transcript path | Ordered, oriented source segments and edits in transcript order. A fusion joins genes on one path. | Varcode `MutantTranscript`, `ReferenceSegment` and `TranscriptEdit` describe the hypothesis. [Isovar](https://github.com/openvax/isovar) assembles RNA and assesses support, including phase via `IsovarReadPhasing`. |
| Protein product | Translation of a path under stated initiation and frame assumptions, possibly incomplete | Varcode `RealizedTranscriptProduct`, `translate_from` and `ProteinCompleteness` |
| Protein consequence | Residues or adjacencies that differ from a specified set of normal products | Varcode `transcript_consequence`, `ProductComparison` and `ProductDifference.altered_protein_intervals` |
| Target interval | Fragment-relative location used to test whether a peptide covers a change | [Topiary](https://github.com/openvax/topiary) projects effects with `fragment_from_effect`, enumerates peptide windows on `ProteinFragment` and predicts binding. |
| Antigen decision | Admission or exclusion under sample-specific evidence and selection criteria | [Vaxrank](https://github.com/openvax/vaxrank) applies selection policy and ranks `VaccinePeptide` candidates. |

**Evidence belongs to the claim it supports.** A [VCF breakend](https://samtools.github.io/hts-specs/VCFv4.5.pdf)
describes a genomic adjacency. Splicing can produce different mature RNA
junctions. [SLC45A3–ELK4](https://doi.org/10.1158/2159-8290.CD-12-0042)
illustrates a fusion RNA produced by cis-splicing without a corresponding
DNA rearrangement. Reads across one junction establish neither the full
transcript nor its translation. Keep unresolved alternatives, source records,
sample and fragment identifiers, conflicts and missing coverage with each
observation. See [RNA phase from Isovar](phasing.md#rna-phase-from-isovar).

## Path-specific consequences

Use [`transcript_consequence`](api_effects.md#varcode.transcript_consequence)
for one proposed chromosome copy at a time. The result contains the exact
baseline products in `normals` and a single comparison in `paths`. The
comparison retains the alternate `product` and its `source`. There is no
read collection or choice of expressed isoform.

### Holding the exon path fixed

Pass an annotated transcript to compare both copies with the same exon
omissions. Exon numbers start at one in [transcript order](https://www.gencodegenes.org/pages/data_format.html).
Use literal exonic alleles on the chosen copy. Put inherited alleles in
`germline_variants` so they enter both products. For uncertain phase, keep
separate hypotheses from `effects()` or `germline_transcript_products`.

```python
from pyensembl import cached_release
from varcode import Variant, transcript_consequence, compare_transcript_products

tx = cached_release(81).transcript_by_id("ENST00000357162")  # VPS13B
snv = Variant("8", 99013811, "C", "G", genome=81)
fixed = transcript_consequence(tx, variants=[snv], skip_exons=[3])
change, = fixed.paths
assert change.altered_protein_intervals == ((7, 8),)
assert change.novel_junctions == ()

# Compare that same product against an intact normal instead.
intact = transcript_consequence(tx).normals
combined, = compare_transcript_products([change.product], normals=intact).paths
assert combined.altered_protein_intervals == ((7, 8), (49, 49))
```

The CLI holds the path fixed when given phased edits. Without `--variant`,
it compares the omission with intact isoforms of the gene. Use the Python
API to specify which inherited alleles are in cis with the edits.

```bash
varcode compare-products --release 81 --transcript ENST00000357162 \
    --variant 8 99013811 C G --skip-exons 3
```

On the [synthetic TXA control](https://github.com/openvax/varcode/blob/main/tests/test_unified_haplotype_isoform_model.py),
`1:202 A>C` changes residue 10. With `skip_exons=[2]` the allele has no
retained site. The proteins agree and the allele appears in
`change.product.evidence["skipped_variants"]`. Comparing the skipped product
against intact TXA instead identifies the new bond at 10.

### Ordered segments and supplied sequences

For a rearranged path, compare with the intact normal products of each
participating transcript. The following function reproduces the TXA/TXB
fixture with its two transcript objects. Offsets are zero-based and
half-open in each source cDNA. A minus segment reverses and complements
its source slice.

```python
from varcode import MutantTranscript, ReferenceSegment

def fusion_consequence(txa, txb):
    path = MutantTranscript.from_segments([
        ReferenceSegment(txa, 0, 30),
        ReferenceSegment(txb, 30, len(txb.sequence)),
    ])
    inherited = Variant("1", 108, "C", "T", genome=txa.genome)
    somatic = Variant("2", 347, "A", "G", genome=txb.genome)
    result = transcript_consequence(
        path, variants=[somatic], germline_variants=[inherited])
    assert result.paths[0].altered_protein_intervals == ((10, 10), (35, 36))
    return result
```

The protein boundary `(10, 10)` is a bond between familiar residues. A peptide
must straddle it. The residue interval `(35, 36)` includes residue 35. The
intervening residues have no target. These coordinates precede any trimming
or windowing by Topiary. A split codon or shifted frame can instead yield
a nonempty interval. Read `ambiguous_residues`, `ambiguous_junctions` and
`product.evidence["start_codon_offset"]` when translation is uncertain.

Use `MutantTranscript.from_sequence` for an external sequence. Supply its
host as `reference_transcript` and carry `base_origins` in evidence, one
`(contig, one_based_position, strand)` or `None` per cDNA base. Mark known
insertions in `inserted_base_offsets`, partial observations with
`partial_sequence=True`, and a justified initiation site with
`start_codon_offset`. Preserve partner slices in `reference_segments` when
constructing a multi-transcript model. Sequence alone cannot identify a
partner or frame.

The original model stays in `product.evidence["source_path"]`. Supplied
alleles are checked at their mapped sites. Existing alternatives appear in
`already_present_variants` and are applied only once. An existing indel
requires mapped flanks. Conflicting spellings raise an error. An incomplete
map or a partly retained edit can leave `unresolved_variants`. A missing
placement on an incomplete path cannot establish exon skipping.

### Keeping DNA alternatives

```python
from varcode import iter_transcript_outcomes

def consequences(effect):
    for outcome, candidates in iter_transcript_outcomes(effect):
        yield candidates, None if outcome is None else transcript_consequence(outcome)
```

The classified outcome keeps its phase, candidate evidence and paired
baseline. Other fusion partners contribute their intact normal copies
with compatible inherited alleles. Archive the DNA prediction with
`effect_to_json`, restore with `effect_from_json` and replay the same
iterator. Interpret any RNA-derived model separately. Retain the original
predictions even when observed RNA suggests a different path. Equal proteins
may come from different paths. [Compare products](structural_variants.md#compare-transcript-products)
with an explicit normal panel and use `groups("protein")` to group indices
without discarding the contributing paths.

## Integration boundaries

Splice, phase and structural hypotheses are not exhaustively enumerated
([#259](https://github.com/openvax/varcode/issues/259),
[#423](https://github.com/openvax/varcode/issues/423)). A partial protein
can leave the downstream consequence unknown. A DNA-only fallback remains a
prediction. Candidate ordering gives no measure of RNA support.

See [Isovar reconstruction and reconciliation](https://github.com/openvax/isovar/blob/master/docs/library-responsibilities.md),
[Topiary target projection](https://github.com/openvax/topiary/issues/808)
and [Vaxrank candidate evaluation](https://openvax.github.io/vaxrank/library-responsibilities/)
for current handoff coverage. Install compatible releases together and run
`python -m pip check` in the target environment. Verify the specific
workflow separately. The [Varcode changelog](changelog.md) records
version-specific changes.
