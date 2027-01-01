# Translation starts and competing open reading frames

## Compare competing starts

[ORFdata](https://github.com/openvax/orfdata/blob/main/docs/initiation-models.md)
compares possible translation starts on the complete spliced sequences that
Varcode predicts from DNA. This is opt-in. The conventional effect and its
priority stay intact. A gained or lost start can change access to downstream
starts even when their own flanking bases are unchanged.

Use `translation_start_sites(effect)` to stream one `TranslationStartSite` per
candidate on each transcript path. Use `compare_translation_start_sites(baseline, mutant)`
to inspect the full ORFdata comparison for one pair of spliced sequences.

For [BRCA2 c.67+3A>G](https://pmc.ncbi.nlm.nih.gov/articles/PMC4041856/),
inspect the exon-2 omission alongside the unchanged and unresolved paths.
The example uses Ensembl 81. It requires no alignments or external model weights.

```python
from pyensembl import cached_release
from varcode import (
    Variant, compare_translation_start_sites, compare_transcript_products,
    translation_start_sites, iter_transcript_outcomes,
)
from varcode.effects import StartLoss

genome = cached_release(81)
tx = genome.transcript_by_id("ENST00000380152")
effect = Variant("13", 32316530, "A", "G", genome=genome).effect_on_transcript(tx)
skip, = [o for o, path in iter_transcript_outcomes(effect)
         if o is not None and isinstance(o.effect, StartLoss)]
changes = compare_translation_start_sites(skip.baseline, skip.mutant)
lead = changes.leading_initiation.primary_offset
in_frame = changes.frame_preserving.best_offset
print(lead, in_frame, changes.canonical_output.direction)

for offset in (lead, in_frame):
    if offset is None:
        continue
    site = changes.pair_for_alt(offset)
    print(site.ref_offset, offset, site.alt_candidate.aa_length, site.route_changed)
    proposed = skip.mutant.translate_from(offset, start_codon=site.alt_codon)
    difference, = compare_transcript_products([proposed], normals=[skip.baseline]).paths
    print(difference.novel_residues)

unavailable = [row for row in translation_start_sites(effect) if row.status == "unavailable"]
```

For this path, ORFdata's default model gives the following predictions.

| Question | Result |
|---|---|
| Which start is provisionally favored? | c.323 at mutant offset 449, yielding 12 amino acids |
| Which start preserves the original frame? | c.370 at mutant offset 496, yielding 3,295 amino acids |
| How do the two local AUG scores change? | Both stay the same. The annotated start is missing upstream. |

Inspect `changes.leading_initiation.alternative_offsets` and
`changes.frame_preserving.alternative_offsets` when several starts compete.
`canonical_output` describes a predicted direction with reasons. It cannot
establish abundance, decay, or absence of translation. A missing Noderer
score means the model could not score that context. The start can still be
a candidate. Include other compatible normal products for peptide screening.

Run the same comparison from the command line with a separate site file.

```bash
varcode effects --genome GRCh38:81 --variant 13 32316530 A G \
  --output effects.csv --translation-start-sites-csv sites.csv
```

- `effect_index` is the zero-based data row in the effects file after any
  filters. `path_index` is the zero-based position in
  `iter_transcript_outcomes(effect)`. Each phase and splice alternative
  keeps its own index. Filtering to coding effects can exclude leader changes.
- Start and stop offsets give the first base of each codon on the respective
  spliced sequence. Each `*_bases` field lists three one-based genomic origins
  in transcript order, separated by `|`. A dot marks an inserted base.
  A partner-derived start can be absent from the host and present in a
  normal partner isoform.
- `no_sites` indicates that the model found no candidate. `unavailable`
  records a missing pair or sequence, ambiguous placement, or unsupported
  translation. Loss of all exons can yield `empty_mutant_sequence`, while
  an unresolved sequence gives `missing_transcript_sequence`.
  Direct `compare_translation_start_sites` calls raise `ValueError` for these
  inputs. A repeated alternate copy can map to the same normal base. A base
  with several possible normal origins cannot be paired uniquely.
- The table streams all sites, including retained starts. Proteins are
  translated on request. The comparison uses the transcript's genetic
  code. Biological end completeness stays unknown unless supplied in
  `five_prime_complete` or `three_prime_complete` product evidence.

## Add TITER context scores

[TITER](https://academic.oup.com/bioinformatics/article/33/14/i234/3953962)
scores a longer sequence around a potential start. Install
`pip install 'varcode[titer]'` for the optional HDF5 reader. The 32 model
files are separate. ORFdata verifies their checksums before loading them.

```bash
varcode effects --genome GRCh38:81 --variant 3 36993548 A G \
  --output effects.csv --translation-start-sites-csv sites.csv --titer
```

Use `--titer` for the local ORFdata cache or `ORFDATA_TITER_WEIGHTS_DIR`.
For new scripts, use `--translation-start-sites-csv` in place of `--initiation-csv`.
To migrate from `--titer-weights-dir DIR`, set `ORFDATA_TITER_WEIGHTS_DIR=DIR`
and pass `--titer`. Use `--titer-download`
to allow ORFdata to fetch missing files into its cache. This also enables scoring. Without a TITER option the site CSV keeps its original columns.

In Python, reuse one scorer across effects. Continuing the BRCA2 example above,

```python
from orfdata.translation_initiation import titer_site_scorer

scorers = (titer_site_scorer(),)  # Local only. Use download=True to fetch missing weights.
paired = compare_translation_start_sites(skip.baseline, skip.mutant, extra_scorers=scorers)
print(paired.leading_initiation.model_conflicts)
print(paired.frame_preserving.best_offset)
for row in translation_start_sites(effect, extra_scorers=scorers):
    if row.effect == "StartLoss" and row.alt_start in (449, 496):
        print(row.alt_start, row.score_delta("titer_context"), row.route_changed)
```

| Mutant transcript | Candidate starts | Noderer reporter units | TITER context scores |
|---|---|---|---|
| MLH1 c.1A>G | c.89, c.103 | 51, 92 | 0.595583, 0.271155 |
| BRCA2 without exon 2 | c.323, c.370 | 100, 78 | 0.222911, 0.325485 |

The models favor different starts in both examples. The `leading_start`
field stays blank and `model_conflicts` explains the disagreement. The
original-frame starts remain c.103 and c.370, respectively.

The additional columns pair `ref_noderer` with `alt_noderer` and
`ref_titer_context` with `alt_titer_context`. The CLI uses sequence-only
AUG scores, without a codon prior. A TITER score requires 100 unambiguous
bases on each side and the standard genetic code. The
`titer_context_delta` column gives alternate minus baseline when comparable.
Missing values stay blank, with `titer_unavailable_reason` for an unscored
pair. At identical windows, [batch rounding](https://github.com/openvax/orfdata/issues/264)
can produce tiny nonzero differences. Neither score measures expression.

## Discover newly created starts

`discover_created_orfs` searches **paired RNA products** for newly created start
codons. It is opt-in and leaves the ordinary transcript consequences unchanged.
Use `extra_orfs=` to annotate supplied reference ORFs, including ORFs on noncoding
host transcripts; discovery answers the separate question of a newly created
initiation hypothesis.

```python
from pyensembl import cached_release
from varcode import Variant, ORFDiscoveryPolicy, discover_created_orfs

genome = cached_release(95)
transcript = genome.transcript_by_id("ENST00000304494")
variant = Variant("9", 21974861, "C", "A", genome=genome)
effect = variant.effect_on_transcript(transcript)
report = discover_created_orfs(effect, policy=ORFDiscoveryPolicy(
    start_codons=("ATG",), max_scan_bases=100_000,
    max_protein_length=1_000, max_candidates=32, max_products=256,
))
for assessment in report.assessments:
    print(assessment.status, assessment.reasons)
for candidate in report.effects:
    print(candidate.transcript_id, candidate.discovered_orf.start,
          candidate.mutant_protein_sequence)
```

This is the published **CDKN2A c.-34G>T** allele (genomic forward-strand C>A on
GRCh38). It creates an upstream AUG. Its conditional peptide is
`MGRAGSGRRGAAWSRRRGAAWSLRLTGWPRPRPGVG`, independently reproduced from
**NM_000077.4**. The Ensembl and RefSeq RNAs have different 5' extents but the same
new coding sequence. [Liu et al., 1999](https://doi.org/10.1038/5082) established
the initiation defect experimentally; this function does not infer the measured
reduction in canonical translation or treat the entire predicted peptide as an
observed patient peptide.

## Translate a proposed start

For [MLH1 c.1A>G](https://pmc.ncbi.nlm.nih.gov/articles/PMC4041856/), the
annotated start changes from ATG to GTG. Two downstream ATGs are present
in both sequences. Inspecting only newly created starts would miss them.

```python
from pyensembl import cached_release
from varcode import Variant, iter_transcript_outcomes, product_coordinate_map

genome = cached_release(81)
tx = genome.transcript_by_id("ENST00000231790")
effect = Variant("3", 36993548, "A", "G", genome=genome).effect_on_transcript(tx)
(outcome, path), = iter_transcript_outcomes(effect)
normal, mutant = outcome.baseline, outcome.mutant
offsets = product_coordinate_map(normal, mutant)
assert offsets[216:219] == ((216,), (217,), (218,))
assert mutant.cdna_sequence[216:219] == "GTG"

short = mutant.translate_from(304)  # c.89
long = mutant.translate_from(318)   # c.103
assert short.protein_sequence == "MLSKR"
assert long.protein_sequence == normal.protein_sequence[34:]
assert long.evidence["stop_codon_offset"] == 2484
```

Each product answers what the sequence would encode **if** translation
started there. A nonstandard initiator can be proposed explicitly with
`mutant.translate_from(216, start_codon="GTG")`. The resulting protein
does not establish which start is used or how much protein is produced.
Use [normal product comparisons](structural_variants.md#compare-transcript-products)
to check residues and peptides against compatible normal isoforms.

- Iterate over all `(outcome, path)` pairs when phase, splicing or fusion
  partners vary. The path retains the original candidate evidence. An
  unavailable pair yields `None` for the outcome. An unresolved hypothesis
  can also have `None` for its cDNA. Skip translation in either case.
- Start and stop offsets count from zero on the spliced cDNA, including
  the leader. The stop offset points to the first base of the stop codon.
  A missing stop gives a partial protein. Inspect
  `mutant.base_origins[start:start + 3]` for the three genomic bases,
  including starts crossing a splice or fusion junction. Genomic positions
  are one-based and retain the strand.
- Each map entry lists every matching normal cDNA offset. An empty tuple
  means no match in this baseline. `None` means the mapping is uncertain.
  A fusion is paired with the host transcript. Check the other partners
  before calling any sequence novel.

## Common effect fields and the new model

Each candidate is a `varcode.effects.StartGain` with the normal host identity and
sequence accessors. The focal fields distinguish a new initiation hypothesis:

| Field | Meaning |
|---|---|
| `reference_transcript`, `transcript_id`, `gene_id` | Original host RNA and gene |
| `baseline_transcript`, `mutant_transcript` | The actual paired RNA sequences |
| `original_protein_sequence` | `None`: baseline initiation in this frame is unassessed |
| `mutant_protein_sequence` | Conditional peptide, possibly a marked prefix |
| `modifies_protein_sequence` | `None`: the candidate does not establish translation |
| `orf` | `None`: discovery has not supplied a reference ORF |
| `discovered_orf` | Mutant start/end, origins, genetic code, termination and context |
| `hypothesis`, `source_evidence`, `discovery_policy` | Phase, provenance and search assumptions |

Offsets and intervals on the mutant RNA are zero-based and half-open. An `end`
includes the stop codon when one is present. `termination` is `observed_stop`
(a stop in the sequence under the selected genetic code), `sequence_boundary`,
`protein_length_limit`, or `ambiguous_sequence`. The latter three retain a
conditional peptide prefix and do not claim a complete protein.

Kozak context records available flanking sequence. It is neither a probability
nor an exclusion threshold. Even a start at supplied offset zero has unknown
biological 5' completeness. Accepted non-AUG codons can be requested explicitly;
conditional initiation supplies methionine, while subsequent codons use the
reference genetic code. Known recoded transcripts require an explicit model.

## Scope, limits and mapped RNA

`report.complete` means every supplied product was searched under the declared
policy. It does not mean the transcriptome or every possible ORF was searched.
Inspect every assessment, including those with no candidates:

- `complete`: every triplet in this supplied RNA was assessed under this policy.
- `bounded`: a scan, candidate or product limit left part of the search unassessed.
- `partial`: sequence or ancestry ambiguity prevents a complete assessment.
- `unavailable`: required paired sequence, ancestry or host reference is missing.

Existing transcript-model phase and splice hypotheses are retained separately.
An unchanged start shifted by an insertion is excluded using its mapped ancestry.
A new junction or newly included RNA segment can create a start candidate.
Neither hypothesis ranking nor phase mass is a translation probability.

`discover_created_orfs_in_products(baseline, mutant, ...)` accepts two
`RealizedTranscriptProduct` objects, including mapped products of a noncoding
host. Both must identify the same host/reference. Their `evidence.base_origins`
contains one `(contig, one_based_position, strand)` or `None` per nucleotide.
The ordinary engine's `genomic_positions` are also accepted. `None` is unknown
unless its offset appears in `inserted_base_offsets`. If both products have
inserted/unmapped sequence, new adjacency cannot always be established; the
report retains that ambiguity. No sequence alignment guesses missing origins.

The initial adapter requires existing paired products. Legacy `fast` results,
ordinary noncoding results without materialized RNA, partial observed RNAs,
unmapped nonlocal structural products and hosts without a Genome return explicit
unavailable assessments. Supplied reference ORFs still use the existing ORF
annotation engine. This bounded addition leaves the broader partial-product and
discovery work in [#583](https://github.com/openvax/varcode/issues/583) open.

## Export

```python
from varcode import EffectCollection, ORFDiscovery, to_proteome

restored = ORFDiscovery.from_json(report.to_json())
effects = EffectCollection(report.effects)
effects.to_csv("created-orfs.csv")
proteome = to_proteome(effects)
proteome.save("created-orfs.json.gz")
```

Native JSON/pickle and CSV archives retain the candidate model, paired RNA,
policy, hypothesis and pinned reference. CSV requires its `effect_json` column;
canonical reannotation cannot reconstruct a discovered frame. Proteome entries
are labeled `nc_orf` / `variant_created` and carry start/stop completeness.
Preserve the full discovery report as well: exporting only its effects omits
empty and unavailable assessments.
