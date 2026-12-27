# Structural variant annotation

Structural variants (SVs) are deletions, duplications, inversions,
insertions, copy-number changes, and breakends (translocations and other novel
junctions). Load them with an explicit VCF option, then use the same
`effects()` interface as for small variants.

## Basic usage

```python
from varcode import load_vcf

variants = load_vcf(
    "structural_variants.vcf",
    genome=81,  # GRCh38; use the annotation chosen for your input
    parse_structural_variants=True,
)
effects = variants.effects()
for effect in effects:
    if getattr(effect.variant, "is_structural", False):
        print(effect.variant.short_description, effect.format_summary("compact"))
        print(effect.mutant_protein_sequence)  # may be None
```

Without `parse_structural_variants=True`, Varcode warns when it skips symbolic
alleles, breakends and recognized sequence-resolved SVs.
[Reference setup](getting_started.md#reference-data) explains the genome argument.

For `REF=N`, `SVTYPE=INS` and a sequence ALT, the
[Severus VCF writer](https://github.com/KolmogorovLab/Severus/blob/main/severus/vcf_output.py)
puts the full insertion in ALT. Varcode preserves that sequence in
`alt_assembly`, including a leading N. [pbsv](https://github.com/PacificBiosciences/pbsv)
can instead include a [VCF padding base](https://samtools.github.io/hts-specs/VCFv4.2.pdf).
For example, `REF=N`, `ALT=NGAT` and `SVLEN=3` give an assembly of `GAT`.
Varcode keeps the entire ALT if the length is missing, imprecise or inconsistent
with padding, or if the caller declares a placeholder convention through
`##source` or `SVMETHOD`. The raw ALT and `start == end == POS` are preserved.

[pbsv 2.0.1](https://github.com/PacificBiosciences/pbsv/blob/v2.0.1/README.md#known-issues)
can take the shared padding base from POS+1. In structural mode, a
concrete single-base REF shared with ALT, `SVTYPE=INS`, `END=POS` and
`SVLEN=len(ALT)-1` identify this representation in a pbsv 2.0.1 file.
Varcode checks that REF at `info["ref_start"]` (POS+1) during sequence
comparison and inserts `ALT[1:]` immediately after POS. Contradictory
length or endpoint fields raise `ValueError`. The original alleles are
preserved. With structural mode off, concrete insertions retain ordinary
trimming and lack the caller-specific padding position.

Some pbsv 2.0.1 deletions put the complete deleted sequence in REF and
repeat its first base in ALT. When `END - POS == -SVLEN == len(REF)`,
structural mode preserves those alleles and deletes positions POS+1 through
END inclusive. If only one of END and SVLEN supports that span, loading
raises a `ValueError`. An ordinary left-padded VCF deletion has one fewer
deleted base than the length of REF.

The [Sniffles 1 writer](https://github.com/fritzsedlazeck/Sniffles/blob/1.0.11/src/print/VCFPrinter.cpp)
can put the deleted sequence in REF and a placeholder N in ALT. For these
deletions Varcode uses the reported END, even when the length of the read
sequence differs from the genomic span. This requires a Sniffles 1 or
SURVIVOR 1 method or source, a multi-base REF and `SVTYPE=DEL`.

Varcode describes calls such as `<DEL/INV>`, `<INVDUP>` and `DUP/INS`
with a literal ALT as **complex variants**. SURVIVOR sometimes reports
a simpler SVTYPE than the original ALT. Read both `original_alt` and
`info["svtype"]` when present. Even a literal sequence can leave its
placement unknown. In that case the coding consequence is `Unresolved`
and the summary explains why with “Allele structure unknown.”

Batch annotation warns and returns `Failure` for primary contigs absent
from the annotation. To exclude those records before annotation, call
`variants.on_annotated_contigs()` or pass `--skip-unannotated-contigs`.
A missing mate alone leaves the primary breakend available for annotation.

## Interpret a structural call

A caller's **event description** names a proposed change, such as an
inverted duplication. To compare callers, first ask which parts of the
allele each record specifies.

| Term | What it tells you |
|---|---|
| Breakpoint location | Where a reference segment ends or begins. `breakpoints` reports contigs and 1-based positions. |
| Breakend orientation | Which side of the breakpoint is retained. `Breakend.keeps` is left, right or unknown. |
| Adjacency | Which two breakends are joined. Each pair in `junctions` represents one novel DNA adjacency. |
| Allele structure | The order, orientation and number of copies of the segments that make up the allele. |
| Allele path | One proposed traversal of those segments, including any inserted bases. |
| Allele sequence | The DNA bases obtained by following that path. |

The [VCF specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf)
describes a novel adjacency using two breakends. A complex call can
report two breakpoint locations while leaving their orientations or
pairing unknown. An empty `junctions` tuple for such a call means Varcode
could not infer an adjacency.

**Transcript context** locates the call relative to a reference
transcript's exons and introns. **Transcript structure** describes which
segments a transcript contains and how they are spliced. Compare the
resulting RNA bases for **transcript sequence** identity and the translated
amino acids for **protein product** identity. Different transcripts can
encode the same protein. A predicted product alone cannot establish
expression.

## Locate a variant on a transcript

Call [`exon_contexts()`](api_variants.md#varcode.Variant.exon_contexts) on a
small variant or an SV. Each [`ExonContext`](api_variants.md#varcode.ExonContext)
describes one reference transcript at one locus. This example uses the
reported bounds of HCC1395 call 7619 in VPS13B on GRCh38. The compound
ALT is illustrative. Only the bounds are needed to locate the call.

```python
from varcode import Variant, parse_symbolic_alt

call = parse_symbolic_alt("8", 99034445, "N", "<DEL/INV>", {"END": 99034464}, genome=81)
assert call.breakpoints == (("8", 99034445), ("8", 99034464))
assert call.junctions == ()
context = next(c for c in call.exon_contexts()
               if c.transcript.id == "ENST00000357162")
assert context.locus_kind == "reported_span"
assert context.is_intronic and not context.is_exonic
assert context.distance_to_nearest_exon == 3959
assert [(e.start, e.end) for e in context.flanking_exons] == [
    (99013760, 99013935), (99038423, 99038566)]
assert [(b.exon_number, b.position) for b in context.upstream_boundaries] == [
    (2, 99013935), (1, 99013347)]
assert [(b.exon_number, b.position) for b in context.downstream_boundaries[:2]] == [
    (3, 99038423), (4, 99096312)]
```

[Isovar](https://github.com/openvax/isovar/issues/902) can start with
exons 2 and 3 and check exon 4 if reads suggest a skip. Either side can
move independently. The two lists describe possible search locations.
An exon 2 to 4 join remains hypothetical. Varcode does not fetch reads,
pair the candidates or choose a splice product.

A deletion can touch both an intron and an exon. The first base in this
padded allele is retained.

```python
deletion = Variant("8", 99038420, "AAGGA", "A", genome=81)
context = next(c for c in deletion.exon_contexts()
               if c.transcript.id == "ENST00000357162")
assert context.is_mixed
assert context.intronic_intervals == ((99038421, 99038422),)
assert context.exonic_intervals == ((99038423, 99038424),)
edge = context.downstream_boundaries[0]
assert (edge.exon_number, edge.position, edge.keeps) == (3, 99038425, "right")
assert edge.exon == context.overlapping_exons[0]
```

- Each interval is one-based and inclusive, with the lower coordinate
  first. Intervals and exon objects follow transcript order on either
  strand. A span includes every intervening exon and intron, even when
  both endpoints lie in introns. External sequence is excluded.
- `upstream_exon` and `downstream_exon` are the nearest exons outside
  the span. Each can be `None`. `overlapping_exons` contains the exons
  that intersect the span.
- Each [candidate boundary](api_variants.md#varcode.ExonBoundary)
  gives the exon, its number from the transcript's 5′ end and the
  retained genomic base closest to the change. `keeps="left"` includes
  the exon through that base and `"right"` includes it from that base on.
  Upstream keeps right on a reverse transcript. Both lists run from
  nearest to farthest. A missing or discarded side gives an empty tuple.
- A split exon can contribute to both lists. A fully deleted exon
  contributes to neither. An explicit tandem duplication can exit and
  re-enter the copied interval. For an inversion, an unspecified copy
  gain or a complex interval, the lists describe the outside pieces.
  See `allele_junctions()` for individual oriented DNA joins.
- An insertion is the cut after the anchor. It consumes no reference
  bases, so both interval tuples are empty. Check `is_exonic`,
  `is_intronic` or `is_splice_boundary` for its location.
- A paired breakend or symbolic translocation describes two separate
  anchor positions. A VCF half-record describes its local anchor. When
  orientation is unknown either side is a candidate at the reported base.
- The method returns an empty tuple for a null allele or no overlapping
  transcripts. An unannotated primary contig raises `InvalidContigError`.

The query preserves the allele's placement after shared bases are trimmed.
In repeats, equivalent indels can sit on different sides of an exon edge.
For consistent placement across callsets, run
[`left_align_indels`](transforms.md#left_align_indels) with the same
genomic FASTA first. Left alignment chooses a coordinate convention.
It cannot determine a unique breakpoint in a repeat.

## Compare transcript products

To keep a splice path fixed while changing an allele, or to include intact
partners in a fusion comparison, see [path-specific consequences](library_roles.md#path-specific-consequences).
The examples below show how to choose a different normal panel.

A new junction can join two familiar stretches of protein. Ask separately
whether the two bases are adjacent in any normal transcript, whether the
reading frame changes and whether the entire peptide occurs in a normal
protein. The answers can differ.

Take the VPS13B locus above. Suppose exon 2 joins exon 4. This example
uses Ensembl 81 and compares that prediction to the annotated path of
the same transcript. No RNA observation is assumed.

```python
from pyensembl import cached_release
from varcode import compare_transcript_products, transcript_product

tx = cached_release(81).transcript_by_id("ENST00000357162")
reference = transcript_product(tx)
skipped = transcript_product(tx, skip_exons=[3])
comparison = compare_transcript_products([skipped], normals=[reference])
path = comparison.paths[0]

assert path.absent_intervals == (((258, 402),),)
assert path.novel_junctions == (258,)
assert not path.novel_residues
assert not path.shifted_residues
assert len(path.peptides) == 8
assert [w.sequence for w in path.peptides if w.status == "shared"] == ["QDDHESCGS"]
window = path.peptides[0]
assert window.cdna_interval == (234, 261)
assert window.junctions == (258,)
assert window.novel_residues == window.shifted_residues == ()
```

Here exon 3 encodes 48 amino acids. The two flanking exons meet between
codons. Seven of the eight spanning nine-residue sequences are absent from
this one protein. One occurs elsewhere in it.

To compare all annotated isoforms of the gene, pass
`normals=map(transcript_product, tx.gene.transcripts)`. The CLI does this
for one hypothetical exon omission and prints JSON. The release matters
because different transcript starts change cDNA offsets.

```bash
varcode compare-products --release 115 --transcript ENST00000357162 --skip-exons 3
```

In Ensembl 115 the same cut is at cDNA offset 250. The gene has 24
annotated transcripts. Eight have translated products. One additional
coding transcript, ENST00000521559, lacks a mapped coding start and stop.
The seven unmatched peptides therefore remain ambiguous in this broader
comparison. The exact match remains shared. No result establishes
expression, tumor specificity, or absence from the rest of the proteome.

### What downstream RNA analysis can check

For the first peptide above, bases `[234, 261)` of the predicted cDNA
encode all nine residues. A downstream tool such as
[Isovar](https://github.com/openvax/isovar) can check the junction at 258
and coverage of those 27 bases separately. The last 24 bases of exon 2
and the first three of exon 4 would have to occur together to spell the
whole window. Evidence spanning just the join leaves part of it untested.
The CLI reports the two oriented genomic bases at each cut in
`junction_flanks`. In Python use `path.product.base_origins[257:259]`.
Coordinates there are one-based. Inserted or unavailable positions can be
`None`. A predicted reading frame alone cannot demonstrate translation.

The peptide's `novel_residues`, `ambiguous_residues` and `shifted_residues`
are half-open intervals **relative to the peptide**. Add `window.start` to
obtain protein offsets. A familiar stretch on each side of a new junction
can leave all three empty. A frameshift can change later windows that
do not cross the junction.

For a peptide absent from the available normal proteins,
`possible_encodings` lists pairs of normal index and cDNA start where
the codons would spell that peptide. This check scans all three forward
frames of each incomplete coding model using its genetic code. It uses
internal codon meanings and preserves stops. It neither selects a start
nor infers special recoding or an expressed reading frame. Check
`unresolved_normal_cdna` for missing, partial or ambiguous input sequences.
An empty hit list cannot rule out sequence outside the model.

### Choose the normal copies

To build the copies directly from one normal VCF, supply a
[germline context](germline.md). Here the exome covers only part of the
genome, so the comparison explicitly records sparse coverage.

```python
from varcode import Completeness, GermlineContext, germline_transcript_products

normal = GermlineContext.from_germline_vcf(
    "normal.vcf.gz", genome=tx.genome, distinct=False, completeness=Completeness.SPARSE
)
panel = [copy for t in tx.gene.transcripts
         for copy in germline_transcript_products(t, normal)]
candidates = germline_transcript_products(tx, normal, skip_exons=[3])
result = compare_transcript_products(candidates, normals=panel)
```

```bash
varcode compare-products --release 115 --transcript ENST00000357162 \
    --skip-exons 3 --germline-vcf normal.vcf.gz
```

The CLI reads the supplied single-sample VCF. Use a gene region including
all isoforms for large datasets. It defaults to sparse coverage. Specify
`--germline-completeness complete` only if absence implies a reference
genotype throughout the locus. JSON with a normal file has one entry per
candidate in `paths` and a `normal_copies` array indexed by `normal_matches`.
Without that file the command still returns one reference-based prediction.

This comparison holds splicing fixed for each supplied path. It accepts
fully called haploid or diploid genotypes for literal alleles inside
individual exons. The two sides of each phase set move together.
Independent blocks can yield several assignments. Within one transcript,
copies with the same `phase_assignment` belong together. An unsupported
edit, conflicting genotype or exceeded phase limit raises an error.
Use the DNA effect predictor for splice disruption and structural alternatives.

Read `ambiguity_reasons` with any partial result. `incomplete_germline`
means that even a match to a modeled copy is conditional.
`uncertain_phase` identifies a match that depends on the assignment. Two
residues can each occur on a normal copy in every assignment but occur
together on one copy in only some assignments. The window then stays
ambiguous and `normal_matches` lists the copies containing the whole peptide.
`unknown_residue`, `no_normal_translation` and `incomplete_normal_protein`
distinguish gaps in the candidate from gaps in the normal protein panel.

Pass all relevant patient haplotypes and isoforms. For a known chromosome
copy, `transcript_product(tx, variants=...)` takes literal, phased exonic
alleles. To use Varcode's paired predictions, collect the outcomes from
a [germline-aware prediction](germline.md). Each outcome adds its own
normal product automatically.

```python
outcomes = [o for candidate in effect.candidates for o in candidate.outcomes]
comparison = compare_transcript_products(
    outcomes, normals=other_normal_products, peptide_lengths=(8, 9, 10, 11))
for indices in comparison.groups("protein"):
    sources = [comparison.paths[i].source for i in indices]
```

A candidate without paired outcomes needs an explicit product and
normal panel. Use one locus and one reference annotation per comparison.
The caller selects compatible copies. Varcode does not infer phase from
sequence similarity. Only include the unmodified reference if it is a
relevant comparator. When no matched normal is available, label the
result as a comparison with reference isoforms.

### Read the differences

- Base and residue intervals are zero-based and half-open. A cut `k` falls
  between cDNA bases `k - 1` and `k`. A peptide spans it when its codons
  contain bases on both sides, including a cut inside a codon.
- `novel_bases` and `novel_residues` compare the letter and oriented genomic
  origin together. A new codon can encode an amino acid used elsewhere.
  `shifted_residues` uses the known normal coding frames. A shift can be
  mapped even if an incomplete normal makes the peptide ambiguous.
  `absent_intervals[i]` refers to offsets in normal product `i`. A missing
  interval can reflect exon skipping or reorientation. It does not identify
  a genomic deletion.
- `novel_junctions` reports new adjacencies, including both edges of a
  mapped insertion. The original sequences, positions and evidence remain
  on `path.product` and `path.source`. Read `path.product.base_origins`
  for contig, one-based position and strand in cDNA order. Unknown origins stay ambiguous.
- `peptides` includes changed windows, spans of new or uncertain junctions,
  phase-dependent matches and combinations absent from every supplied protein. Each peptide is
  tested as a whole at every position. `normal_matches` indexes matching
  proteins in `comparison.normals`. Partial or unavailable normal proteins
  block negative calls. An unknown reading frame gives no peptide windows.
- `groups("cdna")` and `groups("protein")` group predictions independently
  by exact sequence. Unknown or partial products stay separate. Indices
  preserve the original sources, even for identical sequences.
- [Isovar](library_roles.md) reconstructs expressed sequences and evaluates
  read support. Varcode compares supplied products and predicts consequences.
  Keep the native effect archive to retain hypotheses and recompute the
  comparison against other panels.

See the [product comparison API](api_effects.md#transcript-product-comparison).


## Compare DNA junctions

A translocation describes a genomic rearrangement. A fusion describes a
possible transcript product. Several splice paths can arise from a DNA
junction. A junction reported only in RNA can have an unknown genomic origin.

Use `allele_key` to group precise BNDs across caller IDs and traversal
directions. Varcode orders the two retained ends and reverse-complements
inserted DNA when it reverses the traversal. This also applies to exact
matched-normal overlap. A symbolic translocation with unknown intervening
DNA stays distinct from a known direct join.

Pairing can label a junction as a deletion, duplication or inversion.
The key still uses the original breakends. A direct deletion can also
match a literal deletion. A junction with inserted bases remains distinct
from a simple deletion, and one inversion junction describes only one
edge. Removing UCSC labels with `clone_without_ucsc_data()` keeps the
structural type, both endpoints, confidence intervals and sample calls.

For two precise placements within a repeat, compare the DNA between
common anchors. In this example, an A can come from either arm.

```python
from varcode import Genome, allele_key, compare_junction_sequences, parse_symbolic_alt

genome = Genome(81, fasta={"1": "GCAT", "2": "GATC"}, verify=False)
a = parse_symbolic_alt("1", 2, "C", "C[2:2[", genome=genome)
b = parse_symbolic_alt("1", 3, "A", "A[2:3[", genome=genome)
assert allele_key(a) != allele_key(b)
match = compare_junction_sequences(a, b, max_shift_bp=1)
assert match.status == "equivalent"
assert match.left_sequence == match.right_sequence == "CAT"
```

The bound limits reference reads on each arm. Matching needs identical
oriented DNA. An imprecise call, missing sequence, incompatible sides
or a shift beyond the bound yields `unresolved`. Compare all relevant
junctions separately for complex events. RNA and protein identity
require separate evidence.

## Compare the DNA

Use [`compare_variant_sequences`](api_variants.md#dna-sequence-equivalence)
to ask whether two descriptions produce identical forward DNA at one locus.
For example, a tandem copy of GTC and an insertion of TCG one base into
that interval give the same product.

```python
from varcode import Variant, compare_variant_sequences, parse_symbolic_alt

def reference(contig, start, end):
    return "AAGTCG"[start - 1:end]

dup = parse_symbolic_alt("1", 2, "A", "<DUP:TANDEM>", {"END": 5}, genome=81)
ins = Variant("1", 3, "", "TCG", genome=81)
result = compare_variant_sequences(dup, ins, sequence_provider=reference)
assert result.status == "equivalent"
assert (result.contig, result.start, result.end) == ("1", 2, 5)
assert result.left_sequence == result.right_sequence == "AGTCGTC"
```

The first allele path copies the reference segment GTC. The second inserts
TCG at a different position. Both give the allele sequence `AGTCGTC` over
the comparison interval. This match leaves the origin of the added bases
open. It makes no claim about splicing or translation.

For real data, omit `sequence_provider` to use the input genomes'
[reference DNA](api_variants.md#chromosome-dna). A custom reader receives
the annotation contig name and one-based inclusive coordinates. Return
forward DNA on that assembly, or an empty string if unavailable.
The comparison reads the entire span of the inputs. Group nearby edits
on one molecule before calling it.

Each side accepts a single variant or a group of edits in cis. An empty
side denotes the reference. For example, compare a proposed deletion
followed by an inversion with one replacement on the same reference.

```python
deletion = parse_symbolic_alt("1", 1, "A", "<DEL>", {"END": 2}, genome=81)
inversion = parse_symbolic_alt("1", 2, "A", "<INV>", {"END": 5}, genome=81)
replacement = Variant("1", 2, "AGTC", "GAC", genome=81)
result = compare_variant_sequences(
    [deletion, inversion], replacement, sequence_provider=reference)
assert result.status == "equivalent"
assert result.left_sequence == "AGAC"
```

Check `result.status`. A value of `different` means both products are
known and differ in length or bases. For `unresolved`, inspect
`result.reason`. This includes missing sequence, ambiguous bases remaining
in either product, overlapping edits on one side (including insertion
anchors), and uncertain breakpoints. The [VCF specification](https://samtools.github.io/hts-specs/VCFv4.2.pdf)
distinguishes a copy gain (`<DUP>`) from a tandem placement
(`<DUP:TANDEM>`). Only the latter specifies where the copy goes.

A raw `<DEL/INV>` record leaves the path ambiguous. The second example
tests one explicit hypothesis. A match alone cannot establish that
the sample carries it. Comparison leaves record identity, collection
deduplication, genotype and phasing unchanged.

## Internal inversions and splice alternatives

A precise inversion with both junctions strictly inside one coding
transcript exon can preserve that exon's splice boundaries. The DNA
annotator keeps the inverted interval in molecule order when that exon
is retained. It applies inherited substitutions to the patient copy
before reversing and complementing the interval. If that exon is skipped,
the inverted bases are absent from the spliced product.

For example, this CFTR model combines an inversion and a donor change on
one copy. The inherited substitution has unknown phase.

```python
from pyensembl import cached_release
from varcode import Variant, parse_symbolic_alt, predict_transcript_model_effect

genome = cached_release(81)
tx = genome.transcript_by_id("ENST00000003084")
inv = parse_symbolic_alt("7", 117531096, "N", "<INV>", {"END": 117531104}, genome=genome)
donor = Variant("7", 117531115, "G", "A", genome)
inherited = Variant("7", 117531100, "T", "A", genome)
effect = predict_transcript_model_effect((inv, donor), tx, germline_variants=(inherited,))
paths = [o for c in effect.candidates for o in c.outcomes]
assert {o.hypothesis.phase[0][1] for o in paths} == {"cis", "trans"}
```

Compare each outcome's `baseline` and `mutant`. Their evidence records
genomic positions in product order and translation completeness when
available. A missing sequence is unresolved. Competing hypotheses do
not demonstrate expression. RNA reconstruction belongs in Isovar.

This local projection requires an intact translation start outside the
inversion. Events crossing exon boundaries, imprecise calls, single
junctions and supplied assemblies retain structural handling. Overlapping
acquired edits need an explicit path. A conflicting inherited indel leaves
the cis product unresolved while preserving the trans alternative.

## Reading SV results

Varcode reports what an SV does to each transcript, not just the type of DNA
event. The event type is always available as `effect.variant.sv_type`
(`DEL`, `DUP`, `INV`, `BND`, ...); the effect class describes the consequence:

- **One clear consequence.** Local deletions and tandem duplications are
  modeled, translated, and classified like small variants: `StartLoss`,
  `Deletion`, `Insertion`, `FrameShift`, or another protein consequence.
  UTR-only edits keep `FivePrimeUTR` / `ThreePrimeUTR` labels when the protein
  is unchanged.
- **Several possible consequences.** When a breakpoint cuts an exon, or
  splice/motif alternatives exist, `.candidates` retains each consequence.
  Local layout results attach candidates to the preferred classified effect;
  existing junction/fusion builders can return a `StructuralVariantEffect`.
  See [alternative outcomes](effect_annotation.md#alternative-outcomes).
- **Gene fusions.** `GeneFusion` and `TranslocationToIntergenic`; see
  [fusion protein candidates](#fusion-protein-candidates).
- **Unknown.** Unmaterialized inversions, unspecified insertions/CNVs, and
  assemblies without a mapped CDS give `Unresolved` candidates. A deletion that
  contains a whole transcript, or cuts an incompletely annotated coding
  transcript, is `ExonLoss`.

For example, on CFTR (`ENST00000003084`, Ensembl 81), deleting exons 1–3 loses
the annotated start, deleting exon 5 yields an in-frame `Deletion`
(1480 → 1450 aa), and deleting exons 5–6 yields a `FrameShift` (171 aa).
Reading-frame classification uses the spliced edit, consistent with
[Ensembl's consequence definitions](https://www.ensembl.org/info/genome/variation/prediction/predicted_data.html).

Also note:

- The annotated start codon is mapped through the retained transcript
  segments; a downstream ATG that survives a deletion does not rescue a
  deleted start.
- Shared layout candidates retain phase and both baseline/mutant splice plans
  in their hypotheses, with full products in `outcomes`. Existing structural
  builders record `sv_type`, `splice_ambiguous`, `reference_splicing`, and
  `tandem_duplication` where applicable. `mutant_transcript` holds each
  comparison's modeled cDNA, translated protein, and evidence.
- A DNA rearrangement does not by itself establish a complete expressed fusion
  protein. Sequence may be unknown or partial; `None` is not an unchanged protein.
- Every `MutationEffect` exposes `.candidates` directly (empty tuple when bare)
  without requiring a wrapper class.

## Filtering by protein change

To drop SV effects known not to change the protein:

```python
retained = effects.drop_silent_and_noncoding()
# Require a positive prediction of protein change, excluding unknowns:
resolved_changes = effects.drop_silent_and_noncoding(keep_unresolved=False)
```

SV effects report `modifies_protein_sequence` and `modifies_coding_sequence` as
`True` (changed), `False` (unchanged), or `None` (unresolved). A changed CDS can
still encode the same protein. Comparisons use the transcript being annotated;
for a fusion, the 5′ partner supplies the initiation site.

For structural effects with multiple candidates (such as
`StructuralVariantEffect`), these flags cover the whole candidate set.
For ordinary classified effects, they describe that particular comparison.
The collection filter always considers all alternatives: any changed candidate
wins, followed by unknown, followed by unchanged. It retains the original
result with its evidence. Unresolved results are kept by default; a preferred
silent comparison does not hide a protein-changing alternative.

These flags describe existing predictions; they do not establish expression.
Partial BND fragments and assemblies without a mapped ORF stay unresolved.
So do partial observations (`protein_completeness` other than `start_to_stop`)
unless an in-frame reference anchor establishes a difference across the observed
codons (including across a junction, indel, frameshift, or inversion), or—on a
fusion's 3′ partner—an in-frame anchor on the 5′ partner establishes an
N-terminal fusion extension or an out-of-frame translation that cannot match
the 3′ reference. On the same transcript, codons upstream of the annotated
start (`k < 0`, such as an in-frame 5′ UTR ATG in a `partial_end` fragment)
stay unresolved because a partial observation does not establish upstream
initiation. The filter does not construct missing proteins or change the effect
class.

??? note "Selenocysteine and non-ATG start codons"
    Selenocysteine (`U` in the Ensembl reference protein) is encoded by UGA,
    which is decoded as Sec only with a SECIS element in the mRNA's 3′ UTR.
    Ensembl doesn't annotate SECIS positions. A fusion's stored protein reads
    Sec unless no selenoprotein 3′ UTR remains
    ([transcript models](transcript_models.md#selenocysteine)).

    For the flags, UGA is read as Sec where a model keeps the transcript intact
    from that codon through its 3′ end, and as a stop where no selenoprotein
    3′ UTR remains. Otherwise the protein flag is reported only if both
    readings agree, else `None`; for example, a partial 3′ UTR deletion leaves
    the protein unresolved. The coding flag compares CDS bases, which don't
    depend on how Sec is decoded.

    A start codon other than ATG counts as the initiator methionine, even
    though Ensembl writes CTG and TTG starts as `L`.

## Fusion protein candidates

For an annotated effect, inspect every compatible partner isoform rather than
only the protein on the first result:

```python
from varcode.effects import GeneFusion

for candidate in effect.candidates:
    fusion = candidate.effect
    if isinstance(fusion, GeneFusion):
        print(fusion.five_prime_transcript.id, fusion.three_prime_transcript.id)
        print(fusion.mutant_protein_sequence)  # None when unresolved
```

There is no candidate-count cap. Distinct transcript pairs remain separate even
when their predicted proteins match. The first candidate follows annotation
order, not measured likelihood. These are reference-isoform predictions, not
every possible splice/phase combination or evidence that a fusion is expressed.
See [fusion rules](sv_reference.md#fusion-partners).

## Which transcripts get annotated

`effects()` produces one effect per overlapping transcript, as for any
variant. What "overlapping" means depends on the SV:

| Variant | Transcripts annotated |
|---|---|
| Breakend record (`BND`) | The local breakpoint for a half-record, both loci for a paired breakend or a single symbolic translocation. |
| Deletion, duplication, inversion, insertion, copy number change or complex variant | Every transcript overlapping `start`..`end`. |

Two outcomes apply before any SV logic:

- No gene at the variant's position(s) → a single `Intergenic` effect.
- A non-coding transcript → `NoncodingTranscript`.

## Pairing breakend records

`pair_breakends` joins the two records of a breakend pair:

- If both carry the same `SVTYPE` of `DEL`, `DUP` or `INV` and their kept
  sides fit it, the result is that typed event, annotated over its whole
  span. See [pairing rules and examples](transforms.md#pair_breakends).
- Other compatible pairs yield a `BND` anchored at the record whose
  VCF ID sorts first. Both loci contribute genes and transcripts, even
  when one anchor is intergenic. `combined.source_variants` keeps the
  original records.

## Effect classes

| Class | Meaning |
|---|---|
| `GeneFusion` | The SV joins this transcript sense-to-sense with a coding transcript in another gene. |
| `TranslocationToIntergenic` | A breakend in this transcript that doesn't form a gene fusion. |
| `TranslocationToUnannotatedContig` | A `TranslocationToIntergenic` whose mate is on a contig the annotation lacks, so a fusion there isn't ruled out; `partner_contig` names it. |
| `StartLoss` | The annotated initiation codon is not retained. |
| `Deletion` / `Insertion` | An in-frame protein deletion / insertion. |
| `FrameShift` | A spliced coding edit changes the reading frame. |
| `StructuralVariantEffect` | A set of conditional consequences or unresolved models. |
| `Unresolved` | Available sequence/coordinates cannot establish the consequence. |
| `ExonLoss` | Deleted exons: every exon of a transcript wholly inside a deletion, or those of a transcript whose CDS annotation is incomplete. |
| `Intronic` | A span inside the transcript that overlaps no exon. |
| `Intergenic` | No gene at the variant's position. |
| `NoncodingTranscript` | The transcript isn't protein-coding. |

Local DEL/DUP and fusion models retain known inserted junction bases when both
retained breakend anchors are exonic, in transcript orientation. Local consequences
use the net spliced edit, including those bases, to distinguish in-frame changes
from frameshifts. Insertions at two intronic anchors are excluded under the
reference-splicing assumption. The model records `junction_inserted_sequence`
and `junction_insertion_status` in its evidence.

## Limitations

- Partner isoforms are enumerated but not ranked by RNA support or likelihood.
- Inserted junction bases with mixed exonic/intronic retention, conflicting or
  unreadable reciprocal alleles, or unknown local retention remain unresolved.
  Ambiguous coding bases are preserved in cDNA without asserting a protein.
- Chains of several SVs aren't assembled into one allele, and regulatory
  effects (promoter or enhancer hijacking) aren't modeled.
- Annotating multi-megabase spans can be slow
  ([#407](https://github.com/openvax/varcode/issues/407)).

## Migrating to 10.0

`LargeDeletion`, `LargeDuplication`, and `Inversion` remain importable for
legacy objects but are no longer emitted. Read the DNA event from
`effect.variant.sv_type`; use the consequence or its candidates for protein
impact.

<a id="contents"></a>

## Related guides

- <a id="alleles-coordinates-and-exports"></a>[SV coordinates and exports](sv_reference.md#alleles-coordinates-and-exports).
- <a id="junctions-which-side-of-each-breakpoint-is-kept"></a><a id="5-and-3-roles"></a>[Junction orientation and fusion partners](sv_reference.md#junction-orientation).
- <a id="breakends-every-combination"></a><a id="deletions-duplications-and-inversions"></a><a id="where-in-the-gene-a-breakpoint-lands"></a>[Breakend, span, and protein outcomes](sv_reference.md#breakend-outcomes).
