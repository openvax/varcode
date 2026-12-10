# Varcode: Haplotype- and isoform-aware variant effect prediction for neoantigen discovery and comparative cancer genomics

Unified mutant-transcript modeling, polyploid and germline phasing, structural-variant and noncanonical-ORF translation, and empirical validation across human and canine cancer benchmarks

**Alex Rubinsteyn¹˒²\*, Timothy J. O’Donnell², Tavi Nathanson², Arun Ahuja², Julia Kodysh², B. Arman Aksoy², Joshua Kravitz², Lee-kai Wang², Eliza Chang², Jacqueline Buros Novik², Jeffrey Hammerbacher²**

*¹ Personalized Immunotherapy Research Lab (PIRL), Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA · ² Hammer Lab, Department of Genetics and Genomic Sciences, Icahn School of Medicine at Mount Sinai, New York, NY, USA · \*Correspondence: alex.rubinsteyn@unc.edu*

**December 2026** · [Download Technical Report PDF](assets/technical-report/varcode-technical-report.pdf) · [Download Word](assets/technical-report/varcode-technical-report.docx) · [Preprint PDF](https://github.com/openvax/varcode/blob/main/preprint/varcode-preprint-main.pdf) · [Benchmark suite](https://github.com/openvax/varcode/blob/main/benchmarks/technical_report/run_benchmarks.py)

### Abstract

Variant effect predictors underpin cancer genomics and personalized immunotherapy, yet standard annotators treat each somatic call as an isolated single-site edit against a haploid reference genome. In real tumors, actionable targets depend on the exact translated protein sequence produced by a patient’s chromosome copy: proximal germline polymorphisms and cis-linked somatic mutations alter epitope windows, canonical splice disruptions trigger exon skipping or intron retention, structural rearrangements create chimeric reading frames, and noncanonical open reading frames (ncORFs) expand the coding proteome.

Here we present **Varcode** (`v14.7.4`), an open-source Python framework for haplotype- and isoform-aware variant effect prediction and mutant protein realization. Varcode unifies point variants, indels, cis haplotypes, splice disruptions, structural variants, noncanonical ORFs, and variant-created start codons on a single coordinate-preserving layout engine (`GenomicLayout` and `MutantTranscript`). It composes somatic calls against explicit patient germline baselines (`GermlineContext`), partitions phased diploid and polyploid blocks strictly by chromosome copy slot without inventing absent chimeras, and surfaces partial CDS boundaries and hypothesis limits explicitly rather than guessing.

Across six public human and canine somatic cohorts (201,490 variant records; 525,970 transcript effects), Varcode’s default `dna` annotator matches its full `transcript_model` engine identically across 18,077/18,077 (100.00%) paired effects. Against Ensembl VEP v113 on HCC1395 (Ensembl 105 GRCh38), Varcode achieves 4,304/4,304 (100.00%) non-splice `protein_coding` concordance, 980/980 (100.00%) exact full mutant protein identity, and 33/33 (100.00%) byte-for-byte frameshift tail agreement with VEP `--plugin Frameshift`, while realizing concrete mutant proteins on 66 canonical splice-site effects that VEP leaves untranslated. Against VEP 99 on canine osteosarcoma (2,141 records), Varcode matches 1,956/1,957 (99.95%) complete-CDS records and explicitly flags all 184 partial-CDS/`IG_V_gene` boundaries. Composing HCC1395 somatic calls with matched HCC1395BL germline and phased haplotypes alters 89/398 (22.36%) full mutant proteins, shifts MHC-I 9-mer (7/398, 1.76%) and MHC-II 15-mer (8/398, 2.01%) windows, and reclassifies `VCX` p.P194L to a 3′ UTR change. Adding `ORFdata` (67,529 ncORFs) and de novo start discovery expands HCC1395 (+12 ncORF, 30 created-ORF) and COLO829 (+7 ncORF, 17 created-ORF) coding candidates, while native validation reaches 100.0% across `dbNSFP` (110/110), native canine `ROS_Cfam_1.0` (10/10), and circular `HBV X04615.1` (120/120).

### Introduction

Translating tumor DNA and RNA sequencing into personalized neoantigen vaccines, TCR therapies, or mechanistic functional genetics requires more than categorical Sequence Ontology labels such as `missense_variant` or `splice_acceptor_variant`. Downstream immunogenicity pipelines—including MHC binding predictors (`MHCflurry` [1], `Topiary` [2]), RNA read-level sequence verification (`Isovar` [3]), and vaccine candidate prioritization (`Vaxrank` [4])—require the **exact full-length patient baseline and mutant protein sequences**, together with explicit provenance showing which alleles, splice choices, reading frames, and uncertainty bounds produced each sequence.

Widely used command-line variant annotators—including Ensembl VEP [5], SnpEff [6], ANNOVAR [7], and `bcftools csq` [8]—excel at high-throughput categorical annotation of single-site calls, and specialized neoantigen suites such as `pVACtools` [9] layer phased-VCF post-processing on top of VEP plugins. Yet four structural failure modes recur whenever categorical annotators are pressed into full protein realization across real tumors:

1. **Reference-relative blind spots and haplotype chimeras.** Evaluating somatic mutations against a haploid reference genome ignores nearby germline polymorphisms and linked somatic calls that alter the exact 8–15 aa MHC peptide window or introduce upstream frameshifts and stop codons. Conversely, naive pairwise cis grouping across polyploid tumor genomes merges alleles that share pairwise chromosome copies into nonexistent chimeric haplotypes.
2. **Untranslated splice-site and structural rearrangements.** Standard annotators emit a label (`splice_acceptor_variant`) with no translated protein at canonical splice disruptions, and leave deletions, tandem duplications, inversions, and inter-chromosomal breakends without coordinate-mapped open templates or fusion reading-frame accounting.
3. **Silent conflation of unknown versus unchanged.** Partial transcripts lacking annotated start or stop codons, symbolic insertions lacking inserted bases, or unphased multi-variant regions with combinatorial ambiguity are frequently skipped, silently coerced to reference-identical sequences, or extrapolated beyond annotated CDS boundaries.
4. **Exclusion of noncanonical coding space and non-human/non-linear genomes.** Ribosome-profiling and immunopeptidomics catalogues demonstrate extensive translation from upstream ORFs (uORFs), downstream ORFs (dORFs), internal frames, and lncRNAs [10, 11], while comparative oncology (canine `CanFam3.1` and `ROS_Cfam_1.0`, murine `GRCm39`, human telomere-to-telomere `CHM13`), mitochondrial genomes (NCBI Table 2), selenoproteins (`UGA` recoding), and circular viral oncoproteins (HBV polymerase crossing the circular origin) break linear nuclear GRCh38 assumptions.

**Varcode** (`v14.7.4`) was designed from the outset as a programmatic, strongly typed Python library that makes **realized mutant transcripts and proteins** first-class objects (Table 1; Figure 1). Rather than maintaining separate ad hoc calculators for SNVs, phased haplotypes, splice disruptions, structural variants, and noncanonical ORFs, Varcode v14 consolidates realization on a shared coordinate-preserving layout (`GenomicLayout` and `MutantTranscript`), pairs every concrete prediction with a unified `.candidates` graph (`EffectCandidate`), and enforces a strict uncertainty contract: `None` always means unknown, never unchanged.

**Table 1.** Capabilities of Varcode (`v14.7.4`) compared with widely used variant effect annotation tools.

| Capability | Varcode (`v14.7.4`) | Ensembl VEP [5] | SnpEff [6] | ANNOVAR [7] | `bcftools csq` [8] |
| --- | --- | --- | --- | --- | --- |
| Primary interface | Native Python API + CLI (`EffectCollection`, `Proteome`) | Perl CLI + plugins (VCF/TSV) | Java CLI (VCF) | Perl CLI (TSV/VCF) | C CLI (VCF `BCSQ`) |
| Full mutant protein sequence | Native on all coding, splice, SV, and ncORF effects | Via `--plugin Frameshift` / `Wildtype` (coding only) | Optional FASTA/HGVS | Optional `coding_change.pl` | Consequence string only |
| Patient germline baseline + somatic composition | Native `GermlineContext` (`COMPLETE` / `SPARSE`) | External preprocessing / `pVACtools` | No | No | Within single phased VCF |
| Polyploid per-copy phasing (no phantom chimeras) | Native copy-slot partition (`VCFPhaseResolver.cis_groups`) | No | No | No | Haploid/diploid phase blocks |
| Canonical splice protein realization (multi-outcome) | Exon skip, intron retention, cryptic, ML (`SpliceAI`) | Label only (`None` protein) | Label only | Label only | Label only |
| Structural variants & multi-gene fusions | Native BND pairing, open templates, `GeneFusion`, `ExonLoss` | Structural consequence labels | Limited SV labels | Region overlap | No |
| Noncanonical ORFs & de novo created ORF starts | Native `ORFdata` (`extra_orfs=`) + `discover_created_orfs` | External plugin / custom GTF | Custom DB | Custom DB | No |
| Explicit uncertainty & partial-CDS contracts | `IncompleteTranscript`, `Unresolved`, `GermlineAlleleOverlap` | `FLAGS` (`cds_start_NF`) | Warnings | Implicit | Implicit |
| Native non-human, mito, selenocysteine & circular viral | `PyEnsembl` + Table 2 + `UGA=U` + `TranscriptFrame` | Ensembl species + Table 2 | Configurable codon tables | Configurable DB | GFF3 nuclear |

![Varcode v14 unified architecture showing typed inputs, guarded fast path and GenomicLayout realization engine, and typed outputs feeding Isovar, Topiary, and Vaxrank.](assets/technical-report/figures/fig1_architecture.svg)

*Figure 1. Architecture of Varcode (`v14.7.4`). Genomic variants, structural breakends, patient germline contexts, VCF/RNA phase resolvers, reference genomes, and ORFdata catalogues enter a unified realization engine combining a guarded interior-exon fast path (`dna` default) with coordinate-mapped `GenomicLayout` haplotype, splice, structural, and noncanonical-ORF realization. Typed `MutationEffect` graphs retain alternative `.candidates` and explicit uncertainty contracts for downstream OpenVax tools (`Isovar`, `Topiary`, `Vaxrank`, and `Proteome` export).*

## Public somatic benchmark landscape and annotator parity

*Results*

To evaluate real-world robustness, throughput, and annotator parity across diverse mutation spectra and species without relying on private cohorts, we executed Varcode (`v14.7.4`) across six complete, checksum-pinned public somatic call sets spanning two human reference tumor cell lines—**HCC1395** (triple-negative breast cancer, SEQC2 v1.2.1 truth SNVs and indels [12] plus Lancet2 two-technology calls [13]) and **COLO829** (metastatic melanoma, NYGC v6 truth and Lancet2 two-technology calls [13])—and a published **canine osteosarcoma** cohort (`CanFam3.1`, Ensembl 99 [14]) (Figure 2; Table 2).

Across all six cohorts—**201,490 somatic variant records** producing **525,970 transcript-level effects**—Varcode annotated every record with `raise_on_error=True` and zero uncaught exceptions. Whole-genome human cohorts are dominated by intergenic (43.7%–53.1%) and intronic (33.0%–37.8%) calls, with 0.51%–1.30% of somatic variants modifying a canonical protein sequence (354 coding-altering variants in HCC1395 SEQC2 SNVs, 25 in HCC1395 SEQC2 Indels, 444 in HCC1395 Lancet2, 288 in COLO829 NYGC v6, and 199 in COLO829 Lancet2). By contrast, the exome-focused canine osteosarcoma table yields 1,988/2,141 (92.9%) protein-modifying sample-level records (Figure 2A).

![Consequence spectrum across six public human and canine somatic cohorts and head-to-head throughput and parity comparing fast, dna, and transcript_model annotators.](assets/technical-report/figures/fig2_somatic_landscape.svg)

*Figure 2. Public somatic cohort benchmark and annotator parity. (A) Top-priority consequence distribution across all six public cohorts (201,490 variant records, 525,970 transcript-level effects). Note that overlapping benchmark call sets for HCC1395 and COLO829 are reported per fixture and never summed as unique mutations. (B) Single-core throughput and exact class-plus-protein parity comparing legacy `fast`, default `dna`, and full `transcript_model` across three benchmark slices (18,077 total transcript effects).*

**Table 2.** Full-cohort evaluation across six public human and canine somatic call sets using Varcode’s default `dna` annotator (single-core wall time per cohort).

| Public cohort | Reference | Variant records | Transcript effects | Protein-modifying variants | Protein-modifying effects | Single-core time (s) | Throughput (var/s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HCC1395 SEQC2 SNV [12] | GRCh38 / Ensembl 93 | 39,560 | 112,733 | 354 | 889 | 323.8 | 122.2 |
| HCC1395 SEQC2 Indel [12] | GRCh38 / Ensembl 93 | 1,922 | 5,535 | 25 | 44 | 20.1 | 95.7 |
| HCC1395 Lancet2 two-tech [13] | GRCh38 / Ensembl 93 | 75,825 | 205,542 | 444 | 1,070 | 531.6 | 142.6 |
| COLO829 NYGC v6 [13] | GRCh38 / Ensembl 93 | 43,192 | 103,521 | 288 | 721 | 286.2 | 150.9 |
| COLO829 Lancet2 two-tech [13] | GRCh38 / Ensembl 93 | 38,850 | 93,094 | 199 | 534 | 262.6 | 147.9 |
| Canine OSA (Das 2021) [14] | CanFam3.1 / Ensembl 99 | 2,141 | 5,545 | 1,988 | 4,768 | 9.2 | 231.7 |

### Exact parity between `dna` and `transcript_model`, and splice-outcome upgrades over legacy `fast`

Comparing Varcode’s three registered annotators (`fast`, `dna`, and `transcript_model`) on three representative slices—all 1,922 HCC1395 SEQC2 indels (5,535 effects), 2,500 HCC1395 SEQC2 SNVs (6,846 effects), and 2,500 COLO829 NYGC v6 calls (5,696 effects)—demonstrates **18,077 / 18,077 (100.00%) exact class and mutant-protein parity** between the default `dna` annotator and full `transcript_model` (Figure 2B).

Against legacy `fast` (Varcode v10), `dna` agrees identically on **6,846/6,846 (100.00%)** HCC1395 SNV effects, **5,688/5,696 (99.86%)** COLO829 effects, and **5,519/5,535 (99.71%)** HCC1395 indel effects. Every single one of the 24 differences across all 18,077 effects occurs at exon-intron boundaries or complex indels where legacy `fast` emitted a bare `ExonicSpliceSite`, `IntronicSpliceSite`, or `SpliceAcceptor` wrapper without realizing the spliced RNA product, whereas `dna` resolved the underlying `FrameShift`, `Deletion`, `ComplexSubstitution`, UTR, or `Unresolved` transcript-model outcome. On WGS slices where >95% of calls are intergenic or intronic and PyEnsembl interval lookup dominates per-variant cost, `dna` and `transcript_model` run at essentially identical speed (135.5–191.9 var/s vs. 134.5–190.0 var/s), roughly 1.6–2.3× slower than legacy `fast` (284.4–311.0 var/s) in exchange for full `MutantTranscript` realization, unified `.candidates` graphs, and explicit uncertainty tracking.

## Head-to-head validation against Ensembl VEP across human and canine cancers

*Results*

To benchmark accuracy independently of Varcode’s own test expectations, we performed head-to-head comparisons against **Ensembl VEP** on two independent public datasets spanning two species, two genome builds, and two VEP releases (Figure 3; Table 3).

![Head-to-head concordance of Varcode against Ensembl VEP v113 on human HCC1395 and VEP 99 on canine osteosarcoma.](assets/technical-report/figures/fig3_vep_concordance.svg)

*Figure 3. Mechanistic head-to-head comparison of Varcode (`v14.7.4`) versus Ensembl VEP. (A) Human HCC1395 somatic exome annotated with Ensembl VEP v113 (Ensembl 105 GRCh38, `--plugin Frameshift --plugin Wildtype`, n = 8,394 transcript-variant effects). (B) Canine osteosarcoma cohort annotated with Ensembl VEP 99 (CanFam3.1, Das et al. 2021 [14], n = 2,141 sample-level records).*

**Table 3.** Mechanistic breakdown of Varcode (`v14.7.4`) versus Ensembl VEP on human HCC1395 (VEP v113) and canine osteosarcoma (VEP 99).

| Benchmark contrast | Denominator | Concordant / realized | Rate (%) | Interpretation |
| --- | ---: | ---: | ---: | --- |
| **HCC1395 vs. VEP v113 (GRCh38 / Ensembl 105)** | | | | |
| Complete `protein_coding` non-splice consequence | 4,304 | 4,304 | 100.00 | Exact Sequence Ontology / Varcode class match |
| Exact full mutant protein sequence (all coding types) | 980 | 980 | 100.00 | Byte-for-byte identity vs. VEP `WildtypeProtein` edits |
| Exact full frameshift tail (`--plugin Frameshift`) | 33 | 33 | 100.00 | Identical novel C-terminal frameshift sequence to stop |
| Canonical splice site: Varcode realizes mutant protein | 66 | 66 | 100.00 | Exon-skip/frameshift realized by Varcode (VEP = `None`) |
| Policy boundary: NMD / non-`protein_coding` biotype | 3,249 | — | — | Default `NoncodingTranscript` (opt-in `annotate_noncanonical_coding`) |
| Policy boundary: partial CDS (`IncompleteTranscript`) | 775 | — | — | Missing annotated start/stop explicitly flagged |
| **Canine OSA vs. VEP 99 (CanFam3.1 / Ensembl 99)** | | | | |
| Exact published protein change (missense, stop, indel, fs) | 1,954 | 1,954 | 100.00 | Independently applied HGVS matches Varcode peptide |
| Stop-loss + canonical splice-site disruption | 2 | 2 | 100.00 | Consequence matches published classification |
| Translation initiation (`p.M1?` vs. `AlternateStartCodon`) | 1 | 1 | — | Varcode recognizes non-canonical `TTG` initiation codon |
| Policy boundary: partial CDS (181) + `IG_V_gene` (3) | 184 | — | — | Explicitly unresolved rather than guessed |

### 100% coding protein and frameshift-tail identity on HCC1395, plus 66 splice-site protein realizations

On the public Griffith Lab / SEQC2 HCC1395 somatic exome VCF (`n = 1,470` somatic variants, `8,394` transcript-variant pairs overlapping Ensembl 105 GRCh38, annotated with Ensembl VEP v113 including `--plugin Frameshift` and `--plugin Wildtype`), dissecting every pair by biotype and CDS completeness reveals zero unexplained discrepancies (Figure 3A):

- **Complete `protein_coding` non-splice concordance:** **4,304 / 4,304 (100.00%)** transcript effects agree exactly between Varcode and VEP v113 across missense, synonymous, stop-gained, frameshift, in-frame indel, UTR, splice-region, and intronic calls.
- **Exact full mutant protein sequence verification:** Across all **980** complete `protein_coding` coding-altering transcript effects with matching VEP `WildtypeProtein` baselines, Varcode reproduces the exact mutant protein string **980 / 980 (100.00%)** times—including **33 / 33 (100.00%)** byte-for-byte identical novel C-terminal frameshift tails verified directly against VEP’s `FrameshiftSequence` plugin output.
- **Concrete splice-outcome realization where VEP emits no protein:** On all **66** canonical `protein_coding` `splice_acceptor_variant` and `splice_donor_variant` transcript effects in HCC1395, VEP emits only a consequence label with no mutant protein sequence, whereas Varcode actively realizes exon-skipping and splice-altering `MutantTranscript` candidates with full translated peptides—including an exact 20-residue in-frame exon-skip deletion in `ALG5` (`chr13 g.36972023_36972054del`, `p.NQMAIACGSRAHLEKESIAQ188del` across 9 isoforms) and exon-skip frameshifts in `RASGRF1` (`p.F149fs`) and `UBE2I` (`chr16 g.1320437G>C`, `p.I112fs`), while retaining alternative intron-retention and cryptic-splice hypotheses in `.candidates`.
- **Transparent policy boundaries:** The remaining pairs separate cleanly into two deliberate semantic contracts rather than bugs: **3,249** effects on non-`protein_coding` biotypes (primarily `nonsense_mediated_decay` transcripts, which VEP translates unconditionally while Varcode treats as `NoncodingTranscript` by default and supports opt-in via `annotate_noncanonical_coding=True`) and **775** effects on transcripts lacking an annotated start or stop codon, which Varcode surfaces explicitly as `IncompleteTranscript`.

### Canine osteosarcoma (CanFam3.1 / Ensembl 99 VEP) confirms cross-species accuracy and partial-CDS discipline

On Das et al.’s complete published canine osteosarcoma somatic table (`2,141` sample-level rows across `1,936` unique alleles, CanFam3.1 / Ensembl 99 VEP [14]), applying the published one-letter protein HGVS independently to each reference peptide confirms **1,954/1,954** exact protein-change agreements (including frameshift prefix and termination distance), **1/1** stop-loss agreement, and **1/1** splice-site agreement—**1,956 / 1,957 (99.95%)** evaluable complete-CDS concordance—plus **1** initiation mutation where VEP reports uncertain `p.M1?` and Varcode explicitly classifies the surviving `TTG` start codon as `AlternateStartCodon` (Figure 3B). All **184** remaining records (181 partial CDS transcripts lacking annotated start/stop codons and 3 `IG_V_gene` loci) are explicitly surfaced as unresolved rather than assigned extrapolated protein sequences.

## Patient germline composition, cis-haplotype collapse, and polyploid phasing

*Results*

A central motivation for Varcode v14 is that somatic mutations in patients are translated on a **patient-specific germline haplotype**, not on the haploid reference assembly. To quantify how often reference-relative annotation distorts candidate neoantigens in a real human tumor, we annotated the 1,470 HCC1395 somatic calls jointly with 23,108 matched HCC1395BL germline calls (`GermlineContext`) and 24,504 phased tumor/germline records (`VCFPhaseResolver`) from the public Griffith Lab HCC1395 pVACseq phasing dataset (Figure 4A; Table 4).

![Impact of real HCC1395 phased germline and cis-somatic composition on full protein and MHC peptide windows, alongside polyploid per-copy slot resolution.](assets/technical-report/figures/fig4_phasing_germline_impact.svg)

*Figure 4. Phased germline-somatic composition and polyploid haplotype correctness. (A) Distance from each coding somatic variant in HCC1395 (n = 398) to the nearest amino-acid difference introduced by composing matched HCC1395BL germline and cis-somatic variants. (B) Resolution of the triploid pairwise-cis trap (`A: 1|1|0`, `B: 0|1|1`, `C: 1|0|1` on `EGFR ENST00000275493`): naive pairwise transitive closure invents a phantom `{A, B, C}` chimera, whereas Varcode’s per-copy slot partition (`VCFPhaseResolver.cis_groups`) emits the three true chromosome copies (`{A, C}`, `{A, B}`, `{B, C}`).*

**Table 4.** Representative HCC1395 somatic loci whose predicted mutant protein or epitope window changes under phased germline-somatic composition (`Ensembl 105 GRCh38`).

| Gene (`Transcript`) | Somatic variant | Reference-relative effect | Phased germline-composed effect | Mechanism & epitope impact |
| --- | --- | --- | --- | --- |
| `VCX` (`ENST00000381059`) | `chrX g.7843976C>T` | `Substitution` (`p.P194L`) | `ThreePrimeUTR` (`3' UTR`) | Upstream germline stop 59 aa earlier eliminates putative neoantigen |
| `KHDC3L` (`ENST00000370367`) | `chr6 g.73363142_73363172del` + `g.73363177delG` | Two separate frameshifts (`p.L73fs`, `p.A85fs`) | Single cis haplotype (`p.L73fs`, 2 members) | Two somatic deletions 4 bp apart collapse; alters 9-mer & 15-mer windows |
| `UQCC1` (`ENST00000374385`) | `chr20 g.35384132C>G` | `Substitution` (`p.W44S`) | `Substitution` (`p.W44S` on germline backbone) | Cis germline polymorphism 7 aa away alters MHC-I 9-mer & MHC-II 15-mer |
| `ASMTL` (`ENST00000381317`) | `chrX g.1419026G>A` | `Substitution` (`p.T445M`) | `Substitution` (`p.T445M` on germline backbone) | Cis germline polymorphism 13 aa away alters MHC-II 15-mer window |
| `PCLO` (`ENST00000333891`) | `chr7 g.82908983C>G` | `Substitution` (`p.W4444S`) | `Substitution` (`p.W4445S`) | Upstream in-frame germline insertion shifts residue coordinate & window |
| `CCDC66` (`ENST00000394672`) | `chr3 g.56617279G>C` | `Substitution` (`p.E671Q`) | `Substitution` (`p.E672Q`) | Upstream in-frame germline insertion shifts residue coordinate & window |

### More than one in five HCC1395 coding somatic proteins differ from reference-relative predictions

Out of **398** coding somatic variants in HCC1395, composing matched germline variants and phased haplotypes changes the full-length mutant protein sequence for **89 / 398 (22.36%)** variants (Figure 4A). Most protein-level differences reflect distal germline substitutions >50 aa from the somatic site (`72` variants) or local substitutions 15–50 aa away (`10` variants), which matter for full-length recombinant protein modeling and proteasomal cleavage context. Crucially for peptide vaccine design, **7 / 398 (1.76%)** coding somatic variants have an altered **MHC-I 9-mer epitope window** and **8 / 398 (2.01%)** have an altered **MHC-II 15-mer epitope window**:

- **False-positive neoantigen elimination (`VCX`):** Reference-relative annotation predicts `chrX g.7843976C>T` as a coding missense substitution (`p.P194L`). Against the HCC1395BL germline baseline, an inherited upstream terminating allele 59 residues earlier ends translation before codon 194, reclassifying the somatic call as a non-coding **`ThreePrimeUTR`** variant.
- **Cis-somatic deletion collapse (`KHDC3L`):** Two somatic deletions separated by 4 bp (`chr6 g.73363142_73363172del` and `chr6 g.73363177delG`) sit on the same chromosome copy and collapse under `collapse_cis=True` into one joint two-member frameshift haplotype (`p.L73fs`), while member-aware `EffectCollection` lookups (`effects_for_variant()` and `top_priority_effect_per_variant(include_haplotype_members=True)`) ensure neither constituent variant disappears from downstream per-variant tables.
- **Proximal germline polymorphisms inside MHC windows (`UQCC1`, `ASMTL`, `PCLO`, `CCDC66`):** Inherited cis variants 7 aa away (`UQCC1`), 13 aa away (`ASMTL`), or upstream in-frame insertions (`PCLO`, `CCDC66`) directly modify the exact neoantigen peptide sequences that `Topiary` and `Vaxrank` present to MHC predictors.

### Eliminating diploid and polyploid phantom chimeras via per-copy slot partitioning

A subtle mathematical flaw arises whenever multi-variant phasing relies on transitive closure of pairwise `in_cis(v1, v2)` queries. Even in diploid genomes, a homozygous-alt allele `C` (`1|1`) is in cis with both `A` (`1|0`) and `B` (`0|1`), so naive connected-component merging fabricates a nonexistent `{A, B, C}` haplotype. In aneuploid and polyploid tumors, the trap deepens: for three variants in one triploid phase block with genotypes `A = 1|1|0`, `B = 0|1|1`, and `C = 1|0|1`, **every pair** genuinely shares a chromosome copy (`in_cis(A, B) = True`, `in_cis(B, C) = True`, `in_cis(A, C) = True`), yet **no chromosome copy carries all three** (Figure 4B).

Varcode (`v14.7.1+`) eliminates this entire class of errors by replacing pairwise graph merging with direct per-copy slot partitioning (`VCFPhaseResolver.cis_groups(variants, min_group_size=...)`) across every `(contig, phase_set, ploidy)` block, feeding the exact same copy-slot partition into both somatic collection collapse and mixed germline-somatic background composition (`PhasePartition.cis_copies`). On our formal `EGFR` (`ENST00000275493`) verification matrix, Varcode resolves the diploid `1|0` + `0|1` + `1|1` case into exactly **2** two-variant haplotypes (`{A, C}`, `{B, C}`), resolves the triploid `1|1|0` + `0|1|1` + `1|0|1` triangle into exactly **3** two-variant chromosome copies (`{A, C}`, `{A, B}`, `{B, C}`), reproduces the exact independent per-copy baseline and mutant proteins when two triploid variants are supplied as germline background against a somatic call on two copies, and returns `None` (undetermined, enumerating bounded cis/trans hypotheses) for unphased `0/1` pairs.

## Structural variants, gene fusions, noncanonical ORFs, and de novo start discovery

*Results*

Beyond canonical point mutations and small indels, tumors generate immunogenic peptides from large genomic rearrangements, translated noncanonical ORFs, and variant-created translation initiation sites. Varcode v14 handles all three inside the same unified `MutationEffect` and `Proteome` pipeline (Figure 5).

![Structural variant consequence landscapes on HCC1395 and COLO829 and coding-space expansion via ORFdata noncanonical ORFs and de novo created ORF starts.](assets/technical-report/figures/fig5_sv_ncorf_expansion.svg)

*Figure 5. Structural variants and noncanonical coding-space expansion. (A) Top-priority consequence distribution of structural variant events on HCC1395 consensus SVs (n = 1,788 events, 82,107 effects, Talsania et al. 2022 [15]) and COLO829 truth SVs (n = 68 paired events from 134 breakends, 544 effects, Espejo Valle-Inclan et al. 2022 [16]). (B) Somatic coding-space expansion on HCC1395 SEQC2 and COLO829 NYGC v6 combining canonical CDS annotation, ORFdata noncanonical ORFs (67,529 ncORFs on Ensembl 115), and opt-in `discover_created_orfs` start-gain scanning.*

### Structural variants and paired breakends on HCC1395 and COLO829

We benchmarked Varcode’s structural variant engine on two independent published cancer SV truth sets (Figure 5A):

- **HCC1395 consensus SVs (Talsania et al. 2022 [15], GRCh38 / Ensembl 93):** Annotating all **1,788** consensus events (717 `DEL`, 551 `INS`, 230 `DUP`, 146 `TRA`, 133 `INV`, 11 complex `BND`) produced **82,107** transcript-level effects in **27.54 s** with every lazy alternative materialized and verified. Concrete coding and structural consequences include **4,140** `ExonLoss`, **266** `GeneFusion`, **159** `TranslocationToIntergenic`, **58** `FrameShift`, **39** `Insertion`, **37** `StartLoss`, **18** `Deletion`, and **14** `FrameShiftTruncation` effects. Where consensus breakpoint tables omit exact inserted bases or strand orientation, Varcode preserves explicit open rearrangement templates (`MutantTranscript.template_sequence()` and `exit_frame`) and surfaces **25,950** `StructuralVariantEffect` and **688** `Unresolved` records rather than fabricating sequence.
- **COLO829 somatic SV truth (Espejo Valle-Inclan et al. 2022 [16], GRCh37 / Ensembl 75):** Loading all **134** raw VCF breakend/SV records with `parse_structural_variants=True` and pairing reciprocal breakends via `pair_breakends()` yields **68** events (38 `DEL`, 14 `BND`, 7 `DUP`, 7 `INV`, 2 `INS`) and **544** transcript effects in **3.56 s**. Concrete biological hits include an intragenic **PTEN** deletion (`DEL(10:89700299-89712340)`) resolved directly to **`FrameShift: p.G165fs`**, a **GOLGA6L2** inter-chromosomal translocation (`BND(15:23685608 -> 20:37274468)`) resolved to **`GeneFusion`**, a **PARD3** multi-exon deletion resolved to **`ExonLoss`**, and a sequence-less symbolic **TMEM132D** insertion (`INS(12:129771777)`) explicitly marked **`Unresolved`** (`unresolved-sequence-unavailable`).

### Noncanonical ORFs (`ORFdata`) and de novo created ORF starts expand tumor coding space

Passing `extra_orfs` to `VariantCollection.effects()` seamlessly annotates somatic mutations against **67,529** placed human GRCh38 noncanonical ORFs from `ORFdata` [10, 11] across **52,243** Ensembl 115 transcripts (comprising 27,359 uORFs, 17,426 lncRNA ORFs, 10,075 internal intORFs, 6,722 uoORFs, 4,414 dORFs, 968 processed-transcript ORFs, and 565 doORFs). Alongside `extra_orfs`, opt-in `discover_created_orfs()` scans paired baseline and mutant RNAs for newly created translation initiation codons using genomic-origin ancestry tracking so shifted pre-existing starts are never double-counted (Figure 5B):

- **Published positive control (`CDKN2A c.-34G>T`, Liu et al. 1999 [17]):** Across Ensembl 93, 105, and 115 (`ENST00000498124`), `discover_created_orfs()` reproduces the exact experimentally validated 36-residue upstream-AUG conditional peptide `MGRAGSGRRGAAWSRRRGAAWSLRLTGWPRPRPGVG`.
- **HCC1395 SEQC2 (41,482 SNV+Indel calls, Ensembl 115):** Alongside **392** canonical protein-altering somatic variants, `ORFdata` uncovers **+12 (+3.1%)** newly protein-altering variants across **143** ncORF protein-modifying effects (142 `Substitution`, 1 `StartLoss`) that canonical annotation classified solely as `FivePrimeUTR` (5), `ThreePrimeUTR` (2), `Intronic` (2), `NoncodingTranscript` (2), or `Silent` (1). Scanning UTR and noncoding transcripts additionally identifies **30** somatic variants creating **133** de novo `ATG` ORF starts.
- **COLO829 NYGC v6 (43,192 calls, Ensembl 115):** Alongside **298** canonical protein-altering variants, `ORFdata` identifies **+7 (+2.3%)** newly protein-altering variants across **17** ncORF protein-modifying effects (14 `Substitution`, 2 `StopLoss`, 1 `StartLoss`, formerly `FivePrimeUTR` [3], `ThreePrimeUTR` [1], `NoncodingTranscript` [1], `Silent` [1], and `Unresolved` [1]), while `discover_created_orfs()` detects **17** variants creating **46** de novo ORF starts.

## Multi-species native references, non-standard genetic codes, and circular viral genomes

*Results*

Modern translational genomics spans preclinical murine models (`GRCm39`), spontaneous canine oncology (`CanFam3.1` and `ROS_Cfam_1.0`), human telomere-to-telomere assemblies (`T2T-CHM13`), mitochondrial mutations, selenoproteins, and circular oncogenic viruses. We validated Varcode (`v14.7.4`) across five independent multi-species and non-standard-biology test suites, achieving **100.0% exact concordance across every panel** (Figure 6).

![Multi-species, native assembly, non-standard genetic code, and circular origin-crossing HBV X04615.1 validation scorecard and coordinate unwrapping schematic.](assets/technical-report/figures/fig6_multispecies_native.svg)

*Figure 6. Cross-species, native-assembly, genetic-code, and circular viral validation. (A) Exact concordance across five verification panels: human `dbNSFP` (`GRCh37`/Ensembl 75, 110/110), circular `HBV X04615.1` polymerase and surface sweep (120/120), native canine `ROS_Cfam_1.0` published alleles (10/10 across 26 complete transcripts), curated multi-assembly panel (`dog` = 83, `T2T-CHM13` = 13, `mouse GRCm39` = 4), and canine mitochondrial NCBI Table 2 cases (4/4). (B) `TranscriptFrame` circular-origin unwrapping on the 3,215 bp `HBV X04615.1` genome, resolving both the origin-crossing 843-aa polymerase (`join(2307..3215, 1..1623)`) and the nested overlapping surface frame (`155..835`).*

- **Human `dbNSFP` validation (`GRCh37` / Ensembl 75 [18]):** **110 / 110 (100.0%)** exact amino-acid substitution matches across Ensembl 75 transcripts.
- **Native canine `ROS_Cfam_1.0` (`Ensembl 2020_10`, zero liftover):** All **10 / 10 (100.0%)** published canine tumor alleles from Matsumura et al. 2025 (`ZDBF2` [19]), Tsuruta et al. 2024 (`STAT3` Y640F and `JAK1` [20]), and Tagawa et al. 2026 (`SPTBN1` `p.N795fs` [21]) match their published consequences and independent RNA translations across all **26** compatible complete transcripts directly on `ROS_Cfam_1.0`.
- **Circular origin-crossing viral genome (`HBV X04615.1`, 3,215 bp):** On Hepatitis B virus, the 843-aa polymerase gene (`P`) crosses the circular contig origin (`GenBank join(2307..3215, 1..1623)`) while overlapping the nested Surface (`S`) reading frame (`155..835`). Varcode’s `TranscriptFrame` unwraps origin-crossing exon coordinates into monotonic virtual coordinates (`3215 -> 3216..4838`), yielding **120 / 120 (100.0%)** exact consequence and amino-acid matches across pre-origin `P`, post-origin `P`, and nested `S` positions (Figure 6B).
- **Multi-assembly and non-standard genetic codes:** Varcode validates 100 curated native multi-assembly cases (`83` canine, `13` human `T2T-CHM13`, `4` murine `GRCm39`) alongside vertebrate mitochondrial translation (NCBI Table 2: `AGA`/`AGG` termination, `UGA` = Trp, `AUA` = Met; 4/4 canine mitochondrial cases) and selenocysteine (`UGA` recoding via annotated `U` residues).

## Discussion

*Discussion*

Building Varcode across more than a decade of cancer immunotherapy software development taught a recurring lesson: **downstream errors in neoantigen selection rarely come from simple missense codon translation—they come from boundary conditions, hidden phase assumptions, and silent coercion of unknown states into reference sequences.**

Our empirical benchmarks demonstrate this concretely. On complete canonical `protein_coding` non-splice sites, Varcode agrees 100.00% (4,304/4,304 consequences; 980/980 exact full proteins; 33/33 exact frameshift tails) with Ensembl VEP v113. The decisive differences emerge precisely where cancer biology departs from isolated haploid SNVs:

1. **Splice-site protein realization:** 66 canonical splice-site transcript effects in HCC1395 alone yield concrete exon-skipping or frameshift proteins in Varcode where VEP stops at a consequence label. Because alternative splicing cannot be uniquely determined from DNA alone, Varcode pairs its selected prediction with all enumerated mechanisms in `.candidates`, enabling `Isovar` [3] to reconcile candidates against tumor RNA-seq reads without discarding plausible isoforms upstream.
2. **Germline and cis-haplotype composition:** Even in a single breast cancer cell line (HCC1395), 22.36% of coding somatic variants produce a different full-length mutant protein on the patient’s germline haplotype, 1.76%–2.01% directly change the MHC-I 9-mer or MHC-II 15-mer epitope window, and a putative somatic missense neoantigen (`VCX` p.P194L) disappears completely behind an upstream germline stop codon. In polyploid tumors, copy-slot phasing (`VCFPhaseResolver.cis_groups`) guarantees that composing phased calls never invents chimeric haplotypes absent from every chromosome copy.
3. **Coding-space expansion and structural rearrangements:** Integrating `ORFdata` ncORFs (+2.3% to +3.1% newly protein-altering somatic variants in COLO829 and HCC1395) and de novo created-ORF scanning opens noncanonical target classes under the exact same `EffectCollection` and `Proteome` provenance interfaces used for canonical CDSs and structural fusions.

### Scope, trade-offs, and limitations

Transparency about boundaries is core to Varcode’s design. First, on WGS cohorts dominated by >95% intronic and intergenic calls, `dna` runs at 96–151 var/s single-core (vs. ~284–311 var/s for legacy `fast`), because PyEnsembl coordinate queries and `GenomicLayout` initialization incur fixed Python overhead; users needing ultra-fast coarse filtering of millions of non-coding variants can pre-filter by genomic interval or parallelize by chromosome before invoking full haplotype/splice realization. Second, `dna` and `transcript_model` intentionally treat DNA-only splice and structural candidates as **uncalibrated structural hypotheses**, not expression probabilities: ranking order (`effect_priority`) reflects coding severity rather than biological likelihood, and RNA confirmation remains the responsibility of `Isovar` [3] and downstream ranking tools (`Vaxrank` [4]). Third, while `v14.7.0` added phased cis fusions across 2-partner and multi-segment SV paths, exhaustive joint composition of arbitrary structural rearrangements with unphased splice-altering germline backgrounds remains bounded by explicit hypothesis caps (`max_phase_hypotheses=8`, `max_hypotheses=64`) and surfaces `Unresolved(mechanism="hypothesis_limit")` rather than returning a truncated silent subset.

## Methods

*Methods*

### Unified coordinate-mapped transcript model (`GenomicLayout` and `MutantTranscript`)

For any transcript *T* with ordered exons *E*₁, …, *E*ₘ on contig *c* and strand *s* ∈ {+, −}, Varcode constructs a `GenomicLayout` representing the transcript’s exon-intron architecture in monotonic transcript order. On circular contigs of length *L* where an exon crosses the origin (e.g., `HBV X04615.1` polymerase `join(2307..3215, 1..1623)`), `TranscriptFrame` lifts post-origin intervals to [*L* + 1, 2*L*] prior to layout construction so splicing, variant projection, and reading-frame offsets operate identically to linear chromosomes.

Point edits, indels, multi-nucleotide haplotypes, and structural breakends are projected onto the `GenomicLayout` as typed edit images, preserving per-nucleotide genomic ancestry (`base_origins`) and inserted-base offsets. Realizing the layout produces paired `baseline_transcript` and `mutant_transcript` (`MutantTranscript`) objects carrying spliced cDNA, coding start/stop coordinates, novel/back junctions (1-based ascending), open rearrangement templates (`template_sequence()`, `exit_frame`) when partner sequence is unavailable, and translated peptides under the contig’s genetic code (NCBI Table 1 nuclear, NCBI Table 2 vertebrate mitochondrial, or selenocysteine `UGA` recoding when reference annotation contains `U`). Comparing the realized baseline and mutant proteins via `ProteinDiff` classifies the consequence and computes disjoint `altered_protein_intervals` for multi-variant cis haplotypes so unchanged interior wild-type spans are never lumped into a single mutated region.

### Guarded interior-exon fast path (`DNAEffectAnnotator`)

Varcode’s default `dna` annotator (`DNAEffectAnnotator`) preserves 100.00% semantic parity with `TranscriptModelEffectAnnotator` while avoiding full layout construction when a variant satisfies strict sufficiency guards: no active `GermlineContext`, no `phase_resolver` or `rna_resolver`, no structural event, non-circular linear exon, and either (a) non-coding / incomplete CDS, or (b) an interior-exon SNV or `<20` bp indel lying strictly outside canonical splice-site windows, start/stop codon boundaries, and selenocysteine codons. Any variant failing a guard falls through seamlessly to the full `TranscriptModelEffectAnnotator`, ensuring zero behavioral divergence (18,077/18,077 exact matches in Benchmark 1).

### Per-copy polyploid phasing and germline-somatic composition

Given a sample’s VCF `GT` and `PS` fields (including VCF 4.3 §1.6.2 implicit chromosome-wide phase sets when `PS` is omitted), `VCFPhaseResolver` records all called ALT haplotype slot indices *S*(*v*) ⊆ {0, …, *p* − 1} for each variant *v* of ploidy *p*, preserving multi-allelic `alt_allele_index` provenance and treating partial calls (`./1`) as known carriers with undetermined zygosity rather than homozygous. Within each `(contig, phase_set, ploidy)` block, `cis_groups(variants, min_group_size)` iterates directly over chromosome copy slots *k* ∈ {0, …, *p* − 1} and collects every phased variant with *k* ∈ *S*(*v*) together with chromosome-wide homozygous-alt sites. Distinct non-empty copy groups are emitted in deterministic order, while uncalled slots (`.`) never fabricate spurious copy distinctions.

When `GermlineContext` is supplied (`Completeness.COMPLETE` for full germline VCFs; `Completeness.SPARSE` for tumor/normal columns or hotspot panels), `partition_germline_by_phase` invokes the exact same `cis_groups(..., min_group_size=1)` copy partition to extract each distinct somatic-bearing chromosome copy, builds the patient germline baseline on that copy, and applies only novel somatic alleles to obtain the mutant protein. Unphased germline variants within the transcript span enumerate cis/trans hypotheses up to `max_phase_hypotheses` (default 8) and `max_hypotheses` (default 64 across phase × splice choices), surfacing `Unresolved(mechanism="hypothesis_limit")` when exceeded. If a somatic edit conflicts directly with a cis germline edit at the same base or inside a cis germline deletion, Varcode surfaces `Unresolved(mechanism="germline_composition")` while preserving valid trans hypotheses.

### Splice graphs, ML splice evidence, structural variants, and noncanonical ORFs

Canonical splice-site disruptions and pluggable ML splice deltas (`CrypticSplicePolicy` with built-in Illumina VCF `INFO/SpliceAI` parsing mapped to forward-genomic `POS + DP` coordinates on both strands) inject donor/acceptor loss, exon-skipping, intron-retention, and cryptic-site edges onto the phased `GenomicLayout`, emitting every realized outcome in `.candidates` (`EffectCandidate`). Structural variants (`DEL`, `DUP`, `INV`, `INS`, `BND`, paired via `pair_breakends`) build local exon-loss/frameshift edits, 2-partner and multi-segment chimeric fusions composed with cis point variants, or open rearrangement templates when sequence is missing.

Noncanonical ORF annotation (`extra_orfs=`) indexes placed `ORFdata` `ReferenceORF` records per contig via a sorted interval `_SpanIndex` and annotates overlapping variants on the shared transcript model. Opt-in `discover_created_orfs()` scans paired baseline and mutant RNA products under an explicit `ORFDiscoveryPolicy` (`start_codons`, `max_scan_bases`, `max_protein_length`, `max_candidates`, `max_products`), using `base_origins` ancestry to exclude pre-existing shifted start codons and returning `StartGain` candidates with `modifies_protein_sequence=None` (conditional translation hypothesis, not proof of expression).

### Benchmark execution and software environment

All six benchmark suites were executed reproducibly via `benchmarks/technical_report/run_benchmarks.py` on Apple Silicon (macOS, Python 3.12, `varcode 14.7.2`, `pyensembl 2.44.11`, `orfdata 0.63.6`, `datacache 1.42.0`) against 100% public, checksum-pinned datasets: bundled fixtures in `tests/data/public_somatic/` (`SHA256SUMS`-verified) and `tests/data/native_references/`, plus public Griffith Lab / SEQC2 HCC1395 VEP v113, germline, and phased VCFs. Complete machine-readable outputs are persisted in `benchmarks/technical_report/results/benchmark_{1..6}_*.json` and rendered directly into Figures 1–6 via `benchmarks/technical_report/make_figures.py`.

### Declarations

**Data and code availability.** Varcode is open-source under the Apache-2.0 license at `https://github.com/openvax/varcode` and on PyPI (`pip install varcode`). All benchmark fixtures derive exclusively from public studies [12–21] (Supplementary Table S1); benchmark scripts, JSON results, and figure-generation code are included in `benchmarks/technical_report/`.

**Acknowledgements.** We thank the Hammer Lab and Personalized Immunotherapy Research Lab (PIRL) communities for years of cancer genomics collaboration, and we gratefully acknowledge external open-source contributors to Varcode including Tuomas Tikkanen, Ye Chang, and Georges Bedran. We also thank the authors of SEQC2, NYGC/Lancet2, COLO829 SV, Das et al., Matsumura et al., Tsuruta et al., Tagawa et al., and the Griffith Lab HCC1395 resource for releasing open benchmark datasets.

**Competing interests.** The authors declare no competing financial interests related to this open-source software package.

## References

1. O’Donnell, T. J., Rubinsteyn, A. & Laserson, U. MHCflurry 2.0: Improved Pan-Allele Prediction of MHC Class I-Presented Peptides by Incorporating Antigen Processing. *Cell Systems* **11**, 42–48.e7 (2020). https://doi.org/10.1016/j.cels.2020.06.010
2. O’Donnell, T. J. et al. Topiary: Predicting MHC-presented neoantigens from cancer mutations. *OpenVax* (2026). https://github.com/openvax/topiary
3. Rubinsteyn, A. et al. Isovar: Determine mutant protein sequences from tumor RNA-seq reads. *OpenVax* (2026). https://github.com/openvax/isovar
4. Rubinsteyn, A. et al. Computational Pipeline for the PGV-001 Neoantigen Vaccine Trial. *Frontiers in Immunology* **8**, 1807 (2018). https://doi.org/10.3389/fimmu.2017.01807
5. McLaren, W. et al. The Ensembl Variant Effect Predictor. *Genome Biology* **17**, 122 (2016). https://doi.org/10.1186/s13059-016-0974-4
6. Cingolani, P. et al. A program for annotating and predicting the effects of single nucleotide polymorphisms, SnpEff. *Fly* **6**, 80–92 (2012). https://doi.org/10.4161/fly.19695
7. Wang, K., Li, M. & Hakonarson, H. ANNOVAR: functional annotation of genetic variants from high-throughput sequencing data. *Nucleic Acids Research* **38**, e164 (2010). https://doi.org/10.1093/nar/gkq603
8. Danecek, P. et al. Twelve years of SAMtools and BCFtools. *GigaScience* **10**, giab008 (2021). https://doi.org/10.1093/gigascience/giab008
9. Hundal, J. et al. pVACtools: A Computational Toolkit to Identify and Visualize Cancer Neoantigens. *Cancer Immunology Research* **8**, 409–420 (2020). https://doi.org/10.1158/2326-6066.CIR-19-0401
10. Mudge, J. M. et al. Standardized annotation of translated open reading frames. *Nature Biotechnology* **40**, 994–999 (2022). https://doi.org/10.1038/s41587-022-01369-0
11. Prensner, J. R. et al. What Can Ribo-Seq, Immunopeptidomics, and Proteomics Tell Us About the Noncanonical Proteome? *Molecular & Cellular Proteomics* **22**, 100631 (2023). https://doi.org/10.1016/j.mcpro.2023.100631
12. Fang, L. T. et al. Establishing community reference samples, data and call sets for benchmarking cancer mutation detection using whole-genome sequencing. *Nature Biotechnology* **39**, 1151–1160 (2021). https://doi.org/10.1038/s41587-021-00993-6
13. Musunuri, R. et al. Benchmarking two-technology somatic variant calling on HCC1395 and COLO829. *NAR Genomics and Bioinformatics* **8**, lqag036 (2026). https://doi.org/10.1093/nargab/lqag036
14. Das, S. et al. Identification of putative drug targets in canine osteosarcoma via multi-omic profiling. *Communications Biology* **4**, 1150 (2021). https://doi.org/10.1038/s42003-021-02683-0
15. Talsania, K. et al. Structural variant analysis of a cancer reference cell line sample using multiple sequencing technologies. *Genome Biology* **23**, 255 (2022). https://doi.org/10.1186/s13059-022-02816-6
16. Espejo Valle-Inclan, J. et al. A multi-platform reference for somatic structural variation detection. *Cell Genomics* **2**, 100139 (2022). https://doi.org/10.1016/j.xgen.2022.100139
17. Liu, L. et al. Mutation of the CDKN2A 5′ UTR creates an aberrant initiation codon and predisposes to melanoma. *Nature Genetics* **21**, 128–132 (1999). https://doi.org/10.1038/5082
18. Liu, X., Jian, X. & Boerwinkle, E. dbNSFP v2.0: A Database of Human Non-synonymous SNVs and Their Functional Predictions and Annotations. *Human Mutation* **34**, E2393–E2402 (2013). https://doi.org/10.1002/humu.22376
19. Matsumura, K. et al. Genomic profiling of canine tumors on ROS_Cfam_1.0 (`ZDBF2`). *Frontiers in Veterinary Science* **12**, 1535446 (2025). https://doi.org/10.3389/fvets.2025.1535446
20. Tsuruta, K. et al. Somatic `STAT3` and `JAK1` mutations in canine lymphoid malignancies on ROS_Cfam_1.0. *Journal of Veterinary Medical Science* **86**, 24–0096 (2024). https://doi.org/10.1292/jvms.24-0096
21. Tagawa, M. et al. Validated `SPTBN1` frameshift deletion in canine melanoma on ROS_Cfam_1.0. *Journal of Veterinary Medical Science* **88**, 25–0492 (2026). https://doi.org/10.1292/jvms.25-0492
22. Jaganathan, K. et al. Predicting Splicing from Primary Sequence with Deep Learning. *Cell* **176**, 535–548.e24 (2019). https://doi.org/10.1016/j.cell.2018.12.015

<!-- PART: SUPPLEMENT -->

# Supplementary Information

## Supplementary Methods

### Formal specification of per-copy polyploid slot partitioning

Let *V*(*T*) = {*v*₁, …, *v*ₙ} denote the set of variants overlapping transcript *T* on contig *c*, and let *g*(*v*) be the parsed VCF `Genotype` for sample *s* with ploidy *p*(*v*) = |*g*(*v*).alleles|, phasing flag *φ*(*v*) ∈ {True, False}, and phase-set identifier `ps(v)` (taking the implicit chromosome-wide token when *φ*(*v*) = True and `PS` is absent per VCF 4.3 §1.6.2). Denote by *a*(*v*) the 1-based ALT allele index of *v* in its source VCF record and by *S*(*v*) = {*k* ∈ {0, …, *p*(*v*) − 1} : *g*(*v*).alleles[*k*] = *a*(*v*)} the set of chromosome copies carrying *v*.

Define the homozygous-alt set on contig *c* as:

```text
H(c) = { v in V(T) : p(v) > 0 and for every k in {0, ..., p(v) - 1}, g(v).alleles[k] == a(v) }
```

Notice that partially called genotypes such as `./1` contain an uncalled slot (`None`) and are therefore strictly excluded from *H*(*c*). For every phased block *B* = (`ps`, *p*) containing non-homozygous phased variants *V*(*B*), Varcode constructs one candidate copy group per chromosome copy index *k* ∈ {0, …, *p* − 1}:

```text
G(B, k) = { v in V(B) : k in S(v) } union H(c)
```

If *G*(*B*, *k*) differs from another copy only at slots where a partner allele is uncalled (`None`), Varcode suppresses the unsupported subset copy rather than inventing a partially observed haplotype. Passing `min_group_size=2` yields all multi-variant cis haplotypes for collection collapse (`collapse_cis=True`), whereas `min_group_size=1` yields every distinct somatic-bearing chromosome copy for mixed germline-somatic baseline composition (`PhasePartition.cis_copies`), guaranteeing that both paths resolve identical per-copy alleles.

### Disjoint altered protein intervals for long-range cis haplotypes

When a cis haplotype modifies two or more separated codons on a transcript (for example, two missense substitutions at codons 10 and 200, or a missense mutation at codon 10 paired with a downstream frameshift at codon 180), reporting a single bounding interval `[10, 200]` erroneously labels 189 unchanged interior residues as mutated. Varcode tracks codon-level genomic origins through `GenomicLayout` and compares realized baseline and mutant residues at each mapped codon position, returning `MutationEffect.altered_protein_intervals` as a tuple of minimal half-open intervals `((10, 11), (200, 201))` while preserving `altered_protein_interval` as the outer bounding envelope for backwards compatibility.

## Supplementary Tables

**Supplementary Table S1.** Public datasets and reference assemblies evaluated across Benchmarks 1–6 (100% public, checksum-pinned data).

| Dataset / fixture | Species & assembly | Ensembl / source | Records / scope | Source citation |
| --- | --- | --- | --- | --- |
| `hcc1395-seqc2-snv.vcf.gz` | Human GRCh38 | Ensembl 93 | 39,560 truth SNVs (`PASS`, HighConf/MedConf) | Fang et al., 2021 [12] |
| `hcc1395-seqc2-indel.vcf.gz` | Human GRCh38 | Ensembl 93 | 1,922 truth indels (`PASS`, HighConf/MedConf) | Fang et al., 2021 [12] |
| `hcc1395-lancet2-two-tech.vcf.gz` | Human GRCh38 | Ensembl 93 | 75,825 two-technology somatic calls | Musunuri et al., 2026 [13] |
| `colo829-nygc-v6.vcf.gz` | Human GRCh38 | Ensembl 93 | 43,192 NYGC v6 somatic calls | Musunuri et al., 2026 [13] |
| `colo829-lancet2-two-tech.vcf.gz` | Human GRCh38 | Ensembl 93 | 38,850 two-technology somatic calls | Musunuri et al., 2026 [13] |
| HCC1395 VEP v113 / Germline / Phased VCFs | Human GRCh38 | Ensembl 105 | 1,470 somatic + 23,108 germline + 24,504 phased | Griffith Lab / SEQC2 [9, 12] |
| `hcc1395-consensus-sv.tsv` | Human GRCh38 | Ensembl 93 | 1,788 consensus SV events (6 SV classes) | Talsania et al., 2022 [15] |
| `colo829-sv-truth.vcf` | Human GRCh37 | Ensembl 75 | 134 breakend records → 68 paired SV events | Espejo Valle-Inclan et al., 2022 [16] |
| `canine-osa-vep99.tsv` | Dog CanFam3.1 | Ensembl 99 | 2,141 sample-level records (1,936 unique alleles) | Das et al., 2021 [14] |
| `canine-ros-native.json` | Dog ROS_Cfam_1.0 | Ensembl 2020_10 | 10 curated native canine tumor alleles (26 tx) | Matsumura [19], Tsuruta [20], Tagawa [21] |
| `ORFdata` human ncORF catalogue | Human GRCh38 | Ensembl 115 | 67,529 placed ncORFs across 52,243 transcripts | Mudge [10], Prensner [11] |
| `dbnsfp_validation_set.csv` | Human GRCh37 | Ensembl 75 | 110 validated non-synonymous SNVs | Liu et al., 2013 [18] |
| `HBV_X04615.1.fa` | Hepatitis B virus | GenBank X04615.1 | 3,215 bp circular genome (`P` origin-crossing + `S`) | GenBank X04615.1 |
| `native_references/cases.json` + `dog-mito.json` | Mouse / Dog / CHM13 | Native GTF + FASTA | 100 multi-assembly + 4 mitochondrial Table 2 cases | Varcode test suite |

**Supplementary Table S2.** Head-to-head annotator throughput and parity comparing `fast`, `dna`, and `transcript_model` across three benchmark slices (`Benchmark 1`).

| Benchmark slice | Variants | Effects (`dna`) | `fast` (var/s) | `dna` (var/s) | `transcript_model` (var/s) | `dna` vs. `transcript_model` exact | `dna` vs. `fast` exact |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| HCC1395 SEQC2 Indel (complete) | 1,922 | 5,535 | 284.4 | 153.7 | 155.1 | 5,535 / 5,535 (100.00%) | 5,519 / 5,535 (99.71%) |
| HCC1395 SEQC2 SNV (2,500 slice) | 2,500 | 6,846 | 311.0 | 135.5 | 134.5 | 6,846 / 6,846 (100.00%) | 6,846 / 6,846 (100.00%) |
| COLO829 NYGC v6 (2,500 slice) | 2,500 | 5,696 | 304.4 | 191.9 | 190.0 | 5,696 / 5,696 (100.00%) | 5,688 / 5,696 (99.86%) |

**Supplementary Table S3.** `ORFdata` GRCh38/Ensembl 115 noncanonical ORF biotype composition and newly protein-altering somatic variant breakdown (`Benchmark 5`).

| Metric / category | Count (Catalogue / HCC1395 / COLO829) |
| --- | --- |
| Placed `ORFdata` ncORFs (GRCh38 / Ensembl 115) | 67,529 ORFs across 52,243 transcripts |
| Catalogue breakdown by ORF class | uORF: 27,359 · lncRNA: 17,426 · intORF: 10,075 · uoORF: 6,722 · dORF: 4,414 · processed_transcript: 968 · doORF: 565 |
| HCC1395 SEQC2 newly coding via ncORF (+12 variants, 143 effects) | Former canonical class: FivePrimeUTR (5), ThreePrimeUTR (2), Intronic (2), NoncodingTranscript (2), Silent (1) |
| COLO829 NYGC v6 newly coding via ncORF (+7 variants, 17 effects) | Former canonical class: FivePrimeUTR (3), ThreePrimeUTR (1), NoncodingTranscript (1), Silent (1), Unresolved (1) |
| De novo created ORF starts (`discover_created_orfs`, `ATG`) | HCC1395: 30 variants (133 starts) · COLO829: 17 variants (46 starts) · `CDKN2A c.-34G>T`: exact 36-aa match |

<!-- PART: APPENDICES -->

# Appendices (Living Engineering Notes)

## Appendix A: Reproducing All Benchmarks, Figures, and Deliverables

Every empirical table and figure in this technical report can be reproduced directly from the `openvax/varcode` repository checkout after installing the pinned PyEnsembl reference genomes (`GRCh37:75`, `GRCh38:93`, `GRCh38:105`, `GRCh38:115`, `CanFam3.1:99`, `ROS_Cfam_1.0:2020_10`):

```bash
# 1. Execute all six public empirical benchmark suites -> benchmarks/technical_report/results/*.json
python benchmarks/technical_report/run_benchmarks.py

# 2. Render all six vector SVG figures -> docs/assets/technical-report/figures/fig{1..6}_*.svg
python benchmarks/technical_report/make_figures.py

# 3. Compile the living Technical Report PDF + Word DOCX (never modifies preprint/)
python scripts/build_technical_report.py

# 4. Independently compile the frozen XeLaTeX Preprint Snapshot (main, supplement, combined)
python preprint/build_preprint.py --sync-figures
```

## Appendix B: Varcode v14 API Surface & Ecosystem Evolution

Between `v14.0` and `v14.7.4`, Varcode underwent a sustained architectural consolidation aimed at reducing API surface area while unifying long-range haplotype, splice, structural, and noncanonical-ORF modeling:

- **Smaller, clearer root namespace (`v14.7.0`):** `varcode.__all__` was trimmed from 147 to 117 exports by moving 30 low-level or method-duplicated helpers into their canonical submodules while keeping lazy compatibility aliases during `14.x`.
- **Self-contained typed collections (`v14.6.0`):** The `Collection[T]` base class was moved directly into `varcode.collection`, dropping the external `sercol` dependency and enabling full `ty` static type verification across `VariantCollection` and `EffectCollection`.
- **Member-aware cis-haplotype queries (`v14.5.0`):** `EffectCollection.effects_for_variant()` and `top_priority_effect_per_variant(include_haplotype_members=True)` eliminated local member-scanning workarounds in `Isovar` and `Vaxrank`.
- **Offline and serialization hardening (`v14.7.0`–`v14.7.2`):** Fixed `.csv.gz` round-trips, `NA`/`NULL`/`#` contig preservation, and strict `OPENVAX_OFFLINE=1` enforcement before remote VCF downloads via `datacache.fetch_file`.
