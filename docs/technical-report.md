# Varcode: Haplotype- and isoform-aware variant effect prediction for neoantigen discovery and comparative cancer genomics

Unified mutant-transcript modeling, polyploid and germline phasing, structural-variant and noncanonical-ORF translation, and empirical validation across human and canine cancer benchmarks

**Alex Rubinsteyn¹˒²\*, Timothy J. O’Donnell², Tavi Nathanson², Arun Ahuja², Jeffrey Hammerbacher²**

*¹ Personalized Immunotherapy Research Lab (PIRL), Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA · ² Hammer Lab, Department of Genetics and Genomic Sciences, Icahn School of Medicine at Mount Sinai, New York, NY, USA · \*Correspondence: alex.rubinsteyn@unc.edu*

**Varcode 15.21.8 · December 27, 2026** · [Download Technical Report PDF](assets/technical-report/varcode-technical-report.pdf) · [Download Word](assets/technical-report/varcode-technical-report.docx) · [Preprint PDF](https://github.com/openvax/varcode/blob/main/preprint/varcode-preprint-main.pdf) · [Benchmark suite](https://github.com/openvax/varcode/blob/main/benchmarks/technical_report/run_benchmarks.py)

### Abstract

Variant effect predictors sit at the base of cancer genomics and personalized immunotherapy pipelines, yet most annotators evaluate each somatic call as an isolated single-site edit against a haploid reference genome. In tumors, candidate targets depend on the exact protein translated from a patient’s chromosome copy: nearby germline polymorphisms and cis-linked somatic mutations modify major histocompatibility complex (MHC) epitope windows, canonical splice-site disruptions cause exon skipping or intron retention, structural rearrangements generate chimeric reading frames, and translated noncanonical open reading frames (ncORFs) extend the coding proteome beyond canonical annotations.

We present **Varcode** (`v15.16.0`), an open-source Python library for haplotype- and isoform-aware variant effect prediction and mutant protein realization. Varcode models single-nucleotide variants (SNVs), indels, cis haplotypes, splice disruptions, structural variants (SVs), ncORFs, and variant-created start codons on a shared coordinate-preserving layout engine (`GenomicLayout` and `MutantTranscript`). It composes somatic calls against explicit patient germline baselines (`GermlineContext`), partitions phased diploid and polyploid blocks directly by chromosome copy slot without inventing absent chimeras, and surfaces incomplete coding sequence (CDS) boundaries and hypothesis-budget limits explicitly rather than guessing.

Across six public human and canine somatic cohorts (201,490 variant records; 525,970 transcript effects), Varcode’s default `dna` annotator matches its full `transcript_model` engine across 18,077/18,077 (100.00%) paired benchmark effects. Against Ensembl VEP v113 on HCC1395 (Ensembl 105 GRCh38), Varcode achieves 4,304/4,304 (100.00%) non-splice `protein_coding` concordance, 980/980 (100.00%) exact full mutant protein identity, and 33/33 (100.00%) byte-for-byte frameshift tail agreement with VEP `--plugin Frameshift`, while realizing mutant protein sequences on 66 canonical splice-site effects that VEP leaves untranslated. Against VEP 99 on canine osteosarcoma (2,141 records), Varcode matches 1,956/1,957 (99.95%) complete-CDS records and flags all 184 partial-CDS or `IG_V_gene` boundaries. Composing HCC1395 somatic calls with matched HCC1395BL germline variants and phased haplotypes alters 89/398 (22.36%) full mutant proteins, changes MHC-I 9-mer (7/398, 1.76%) and MHC-II 15-mer (8/398, 2.01%) windows, and reclassifies `VCX` p.P194L to a 3′ untranslated region (UTR) variant. Adding `ORFdata` (67,529 ncORFs) and de novo start discovery expands HCC1395 (+12 ncORF, 30 created-ORF) and COLO829 (+7 ncORF, 17 created-ORF) coding candidates. Native validation reaches 100.0% across `dbNSFP` (110/110), native canine `ROS_Cfam_1.0` alleles (10/10), and circular `HBV X04615.1` (120/120).

### Introduction

Translating tumor DNA and RNA sequencing into personalized neoantigen vaccines, engineered TCR therapies, or functional genetics requires more than categorical Sequence Ontology labels such as `missense_variant` or `splice_acceptor_variant`. Downstream immunogenicity tools in the OpenVax stack, including `MHCflurry` (pan-allele MHC-I binding and presentation prediction [1]), `Topiary` (epitope extraction and MHC binding orchestration [2]), `Isovar` (RNA-seq read-level mutant sequence reconstruction [3]), and `Vaxrank` (personalized vaccine candidate ranking [4]), require exact full-length patient baseline and mutant protein sequences paired with provenance recording which alleles, splice choices, reading frames, and uncertainty bounds produced each sequence.

Command-line variant annotators such as Ensembl VEP [5], SnpEff [6], ANNOVAR [7], and `bcftools csq` [8] are fast and widely used for single-site categorical annotation, and pipelines such as `pVACtools` [9] layer phased-VCF post-processing on top of VEP plugins. Four structural failure modes still recur whenever categorical annotators are used for full protein realization in tumors:

1. **Reference-relative blind spots and haplotype chimeras.** Evaluating somatic calls against a haploid reference ignores nearby germline polymorphisms and cis-linked somatic mutations that change the 8–15 amino-acid (aa) MHC peptide window or introduce upstream stop codons and frameshifts. Conversely, naive pairwise cis grouping in diploid or polyploid tumors merges variants that share pairwise chromosome copies into chimeric haplotypes absent from every physical chromosome.
2. **Untranslated splice-site and structural rearrangements.** Standard annotators emit a label (`splice_acceptor_variant`) with no mutant protein at canonical splice disruptions, and leave deletions, tandem duplications, inversions, and inter-chromosomal breakends (BNDs) without coordinate-mapped open templates or fusion reading-frame tracking.
3. **Silent conflation of unknown and unchanged.** Partial transcripts lacking annotated start or stop codons, symbolic insertions lacking inserted bases, or unphased multi-variant regions with combinatorial ambiguity are often skipped, coerced to reference-identical sequences, or extrapolated past annotated CDS boundaries.
4. **Exclusion of noncanonical coding space and non-human or non-linear genomes.** Ribosome-profiling and immunopeptidomics catalogues document widespread translation of upstream ORFs (uORFs), downstream ORFs (dORFs), internal ORFs (intORFs), and lncRNAs [10, 11]. Meanwhile, comparative oncology assemblies (canine `CanFam3.1` and `ROS_Cfam_1.0`, murine `GRCm39`, human telomere-to-telomere `CHM13`), mitochondrial genomes (NCBI Table 2), selenoproteins (`UGA` recoding), and circular viral genomes such as hepatitis B virus (HBV) break linear nuclear GRCh38 assumptions.

**Varcode** (`v14.7.6`) is a typed Python library and command-line tool that represents realized mutant transcripts and proteins as first-class objects (Table 1; Figure 1). It reads reference gene annotations through `PyEnsembl` (the OpenVax Ensembl GTF/FASTA interface) and noncanonical ORF catalogues through `ORFdata` (curated human and mouse ncORFs backed by ribosome profiling, proteomics, and immunopeptidomics). Rather than maintaining separate calculators for SNVs, multi-nucleotide variants (MNVs), phased haplotypes, splice disruptions, SVs, and ncORFs, Varcode v14 executes all of them on a shared coordinate-preserving layout (`GenomicLayout` and `MutantTranscript`), attaches alternative hypotheses through one unified `.candidates` graph (`EffectCandidate`), and enforces a strict contract: `None` always means unknown, never unchanged.

**Table 1.** Capabilities of Varcode (`v14.7.6`) compared with widely used variant effect annotation tools.

| Capability | Varcode (`v14.7.6`) | Ensembl VEP [5] | SnpEff [6] | ANNOVAR [7] | `bcftools csq` [8] |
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

*Figure 1. Architecture of Varcode (`v14.7.6`). Genomic variants, structural breakends, patient germline contexts, VCF/RNA phase resolvers, reference genomes, and ORFdata catalogues enter a unified realization engine combining a guarded interior-exon fast path (`dna` default) with coordinate-mapped `GenomicLayout` haplotype, splice, structural, and noncanonical-ORF realization. Typed `MutationEffect` graphs retain alternative `.candidates` and explicit uncertainty contracts for downstream OpenVax tools (`Isovar`, `Topiary`, `Vaxrank`, and `Proteome` export).*

## Public somatic benchmark landscape and annotator parity

*Results*

To evaluate robustness, throughput, and annotator parity across mutation classes and species using only public data, we ran Varcode across six complete, checksum-pinned somatic call sets: two human reference cancer cell lines, **HCC1395** (triple-negative breast cancer: SEQC2 v1.2.1 truth SNVs and indels [12], plus Lancet2 two-technology calls [13]) and **COLO829** (metastatic melanoma: NYGC v6 truth and Lancet2 two-technology calls [13]), together with a published **canine osteosarcoma** cohort (`CanFam3.1`, Ensembl 99 [14]) (Figure 2; Table 2).

Across all six fixtures, totaling **201,490 somatic variant records** and **525,970 transcript-level effects**, Varcode annotated every call under `raise_on_error=True` with zero uncaught exceptions. Whole-genome human call sets are predominantly intergenic (43.7%–53.1%) and intronic (33.0%–37.8%), with 0.51%–1.30% of calls altering a canonical protein sequence (354 variants in HCC1395 SEQC2 SNVs, 25 in HCC1395 SEQC2 Indels, 444 in HCC1395 Lancet2, 288 in COLO829 NYGC v6, and 199 in COLO829 Lancet2). In the exome-focused canine osteosarcoma table, 1,988/2,141 (92.9%) sample-level records modify a protein sequence (Figure 2A).

![Consequence spectrum across six public human and canine somatic cohorts and head-to-head throughput and parity comparing fast, dna, and transcript_model annotators.](assets/technical-report/figures/fig2_somatic_landscape.svg)

*Figure 2. Public somatic cohort benchmark and annotator parity. (A) Top-priority consequence distribution across all six public cohorts (201,490 variant records, 525,970 transcript-level effects). Overlapping benchmark call sets for HCC1395 and COLO829 are reported per fixture and never summed as unique mutations. (B) Single-core throughput and exact class-plus-protein parity comparing legacy `fast`, default `dna`, and full `transcript_model` across three benchmark slices (18,077 total transcript effects).*

**Table 2.** Full-cohort evaluation across six public human and canine somatic call sets using Varcode’s default `dna` annotator (single-core wall time per cohort).

| Public cohort | Reference | Variant records | Transcript effects | Protein-modifying variants | Protein-modifying effects | Single-core time (s) | Throughput (var/s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HCC1395 SEQC2 SNV [12] | GRCh38 / Ensembl 93 | 39,560 | 112,733 | 354 | 889 | 387.1 | 102.2 |
| HCC1395 SEQC2 Indel [12] | GRCh38 / Ensembl 93 | 1,922 | 5,535 | 25 | 44 | 26.1 | 73.8 |
| HCC1395 Lancet2 two-tech [13] | GRCh38 / Ensembl 93 | 75,825 | 205,542 | 444 | 1,070 | 617.4 | 122.8 |
| COLO829 NYGC v6 [13] | GRCh38 / Ensembl 93 | 43,192 | 103,521 | 288 | 721 | 348.0 | 124.1 |
| COLO829 Lancet2 two-tech [13] | GRCh38 / Ensembl 93 | 38,850 | 93,094 | 199 | 534 | 325.6 | 119.3 |
| Canine OSA (Das 2021) [14] | CanFam3.1 / Ensembl 99 | 2,141 | 5,545 | 1,988 | 4,664 | 16.6 | 128.7 |

### Exact parity between `dna` and `transcript_model`, and splice-outcome upgrades over legacy `fast`

Comparing Varcode’s three registered annotators (`fast`, `dna`, and `transcript_model`) across three benchmark slices (all 1,922 HCC1395 SEQC2 indels yielding 5,535 effects, 2,500 HCC1395 SEQC2 SNVs yielding 6,846 effects, and 2,500 COLO829 NYGC v6 calls yielding 5,696 effects) confirms **18,077 / 18,077 (100.00%) exact consequence-class and mutant-protein parity** between the default `dna` annotator and full `transcript_model` (Figure 2B; Supplementary Table S2).

Against legacy `fast` (Varcode v10), `dna` matches identically on **6,846/6,846 (100.00%)** HCC1395 SNV effects, **5,688/5,696 (99.86%)** COLO829 effects, and **5,519/5,535 (99.71%)** HCC1395 indel effects. All 24 differences across the 18,077 effects occur at exon-intron boundaries or complex indels where legacy `fast` emitted a bare `ExonicSpliceSite`, `IntronicSpliceSite`, or `SpliceAcceptor` wrapper without realizing the spliced RNA product, whereas `dna` resolved the underlying `FrameShift`, `Deletion`, `ComplexSubstitution`, UTR, or `Unresolved` transcript-model outcome. On whole-genome slices where >95% of calls are intergenic or intronic and `PyEnsembl` interval lookup dominates runtime, `dna` and `transcript_model` run at comparable throughput (120.3–163.1 var/s vs. 132.6–183.7 var/s), approximately 1.7–2.2× slower than legacy `fast` (230.3–270.9 var/s) in return for full `MutantTranscript` realization, unified `.candidates` graphs, and explicit uncertainty tracking.

## Head-to-head validation against Ensembl VEP across human and canine cancers

*Results*

To validate predictions against an independent reference implementation, we compared Varcode head-to-head with **Ensembl VEP** on two public cancer datasets spanning two species, two assemblies, and two VEP releases (Figure 3; Table 3).

![Head-to-head concordance of Varcode against Ensembl VEP v113 on human HCC1395 and VEP 99 on canine osteosarcoma.](assets/technical-report/figures/fig3_vep_concordance.svg)

*Figure 3. Mechanistic head-to-head comparison of Varcode (`v14.7.6`) versus Ensembl VEP. (A) Human HCC1395 somatic exome annotated with Ensembl VEP v113 (Ensembl 105 GRCh38, `--plugin Frameshift --plugin Wildtype`, n = 8,394 transcript-variant effects). (B) Canine osteosarcoma cohort annotated with Ensembl VEP 99 (CanFam3.1, Das et al. 2021 [14], n = 2,141 sample-level records).*

**Table 3.** Mechanistic breakdown of Varcode (`v14.7.6`) versus Ensembl VEP on human HCC1395 (VEP v113) and canine osteosarcoma (VEP 99).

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

### Complete coding protein and frameshift-tail identity on HCC1395, plus 66 splice-site protein realizations

On the public Griffith Lab / SEQC2 HCC1395 somatic exome VCF (`n = 1,470` somatic calls; `8,394` transcript-variant pairs overlapping Ensembl 105 GRCh38, annotated with Ensembl VEP v113 using `--plugin Frameshift` and `--plugin Wildtype`), stratifying every pair by biotype and CDS completeness leaves zero unexplained discrepancies (Figure 3A):

- **Complete `protein_coding` non-splice concordance:** **4,304 / 4,304 (100.00%)** transcript effects agree between Varcode and VEP v113 across missense, synonymous, stop-gained, frameshift, in-frame indel, UTR, splice-region, and intronic calls.
- **Exact full mutant protein sequence verification:** Across all **980** complete `protein_coding` protein-altering effects with matching VEP `WildtypeProtein` baselines, Varcode reproduces the exact mutant protein string **980 / 980 (100.00%)** times, including **33 / 33 (100.00%)** byte-for-byte identical C-terminal frameshift tails verified against VEP’s `FrameshiftSequence` plugin output.
- **Splice-outcome realization where VEP emits no protein:** Across all **66** canonical `protein_coding` `splice_acceptor_variant` and `splice_donor_variant` transcript effects in HCC1395, VEP reports only a consequence label with no mutant protein sequence. Varcode realizes concrete exon-skipping and splice-altering `MutantTranscript` candidates with translated peptides, including a 20-residue in-frame exon-skip deletion in `ALG5` (`chr13 g.36972023_36972054del`, `p.NQMAIACGSRAHLEKESIAQ188del` across 9 isoforms) and exon-skip frameshifts in `RASGRF1` (`p.F149fs`) and `UBE2I` (`chr16 g.1320437G>C`, `p.I112fs`), while retaining alternative intron-retention and cryptic-splice hypotheses in `.candidates`.
- **Explicit policy boundaries:** The remaining pairs reflect two intentional semantic contracts rather than errors: **3,249** effects on non-`protein_coding` biotypes (chiefly nonsense-mediated decay [NMD] transcripts, which VEP translates unconditionally while Varcode reports as `NoncodingTranscript` by default and supports opt-in via `annotate_noncanonical_coding=True`) and **775** effects on transcripts missing an annotated start or stop codon, which Varcode marks explicitly as `IncompleteTranscript`.

### Canine osteosarcoma (CanFam3.1 / Ensembl 99 VEP) confirms cross-species accuracy and partial-CDS discipline

On Das et al.’s published canine osteosarcoma somatic table (`2,141` sample-level rows across `1,936` unique alleles, CanFam3.1 / Ensembl 99 VEP [14]), applying the published one-letter protein HGVS independently to each reference peptide matches Varcode on **1,954/1,954** protein-change records (including frameshift prefix and termination distance), **1/1** stop-loss record, and **1/1** splice-site record (**1,956 / 1,957 [99.95%]** evaluable complete-CDS concordance), plus **1** initiation mutation where VEP reports `p.M1?` and Varcode classifies the surviving `TTG` start codon as `AlternateStartCodon` (Figure 3B). All **184** remaining records (181 partial CDS transcripts lacking annotated start or stop codons and 3 `IG_V_gene` loci) are surfaced explicitly as unresolved rather than assigned extrapolated protein sequences.

## Patient germline composition, cis-haplotype collapse, and polyploid phasing

*Results*

In a patient’s tumor, somatic mutations are translated on a patient-specific germline haplotype rather than on the haploid reference assembly. To measure how often reference-relative annotation alters candidate neoantigens in a human tumor, we annotated the 1,470 HCC1395 somatic calls jointly with 23,108 matched HCC1395BL germline calls (`GermlineContext`) and 24,504 phased tumor and germline records (`VCFPhaseResolver`) from the public Griffith Lab HCC1395 pVACseq phasing dataset (Figure 4A; Table 4).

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

Out of **398** coding somatic variants in HCC1395, composing matched germline variants and phased haplotypes changes the full-length mutant protein sequence for **89 / 398 (22.36%)** variants (Figure 4A). Most protein-level differences arise from distal germline substitutions >50 aa from the somatic site (`72` variants) or local substitutions 15–50 aa away (`10` variants), which affect full-length recombinant protein modeling and flanking cleavage context. For peptide vaccine design, **7 / 398 (1.76%)** coding somatic variants have an altered **MHC-I 9-mer epitope window** and **8 / 398 (2.01%)** have an altered **MHC-II 15-mer epitope window**:

- **False-positive neoantigen elimination (`VCX`):** Reference-relative annotation calls `chrX g.7843976C>T` a coding missense substitution (`p.P194L`). Against the HCC1395BL germline baseline, an inherited upstream terminating allele 59 residues earlier ends translation before codon 194, reclassifying the somatic call as a non-coding **`ThreePrimeUTR`** variant.
- **Cis-somatic deletion collapse (`KHDC3L`):** Two somatic deletions separated by 4 bp (`chr6 g.73363142_73363172del` and `chr6 g.73363177delG`) reside on the same chromosome copy and collapse under `collapse_cis=True` into one two-member frameshift haplotype (`p.L73fs`). Member-aware `EffectCollection` lookups (`effects_for_variant()` and `top_priority_effect_per_variant(include_haplotype_members=True)`) keep both constituent calls addressable in downstream per-variant tables.
- **Proximal germline polymorphisms inside MHC windows (`UQCC1`, `ASMTL`, `PCLO`, `CCDC66`):** Inherited cis variants 7 aa away (`UQCC1`), 13 aa away (`ASMTL`), or upstream in-frame insertions (`PCLO`, `CCDC66`) directly alter the neoantigen peptides that `Topiary` and `Vaxrank` pass to MHC binding predictors.

### Eliminating diploid and polyploid phantom chimeras via per-copy slot partitioning

Multi-variant phasing fails when it relies on transitive closure of pairwise `in_cis(v1, v2)` queries. Even in diploid genomes, a homozygous-alt allele `C` (`1|1`) is in cis with both `A` (`1|0`) and `B` (`0|1`), so connected-component merging fabricates a nonexistent `{A, B, C}` haplotype. In aneuploid and polyploid tumors, three variants in one triploid phase block with genotypes `A = 1|1|0`, `B = 0|1|1`, and `C = 1|0|1` share a chromosome copy for **every pair** (`in_cis(A, B) = True`, `in_cis(B, C) = True`, `in_cis(A, C) = True`), yet **no chromosome copy carries all three** (Figure 4B).

Varcode (`v14.7.1+`) avoids this failure mode by partitioning phased blocks directly by chromosome copy slot (`VCFPhaseResolver.cis_groups(variants, min_group_size=...)`) within each `(contig, phase_set, ploidy)` block, using the same copy-slot partition for both somatic collection collapse and mixed germline-somatic composition (`PhasePartition.cis_copies`). On our formal `EGFR` (`ENST00000275493`) verification matrix, Varcode resolves the diploid `1|0` + `0|1` + `1|1` case into **2** two-variant haplotypes (`{A, C}`, `{B, C}`), resolves the triploid `1|1|0` + `0|1|1` + `1|0|1` triangle into **3** two-variant chromosome copies (`{A, C}`, `{A, B}`, `{B, C}`), reproduces the exact independent per-copy baseline and mutant proteins when two triploid variants are supplied as germline background against a somatic call on two copies, and returns `None` (undetermined, enumerating bounded cis/trans hypotheses) for unphased `0/1` pairs.

For two phased carriers, the resolver compares observed ALT slots first, then all possible ALT slots including missing calls. An observed overlap establishes cis. Disjoint possible sets establish trans. The remaining cases are unresolved, including a copy missing at both loci. Only observed overlaps support a cis group.

## Structural variants, gene fusions, noncanonical ORFs, and de novo start discovery

*Results*

Tumors also generate candidate antigens from large genomic rearrangements, translated noncanonical ORFs, and variant-created translation initiation sites. Varcode v14 handles all three inside the same `MutationEffect` and `Proteome` pipeline (Figure 5).

![Structural variant consequence landscapes on HCC1395 and COLO829 and coding-space expansion via ORFdata noncanonical ORFs and de novo created ORF starts.](assets/technical-report/figures/fig5_sv_ncorf_expansion.svg)

*Figure 5. Structural variants and noncanonical coding-space expansion. (A) Top-priority consequence distribution of structural variant events on HCC1395 consensus SVs (n = 1,788 events, 82,107 effects, Talsania et al. 2022 [15]) and COLO829 truth SVs (n = 68 paired events from 134 breakends, 544 effects, Espejo Valle-Inclan et al. 2022 [16]). (B) Somatic coding-space expansion on HCC1395 SEQC2 and COLO829 NYGC v6 combining canonical CDS annotation, ORFdata noncanonical ORFs (67,529 ncORFs on Ensembl 115), and opt-in `discover_created_orfs` start-gain scanning.*

### Structural variants and paired breakends on HCC1395 and COLO829

We evaluated Varcode’s structural variant engine on two published cancer SV truth sets (Figure 5A):

- **HCC1395 consensus SVs (Talsania et al. 2022 [15], GRCh38 / Ensembl 93):** Annotating all **1,788** consensus events (717 `DEL`, 551 `INS`, 230 `DUP`, 146 `TRA`, 133 `INV`, 11 complex `BND`) produced **82,107** transcript-level effects in **32.87 s** with every lazy alternative materialized and verified. Resolved coding and structural consequences include **4,140** `ExonLoss`, **266** `GeneFusion`, **159** `TranslocationToIntergenic`, **58** `FrameShift`, **39** `Insertion`, **37** `StartLoss`, **18** `Deletion`, and **14** `FrameShiftTruncation` effects. Where consensus tables omit exact inserted bases or strand orientation, Varcode preserves explicit open rearrangement templates (`MutantTranscript.template_sequence()` and `exit_frame`) and surfaces **25,950** `StructuralVariantEffect` and **688** `Unresolved` records rather than fabricating sequence.
- **COLO829 somatic SV truth (Espejo Valle-Inclan et al. 2022 [16], GRCh37 / Ensembl 75):** Loading all **134** raw VCF breakend and SV records with `parse_structural_variants=True` and pairing reciprocal breakends via `pair_breakends()` yields **68** events (38 `DEL`, 14 `BND`, 7 `DUP`, 7 `INV`, 2 `INS`) and **544** transcript effects in **3.90 s**. Notable resolved calls include an intragenic **PTEN** deletion (`DEL(10:89700299-89712340)`) classified directly as **`FrameShift: p.G165fs`**, a **GOLGA6L2** inter-chromosomal translocation (`BND(15:23685608 -> 20:37274468)`) resolved to **`GeneFusion`**, a **PARD3** multi-exon deletion resolved to **`ExonLoss`**, and a sequence-less symbolic **TMEM132D** insertion (`INS(12:129771777)`) marked **`Unresolved`** (`unresolved-sequence-unavailable`).

### Noncanonical ORFs (`ORFdata`) and de novo created ORF starts expand tumor coding space

Passing `extra_orfs` to `VariantCollection.effects()` annotates somatic variants against **67,529** placed human GRCh38 noncanonical ORFs from `ORFdata` [10, 11] across **52,243** Ensembl 115 transcripts (27,359 uORFs, 17,426 lncRNA ORFs, 10,075 intORFs, 6,722 uoORFs, 4,414 dORFs, 968 processed-transcript ORFs, and 565 doORFs). Separately, opt-in `discover_created_orfs()` scans paired baseline and mutant RNAs for newly created initiation codons using genomic-origin ancestry tracking so shifted pre-existing starts are excluded (Figure 5B):

- **Published positive control (`CDKN2A c.-34G>T`, Liu et al. 1999 [17]):** Across Ensembl 93, 105, and 115 (`ENST00000498124`), `discover_created_orfs()` reproduces the experimentally validated 36-residue upstream-AUG conditional peptide `MGRAGSGRRGAAWSRRRGAAWSLRLTGWPRPRPGVG`.
- **HCC1395 SEQC2 (41,482 SNV+Indel calls, Ensembl 115):** Alongside **392** canonical protein-altering somatic variants, `ORFdata` identifies **+12 (+3.1%)** newly protein-altering variants across **143** ncORF protein-modifying effects (142 `Substitution`, 1 `StartLoss`) that canonical annotation classified as `FivePrimeUTR` (5), `ThreePrimeUTR` (2), `Intronic` (2), `NoncodingTranscript` (2), or `Silent` (1). Scanning UTR and noncoding transcripts identifies **30** somatic variants creating **133** de novo `ATG` ORF starts.
- **COLO829 NYGC v6 (43,192 calls, Ensembl 115):** Alongside **298** canonical protein-altering variants, `ORFdata` identifies **+7 (+2.3%)** newly protein-altering variants across **17** ncORF protein-modifying effects (14 `Substitution`, 2 `StopLoss`, 1 `StartLoss`, formerly `FivePrimeUTR` [3], `ThreePrimeUTR` [1], `NoncodingTranscript` [1], `Silent` [1], and `Unresolved` [1]). Scanning UTR and noncoding transcripts identifies **17** variants creating **46** de novo ORF starts.

## Multi-species native references, non-standard genetic codes, and circular viral genomes

*Results*

Translational genomics increasingly extends beyond nuclear human GRCh38 to preclinical murine models (`GRCm39`), spontaneous canine oncology (`CanFam3.1` and `ROS_Cfam_1.0`), human telomere-to-telomere assemblies (`T2T-CHM13`), mitochondrial mutations, selenoproteins, and circular oncogenic viruses. We validated Varcode across five independent multi-species and non-standard-biology suites, observing **100.0% exact concordance across all five panels** (Figure 6).

![Multi-species, native assembly, non-standard genetic code, and circular origin-crossing HBV X04615.1 validation scorecard and coordinate unwrapping schematic.](assets/technical-report/figures/fig6_multispecies_native.svg)

*Figure 6. Cross-species, native-assembly, genetic-code, and circular viral validation. (A) Exact concordance across five verification panels: human `dbNSFP` (`GRCh37`/Ensembl 75, 110/110), circular `HBV X04615.1` polymerase and surface sweep (120/120), native canine `ROS_Cfam_1.0` published alleles (10/10 across 26 complete transcripts), curated multi-assembly panel (`dog` = 83, `T2T-CHM13` = 13, `mouse GRCm39` = 4), and canine mitochondrial NCBI Table 2 cases (4/4). (B) `TranscriptFrame` circular-origin unwrapping on the 3,215 bp `HBV X04615.1` genome, resolving both the origin-crossing 843-aa polymerase (`join(2307..3215, 1..1623)`) and the nested overlapping surface frame (`155..835`).*

- **Human `dbNSFP` validation (`GRCh37` / Ensembl 75 [18]):** **110 / 110 (100.0%)** exact amino-acid substitution matches across Ensembl 75 transcripts.
- **Native canine `ROS_Cfam_1.0` (`Ensembl 2020_10`, zero liftover):** All **10 / 10 (100.0%)** published canine tumor alleles from Matsumura et al. 2025 (`ZDBF2` [19]), Tsuruta et al. 2024 (`STAT3` Y640F and `JAK1` [20]), and Tagawa et al. 2026 (`SPTBN1` `p.N795fs` [21]) match their published consequences and independent RNA translations across all **26** compatible complete transcripts directly on `ROS_Cfam_1.0`.
- **Circular origin-crossing viral genome (`HBV X04615.1`, 3,215 bp):** On HBV, the 843-aa polymerase gene (`P`) crosses the circular contig origin (`GenBank join(2307..3215, 1..1623)`) while overlapping the nested Surface (`S`) reading frame (`155..835`). Varcode’s `TranscriptFrame` unwraps origin-crossing exon coordinates into monotonic virtual coordinates (`3215 -> 3216..4838`), yielding **120 / 120 (100.0%)** exact consequence and amino-acid matches across pre-origin `P`, post-origin `P`, and nested `S` positions (Figure 6B).
- **Multi-assembly and non-standard genetic codes:** Varcode passes 100 curated native multi-assembly cases (`83` canine, `13` human `T2T-CHM13`, `4` murine `GRCm39`), vertebrate mitochondrial translation (NCBI Table 2: `AGA`/`AGG` termination, `UGA` = Trp, `AUA` = Met; 4/4 canine mitochondrial cases), and selenocysteine (`UGA` recoding via annotated `U` residues).

## Discussion

*Discussion*

Across cancer immunotherapy workflows, errors in neoantigen selection rarely come from translating an isolated missense codon; they come from boundary conditions, unstated phase assumptions, and silent coercion of unknown states into reference sequences.

On complete canonical `protein_coding` non-splice sites, Varcode agrees 100.00% with Ensembl VEP v113 (4,304/4,304 consequences; 980/980 exact full proteins; 33/33 exact frameshift tails). The practical differences appear where tumor biology departs from isolated haploid SNVs:

1. **Splice-site protein realization:** 66 canonical splice-site transcript effects in HCC1395 yield concrete exon-skipping or frameshift proteins in Varcode where VEP stops at a consequence label. Because alternative splicing cannot be uniquely determined from DNA alone, Varcode pairs its selected prediction with all enumerated mechanisms in `.candidates`, letting `Isovar` [3] reconcile those hypotheses against tumor RNA-seq reads rather than discarding plausible isoforms upstream.
2. **Germline and cis-haplotype composition:** In HCC1395, 22.36% of coding somatic variants produce a different full-length mutant protein on the patient’s germline haplotype, 1.76%–2.01% alter the MHC-I 9-mer or MHC-II 15-mer epitope window, and a putative somatic missense neoantigen (`VCX` p.P194L) disappears behind an upstream germline stop codon. In polyploid tumors, copy-slot phasing (`VCFPhaseResolver.cis_groups`) ensures that composing phased calls never invents chimeric haplotypes absent from every chromosome copy.
3. **Coding-space expansion and structural rearrangements:** Integrating `ORFdata` ncORFs (+2.3% to +3.1% newly protein-altering somatic variants in COLO829 and HCC1395) and de novo created-ORF scanning brings noncanonical target classes under the same `EffectCollection` and `Proteome` provenance interfaces used for canonical CDSs and structural fusions.

### Scope, trade-offs, and limitations

Three practical trade-offs bound how Varcode should be applied. First, on whole-genome cohorts dominated by >95% intronic and intergenic calls, `dna` runs at 74–124 var/s on a single core (vs. 230–271 var/s for legacy `fast`) because `PyEnsembl` coordinate queries and `GenomicLayout` initialization carry fixed Python overhead. Pipelines filtering millions of non-coding calls should pre-filter by genomic interval or shard across chromosomes before running full haplotype and splice realization. Second, `dna` and `transcript_model` treat DNA-only splice and structural candidates as **uncalibrated structural hypotheses**, not expression probabilities: `effect_priority` ranks by coding severity rather than biological likelihood, and RNA confirmation remains the responsibility of `Isovar` [3] and downstream ranking tools (`Vaxrank` [4]). Third, although `v14.7.0` added phased cis fusions across 2-partner and multi-segment SV paths, joint composition of arbitrary structural rearrangements with unphased splice-altering germline backgrounds remains bounded by explicit hypothesis caps (`max_phase_hypotheses=8`, `max_hypotheses=64`) and surfaces `Unresolved(mechanism="hypothesis_limit")` rather than returning a silently truncated subset.

## Methods

### Reproducible input-level annotation

We archive DNA consequences before transcript selection, with the annotation
release, reference DNA identity when available, failure policy, normal sample,
phase source and extra ORF catalogue scope. In a replay of the five
[B16-F10 calls](https://github.com/openvax/vaxrank/blob/81aa94307303d3457bbe5aea2df4169879a9ba86/tests/data/b16.f10/b16.vcf)
on GRCm38, Ensembl 102, the complete archive retained 18 effects. Selecting
one per variant yielded five. On GRCh38, Ensembl 87, the DYNLL2 3′ UTR
variant 17:58089866 G>A yielded one effect by default. Enabling the locally
installed catalogue added a substitution in c17norep133 and a synonymous
change in c17riboseqorf123. These are checks of annotation scope.

We preserve [VEP JSON](https://www.ensembl.org/info/docs/tools/vep/vep_formats.html#json)
exonic SNV interpretations and native scores separately from Varcode calls.
For [CIRCexplorer2](https://circexplorer2.readthedocs.io/en/latest/modules/annotate/)
exonic junctions, each compatible exon path is a reference-based hypothesis.
We tested both orientations and the distinction between junction support
and an established reading frame using TP53 and CFTR exon boundaries.

*Methods*

### Unified coordinate-mapped transcript model (`GenomicLayout` and `MutantTranscript`)

For any transcript *T* with ordered exons *E*₁, …, *E*ₘ on contig *c* and strand *s* ∈ {+, −}, Varcode constructs a `GenomicLayout` representing the transcript’s exon-intron structure in monotonic transcript order. On circular contigs of length *L* where an exon crosses the origin (for example, `HBV X04615.1` polymerase `join(2307..3215, 1..1623)`), `TranscriptFrame` lifts post-origin intervals to [*L* + 1, 2*L*] prior to layout construction so splicing, variant projection, and reading-frame offsets operate identically to linear chromosomes.

Point edits, indels, multi-nucleotide haplotypes, and structural breakends are projected onto the `GenomicLayout` as typed edit images that preserve per-nucleotide genomic ancestry (`base_origins`) and inserted-base offsets. Realizing the layout produces paired `baseline_transcript` and `mutant_transcript` (`MutantTranscript`) objects carrying spliced cDNA, coding start/stop coordinates, novel and back junctions (1-based ascending), open rearrangement templates (`template_sequence()`, `exit_frame`) when partner sequence is unavailable, and translated peptides under the contig’s genetic code (NCBI Table 1 nuclear, NCBI Table 2 vertebrate mitochondrial, or selenocysteine `UGA` recoding when reference annotation contains `U`). Comparing the realized baseline and mutant proteins via `ProteinDiff` classifies the consequence and computes disjoint `altered_protein_intervals` for multi-variant cis haplotypes so unchanged interior wild-type spans are not merged into a single mutated region.

### Memory use across phase hypotheses

Within one prediction, Varcode groups consecutive coordinate runs before materializing the genomic position tuple. A substitution may split a layout segment without changing that tuple. Baselines and mutants with identical ordered runs can then share it. Inserted offsets are tracked separately from unmapped positions. Varcode computes start eligibility on each segment and retains the full sequence and evidence of each product. Reading an effect archive also shares immutable vectors within that graph. A distinct path still requires its own tuple.

The [memory benchmark](https://github.com/openvax/varcode/blob/v15.4.1/benchmarks/technical_report/product_memory.py) predicts a somatic substitution or one-base insertion on a synthetic 60,000-base transcript with 20 exons. Zero or six unphased germline substitutions yield one or 64 hypotheses. The table gives median whole-process peak resident memory and median elapsed prediction time across three fresh CPython 3.12.6 processes per case on macOS. Peak memory includes the interpreter and imports, about 104 MiB before prediction. These measurements cover transcript prediction and classification. They exclude file loading, RNA assembly and output serialization.

| Somatic edit | Hypotheses | Position tuples, 15.4.0 → 15.4.1 | Peak MiB, 15.4.0 → 15.4.1 | Seconds, 15.4.0 → 15.4.1 |
|---|---:|---:|---:|---:|
| Substitution | 1 | 2 → 1 | 115.3 → 107.1 | 0.0215 → 0.0125 |
| Insertion | 1 | 2 → 2 | 116.2 → 114.6 | 0.0198 → 0.0199 |
| Substitution | 64 | 128 → 1 | 418.1 → 116.8 | 1.1887 → 0.6206 |
| Insertion | 64 | 128 → 2 | 421.7 → 124.6 | 1.1149 → 0.3600 |

Run the benchmark with `--hets 0` and `--hets 6`, each with and without `--insertion`, setting `PYTHONPATH` to the checkout under test. The output digests matched between versions for each case. Serialized effects also matched byte for byte on seven phased GRCh38 cases using Ensembl 81 transcripts ENST00000003084 (CFTR) and ENST00000269305 (TP53), including a CFTR splice-site change.

### Whole-genome annotation and sequence reuse

The [WGS benchmark](https://github.com/openvax/varcode/blob/v15.5.0/benchmarks/technical_report/wgs_memory.py) reads the complete public somatic VCFs with Ensembl 93. A fresh Python 3.12 process per cohort and version runs the DNA annotator twice on the same inputs, consuming effects as they are produced. The first pass includes initial annotation lookups. Timings exclude VCF loading, include result hashing and use local reference caches. Peak resident memory covers the process through both passes.

| Somatic WGS callset | Alleles | Effects | First pass, alleles/s | Repeat, alleles/s | Peak MiB |
|---|---:|---:|---:|---:|---:|
| HCC1395 SEQC2 SNVs and indels | 41,482 | 118,268 | 990 → 1,018 | 3,108 → 3,106 | 1,221 → 1,222 |
| COLO829 NYGC v6 | 43,192 | 103,521 | 1,111 → 1,189 | 3,857 → 3,868 | 1,301 → 1,303 |

Values compare 15.4.1 with 15.5.0 in one serial run. Allele, effect class, transcript identifier and mutant protein digests matched on both passes. Time varied between runs. These observations support similar whole-cohort throughput and memory use. They do not measure germline callsets or accumulation of all effects in memory.

A separate stress test (`product_memory.py --hets 6 --intronic`) generates 64 phase assignments on a 60,000-base spliced product. Each assignment has the same pair of spliced sequences. Time fell from 0.700 to 0.372 s and peak memory from 117.2 to 107.7 MiB with identical output digests. Within one prediction the cache holds at most 256 materialized segments, 32 joined sequences and 32 translations. Translation reuse accounts for the transcript, exact sequence, start offset and mapped selenocysteines. Each outcome retains its own evidence. The exon interval cache holds frames weakly, so it can reuse intervals without retaining discarded transcript objects.

### Assembly and haplotype validation

[Assembly liftover](api_variants.md#assembly-liftover) requires one complete ungapped placement, including both flanks for insertions. The Ensembl GRCh38 to GRCh37 and reverse chains pinned by ORFdata 0.70.0 mapped 40,559 of 41,482 HCC1395 alleles back to their exact starting coordinates and trimmed alleles. The forward pass reported 527 ambiguous, 325 unmapped, 41 missing or ambiguous reference sequences and 30 reference disagreements. The analysis retained all failures. These counts measure consistency of placement, not independent biological validation.

The [VCF phase resolver](phasing.md) groups copy slots by source, sample, chromosome, phase set and ploidy. The [CFTR inversion example](structural_variants.md#internal-inversions-and-splice-alternatives) exercises both inherited phases and splice alternatives. Its regression checks the reverse-complemented sequence, exon skipping, unresolved paths and effect archive round trip. A BRCA1 example checks orientation on the negative strand.

For repeated alleles, [VCF 4.3 §1.6.2](https://samtools.github.io/hts-specs/VCFv4.3.pdf) distinguishes depth and quality measurements from genotype and phase. Varcode keeps original measurements by source. It compares relative phase within jointly observed blocks and raises an explicit conflict for incompatible copy assignments. In the [two-file regression](https://github.com/openvax/varcode/issues/915), changing the repeated allele's depth from 10 to 20 preserves both the singleton and joint chromosome copies in either file order. The jointly phased substitutions still spell the same DNA as the compound allele.

### Guarded interior-exon fast path (`DNAEffectAnnotator`)

Varcode’s default `dna` annotator (`DNAEffectAnnotator`) maintains 100.00% semantic parity with `TranscriptModelEffectAnnotator` while skipping full layout construction when a variant satisfies strict sufficiency guards: no active `GermlineContext`, no `phase_resolver` or `rna_resolver`, no structural event, linear non-circular exon, and either (a) non-coding or incomplete CDS, or (b) an interior-exon SNV or `<20` bp indel strictly outside canonical splice-site windows, start/stop codon boundaries, and selenocysteine codons. Any variant failing a guard falls back to the full `TranscriptModelEffectAnnotator`, ensuring zero behavioral divergence (18,077/18,077 exact matches in Benchmark 1).

### Whole-genome input selection

For sequence-resolved [Severus insertions](structural_variants.md), the parser uses the entire ALT at the reported junction when REF is N and SVTYPE is INS. For pbsv insertions with a shared N, Varcode excludes that base from the assembled sequence when the allele's exact SVLEN confirms padding. On three SEQC2 HCC1395 and HCC1395BL Sniffles and SURVIVOR callsets, Varcode retained all 61,127 alleles, including 14,126 deletions with ALT=N and 60 complex calls. For all 60 complex calls, Varcode preserves the reported breakpoint locations and event descriptions. The records leave [allele structure](structural_variants.md#interpret-a-structural-call) unresolved.

The [pbsv 2.0.1 release notes](https://github.com/PacificBiosciences/pbsv/blob/v2.0.1/README.md#known-issues) document a shifted reference allele. For all 22,146 HCC1395BL PacBio insertions, the first ALT base matched REF and GRCh38 at POS+1. In 16,074 cases the concrete base differed from GRCh38 at POS. Varcode keeps the insertion after POS and checks the concrete padding at POS+1 in structural mode. All 22,146 products matched direct insertion of the unpadded sequence. For an independent comparison, we selected precise ONT Sniffles insertions within 50 bases with the same payload length and a product matching exactly one of the two candidate placements. All eight matches supported insertion after POS. These observations test the coordinate convention, without establishing the accuracy of every reported insertion.

For pbsv 2.0.1 deletions, the full REF can describe the sequence from POS+1 through END. In the SEQC2 HCC1395BL PacBio callset, all 21,700 such records had matching GRCh38 sequence and consistent END and SVLEN. In 422 comparisons with Sniffles deletions at the same declared interval, applying each record independently to a shared reference window produced identical DNA. This comparison tests the sequence implied by both representations. It does not establish the underlying mechanism or confirm the event in the sample.

Annotation checks the primary contig against the installed genome. Missing loci produce a warning and a failure record unless the caller explicitly excludes them.

Varcode checks the column count of each selected [VCF record](https://samtools.github.io/hts-specs/VCFv4.5.pdf) before discarding sample columns. For a genotyped matched normal, only ALT indices present in the selected sample’s genotype contribute to overlap detection and transcript editing. A partial genotype establishes the presence of its called alleles while leaving the remaining copies unknown. Sites-only inputs supply explicit allele lists.

For [scoped normal VCFs](germline.md#whole-genome-matched-normals), Varcode merges overlapping somatic spans and mate intervals with a default 10 kb flank. Indexed queries assign each record to its first intersected window. Sequential reads use a binary search over merged intervals before parsing sample fields. Both preserve the original genotype and phase indices. A bounded search can omit distant coding and splice variants, so Varcode marks the context sparse by default. Shared alleles remain in the baseline unless the caller explicitly requests removal or rejection.

### Transcript-relative exon context

[`Variant.exon_contexts()`](structural_variants.md#locate-a-variant-on-a-transcript) intersects the genomic locus with each transcript’s exons and the gaps between consecutive exons in [annotation order](https://www.gencodegenes.org/pages/data_format.html). Coordinates follow the [one-based inclusive Ensembl convention](https://www.ensembl.org/info/website/upload/gff.html). A span can intersect both feature types. Insertions probe the two bases adjacent to the cut and consume neither. The query excludes [VCF padding](https://samtools.github.io/hts-specs/VCFv4.2.pdf) for symbolic reference spans, localizes breakends separately and preserves the reported bounds of complex variants without inferring a sequence product.

The same exon traversal supplies candidate boundaries and the host segments of open DNA templates. On each side, Varcode clips the nearest exon to the retained bases and lists more distant exons in order. It excludes deleted exons and respects the retained side of each [oriented breakend](https://samtools.github.io/hts-specs/VCFv4.3.pdf). The work scales with exon count, without fetching the intervening genomic sequence or enumerating exon pairs. Tests on Ensembl 81 include a 1.2 Mb DMD deletion, a whole VPS13B exon deletion and three encodings of one 500-base CFTR insertion.

Of 60 complex calls on GRCh38 with Ensembl 115, 37 overlapped 362 transcript loci, 16 lacked transcript overlap and seven were on unannotated contigs. Two calls overlapped both exons and introns on at least one transcript. The reported interval of HCC1395 call 7619 lay between exons 2 and 3 of all three overlapping protein-coding VPS13B transcripts. Call 5614 intersected exons 4 through 7 and four introns of ENST00000370435. These results establish transcript context. Which splice junctions occur in expressed transcripts remains unknown.

We also checked the exon and intron intersections of 422 shared deletion intervals and 5,478 pairs of sequence-equivalent COLO829BL indels against the annotated exon coordinates. For five indel pairs the original placements differed in transcript overlap, exon assignment or location class. After [left alignment](transforms.md#left_align_indels) with the same GRCh38 genomic FASTA, every pair returned identical contexts. This agreement reflects consistent placement in repeats and does not establish the precise site of the original event.

### Comparing predicted products across normal isoforms

A [path-specific consequence](library_roles.md#path-specific-consequences) asks what changes under a stated splice and haplotype assumption. In the synthetic TXA control, `1:202 A>C` changes residue 10 on the annotated path and has no protein effect when both copies omit exon 2. We also tested a TXA–TXB fusion against the two intact partners, carrying the inherited substitution into the relevant normal copy. The comparison retained the new bond at 10 and the somatic substitution at 35 as separate changes after an effect archive round trip. These are conditional predictions. No RNA support or antigen selection is assumed.

The [product comparison](structural_variants.md#compare-transcript-products) indexes oriented genomic coordinates and bases, adjacent coordinates, translated codon origins and peptide sequences across the supplied normal products. An insertion is identified by its two mapped flanks, full sequence and position within the insert. Codon comparisons preserve reading frame and origin. Peptide comparison searches for the whole string anywhere in the panel, including sequences that span a new junction between unchanged codons. [Kahles et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC9844097/) describe the distinct contribution of junction-spanning peptides. Our comparison measures sequence differences and makes no inference about expression or presentation.

An exact match can depend on which normal alleles occur on the same chromosome copy. If only some assignments contain the whole peptide, Varcode reports the window as ambiguous with `uncertain_phase` and retains the matching copy indices. A match on a known copy or across all assignments establishes sequence sharing even if the matching copy differs between assignments.

We [replayed the 60-record inventory](https://github.com/openvax/varcode/blob/v15.6.0/benchmarks/technical_report/transcript_products.py) with Ensembl 115. The 362 reference transcript controls produced no false novelty calls. For each complete coding model we omitted the intersected exon block or, for an intronic span, the following exon, requiring flanking exons on both sides. This artificial perturbation gave 170 hypotheses from 13 records. Ten lost their coding start and 160 yielded a translation. Of 697 nine-residue windows spanning a new adjacency, 44 matched a protein of the same gene and 629 remained uncertain because the normal panel contained incomplete coding models. The other 24 windows represented eight distinct sequences across three HCN1 transcripts. The source record came from the normal cell line. These are reference comparisons without patient haplotypes, observed RNA or evidence of a tumor-specific event.

### Localizing the change within a predicted peptide

Each peptide window retains its exact cDNA interval, junctions and peptide-relative residue intervals. An exon join between intact codons can change the adjacency alone. A join inside a codon can also change that residue and the downstream frame. RNA reconstruction and read assessment remain in [Isovar](https://github.com/openvax/isovar). The comparison runs only on request and does not influence effect classes or their ranking.

For incomplete coding models, we scan the available cDNA in all three forward frames with the transcript's [genetic code](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi), using internal codon meanings and retaining stops. Of 629 ambiguous reference windows, three had an exact possible encoding, one in ACTN2 and two in SMAP1. The remaining 626 had none in the supplied sequence. Missing sequence and the absence of an established reading frame still limit interpretation.

We [repeated the benchmark](https://github.com/openvax/varcode/blob/v15.7.0/benchmarks/technical_report/transcript_products.py) using HCC1395BL WashU normal exome calls (HaplotypeCaller, GRCh38). We applied exonic alleles to both the annotated and hypothetical paths, respecting genotype slots and phase sets within the [source VCF](https://samtools.github.io/hts-specs/VCFv4.5.pdf). Separate phase assignments are alternatives. All 520 unmodified copy controls agreed with their modeled panel. The 170 exon omissions yielded 286 copy-specific hypotheses, 276 with a translation. The 1,546 junction windows contained 128 distinct gene and peptide pairs, six gained and one lost relative to the 123 reference pairs. All seven differences involved normal-file records in ACTN2 and BCAS4. The eight VPS13B sequences were unchanged. Because exome coverage is sparse, the modeled matches and differences remain conditional. No expression, translation or tumor specificity is inferred.

### Local haplotype equivalence

For single edits, [`local_edit`](api_variants.md#local-dna-edits) maps trimmed alleles and precise structural insertions or deletions to a zero-based, half-open reference slice and replacement DNA. Under the [VCF padding convention](https://samtools.github.io/hts-specs/VCFv4.5.pdf), deleting one-based bases 101 through 600 retains bases 100 and 601. Computing those coordinates requires no reference sequence. An empty replacement specifies a deletion. Unknown insertion sequence stays unknown. Imprecise breakpoints cannot specify a unique slice. `allele_junctions` preserves orientation for paired breakends. `as_literal_variant` checks the caller's reference lookup limit before reading the deleted interval and requires complete, unambiguous DNA.

The assembly, resolved contig and edit identify a local allele for effect lookup, matched-normal comparison and phase modeling. The original records remain available. At a coding site in CFTR, a 500-base test insertion encoded as padded alleles, a symbolic insertion with assembled sequence or an unpadded allele with placeholder REF yielded the same frameshift and translated sequence. Separate predictions for additional reading frames group with the host [Ensembl identifiers](https://www.ensembl.org/info/genome/stable_ids/index.html) within an annotation release. A TPST1 regression preserved five effects across four transcripts, with the same top-ranked consequence after CSV and JSON round trips.

For [DNA junctions](structural_variants.md#compare-dna-junctions), pairing checks reciprocal VCF identifiers within each source, retained sides and positional confidence. The comparison key for a precise breakend includes both retained bases, their orientations and any inserted sequence in a common traversal direction. To compare shifted placements, `compare_junction_sequences` reads the interval between reported anchors on each arm and compares oriented DNA including the insert. The four possible side combinations have regression tests. The offset breakend example in [VCF 4.5](https://samtools.github.io/hts-specs/VCFv4.5.pdf) remains imprecise after pairing. For indels, left alignment checks the original reference allele before shifting through a repeat.

For matched normals, the VCF header identifies the sample even when a window contains no calls. Before filtering repeated records, Varcode counts copies of the selected ALT within each row and checks ploidy and missing copies. Finding and removing exact overlaps use the same allele key. A direct deletion reconstructed from reciprocal breakends can match a literal deletion. A single inversion junction cannot establish the entire inversion.

A CFTR regression shifts both an insertion and a deletion through the repeat at GRCh38 chromosome 7 positions 117559600–117559601. JSON retains the input row. VCF export uses the preceding G at 117559599 and preserves the genotype. Separate tests parse exported alleles with [pysam](https://pysam.readthedocs.io/), including a deletion that needs padding on its right at the start of a contig.

Following the [haplotype comparison approach of Krusche et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6699627/), [`compare_variant_sequences`](structural_variants.md#compare-the-dna) replays each supplied set of cis edits on the same forward reference interval using `GenomicLayout`. It compares the resulting DNA strings exactly. A mismatch requires two determined products. Unknown bases removed from both products do not affect the comparison. Ambiguous retained sequence, uncertain breakpoints and unspecified rearrangement paths leave the result unresolved.

On GRCh38, the API reproduced 5,478 chromosome 1 indel matches between the Clair3 and SMaHT callsets for two COLO829BL stocks. Of the 422 deletion pairs above, 411 were equivalent and 11 remained unresolved because Sniffles marked the breakpoints imprecise.

Eight of the 60 complex records contained literal ALT sequences. We tested two candidate allele paths where the reported bounds allowed them. One inserted the ALT after POS. The other replaced POS+1 through END with the ALT. Across the eight calls, nine of 14 candidate paths could be represented as pure insertions. All 132 alternative placements tested for these insertions reproduced the corresponding allele sequence. For each of the six records admitting both paths, insertion and replacement produced different DNA sequences. The sequence comparisons distinguish the hypotheses but cannot establish which path occurred in the sample.

### Per-copy polyploid phasing and germline-somatic composition

Local phasing and germline selection share a transcript coordinate frame. It intersects one-based inclusive genomic intervals with each exon in transcript order and maps the intersections to zero-based inclusive cDNA offsets. The same splice windows define which flanking bases to query and which splice sites an allele touches. A continuous join across a circular origin adds no splice site.

We compared version 15.7.1 with 15.7.0 on 14,128 intervals across CFTR, TP53 and VPS13B (Ensembl 81) and two circular transcript fixtures. The exonic spans, terminal overhangs and splice contacts agreed for every interval. In a separate set of 96 DNA cases, including 90 with a germline context, the two versions agreed on effect classes, protein sequences and altered intervals for 867 effects and 3,606 candidate effects. The comparison used transcript sequences without chromosome FASTA, so it did not assess cryptic exons outside annotated sequence.

Given a sample’s VCF `GT` and `PS` fields (including VCF 4.3 §1.6.2 implicit chromosome-wide phase sets when `PS` is omitted), `VCFPhaseResolver` records all called ALT haplotype slot indices *S*(*v*) ⊆ {0, …, *p* − 1} for each variant *v* of ploidy *p*, preserving multi-allelic `alt_allele_index` provenance and treating partial calls (`./1`) as known carriers with undetermined zygosity rather than homozygous. Within each `(contig, phase_set, ploidy)` block, `cis_groups(variants, min_group_size)` iterates directly over chromosome copy slots *k* ∈ {0, …, *p* − 1} and collects every phased variant with *k* ∈ *S*(*v*) together with chromosome-wide homozygous-alt sites. Distinct non-empty copy groups are emitted in deterministic order, while uncalled slots (`.`) never fabricate unsupported copy distinctions.

When `GermlineContext` is supplied (`Completeness.COMPLETE` for full germline VCFs; `Completeness.SPARSE` for tumor/normal columns or hotspot panels), `partition_germline_by_phase` calls the same `cis_groups(..., min_group_size=1)` partition to extract each distinct somatic-bearing chromosome copy, constructs the patient germline baseline on that copy, and applies only novel somatic alleles to obtain the mutant protein. Unphased germline variants within the transcript span enumerate cis/trans hypotheses up to `max_phase_hypotheses` (default 8) and `max_hypotheses` (default 64 across phase × splice choices), surfacing `Unresolved(mechanism="hypothesis_limit")` when exceeded. If a somatic edit conflicts with a cis germline edit at the same base or inside a cis germline deletion, Varcode surfaces `Unresolved(mechanism="germline_composition")` while preserving valid trans hypotheses.

### Splice graphs, ML splice evidence, structural variants, and noncanonical ORFs

Canonical splice-site disruptions and pluggable ML splice deltas (`CrypticSplicePolicy`, including built-in Illumina VCF `INFO/SpliceAI` parsing mapped to forward-genomic `POS + DP` coordinates on both strands [22]) inject donor/acceptor loss, exon-skipping, intron-retention, and cryptic-site edges onto the phased `GenomicLayout`, emitting every realized outcome in `.candidates` (`EffectCandidate`). Structural variants (`DEL`, `DUP`, `INV`, `INS`, `BND`, paired via `pair_breakends`) build local exon-loss or frameshift edits, 2-partner and multi-segment chimeric fusions composed with cis point variants, or open rearrangement templates when sequence is missing.

Noncanonical ORF annotation (`extra_orfs=`) indexes placed `ORFdata` `ReferenceORF` records per contig with a sorted interval index and annotates overlapping variants on the shared transcript model. Opt-in `discover_created_orfs()` scans paired baseline and mutant RNA products under an explicit `ORFDiscoveryPolicy` (`start_codons`, `max_scan_bases`, `max_protein_length`, `max_candidates`, `max_products`), using `base_origins` ancestry to exclude pre-existing shifted start codons and returning `StartGain` candidates with `modifies_protein_sequence=None` (a conditional translation hypothesis, not evidence of expression).

Cis collapse uses the identity of the bound ORF, including its source, transcript, coding intervals and reading frame. In a regression test on TPST1 (Ensembl 95, ENST00000304842), we gave two coding models at zero-based transcript offsets 425 and 509 the same local identifier. Only the first spanned both test substitutions. After collapse, the first retained its joint effect and the second retained its single-variant effect. CSV import preserves literal transcript and ORF identifiers through archive validation.

### Comparing initiation at paired ORF starts

Each ORF outcome uses the start context of its own spliced baseline and mutant products. ORFdata 0.72.0 scores the six upstream bases, AUG and two downstream bases using [Noderer et al. (2014), Supplementary Table S2](https://doi.org/10.15252/msb.20145136). Varcode subtracts the baseline estimate from the mutant estimate in relative mammalian reporter units. The reported 95% bounds apply to each estimate individually. Missing estimates propagate to the difference. Scores do not change effect classification or establish translation in a sample.

We checked the 3,771 records in ORFdata's human upstream ORF catalogue against Ensembl 95. Of these, 150 could not bind to this annotation and 92 more lacked a scorable reference context. For the remaining 3,529 ORFs (1,744 forward and 1,785 reverse), we substituted the complementary nucleotide at positions −3 and +4 separately, with the A of AUG at +1. All 7,058 directly edited products agreed with applying the ORFdata scorer to the independently edited spliced sequence. The DataFrame export retained all 7,269 outcomes in order, including 211 alternative products or unresolved paths. This check tests coordinate mapping and export fidelity, without measuring biological prediction accuracy.

### Conditional translation of DNA-predicted transcripts

For each phase and splice hypothesis, `iter_transcript_outcomes` returns the paired normal and mutant spliced sequences with their original candidate path. It materializes simple effects on demand. `product_coordinate_map` matches oriented genomic positions and preserves repeated copies. An inserted base can match by flanking origins, inserted sequence and offset within the insertion. A missing match against a partially mapped normal remains uncertain. Fusion coordinates follow the retained partners after inherited and somatic edits. A comparison against the host alone cannot establish novelty in other partners.

Given a zero-based start offset, `translate_from` uses [ORFdata](https://github.com/openvax/orfdata) to read through the first in-frame stop under the transcript's genetic code. Translations share their source cDNA. In Ensembl 81, the [MLH1 c.1A>G and BRCA2 exon-2 skipping examples](https://pmc.ncbi.nlm.nih.gov/articles/PMC4041856/) produce 5 and 722 residues from MLH1 c.89 and c.103, and 12 and 3,295 residues from BRCA2 c.323 and c.370. BRCA2 alternatives retain separate outcomes. For [BRCA1 c.68_69delAG](https://pmc.ncbi.nlm.nih.gov/articles/PMC4966309/), the annotated start yields 38 residues before a premature stop. Starting at Met128 or Met297 restores the corresponding reference suffix. In a [TMPRSS2–ERG T1:E4](https://pmc.ncbi.nlm.nih.gov/articles/PMC3589450/) model, the ERG start lies downstream of the join. These checks assess sequence and coordinate fidelity. Start preference, expression and decay remain unmeasured.

### Comparing competing starts on DNA-predicted transcripts

`compare_translation_start_sites` passes each paired spliced sequence and its base-origin map to [ORFdata 0.75.0](https://github.com/openvax/orfdata/blob/v0.75.0/docs/initiation-models.md). The normal coding boundaries anchor the comparison. A premature stop in the alternate reading frame does not redefine the original frame. A uniquely mapped alternate base retains its normal offset, including after a substitution. Several alternate copies may share a normal offset. Where a base has unknown or competing normal origins, the site table reports an unavailable comparison. Varcode projects the three bases of each start and stop separately to preserve codons crossing joins. It streams the resulting rows without copying whole transcripts into the table.

On the BRCA2 exon-2 omission, the default model provisionally favors the 12-residue product while independently identifying the 3,295-residue product in the original frame. Both sites retain their normal context scores and change their upstream competition. For the [HR inhibitory upstream start](https://pubmed.ncbi.nlm.nih.gov/19122663/), the model predicts increased canonical output after loss of the upstream AUG. In [HPR and NSD2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12859497/), the same workflow recovers a new AUG in each leader. The HPR allele also shortens a pre-existing overlapping reading frame, leaving the predicted direction uncertain. These are qualitative predictions on supplied transcript structures. Expression, protein stability and decay require separate evidence.

With the optional [TITER](https://academic.oup.com/bioinformatics/article/33/14/i234/3953962) scorer, ORFdata evaluates 203-base windows on each product in batches. We used the mean sequence scores from the [32 verified models](https://github.com/openvax/orfdata/blob/v0.75.0/docs/initiation-models.md) without codon priors. For MLH1 c.1A>G, TITER favored c.89 over c.103 (0.595583 versus 0.271155). For BRCA2 exon-2 omission it favored c.370 over c.323 (0.325485 versus 0.222911). Noderer ranked each pair in reverse order. ORFdata left both leading starts unresolved while retaining each original-frame alternative. The two BRCA2 windows match their respective normal sequences exactly and the scores agree within 0.000001. The upstream competition changed in both cases.

### Benchmark execution and software environment

All six benchmark suites were executed via `benchmarks/technical_report/run_benchmarks.py` on Apple Silicon (macOS, Python 3.12, `varcode 14.7.6`, `pyensembl 2.44.12`, `orfdata 0.63.7`, `datacache 1.42.1`) against public, checksum-pinned datasets: bundled fixtures in `tests/data/public_somatic/` (`SHA256SUMS`-verified) and `tests/data/native_references/`, plus public Griffith Lab / SEQC2 HCC1395 VEP v113, germline, and phased VCFs. Complete machine-readable outputs are stored in `benchmarks/technical_report/results/benchmark_{1..6}_*.json` and rendered into Figures 1–6 via `benchmarks/technical_report/make_figures.py`.

### Declarations

**Data and code availability.** Varcode is open-source under the Apache-2.0 license at `https://github.com/openvax/varcode` (`v14.7.6`) and on PyPI (`pip install varcode`). All benchmark fixtures derive exclusively from public studies [12–21] (Supplementary Table S1); benchmark scripts, JSON results, and figure-generation code are included in `benchmarks/technical_report/`.

**Acknowledgements.** We thank former Hammer Lab contributors Julia Kodysh, B. Arman Aksoy, Joshua Kravitz, Lee-kai Wang, Eliza Chang, and Jacqueline Buros Novik, as well as external open-source contributors Tuomas Tikkanen, Ye Chang, and Georges Bedran, for patches, documentation, and bug fixes over the project’s history. We also thank the Personalized Immunotherapy Research Lab (PIRL) and Hammer Lab communities and the authors of SEQC2, NYGC/Lancet2, COLO829 SV, Das et al., Matsumura et al., Tsuruta et al., Tagawa et al., and the Griffith Lab HCC1395 resource for releasing open benchmark datasets.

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
13. Musunuri, R. L. et al. Lancet2: Improved and accelerated somatic variant calling with joint multi-sample local assembly graphs. *NAR Genomics and Bioinformatics* **8**, lqag036 (2026). https://doi.org/10.1093/nargab/lqag036
14. Das, S. et al. Immune pathways and TP53 missense mutations are associated with longer survival in canine osteosarcoma. *Communications Biology* **4**, 1178 (2021). https://doi.org/10.1038/s42003-021-02683-0
15. Talsania, K. et al. Structural variant analysis of a cancer reference cell line sample using multiple sequencing technologies. *Genome Biology* **23**, 255 (2022). https://doi.org/10.1186/s13059-022-02816-6
16. Espejo Valle-Inclan, J. et al. A multi-platform reference for somatic structural variation detection. *Cell Genomics* **2**, 100139 (2022). https://doi.org/10.1016/j.xgen.2022.100139
17. Liu, L. et al. Mutation of the CDKN2A 5′ UTR creates an aberrant initiation codon and predisposes to melanoma. *Nature Genetics* **21**, 128–132 (1999). https://doi.org/10.1038/5082
18. Liu, X., Jian, X. & Boerwinkle, E. dbNSFP v2.0: A Database of Human Non-synonymous SNVs and Their Functional Predictions and Annotations. *Human Mutation* **34**, E2393–E2402 (2013). https://doi.org/10.1002/humu.22376
19. Matsumura, N. et al. Comprehensive investigation of gene mutations in canine large cell gastrointestinal lymphoma. *Frontiers in Veterinary Science* **12**, 1535446 (2025). https://doi.org/10.3389/fvets.2025.1535446
20. Tsuruta, T. et al. Investigation of the mutations in the genes involved in Janus kinase/signal transducer and activator of transcription pathway in canine large cell gastrointestinal lymphoma. *Journal of Veterinary Medical Science* **86**, 1052–1055 (2024). https://doi.org/10.1292/jvms.24-0096
21. Tagawa, M. et al. Individualized circulating tumor DNA monitoring in two dogs with malignant melanoma. *Journal of Veterinary Medical Science* **88**, 930–934 (2026). https://doi.org/10.1292/jvms.25-0492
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

Partially called genotypes such as `./1` contain an uncalled slot (`None`) and are strictly excluded from *H*(*c*). For every phased block *B* = (`ps`, *p*) containing non-homozygous phased variants *V*(*B*), Varcode constructs one candidate copy group per chromosome copy index *k* ∈ {0, …, *p* − 1}:

```text
G(B, k) = { v in V(B) : k in S(v) } union H(c)
```

If *G*(*B*, *k*) differs from another copy only at slots where a partner allele is uncalled (`None`), Varcode suppresses the unsupported subset copy rather than inventing a partially observed haplotype. Passing `min_group_size=2` yields all multi-variant cis haplotypes for collection collapse (`collapse_cis=True`), whereas `min_group_size=1` yields every distinct somatic-bearing chromosome copy for mixed germline-somatic baseline composition (`PhasePartition.cis_copies`), guaranteeing that both paths resolve identical per-copy alleles.

### Disjoint altered protein intervals for long-range cis haplotypes

When a cis haplotype modifies two or more separated codons on a transcript (for example, two missense substitutions at codons 10 and 200, or a missense mutation at codon 10 paired with a downstream frameshift at codon 180), reporting a single bounding interval `[10, 200]` labels 189 unchanged interior residues as mutated. Varcode tracks codon-level genomic origins through `GenomicLayout` and compares realized baseline and mutant residues at each mapped codon position, returning `MutationEffect.altered_protein_intervals` as a tuple of minimal half-open intervals `((10, 11), (200, 201))` while preserving `altered_protein_interval` as the outer bounding envelope for backwards compatibility.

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
| HCC1395 SEQC2 Indel (complete) | 1,922 | 5,535 | 230.3 | 127.5 | 150.9 | 5,535 / 5,535 (100.00%) | 5,519 / 5,535 (99.71%) |
| HCC1395 SEQC2 SNV (2,500 slice) | 2,500 | 6,846 | 270.2 | 120.3 | 132.6 | 6,846 / 6,846 (100.00%) | 6,846 / 6,846 (100.00%) |
| COLO829 NYGC v6 (2,500 slice) | 2,500 | 5,696 | 270.9 | 163.1 | 183.7 | 5,696 / 5,696 (100.00%) | 5,688 / 5,696 (99.86%) |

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

Every empirical table and figure in this technical report can be reproduced from the `openvax/varcode` repository checkout after installing the pinned `PyEnsembl` reference genomes (`GRCh37:75`, `GRCh38:93`, `GRCh38:105`, `GRCh38:115`, `CanFam3.1:99`, `ROS_Cfam_1.0:2020_10`):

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

## Appendix B: Varcode v14 API Surface and Ecosystem Evolution

Between `v14.0` and `v14.7.6`, Varcode consolidated its API surface while unifying haplotype, splice, structural, and noncanonical-ORF modeling:

- **Smaller root namespace (`v14.7.0`):** `varcode.__all__` was trimmed from 147 to 117 exports by moving 30 low-level or method-duplicated helpers into their canonical submodules while keeping lazy compatibility aliases during `14.x`.
- **Self-contained typed collections (`v14.6.0`):** The `Collection[T]` base class was moved into `varcode.collection`, dropping the external `sercol` dependency and enabling full `ty` static type verification across `VariantCollection` and `EffectCollection`.
- **Member-aware cis-haplotype queries (`v14.5.0`):** `EffectCollection.effects_for_variant()` and `top_priority_effect_per_variant(include_haplotype_members=True)` eliminated local member-scanning workarounds in `Isovar` and `Vaxrank`.
- **Offline and serialization hardening (`v14.7.0`–`v14.7.2`):** Fixed `.csv.gz` round-trips, `NA`/`NULL`/`#` contig preservation, and strict `OPENVAX_OFFLINE=1` enforcement before remote VCF downloads via `datacache.fetch_file`.
