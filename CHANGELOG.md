# Change Log

## v15.21.17

- Import translation-initiation types, `compare_start_sites`, and `titer_site_scorer` from `orfdata.translation_initiation` (with fallback to `orfdata.models` for `orfdata<0.89`) to eliminate `DeprecationWarning` on `orfdata>=0.89` (#1024).

## v15.21.16

- Recognize exact `INSSEQ` / `SVINSSEQ` on directly constructed symbolic `<INS>` `StructuralVariant`s in `StructuralVariant`, `local_edit`, `allele_key`, `as_literal_variant`, and `compare_variant_sequences` identically to `alt_assembly`, while preserving imprecise, CI-bounded, ambiguous, and conflicting-sequence guards (#1030).

## v15.21.15

- Show the command index on bare `varcode` and complete options with or without an explicit `effects` command (#1026).
- Use DataCache’s shared help formatter so terminal styling preserves line endings (#1027).

## v15.21.13

- Group standalone annotation options and let embedded CLIs own the annotation error flag (#1022).

## v15.21.12

- Keep relative FASTA paths stable across directory changes so copies read the original file and archive writes cannot overwrite it (#1018).
- Keep a shared FASTA reader open until the last owning `Genome` releases it. Assigning an opened reader back to itself preserves ownership (#1015, #1019).
- Honor an explicit replacement FASTA path when `Genome.from_dict` wraps another `Genome` (#1020).

## v15.21.11

- Prevent `varcode genes` from overwriting an input file through `--output-csv`, `--output` or `-o`, including relative paths, symlinks and hard links (#1016).

## v15.21.10

- Align `varcode.Genome.__eq__` / `__hash__` with `pyensembl.Genome` and `pyensembl.EnsemblRelease` (comparing the wrapped annotation genome rather than object identity, without opening lazy FASTA handles) and unwrap `varcode.Genome` in `Variant.__eq__` and `MutationEffect.__eq__` so `Genome`, `Variant`, `StructuralVariant`, `MutationEffect`, and `VariantCollection` preserve equality and dict/set membership across pickling, `ProcessPoolExecutor`, JSON round-trips, multi-VCF `--genome-fasta` loads, and mixed wrapped/unwrapped genomes (#1013).

## v15.21.9

- Sort overlapping transcripts deterministically by `transcript.id` (matching PyEnsembl's `transcripts_at_locus` contract) across `circular_origin.transcripts_at_locus`, `circular_origin.transcripts_for_gene_ids_at_locus`, and `predict_variant_effects` so `Variant.effects()` and `VariantCollection.effects()` return identical ordering before and after accessing `variant.transcripts` (#1011).

## v15.21.8

- Leave relative phase unresolved when both loci are uncalled on a possible shared copy. Preserve observed cis groups and avoid false cross-source conflicts (#997).

## v15.21.7

- Retain ambiguous peptide windows when only some normal phase assignments contain the whole sequence, even with fully mapped residues and junctions (#998).

## v15.21.6

- Protect separate phasing VCFs from archive overwrites, including symlinks and hard links. Record the phasing sources and the resolved germline sample in DNA annotation settings (#999, #1000).
- Store repeated PyEnsembl transcripts once per effect graph while preserving distinct transcript objects and reading older archives with inline transcripts (#1004, #1007).

## v15.21.1

- Reject explicitly supplied degenerate `INFO/END <= POS` values on symbolic `DEL`/`DUP`/`INV`/`CNV` records in `symbolic_span_end` rather than silently overriding them from `SVLEN`, while preserving VCF 4.5 `SVLEN`-only rows (without `END`) and mixed-length multiallelic rows (`END > POS`) (#989).

## v15.21.0

- Resolve multi-gene (>2 partner) RNA fusions on all participating partner transcripts in `RNAEvidence.observed_outcomes` via `mutant_transcript.reference_segments` (#259).
- Preserve typed observed structural effects (`GeneFusion`, `TranslocationToIntergenic`), specialized mechanisms (such as `backsplice`), and producer `source` attribution when reconciling RNA observations onto germline-phased or paired DNA effects, while keeping distinct observed models separate (#259).
- Reconcile observed `back_junctions` against predicted DNA back-splice junctions (`back_junctions_for_signature`) without conflating forward and back-spliced junctions or promoting reference-completed circRNA hypotheses to full RNA support (#259).

## v15.20.0

- Preserve per-ALT VCF 4.5 `SVCLAIM` (`D`, `J`, `DJ`) through parsing, `StructuralVariant` identity, and serialization, keeping depth-only (`SVCLAIM=D`) `DEL`/`DUP` copy-number calls out of exact sequence matching, deterministic excision, and matched-normal overlap removal while retaining `DJ` and legacy VCF behavior (#979).
- Share VCF 4.5 per-ALT `SVLEN` span derivation (with legacy `END` fallback) across symbolic SV parsing, streaming window selection, and tabix-indexed regional queries, including `SVLEN`-only rows and mixed-length multiallelic records (#980).
- Preserve per-ALT `CILEN` confidence intervals on `StructuralVariant` (`ci_len`) and implement VCF 4.5 mixed-record `IMPRECISE` precision rules so non-zero `CILEN` prevents exact matching while explicitly `(0, 0)` sibling alleles on an `IMPRECISE` multiallelic row stay precise (#981).
- Resolve matched-normal overlap candidates using the same local-edit and breakend-junction identity (`overlap_lookup_loci`) as `allele_key`, fixing asymmetric overlap detection between paired typed `INV`/`DUP`/`DEL+INS` events and single `BND` rows while preserving the distinction between a single junction and a complete inversion (#982).

## v15.19.0

- Support VCF 4.5 explicit leading genotype phase indicators (`/0/1`, `|0|1`, `|1`) and lossless parsing of partially phased calls (`|0/1/2`, `0|0/1`, `/0|1`) via `parse_gt` and `Genotype.allele_phased` / `copy_phased` / `is_partially_phased`, raising `NotImplementedError` in whole-genotype phase operations that cannot represent partial phasing (#986).
- Reject empty VCF sample columns and empty `FORMAT/GT` subfields before projecting away genotypes, while keeping omitted trailing `FORMAT` subfields valid (#984).
- Validate contradictory matched-normal carrier counts across multiple genotyped VCFs before carrier filtering and overlap removal (#983).
- Compare unphased genotypes by ALT allele count, ploidy, and missing copies (accounting for each row's ALT index) in `pair_breakends` while preserving true dosage conflicts and phased distinctions (#985).

## v15.18.0

- Keep local input paths stable across working directory changes so annotation archives cannot overwrite a loaded VCF or MAF (#968).
- Validate sample names, FORMAT fields and genotype indices against the source VCF. Matched-normal loading checks sample identity even in empty windows and detects conflicting carrier counts before filtering (#971–974).
- Use the same DNA identity for finding and removing germline matches. Compare typed breakend pairs independently of caller IDs and recognize direct paired deletions across representations (#969, #970).
- Preserve structural alleles, mate information and each row's genotype when removing UCSC labels (#975).
- Retain original records through left alignment and JSON. Export normalized biallelic indels with reference padding through `vcf_alleles` and `variants_to_vcf`, rejecting unavailable anchors before writing (#976, #977).

## v15.17.0

- Match precise breakend junctions in either traversal direction, including inserted DNA and matched-normal lookup. Compare shifted placements explicitly with `compare_junction_sequences` (#964).
- Scope VCF mate IDs to their file, check reciprocal loci and orientations, and retain confidence at both ends when pairing (#960, #962).
- Preserve paired records in JSON and include both partners in gene names (#961, #966).
- Validate original REF and padding before repeat alignment. Known disagreements raise `ReferenceMismatchError` (#963).

## v15.16.1

- Protect known variant, matched-normal and FASTA inputs from accidental overwrite by the Python DNA archive writer. Python and CLI exports check for symlink and hard-link aliases before annotation (#959).

## v15.16.0

- Share DNA annotation and save complete, replayable effect graphs before selection with `annotate_variants` and `--output-effects-json` (#952). Explicit `to_dataframe(include_archive=True)` includes ordinary predictions too.
- Filter by Picard capture intervals and choose protein-change ranking for representative effects (#59, #54). Both features are opt-in.
- Import validated Ensembl VEP JSON for exonic SNVs as separate external candidates (#258).
- Preserve exonic CIRCexplorer2 back-splice hypotheses, transcript alternatives and junction evidence without assuming translation (#259).
- Key CI reference caches by PyEnsembl version and reference panel. Document recoverable fixture recipes and gaps in the historical record (#944, #571).

## v15.15.0

- Expose shared VCF, germline and collection annotation defaults through the public API. The Python loaders and CLI argument groups use the same values.

## v15.14.4

- Add `transcript_consequence` for a specified exon path, a supplied `MutantTranscript` or an existing annotation outcome. Compare phased edits against the appropriate normal copies, retain partner origins and distinguish skipped, unresolved and already present edits (#953).
- Build ordered paths with `MutantTranscript.from_segments`. Read changed residues and new protein adjacencies together from `ProductDifference.altered_protein_intervals` or `compare-products` JSON.

## v15.14.3

- `GermlineContext.from_germline_vcf` and `--germline-vcf` now select the normal sample's called ALTs before overlap checks and transcript annotation. Partial calls retain the known alleles and their original indices. Sites-only inputs retain all listed alleles. Ambiguous samples raise an error (#950).
- `load_vcf` checks the number of columns in each selected record even with `include_info=False`, including regional queries. Missing and extra sample columns now fail consistently (#951).

## v15.14.2

- Use `ChainFile.locate()` directly in `varcode.liftover.chain_placements`, removing the private `chain._index` bisect workaround now that ORFdata 0.77.0 exposes all unfiltered full placements by default (`openvax/orfdata#253`). Requires `orfdata>=0.77.0,<1`.

## v15.14.1

- Use public ORFdata APIs in the T2T reference tests, ORF examples and transcript serialization. This restores test compatibility with ORFdata 0.78.0 and keeps the minimum at 0.75.0 (#947).

## v15.14.0

- Use `translation_start_sites(effect)` for rows of type `TranslationStartSite` and `compare_translation_start_sites(baseline, mutant)` for a paired comparison. The CLI option is `--translation-start-sites-csv`. Scores, offsets, CSV columns and effect priorities are unchanged.
- Existing direct imports of `initiation_sites`, `InitiationSite` and `compare_initiation` and the `--initiation-csv` option still work. Star imports and autocomplete use the new names.

## v15.13.0

- Pass ORFdata site scorers to `compare_initiation` and `initiation_sites` with `extra_scorers`. Rows retain paired scores, units, missing values and model disagreements. Requires ORFdata 0.75.0 or later (#940).
- Use `varcode effects --initiation-csv sites.csv --titer` with `varcode[titer]` and verified local weights. Only `--titer-download` permits fetching missing weights. Default effect priorities and CSV columns are unchanged.

## v15.12.0

- Compare competing translation starts on paired normal and mutant transcripts with `compare_initiation` and ORFdata 0.73.0. Keep the predicted leading site, best original-frame product and estimated direction of canonical protein output separate (#940).
- Stream `initiation_sites(effect)` or add `--initiation-csv` to `varcode effects` for mapped start and stop codons on each phase and splice path, including explicit unavailable results. Ordinary effect priorities are unchanged.

## v15.11.0

- Inspect paired normal and mutant cDNA for each DNA effect with `iter_transcript_outcomes`. Map bases with `product_coordinate_map` and translate a proposed start with `product.translate_from(offset)`. The opt-in calculation leaves effect priorities unchanged (#940).
- Keep an inherited insertion inside a retained fusion partner when both flanking bases survive the cut. Track the resulting shift in partner coordinates separately for each chromosome copy (#941).

## v15.10.0

- `variant.exon_contexts()` now gives nearest-first `upstream_boundaries` and `downstream_boundaries`, including partial exons and alternatives on either strand. `flanking_exons` still returns the nearest outside exons (#937).
- Open DNA templates use those same boundaries for host segments, exon numbers and reading frames. Exclude deleted bases and follow the retained side of an oriented breakend, including a 3′ host following its partner (#938).

## v15.9.0

- Use `local_edit` for a forward DNA replacement and its retained flanks. Use `allele_key` to group equivalent literal and structural insertions and deletions without fetching a reference. Lookup, ranking, phased effects and matched-normal comparisons now share the same matching rules (#929).
- Read oriented DNA ends with `allele_junctions` and recover exact literal indels within a caller-supplied reference lookup budget with `as_literal_variant` (#934, #935).
- Keep distinct inserted sequences, unresolved insertion lengths, affected intervals, breakpoint uncertainty, orientations and genome builds separate (#929, #932).
- Provide the same large-insertion template for literal and assembled alleles and include each host base once on both strands (#933).
- Group ordinary and additional open reading frame (ORF) effects together by their host gene and transcript after JSON or CSV reload. Preserve ranking inputs and tolerate missing gene biotypes in older archives (#930, #931).

## v15.8.2

- Collapse phased effects within each bound ORF model. A joint effect can no longer hide a separate consequence from a different source or coding start that shares its identifier (#927).
- Preserve literal transcript IDs, ORF IDs and sources such as `00042` and `NA` when reading effect CSVs. Empty cells remain distinct and archive checks still detect edited identifiers (#926).

## v15.8.1

- Preserve each ORF outcome's initiation efficiency change in CLI, DataFrame and CSV summaries. Unscored outcomes remain `null`, including lost starts.
- Fix DataFrame and CSV export for bound ORFs supplied without a catalogue record (#923).

## v15.8.0

- ORF products expose ORFdata's mammalian AUG initiation prediction. Each paired outcome reports the mutant minus baseline change in relative reporter units when both contexts are scorable. Unavailable predictions remain unknown. Existing effect classes and translation evidence are unchanged.

## v15.7.1

- Use the same exon boundaries, splice windows and transcript offsets for local phasing and matched-normal DNA prediction.
- Derive the package export list from the lazy import table and check each export against its type declaration. The public names and their order are unchanged.
- Remove the unused splice heuristic in the internal `varcode.effects.effect_helpers` module (#920). Code importing `exon_length` directly from that module should use `varcode.effects.transcript_helpers`.

## v15.7.0

- Map each predicted peptide to its coding bases, crossed junctions and changed or shifted residues. Report exact codon matches in incomplete normal transcripts separately from known protein matches (#259).
- Build alternative chromosome copies from a genotyped normal VCF with `germline_transcript_products` or `varcode compare-products --germline-vcf`. Preserve phase uncertainty and incomplete coverage. Ordinary DNA effect prediction is unchanged.

## v15.6.1

- Preserve per-file genotypes and read depths when a sample appears in multiple VCFs. The phase resolver keeps each file's chromosome slots and raises `GenotypeConflictError` for incompatible alleles or contradictory joint phase evidence (#915).

## v15.6.0

- Compare predicted transcript products against supplied normal isoforms and patient haplotypes with `compare_transcript_products`. Group exact cDNA or protein sequences while retaining each hypothesis. Report changed bases, joins, translated codons, frame shifts and junction-spanning peptides (#259).
- Build explicit exon paths with `transcript_product` and compare an exon omission to a gene's annotated isoforms with `varcode compare-products`. Preserve cDNA without a coding start and track inverted bases on their actual strand (#916).

## v15.5.2

- Use “complex variant” in summaries and diagnostics. Preserve the original alleles and machine-readable variant type.

## v15.5.1

- Clarify allele structure, breakpoint locations, adjacencies and transcript context in the structural variant guide. DNA comparison and coding annotation now report the same reason when a complex call leaves allele structure unresolved.

## v15.5.0

- Release unused transcript frames and transcripts while retaining reusable exon geometry (#910).
- Scope explicit and implicit VCF phase blocks to the source file and sample (#911).
- Reuse sequence fragments and translations across hypotheses within one prediction. Add complete WGS callset benchmarks (#133).
- Add `Variant.liftover`, `VariantCollection.liftover` and `varcode liftover` for validated literal allele placement with source provenance and explicit failures (#243).
- Compose precise exon-internal inversions with splice alternatives and phased or unphased inherited substitutions (#259).

## v15.4.1

- Share identical coordinate tuples across phase and splice hypotheses within one transcript prediction and when reading an effect archive. Preserve per-product sequences, inserted bases and origin evidence (#907).

## v15.4.0

- Add `Variant.exon_contexts()` for small and structural variants. Each transcript reports the overlapping and flanking exons, the exonic and intronic parts of the span, and the distance to the nearest exon. Insertions use the cut between bases. Complex calls retain their reported span without inferring a rearrangement.

## v15.3.1

- In structural mode, read pbsv 2.0.1 insertions with validated length at POS and check the submitted padding base at POS+1 (#905).
- Stop before starting pytest if the shared test lock cannot be acquired (#902).

## v15.3.0

- Compare the DNA produced by two local alleles or phased groups with `compare_variant_sequences`. The result includes both sequences or a reason the comparison is unresolved.
- Preserve the VCF IMPRECISE flag on structural alleles even when collection metadata is omitted (#903).

## v15.2.1

- Read legacy pbsv 2.0.1 deletions using the full declared span in structural mode (#895). Place suffix-only insertions before the retained base (#900).
- Preserve input ordering and duplicate record metadata during left alignment and breakend pairing (#896).
- Check sample column counts on full and regional VCF reads (#897). Recover legacy Clair3 FORMAT/AF vectors with a warning when their length matches the ALT count (#898).
- Match equivalent breakends in germline overlap checks using normalized mate contigs while retaining the original ALT (#899).

## v15.2.0

- Load sequence-resolved Sniffles 1 and SURVIVOR deletions with ALT=N using their declared END (#892).
- Recognize calls such as `<DEL/INV>` and `<INVDUP>` as complex variants. Keep the original alleles, caller labels and endpoints. Coding consequences remain unresolved when the rearrangement is ambiguous.

## v15.1.1

- Exclude the shared VCF padding base from the inserted sequence of pbsv `REF=N` insertions when the allele's SVLEN confirms it. Preserve the original ALT and unpadded Severus sequence (#891).

## v15.1.0

### Long-read and whole-genome VCFs (#889)

- Load Severus `REF=N`, `SVTYPE=INS` records as structural insertions with the full ALT sequence in `alt_assembly`. The small-variant loader skips them with a warning.
- Use `VariantCollection.on_annotated_contigs()` or `--skip-unannotated-contigs` to exclude unannotated primary loci with one warning. Batch annotation still retains failures by default.
- `GermlineContext.from_germline_vcf(..., somatic_variants=...)` and `varcode effects --germline-vcf` load matched-normal calls within 10,000 bases of each somatic span and breakend mate. Use `window_bp=None` or `--germline-window-bp all` for full transcripts and distant alleles. Local indexed files use tabix when pysam is installed. Other files are filtered while streaming.
- Keep exact overlaps for annotation by default. `overlap_policy="drop"` warns and removes shared alleles from the normal, and `"error"` rejects them. The CLI exposes both through `--germline-overlap`.
- Resolve the germline sample once per context. Multi-sample normals retain genotypes and phase sets and select only ALTs carried by the named sample, preventing false overlaps with tumor-only alleles.

## v15.0.2

### Fixes

- Fixed `varcode.genome.Genome.from_dict()` exhausting file descriptors when deserializing >250 variants sharing a `--genome-fasta` path (#884):
  - `Genome.from_dict()` now records explicit FASTA paths lazily when `verify=False` (the default emitted by `to_dict()`), opening zero file descriptors until `.fasta` or `.sequence()` is accessed while preserving `to_dict()` and `repr()` output.
  - Shared `pyfaidx.Fasta` readers opened from explicit paths across live `Genome` instances via a thread-safe, refcounted pool keyed by `(Fasta_cls, realpath, stat)` with `weakref.finalize` cleanup, so deserializing or constructing hundreds of `Genome` wrappers for the same FASTA reuses a single file handle and still closes it when the last owner closes or is garbage-collected.

## v15.0.1

### Fixes

- Fixed C-terminal in-frame classification in `varcode.effects.classify.classify_from_protein_diff` and `varcode.dna_annotator`:
  - Check `_same_mapped_stop` (or explicit `same_mapped_stop=True` from the guarded fast path when the reference stop codon is verified intact and no internal stop is created) on the `StopLoss` branch as well as the `PrematureStop` branch.
  - Prevents C-terminal in-frame insertions, repeat deletions (e.g. `RAC1` `...KCLLL*`, `COX19` `...SEAKK*`), codon-spanning deletions, and last-codon in-frame lengthening delins (where the stop codon is untouched) from being misclassified as `StopLoss` or `PrematureStop` on either the fast path or the full transcript model.
  - Require verified stop-codon alignment (`cds_stop_end >= 0`) on the coding fast path and delegate rare multi-base in-frame stop-creating edits to the full transcript model.
- Fixed `enumerate_and_attach_splice_outcomes()` in `varcode.effects.structural_candidates`:
  - Gate structural splice-window enumeration on `has_complete_coding_sequence(transcript)` so 5'-incomplete `protein_coding` transcripts without a start codon do not raise `ValueError` and 3'-incomplete transcripts do not receive fabricated splice outcomes.
  - Filter `BND` and span breakpoints by `transcript.contig` (and ignore `None` coordinates) so cross-contig translocations never attach phantom splice candidates from another chromosome and properly detect mate breakpoints landing on the transcript's own contig.
- Fixed `is_speculative_splice_candidate()` in `varcode.effects.effect_ordering` and `StructuralVariantEffect.priority_class` in `varcode.effects.structural_effects` so unconfirmed `weak_intronic` / `weak_exonic` `varcode_splice` candidates remain in `.candidates` and pass `drop_silent_and_noncoding()` without inflating `effect_priority()` above the primary consequence, while canonical `"lost"` dinucleotide disruptions and RNA-supported outcomes keep full priority.
- Fixed real-world structural-variant annotation gaps uncovered on the COLO829 truth SVs and HCC1395 consensus SVs:
  - Added `StructuralVariant.includes_mate_locus` and mate-locus lookups in `StructuralVariant.gene_ids`, `genes`, and `transcripts` so paired breakends from `pair_breakends()` and single-row symbolic `<BND>` / `<TRA>` events annotate genes at both endpoints instead of dropping mate-locus genes when the primary breakend is intergenic (while unpaired VCF breakend half-records remain anchored to their own record locus). Updated `build_translocation_mutant_transcript()` in `varcode.effects.structural_models` to resolve the breakend matching `transcript.contig` so mate-end translocations also carry retained reference fragments.
  - Routed intronic symbolic `<INS>` structural variants without `alt_assembly` through `predict_structural_variant_effect` in `varcode.transcript_model` so deep-intronic `<INS>` calls return `Intronic` rather than `Unresolved(sequence_unavailable)` while exonic `<INS>` without `alt_assembly` remains `Unresolved`.
  - Wrapped exon-overlapping `DUP` and `INV` effects on complete transcripts whose full spliced sequence cannot be realized in typed `LargeDuplication` (`sv-duplication`, priority 25) and `Inversion` (`sv-inversion`, priority 26) instead of generic `StructuralVariantEffect` (`unresolved-structural-transcript`, priority 7), while keeping incomplete transcripts from outranking complete coding predictions.

### Tests

- Added adversarial edge-case regression suite in `tests/test_core_edge_cases.py` covering C-terminal in-frame indels/repeats/delins, internal stop creation, zero-3'-UTR frameshifts, incomplete coding transcripts under SVs, cross-contig BND breakpoint filtering, paired/symbolic BND mate-locus annotation, intronic vs exonic symbolic `<INS>`, typed `LargeDuplication`/`Inversion` wrapping, SV weak vs canonical splice priority, RNA evidence idempotency/promotion/phase conflicts on fast-pathed effects, created uORF JSON roundtrips, and minus-strand joint cis/germline/certified-local phase blocking.

## v15.0.0

Major core consolidation around one built-in annotator (`"dna"` / `DNAEffectAnnotator`) and one flat `EffectCandidate` model, deleting ~6,500 lines of duplicate annotator stacks, legacy splice-wrapper classes, and sidecar refinement helpers.

### Breaking changes

- **Single built-in annotator (`"dna"`)**:
  - Removed the legacy `fast`, `protein_diff`, and `transcript_model` annotator registrations (`FastEffectAnnotator`, `ProteinDiffEffectAnnotator`, `TranscriptModelEffectAnnotator`) and their private coding-predictor modules (`varcode/annotators/{fast,protein_diff}.py`, `varcode/effects/{effect_prediction_coding,effect_prediction_coding_in_frame,effect_prediction_coding_frameshift,fast_path,mutate}.py`).
  - `registered_annotators()` now takes no arguments and returns `("dna",)`. The pluggable `EffectAnnotator` protocol and registry (`register_annotator`, `get_annotator`, `set_default_annotator`, `use_annotator`) remain intact for third-party annotators.
  - Lower-level coordinate-aware transcript-model entrypoints (`predict_transcript_model_effect`, `annotate_transcript_with_context`) remain available directly for callers needing custom `sequence_provider`, `max_hypotheses`, or `local_aa_flank` controls.
- **Flat `EffectCandidate` model on `MutationEffect`**:
  - Removed `MultiOutcomeEffect`. Every `MutationEffect` exposes `.candidates`, `.effects`, `.most_likely_candidate`, `.most_likely_effect`, `.highest_priority_candidate`, `.highest_priority_effect`, and `.add_candidates()` directly.
  - Removed the legacy splice-site wrapper and second splice-builder stack (`SpliceSite`, `SpliceDonor`, `SpliceAcceptor`, `IntronicSpliceSite`, `ExonicSpliceSite`, `SpliceMechanismEffect`, `NormalSplicing`, `ExonSkipping`, `IntronRetention`, `CrypticDonor`, `CrypticAcceptor`, `varcode.splice_outcomes`, `varcode.splice_exon_builders`, `varcode.splice_intron_builders`, `varcode.effects.splice_effects`, and `varcode.splice_events`). Splice-disrupting variants now always return their concrete classified consequences (`Deletion`, `FrameShift`, `Intronic`, `Unresolved`, etc.) with splice mechanisms and novel junctions on `.candidates` and `MutantTranscript`.
- **Simplified germline and RNA reconciliation APIs**:
  - Removed `predict_germline_aware_effect` / `classify_against_patient_baseline` (use `effects(germline=..., phase_resolver=..., rna_resolver=...)` or `annotate_transcript_with_context`) and `varcode.prediction_refinement` (`.refine()`, `.query_outcomes()`, `.phase_summary`, `PhaseSummary`, `OutcomeQueryResult`, `RefinementResult`).
  - Retained `apply_variant_to_transcript` / `apply_variants_to_transcript`, `ExonLoss`, `partition_local_phase_blocks` (in `varcode.local_phase_blocks`, re-exported from `varcode.germline_phasing`), and RNA candidate reconciliation (`reconcile_rna_observations` in `varcode.rna_evidence`, invoked via `apply_rna_evidence_to_effects`).

### Fixes

- Fixed `infer_uncertainty_axes()` in `varcode.summary.context` to also inspect `candidate.outcomes` when `predict_transcript_model_effect` or `annotate_transcript_with_context` is called directly without `DNAEffectAnnotator` flattening.
- Fixed `enumerate_and_attach_splice_outcomes()` in `varcode.effects.structural_candidates` to pass `provider_for_genome()` and 1-based `(exon_number, 1)` exon-run keys into the unified splice graph instead of silently skipping breakpoint splice windows.

## v14.11.0

- Extend `DNAEffectAnnotator`'s guarded fast path to interior 5' UTR and 3' UTR variants, avoid loading cDNA sequences on deep-intronic variants, and eliminate whole-transcript string slicing on coding SNVs:
  - Split `_transcript_geometry_info()`, `_transcript_intronic_protein()`, and `_transcript_coding_info()` in `varcode.dna_annotator` so deep-intronic variants never load `transcript.sequence` or `start_codon_spliced_offsets`.
  - Handle interior 5' UTR and 3' UTR small edits directly on the guarded fast path (preserving `ReferenceMismatchError` validation and keeping start/stop-codon-adjacent and splice-window edits on the full `GenomicLayout` model), cutting slow-path fallbacks by ~73% on COLO829 WGS (`67 → 18` across 2,000 variants; ~1.5x faster on WGS and coding workloads with 0 semantic diffs against `transcript_model`).
  - Classify interior standard-code coding SNVs directly from the 3-base codon slice without copying `seq[cds_start:]` or re-querying `transcript.protein_sequence` / `codon_table_for_transcript()`.
  - Lazily materialize paired baseline/mutant products inside `discover_created_orfs()` when given a fast-pathed `varcode.dna` effect, so created-ORF discovery works seamlessly on fast-pathed UTR and coding effects alike.
- Raise minimum dependency to `pyensembl>=2.47.0` so `MANE_Select`, `MANE_Plus_Clinical`, `Ensembl_canonical`, and `ccds_id` canonical transcript ranking (openvax/pyensembl#591) is active out of the box.

## v14.10.0

- Prevent speculative weak splice-region candidates from inflating `effect_priority()` across transcripts and adopt canonical/support-aware transcript selection (#882):
  - Add `SPECULATIVE_SPLICE_STRENGTHS` and `is_speculative_splice_candidate()` in `varcode.effects.effect_ordering`. Unconfirmed non-normal splice hypotheses arising only from `weak_exonic`, `weak_intronic`, low-confidence `predicted_loss`, or `predicted_gain` signals remain preserved in `.candidates`, `.highest_priority_candidate`, and `EffectCollection.drop_silent_and_noncoding()`, but no longer inflate `effect_priority()` above primary coding consequences. Canonical dinucleotide splice loss (`"lost"`), high-confidence predicted disruption (`"predicted_loss_high"`, `"predicted_gain_high"`), RNA-supported alternatives, germline phase hypotheses, and SV candidates retain their full severity.
  - Replace the disjoint `max_cds ∪ max_seq` + exon-count tie-breaker in `top_priority_effect_for_single_gene()` and `multi_gene_effect_sort_key()` with a unified canonical/support-aware lexicographic ordering: `MANE_Select` → `MANE_Plus_Clinical` → `Ensembl_canonical` → `CCDS` → `TSL` (`transcript.support_level`, 1 best down to 5, `None`/NA last) → CDS length → transcript length → exon count → `"01"` suffix → lowest transcript number.
  - Add duck-typed transcript metadata accessors (`transcript_tags()`, `effect_associated_with_mane_select_transcript()`, `effect_associated_with_mane_plus_clinical_transcript()`, `effect_associated_with_ensembl_canonical_transcript()`, `effect_associated_with_ccds_transcript()`, and `transcript_support_level_priority()`) so `support_level` takes effect immediately with current `pyensembl` and full `MANE_Select`/`Ensembl_canonical`/`CCDS` support activates automatically once upstream `openvax/pyensembl#591` ships.
  - Fixes DNA `top1` selection on HCC1395 `ADAR` (`chr1:154590263 T>A`), recovering canonical `ADAR-202` (`p.E806V`) and its MS-validated epitope `AERMGFTVVT` under both `dna` and `fast` annotators.

## v14.9.0

- Decode breakend orientation from `INFO/CT` and `INFO/STRANDS` and classify sequence-resolved `INS` structural variants (#879):
  - Add `decode_connection_type()`, `decode_strands()`, and `decode_breakend_info_sides()` to `varcode.sv_allele_parser`, supporting Delly `CT` (`3to5`, `5to3`, `3to3`, `5to5`) and BEDPE-style `STRANDS` (`+-`, `-+`, `++`, `--`, optional `:count` suffixes, and `Number=.` string lists from Sniffles2, LUMPY, CuteSV, and SURVIVOR), while rejecting conflicting orientation fields.
  - Preserve `INFO/STRANDS` under `sv.info["strands"]` (and `INFO/CT` under `sv.info["connection_type"]`) in `parse_symbolic_alt()`, and decode them onto `Breakend.keeps` in `StructuralVariant.junctions` for symbolic `<TRA>`/`<BND>` and single-junction `<INV>` records.
  - Propagate junction-resolved orientations to `annotate_breakend()`, `build_translocation_mutant_transcript()`, and `DNAEffectAnnotator` mate-search regions so oriented symbolic translocations drive fusion polarity without emitting false unknown-orientation warnings.
  - Add `insertion_cdna_offsets()` and `build_insertion_mutant_transcript()` in `varcode.effects.structural` and classify sequence-resolved `INS` structural variants (`alt_assembly` from `INSSEQ`/`SVINSSEQ`) on both strands into coding, UTR, start-loss, and frameshift consequences matching `dna` and `transcript_model` annotators, while preserving unmapped `alt_assembly` semantics for `DEL`/`DUP`/`INV`/`BND`.

## v14.8.1

- API cleanup and hygiene:
  - Expose the remaining public submodules (`cli`, `collection`, `dna_annotator`, `effect_summary`, `genomic_layout`, `prediction_refinement`, `protein_completeness`, `provenance`, `splice_events`, `transcript_layout`) via lazy attribute access on `varcode` without expanding `varcode.__all__`.
  - Remove unused dead helpers and aliases (`warn_deprecated` in `varcode.effects.common`, `_DEPRECATED_ALIASES` in `varcode.annotators.registry`, and `_attach_candidate_set` in `varcode.transcript_model`).
  - Update stale `Variant.effects()`, `VariantCollection.effects()`, `predict_variant_effects()`, and `use_annotator()` docstrings to reflect the default `"dna"` annotator.
  - Replace the unbounded global `_transcript_ids_cache` dict in `varcode.util` with a `WeakKeyDictionary` so temporary `Genome` instances are garbage-collected (#133).
- Annotation and layout performance improvements (0 diffs across 9,335 HCC1395 GRCh38 Ensembl 115 effects; ~2.9x faster on SNVs, ~6.7x faster on indels, and ~4.8x–7.7x faster on `annotator="transcript_model"`):
  - Skip `transcripts_at_locus` queries for intergenic variants in `predict_variant_effects()` and resolve overlapping transcripts for genic variants via PyEnsembl's indexed, memoized `transcript_ids_of_gene_id()` (`circular_origin.transcripts_for_gene_ids_at_locus`), with deterministic `(start, end, id)` ordering and fallback for circular contigs and custom or monkeypatched genomes.
  - Avoid building and sorting `EffectCollection` twice in `predict_variant_effects()` when no legacy `SpliceSite` effects need wrapping, and add a direct fast path in `effect_priority()` for unattached or single self-referencing `EffectCandidate` effects.
  - Extend `DNAEffectAnnotator._try_dna_fast_path` to deep-intronic deletions of any length and insertions below `LARGE_INSERTION_THRESHOLD` (50 bp net gain) while keeping exon-spanning deletions and `>= 50` bp open-template insertions on the full model.
  - Cache `TranscriptFrame` per transcript in a `WeakKeyDictionary` over `exon_intervals` (loading `transcript.exons` lazily only when accessed) and reuse `exon_intervals` in `splice_graph.disrupted_splice_sites()`, `dna_annotator._reference_exon_joins()`, and `transcript_layout._unchanged_product_effect()`.
  - Precompute segment lengths and cumulative segment offsets on `GenomicLayout` for `O(1)` `.length`, `bisect`-indexed `.origin()`/`.base()`, single-pass `.slice()`/`.replace()`, and `GenomicLayout.is_contiguous_reference_window()` fast checks in `splice_graph.donor_status()` and `acceptor_status()`.
  - Reuse precomputed `ExonRun` tuples and per-plan realized products inside `transcript_model._realize_outcomes()`, short-circuit empty-axis plans in `enumerate_splice_plans()`, and tighten the non-selenocysteine loop in `codon_tables.translate_sequence()`.

## v14.8.0

- Harmonize shared germline and mixed SNV/SV VCF CLI inputs across the OpenVax stack (#877):
  - Add `add_germline_args()` and `germline_context_from_args()` to `varcode.cli` (with opt-in `include_germline=False` on `add_variant_args()` and `make_variants_parser()` to avoid conflicts with existing downstream CLIs) and wire repeatable `--germline-vcf` into `varcode effects`.
  - Add `VariantCollection.partition_structural_variants()` returning `(small_variants, structural_variants)` with metadata and source provenance preserved so downstream callers can route mixed `--vcf` inputs without separate `--sv-vcf` / `--sv-variants` flags.
  - Parse `INFO/CHR2` (with `INFO/POS2` or `INFO/END`, plus optional Delly `INFO/CT`) onto `mate_contig` / `mate_start` for symbolic `<TRA>` / `<BND>` alleles in `sv_allele_parser.parse_symbolic_alt()`, preventing cross-contig `END < start` errors on Sniffles2/Delly translocation VCFs.

## v14.7.14

- Support `datacache 2.x` (#876).

## v14.7.13

- Remove unused single-result private wrappers (`_haplotype_slot`, `_best_cryptic_boundary`, `_in_splice_window`) superseded by multi-result helpers (#872).

## v14.7.12

- Speed up `variant.effects()` (~4.2x faster steady-state across GRCh38 Ensembl 115 somatic variants, 0 diffs) (#860):
  - Add a guarded deep-intronic fast path and precomputed exon cDNA offsets in `DNAEffectAnnotator._try_dna_fast_path`, bypassing full layout realization for variants strictly outside splice windows while preserving `mutant_protein_sequence` and `ReferenceMismatchError` validation.
  - Replace per-base `piece.origins()` expansion in `transcript_layout._assemble_product` with segment-level coordinate emission and start-codon offset lookup.
  - Precompute exon cDNA offset tables from monotonic `exon_intervals` in `genome_sequence.plus_strand_slice` (avoiding repeated `Transcript.spliced_offset` / `exons` lookups) and add a bounded identity-keyed per-genome cache to transcript-cDNA `reference_range` lookups.

## v14.7.11

- Preserve sample barcodes as text and retain both distinct non-reference tumor alleles when reading MAF (#866, #867).
- Keep repeated VCF rows separate on export after loading with distinct=False, including multi-allelic groups (#863).
- Decode quoted VCF header escapes without interpreting description text as field declarations (#868).

## v14.7.10

- Keep tumor and matched-normal barcodes and optional counts with each MAF row when loading with `distinct=False`. Deduplication keeps the first row and warns on conflicts (#865).

## v14.7.9

- Preserve each repeated variant's ID and genotype across JSON, pickle and deep copy, including filtered and reordered collections (#861, #862).

## v14.7.8

- Keep the first VCF record's metadata with its original coordinates during deduplication. Warn when discarded records have conflicting metadata. Use `distinct=False` to retain all records (#864).

## v14.7.7

- Exempt `cpu_cap()` in CI inside `test.sh` (unlocking full runner vCPUs while keeping local machine reserves intact) and collect `--cov` + Coveralls strictly on Python 3.14 (PEP 669 `sys.monitoring`).

## v14.7.6

- Re-run all six public empirical benchmark suites end-to-end on the latest OpenVax stack (`varcode 14.7.6`, `pyensembl 2.44.12`, `orfdata 0.63.7`, `datacache 1.42.1`), record ecosystem versions in `benchmarks/technical_report/results/summary_meta.json`, and regenerate all figures, the living Technical Report PDF/DOCX, and the frozen XeLaTeX Preprint Snapshot PDFs directly from the `14.7.6` outputs.

## v14.7.5

- Editorial polish and co-author refinement across the living Technical Report (`docs/technical-report.md`, PDF/DOCX) and frozen XeLaTeX Preprint Snapshot (`preprint/`):
  - Narrow co-author list to major contributors based on repository commit history (Alex Rubinsteyn, Timothy J. O’Donnell, Tavi Nathanson, Arun Ahuja, Jeffrey Hammerbacher) and explicitly acknowledge smaller Hammer Lab and external contributors (Julia Kodysh, B. Arman Aksoy, Joshua Kravitz, Lee-kai Wang, Eliza Chang, Jacqueline Buros Novik, Tuomas Tikkanen, Ye Chang, Georges Bedran) in Acknowledgements.
  - Tighten prose across all sections (removing em-dash filler and promotional phrasing, clarifying OpenVax sibling tools and genomics acronyms on first mention) and verify all 22 bibliographic citations against Crossref metadata.

## v14.7.4

- Add the living **Varcode Technical Report** (`docs/technical-report.md`, web stylesheet/lightbox, ReportLab PDF, and Word DOCX via `scripts/build_technical_report.py`) and a decoupled frozen **XeLaTeX Preprint Snapshot** (`preprint/manuscript.md`, vector PDF figures, inspectable `.tex` sources, and main/supplement/combined PDFs via `preprint/build_preprint.py`).
- Add reproducible 100% public empirical benchmark and figure-generation scripts (`benchmarks/technical_report/run_benchmarks.py` and `make_figures.py`) covering six human and canine somatic cohorts (201,490 variant records; 525,970 transcript effects), head-to-head concordance against Ensembl VEP v113 (HCC1395) and VEP 99 (canine osteosarcoma), real HCC1395 phased somatic+germline composition and polyploid per-copy phasing, HCC1395 and COLO829 structural variants, `ORFdata` noncanonical ORFs and `discover_created_orfs`, and multi-species/native/circular viral (`HBV X04615.1`) validation.

## v14.7.3

- Synchronize `AGENTS.md` and `CLAUDE.md` (`@AGENTS.md` pointer) with OpenVax ecosystem standards (Python 3.11+, NumPy 2+, Pandas 3+, `datacache`/`mhcgnomes` reuse, pre-LLM code/testing conventions, living Technical Report and preprint snapshot policy).

## v14.7.2

- Enforce `OPENVAX_OFFLINE` / `DATACACHE_OFFLINE` before remote VCF downloads in `load_vcf()` and route remote VCF downloads through `datacache.fetch_file` (#849):
  - Reject remote VCF URLs (`http`, `https`, `ftp`, `ftps`) with `datacache.OfflineError` before touching disk or transport when offline mode is active while continuing to load local paths and `file://` URIs.
  - Download remote VCFs into a scoped `tempfile.TemporaryDirectory` using `datacache.fetch_file(..., force=True, raw=True, http_representation="encoded")`, sharing `datacache`'s retry/streaming behavior while preserving raw gzip bytes, file suffixes (including with URL query strings/fragments), and automatic temporary-file cleanup.

## v14.7.1

- Fix polyploid VCF per-copy haplotype grouping across both collection phasing and mixed germline-somatic annotation (#851, #853):
  - Add `VCFPhaseResolver.cis_groups(variants, transcript=None, *, min_group_size=2)` and `query_cis_groups(...)` (duck-typed by haplotype grouping, germline phase partitioning, `ORFPhaseResolver`, and `combine_cis_snvs`) to partition phased variants directly by chromosome copy slot within each `(contig, phase_set, ploidy)` block.
  - Triploid pairwise-cis triangles such as `1|1|0`, `0|1|1`, and `1|0|1` now emit the three actual per-copy haplotypes (`AB`, `AC`, `BC`) instead of an absent three-variant chimera (`ABC`) (#851), while preserving real distinct subset copies (e.g. `1|1|0` + `1|1|0` + `0|1|0` emitting both `AB` and `ABC`) and suppressing copies only distinguished by uncalled `.` alleles.
  - Extend `PhasePartition` (`cis_copies`) and `partition_germline_by_phase` to resolve distinct somatic-bearing chromosome copies from `cis_groups(..., min_group_size=1)`, so mixed germline-somatic annotation (e.g. germline `1|1|0` + `0|1|1` with somatic `1|0|1`, or diploid compound-het germline with homozygous somatic `1|1`) reproduces the exact patient baseline and mutant proteins of each somatic-bearing copy independently instead of merging germline alleles from different copies (#853).
  - Require matching ploidies in `VCFPhaseResolver.in_cis` before comparing slot indices across phased records in the same phase set, and require single-copy support in `combine_cis_snvs` before proposing a multi-SNV codon clique.

## v14.7.0

- Unify long-range haplotype and isoform realization on the shared coordinate-aware `GenomicLayout` engine while strictly simplifying and shrinking the public root API surface (`varcode.__all__` reduced from 147 to 117 exports with zero new root exports; runtime lazy compatibility retained during 14.x):
  - **Disjoint altered protein intervals**: add `MutationEffect.altered_protein_intervals -> tuple[tuple[int, int], ...]` using codon-level genomic-origin mapping and fusion partner baselines so distant cis mutations (e.g. two missenses, missense + downstream frameshift/indel/nonsense, or a fusion with a cis partner mutation) omit unchanged interior wild-type spans while keeping `altered_protein_interval` backwards-compatible.
  - **Pluggable ML splice evidence composed with cis phasing (#297)**: extend `CrypticSplicePolicy` with `min_splice_delta` and optional `splice_scorer`, add built-in Illumina VCF `INFO/SpliceAI` parsing (verified forward-genomic `POS + DP` coordinates on both strands, auto-wired in `VariantCollection.effects()`), and inject ML donor/acceptor loss and cryptic donor/acceptor gain choices directly onto phased `GenomicLayout`s so ML splicing composes automatically with cis germline and somatic edits.
  - **Complete-CDS coding consequences for selected noncanonical biotypes (#195)**: add opt-in `annotate_noncanonical_coding: bool = False` on `DNAEffectAnnotator`, `TranscriptModelEffectAnnotator`, `predict_transcript_model_effect`, and `annotate_transcript_with_context` so transcripts with complete annotated CDS (such as Ensembl `nonsense_mediated_decay`, `IG_*_gene`, `TR_*_gene`, and `polymorphic_pseudogene`) receive full coding consequences with `transcript_biotype` provenance while preserving default unfiltered behavior and keeping incomplete noncoding transcripts as `NoncodingTranscript`.
  - **Phased cis fusions and ordered multi-gene (>2 partner) SV paths (#252)**: realize 2-partner and ordered multi-segment fusion chains composed with cis/unphased germline and somatic point variants across partner transcripts via `GenomicLayout` and `MutantTranscript.reference_segments`, propagate cross-partner cis variants in `build_haplotype_effects`, and accept optional `reference_segments` in `make_fusion_outcome` with full JSON serialization round-trips.
  - **API surface simplification**: move 30 deprecated, low-level, and method-duplicated helpers (`ProteinDiffEffectAnnotator`, cryptic-exon motif helpers, standalone wrappers duplicated by `MutationEffect`/`Genome` methods, and low-level germline/serialization plumbing) out of `varcode.__all__` into their canonical submodules while keeping runtime compatibility imports during `14.x`.
- Fix CSV round-trip and parsing regressions in `VariantCollection` and `EffectCollection` (#838, #839, #840):
  - Write and read `.csv.gz` files consistently with gzip compression for both `include_header=True` and `include_header=False` (#838).
  - Preserve literal contig names such as `NA` and `NULL` without pandas NA substitution while keeping empty indel allele handling intact (#839).
  - Skip only leading `#` metadata header lines instead of passing `comment="#"` to pandas so embedded `#` characters in contig names (e.g. `chr1#alt`) never truncate data rows (#840).
- Fix `build_haplotype_effects` joining known-trans (or unphased) variants into a chimeric haplotype through a shared homozygous-alt site (#841):
  - Partition cis components respecting explicit `in_cis(...) is False` trans edges (via maximal trans-free cis-connected sub-haplotypes) and preventing homozygous-alt variants from bridging separate heterozygous haplotypes, so diploid `1|0` + `0|1` + `1|1` emits the two real haplotypes instead of a spurious three-variant chimera.
- Fix VCF phasing and genotype provenance bugs (#842, #843, #844, #845, #846, #847, #848):
  - Scope `VCFPhaseResolver.in_cis` and `phased_partners` to the same chromosome before phase-set and homozygous shortcuts (#842).
  - Treat partially called genotypes such as `./1` as known carriers (`carries_alt=True`, retained by `for_sample`) with undetermined zygosity (`Zygosity.MISSING`) rather than `HOMOZYGOUS`, preventing unsupported cis calls (#843).
  - Compare all ALT haplotype slots in `VCFPhaseResolver` so polyploid genotypes sharing a non-first copy (e.g. `1|1|0` and `0|1|0`) resolve as cis (#844).
  - Honor VCF 4.3 §1.6.2 implicit chromosome-wide phase sets for phased GT-only records omitting `PS` (#845).
  - Return `None` (undetermined) instead of `False` (trans) when a homozygous-alt call is paired with a missing `./.` or uncalled genotype (#848).
  - Resolve `(variant, sample)` metadata and `alt_allele_index` across all sources in `VariantCollection` so unions of single-sample VCFs preserve every sample's genotype independent of operand order (#846).
  - Preserve per-record metadata and genotypes for retained duplicate rows loaded with `load_vcf(..., distinct=False)` via identity-aware lookup, surfacing an explicit `ValueError` on ambiguous value-only lookup (#847).

## v14.6.2

- Reconcile allele-consistent overlapping cis substitutions (e.g. composite MNV + constituent SNVs) on `GenomicLayout` and `FastEffectAnnotator` instead of failing with `Failure` (#836).

## v14.6.1

- Harden `test.sh` against local OOM and pytest-xdist respawn storms (#834):
  - Serialize concurrent local `./test.sh` runs across sibling OpenVax repos via OS-managed `flock` (`/tmp/openvax-pytest-<uid>.lock`, skipped in CI, nested runs, or when `TEST_SH_ALLOW_CONCURRENT=1`).
  - Use macOS `memory_pressure` (with conservative `vm_stat` fallback), reserve `RAM_RESERVE_GB=4` locally (`0` in CI), default `PER_WORKER_GB=4.0`, and fail safe to 1 worker on probe errors.
  - Add `--max-worker-restart=0` under xdist, pin BLAS/OpenMP/Accelerate/loky threads to 1 per worker, and reject unsafe `-n` overrides (`auto`, `logical`, or `N > WORKERS`).

## v14.6.0

- Move the `Collection` base class into `varcode.collection` as a typed `Generic[_T]` base class and drop the external `sercol` dependency (`openvax/sercol#24`):
  - `VariantCollection(Collection[Variant])` and `EffectCollection(Collection["MutationEffect"])` inherit typed `__iter__`, `__getitem__`, `filter`, `groupby`, `multi_groupby`, `filter_above_threshold`, `filter_any_above_threshold`, `source`/`path`, `short_string`/`to_string`, `to_json`, and dunder methods directly without redundant forwarding wrappers or `ty` ignore comments.
  - Preserve `sort_key=False` (unsorted order) across `EffectCollection.clone_with_new_elements()`, `filter()`, and `groupby()`.

## v14.5.0

- Fix `transcript_model` (and default `dna` annotator) crashing with `ValueError` / `KeyError` when a somatic variant overlaps a cis germline edit at the same site or within a cis germline deletion (#830):
  - Surface an explicit `Unresolved(mechanism="germline_composition")` outcome (carrying `reference_effect` for severity ranking and serialization) on conflicting cis phase hypotheses instead of raising, while preserving normal resolved trans candidates, `germline_phase_state`, and `germline_variants_in_window`.
  - Keep genuine `ReferenceMismatchError` on untouched reference bases (and conflicting somatic-vs-somatic edits) raising as before; fix `GenomicLayout._apply_point_image()` so somatic deletions spanning a smaller cis germline deletion raise a layout composition conflict rather than a spurious `ReferenceMismatchError`.
- Add member-aware per-variant lookup on `EffectCollection` for collapsed cis-haplotype effects (#832):
  - Add `EffectCollection.effects_for_variant(variant, *, include_haplotype_members=True)` matching both `effect.variant` and `effect.variants` via normalized coordinates/alleles.
  - Add optional `include_haplotype_members: bool = False` keyword parameter to `EffectCollection.groupby_variant()` and `EffectCollection.top_priority_effect_per_variant()`.

## v14.4.1

- Treat overlapping / split multi-allelic germline variants at the same locus as physically mutually exclusive during phase partitioning and hypothesis enumeration so they are never placed together in `PhaseHypothesis.cis` and no longer raise `KeyError` / `ValueError` in `GenomicLayout` (#829):
  - Bipartite overlap components (including every diploid split multi-allelic pair such as deletion + SNV at the same position, or deletion overlapping downstream SNVs) are linked in trans in `partition_germline_by_phase()`, keeping them as a single mutually exclusive phase block and propagating phase when a `phase_resolver` places one allele.
  - Non-bipartite components (3+ mutually overlapping alleles), directly constructed `PhasePartition` instances, conflicting `homozygous` calls, and heteroplasmic hemizygous (`chrM`/`chrY`) alleles are pruned to conflict-free `cis` hypotheses rather than crashing layout application.

## v14.4.0

- Support cross-release same-assembly `orfdata` catalogue binding in `bind_orf_reference()`, `predict_orf_effects()`, and `Variant.effects(extra_orfs=catalog)` (matching `orfdata.extra_orfs`, unblocking `openvax/isovar#781`):
  - When an `ORFRecord` carries a pinned `reference_context` from another annotation release of the same assembly (e.g. an Ensembl 107 GRCh38 optional catalogue bound against an Ensembl 115 GRCh38 transcript), `bind_orf_reference()` relaxes the pinned annotation-release and transcript-version checks while still requiring a matching base transcript ID (unless `any_transcript=True`), the same assembly/species/strain/taxon, the exact spliced coding exon path, and the exact translated protein sequence.
  - Export `bind_orf_reference` from the top-level `varcode` package and add optional `any_transcript` and `allow_annotation_release_mismatch` parameters (`genome_build` is now optional).

## v14.3.0

- Clean break on pre-14 native JSON archive support:
  - Remove all pre-14 legacy archive class aliases (`('varcode.germline', 'PhasePartition')`, `('varcode.germline', 'PhaseHypothesis')`, `('varcode.effects.effect_classes', <Name>)`, `HypothesisLimit`, `RealizedEffectCandidate`, `_EffectReference`, `_AssembledAllele`, `_ORFTranscript`, `varcode.uorf`, `_ReferenceGenome`, `_Feature`, `_ReferenceTranscript`, `_default_effect_sort_key`, and `orfdata.PinnedEnsemblGenome`) from `effect_serialization_classes()` and update its docstring accordingly.
  - Remove legacy `HypothesisLimit` state normalization (`Unresolved.from_dict()` / `normalize_legacy_hypothesis_limit_state()`) and dead module-level archive alias bindings (`_AssembledAllele`, `_ORFTranscript`, `_ReferenceGenome`, `_Feature`, `_ReferenceTranscript`, `_default_effect_sort_key`).

## v14.2.4

- Migrate static type checking from `mypy` to `ty` (`[tool.ty]` in `pyproject.toml`, `lint.sh`, and the `lint` dependency group) and expand coverage from the gradual 46-file subset to the entire `varcode` package plus `tests/typing/api_inputs.py`.
- Resolve package-wide `ty` diagnostics across `varcode/` (including `MutationEffect` dynamic-attribute annotations, `EffectInspectionMixin` and `SpliceSite` mixin typing, `VCFHeader.get_metadata()` unwrapping in `_resolve_vcf_genome_and_header`, `pandas.DataFrame.to_dict("records")` in `load_maf` replacing deprecated `iterrows()`, `Generator` return annotation on `use_annotator`, and `None`-narrowing across `genomic_layout`, `effect_hypotheses`, `orf`, `orf_discovery`, `proteome`, `genome`, `extra_orfs`, `effects/codon_tables`, and `effects/sequence_change`).

## v14.2.3

- Fix `HaplotypeEffect` inheriting `_default_modifies_protein_sequence = False` so `modifies_protein_sequence`, `local_modifies_protein_sequence`, `modifies_coding_sequence`, `altered_protein_interval`, and `EffectCollection.drop_silent_and_noncoding()` accurately reflect joint cis protein/coding changes (#821).
- Restore historical Varcode 11.x–13.x archive class aliases (including `('varcode.germline', 'PhasePartition')`, `('varcode.effects.effect_classes', ...)`, `('varcode.effects.effect_classes', 'HypothesisLimit')`, `('varcode.effect_hypotheses', 'RealizedEffectCandidate')`, `_EffectReference`, and `_AssembledAllele`) in `effect_serialization_classes()` and legacy `HypothesisLimit` state normalization in `Unresolved.from_dict()` / `structural_effect_from_dict()` so saved pre-14 native JSON archives continue to deserialize cleanly (#824).

## v14.2.2

- Remove two annotation tests whose inputs and assertions are covered by the phase-candidate and intergenic mutant-transcript tests.

## v14.2.1

- Bump minimum `orfdata` requirement to `orfdata>=0.63.4,<1` so `extra_orfs` and `ReferenceORF` binding pick up the `same_annotation()` fix for catalogues omitting `assembly_accession` on modern PyEnsembl releases (openvax/orfdata#230, #231).
- Clean up stale `"optional orf dependency"` docstrings in `EffectCollection.to_proteome` and `varcode.orf`.

## v14.2.0

- Consolidate RNA and phasing refinement behind `effect.refine(...)` / `varcode.refine_effect(...)` as the single canonical refinement entry point:
  - Resolve newly phased blocks out of `open_phase_blocks` when refining `certified_local` effects with a `phase_resolver` (e.g. DNA-local → RNA long-range phasing), preserving DNA-established cis/trans phase where the new resolver has no coverage and upgrading `search_status` to `"exhaustive"` once all open blocks resolve.
  - Route `GermlineContext` passed to `effect.refine(germline=...)` through `annotate_transcript_with_context()` rather than raw whole-transcript `variants_in_window()`.
  - Query `rna_resolver.observed_outcomes` and `phase_resolver.mutant_transcript` across every member of `effect.variants` on joint cis-haplotype effects.
  - Funnel `refine_transcript_model_effect()`, `apply_rna_evidence_to_effects()`, and `apply_phase_resolver_to_effects()` for paired/`"dna"` effects through `refine_effect()`, unifying junction-level matching (including short-read `junction_fragment` observations), partial/reference-completion safety guards, 4-tier allele-linked vs unphased ranking, molecule deduplication, conflict detection, and `open_phase_blocks` / `search_status` preservation.
- Add `EffectCollection.collapse_cis_haplotypes()` and `VariantCollection.effects(..., collapse_cis=True)` (default `False` for backwards compatibility) so downstream consumers can drop nonexistent single-variant ghost effects on transcripts where those variants are phased into a joint cis-haplotype effect.

## v14.1.1

- Support `--no-cov` in `test.sh`, run Python 3.11 CI without CTracer coverage overhead (retaining PEP 669 `sysmon` coverage on Python 3.12–3.14), move the parity gate to Python 3.12, set `fail-fast: false`, and make the Coveralls upload step non-blocking so transient Coveralls reporter checksum/download failures do not fail or cancel passing test runs (#807).

## v14.1.0

- Promote `TranscriptModelEffectAnnotator._annotate_with_context` to the public, typed, documented top-level function `varcode.annotate_transcript_with_context()` (and delegate `TranscriptModelEffectAnnotator.annotate_with_context` / `annotate_haplotype` to it) (#814).
- Prevent deep-intronic, 5'-UTR, 3'-UTR, isolated synonymous coding, and distant coding heterozygous germline SNPs from exhausting `max_phase_hypotheses` and collapsing coding somatic mutations to `Unresolved(mechanism="hypothesis_limit")` (#814):
  - Restrict genomic germline queries to exons (+ donor `+6` / acceptor `-3` splice-signal flanks), somatic spans, and disrupted introns bounded by cryptic windows and the first intact in-frame intronic stop (ignoring distant weak germline splice flanks).
  - Prune provably protein-invariant heterozygous non-splice germline variants (preserving same-codon interactions, frameshift neo-tails up to the new premature stop codon, stop-loss readthrough targets, terminal-exon-crossing deletions, and homozygous/phased variants).
  - Unify local-vs-distant germline partitioning in `partition_local_phase_blocks(..., local_aa_flank=...)` and use it for `annotate_transcript_with_context`'s `local_aa_flank` fallback (default `50` aa; pass `None` for strict full-transcript phasing), preserving upstream germline `StartLoss`/`PrematureStop` under `search_status="certified_local"` and recording omitted distant blocks on `effect.open_phase_blocks`.

## v14.0.2

- Normalize contigs with reference-aware rules in `GermlineContext._index()`, `GermlineContext.variants_in_window()`, and `detect_germline_overlap()` so `chr`-prefixed germline variants (e.g. `"chr15"` vs `"15"`, `"chrM"` vs `"MT"` on GRCh38) no longer silently drop out of lookups while GRCh37 non-rCRS `"chrM"` remains distinct from `"MT"` (#815).
- Emit a warning in `GermlineContext.validate_against()` when somatic and germline contigs share no normalized names across disjoint contig naming conventions or GRCh37 `chrM`/`MT` (#815).

## v14.0.1

- Fix `GermlineContext.variants_in_window()` to binary-search both interval bounds using per-contig `prefix_max_ends` instead of scanning from index `0` (#812), restoring true `O(log N)` queries even with large upstream deletions, and avoid sorting each contig twice when building `_index()`.

## v14.0.0

### Unified candidate model, removed wrapper proliferation, and isoform completeness

- **Unified `EffectCandidate` across all annotators**: merged `RealizedEffectCandidate` into `EffectCandidate` so `dna`, `transcript_model`, `fast`, structural, and RNA-refined effects all expose one candidate class with uniform `.effect`, `.outcomes`, `.mechanisms`, `.phase`, `.uncertainty`, `.probability`, and `candidate_provenance(...)`.
- **Removed bespoke outcome-set wrapper classes**: deleted `SpliceOutcomeSet`, `SpliceCandidateRNAEvidence`, `PhaseCandidateSet`, `HypothesisLimit`, and `LocalPhaseSplit`; demoted internal phasing types (`PhasePartition`, `PhaseHypothesis`) out of top-level `varcode.__all__`. Splice and germline-phased effects now attach `EffectCandidate`s directly onto the concrete `MutationEffect` (`SpliceDonor`, `ExonicSpliceSite`, `Substitution`, `StartLoss`, etc.).
- **Dropped legacy pre-v14 archive read aliases**: removed historical serialized class/field compatibility shims (`HypothesisLimit`, `_EffectReference`, `_AssembledAllele`, `varcode.uorf`, pre-13.2 `varcode.effects.effect_classes` barrel keys, and pre-13.1 private attachment keys) from `structural_serialization.py`.
- **Completed isoform `protein_completeness` & `altered_protein_interval` contracts**:
  - Stamped `protein_completeness` on all remaining `MutantTranscript` producers (`splice_exon_builders`, `splice_intron_builders`, and `orf`).
  - Prevented `altered_protein_interval` from blaming unsequenced ends on partial protein fragments (`PARTIAL_START`, `PARTIAL_BOTH`, and non-SV `PARTIAL_END`), and returned the novel readthrough span `(start, end)` for coding 5' to non-coding 3' `GeneFusion` products.
  - Guarded `restore_product_fields` against malformed/non-mapping `evidence` fields.

## v13.8.0

- Expose typed protein completeness on mutant transcripts. Missing producer metadata gives `ProteinCompleteness.UNKNOWN` (#798).
- Add candidate-local protein change flags and zero-based altered protein intervals. For mapped fusions, use the frame and coordinates of both retained partners (#800).
- Export paired candidate provenance from either annotator with `candidate_provenance` and provide a native effect-graph class registry for archive consumers (#799).
- Encode cDNA coordinate vectors as lossless runs in candidate exports and native effect archives. Historical arrays remain readable (#797).

## v13.7.2

- Preserve the distinction between predicted splice junctions and junctions observed by an RNA producer during refinement and serialization (#808).

## v13.7.1

### Summary correctness, contig/genome fidelity, and modular decomposition (#802, #803, #804, #805)

- **Removed source substring-sniffing and tightened RNA allele-linkage checks (#802)**:
  `varcode.summary` and `varcode.prediction_refinement` now require explicit
  structured RNA provenance instead of matching tokens like `"transcript"` in
  `source`, only set `rna_junction_observed=True` when actual junction evidence
  is present in an RNA record, and require explicit mutant linkage. Arbitrary
  haplotype IDs such as `"HP1"` carry no allele assignment.
  `make_rna_outcome` records RNA provenance for custom producer names.
- **Tightened invariants and `equivalence="protein"` / `"transcript"` grouping (#803)**:
  universal invariants are emitted only for `search_status == "exhaustive"`,
  local-scope invariants are explicitly qualified under `"certified_local"`,
  and non-exhaustive (`"best_so_far"`, `"certified_top_k"`, `"capped"`)
  summaries emit `None`. Grouping by `equivalence="protein"` or `"transcript"`
  now retains patient baseline identity and evidence tier.
- **Preserved exact contig spelling and truthful genome/annotation labels (#804)**:
  removed blind `"chr"` prefixing in exon/junction interval formatting
  (preserving accession, viral, and `MT` contigs verbatim) and read
  `annotation_name` / `annotation_version` instead of hardcoding `"Ensembl"`.
- **Decomposed `varcode/effect_summary.py` into `varcode/summary/` (#805)**:
  split structured models (`models.py`), domain builder (`builder.py`), plain-text
  renderers (`text.py`), and HTML renderers (`html.py`), kept
  `varcode/effect_summary.py` as a thin compatibility facade, moved lazy
  `MutationEffect` delegators to presentation-free `varcode/effects/inspection.py`,
  reused `MutantTranscript.novel_junctions`, and removed eager pre-rendered
  strings from `EffectSummary.to_dict()`.

## v13.7.0

### Bounded local phase/splice queries and iterative DNA/RNA refinement (#794, Wave 3)

- **Added local-relevance phase partitioning and bounded queries (`varcode.prediction_refinement`)**:
  `effect.query_outcomes(max_outcomes=3, max_work=64)` and `effect.phase_summary`
  partition germline phase blocks into locally interacting blocks vs independent
  distant blocks so dozens of irrelevant blocks do not prevent answering local
  codon/splice queries. Explicitly distinguishes `exhaustive`, `certified_local`,
  `best_so_far`, and `capped` search states while retaining residual open blocks.
- **Added iterative serializable refinement (`effect.refine(...)`)**: applies
  `phase_resolver`, `rna_resolver`, or `germline` updates without mutating the
  original effect, distinguishes unphased sample RNA junctions from allele-linked
  RNA support, preserves co-expressed isoforms and conflicting observations,
  deduplicates shared molecules, keeps missing coverage unknown, and preserves
  `open_phase_blocks`, `search_status`, and `refinement_conflicts` across JSON
  round-trips (`to_json()` / `from_json()`).

## v13.6.1

- Decomposed long internal functions in `varcode.vcf`, `varcode.effects.classify`,
  `varcode.effects.effect_prediction_coding_in_frame`, and
  `varcode.transforms.cis_snvs` into focused helpers for readability and
  maintainability.
- Removed the unused internal module `varcode.cli.version_info`, narrowed
  broad exception handlers where safe, and cleaned stale TODO comments.
- Added NumPy-style docstrings across core classes and previously undocumented
  modules.
- Finalized parallel Coveralls uploads in `.github/workflows/tests.yml` with a
  non-blocking `coveralls-finish` job.

## v13.6.0

### Discoverable exon-level splice events and dual rankings (#794, Wave 2)

- **Added `varcode.splice_events` and `MutationEffect.splice_events`**: callers
  can now discover affected splice sites (`AffectedSpliceSite`), exon identities
  (`ExonRef` with annotation exon ID, transcript ID, source/release, assembly,
  1-based inclusive interval, strand, and transcript-local ordinal), junctions
  (`SpliceJunctionRef`), and ranked exon-skipping events
  (`effect.splice_events.exon_skips()`) directly from a variant without knowing
  an exon number in advance.
- **Added orthogonal dual rankings without protein-candidate inflation**: every
  `SpliceEvent` exposes both `within_mechanism_rank` (best exon conditional on
  skipping) and `overall_rank` (skipping vs preserved splicing, intron
  retention, cryptic sites, or novel RNA junctions), with ties preserved and
  multiple phased protein candidates collapsed into `protein_candidates` on one
  event.
- **Secondary exon filtering and novel RNA junctions**: `exon_skips(exon=...)`,
  `intron_retentions(exon=...)`, `cryptic_sites(exon=...)`, and
  `all_events(exon=...)` filter by returned `ExonRef`, `exon_id`, genomic locus,
  or ordinal; novel RNA junctions report explicit boundaries with
  `exon_id=None` and `is_novel=True`.

## v13.5.0

### Universal multi-resolution effect summaries and uncertainty views (#794, Wave 1)

- **Added `varcode.effect_summary` and `MutationEffect.summary()`**: every
  effect (coding, splice-adjacent, germline-phased, structural, extra-ORF, or
  unresolved) now exposes a structured `EffectSummary` with
  `effect.uncertainty_axes`, `effect.format_summary("compact" | "oneline" | "detailed")`,
  and Jupyter `_repr_html_()` cards while keeping `short_description`,
  `__str__`, and existing DataFrame columns backwards-compatible.
- **Surfaced hidden splice and phase uncertainty**: splice-adjacent `Silent`
  and `Intronic` effects immediately report their disrupted exon/site geometry,
  Sequence Ontology compound tags (e.g.
  `synonymous_variant&splice_region_variant`), reference anchor conditional on
  preserved splicing, protein length/flank previews (using range notation
  instead of raw multi-residue dumps), unavailable-product reasons, and
  distinct DNA heuristic vs unphased RNA vs allele-linked RNA provenance.
- **Added `EffectCollection` summary and uncertainty discovery**: added
  `effects.summary()`, `effects._repr_html_()`, `effects.with_uncertainty(axis=...)`,
  and opt-in `effects.to_dataframe(include_summary=True)`.

## v13.4.4

- Restore the legacy `HypothesisLimit` constructor, cap-specific type checks, and
  access to `phase` and `max_hypotheses`. Current annotations and restored
  13.3 effect pickles use `Unresolved` with structured details (#789, #791).
- Allow direct imports of `varcode.germline_phasing` and loading standalone
  phase pickles in a fresh Python process (#790).

## v13.4.3

### Trim source distribution and archive older changelog history

- **Excluded bulky `tests/data/` fixtures from source distributions**:
  replaced `graft tests/data` with `prune tests/data` in `MANIFEST.in`,
  shrinking `varcode-*.tar.gz` from ~15.5 MiB to under 1 MiB while preserving
  all `varcode` package modules, runtime package data (`varcode/py.typed`,
  `varcode/data/genetic_codes.json`, `varcode/cli/logging.conf`), docs,
  examples, scripts, and Python test modules.
- **Updated source-distribution tests and CI**: updated
  `tests/test_source_distribution.py` to assert the sdist excludes
  `tests/data/`, stays under 2 MiB, and carries all required package and
  metadata files; updated `.github/workflows/tests.yml` and `tests/README.md`
  to install and smoke-test the built sdist while running the full test suite
  against the repository checkout's fixtures.
- **Archived pre-12.x changelog history**: moved release notes for
  `v0.4.2`–`v11.21.0` into `CHANGELOG_ARCHIVE.md` and linked to it from
  `CHANGELOG.md`.

## v13.4.2

### Adopt the mhctools documentation style

- **Adopted mhctools typography and theme configuration (`#570`)**: switched
  `mkdocs.yml` to the quiet Material white/blue palette with system fonts
  (`font: false`), added `docs/stylesheets/docs.css`, enabled MkDocs nav and
  link/anchor validation alongside `strict: true`, aligned `mkdocstrings`
  display options, and added `workflow_dispatch` to `.github/workflows/docs.yml`.
- **Shortened the site entry path (`docs/index.md`)**: added installation and
  the executable CFTR single-variant + VCF quickstart directly on the home page
  with scientific uncertainty beside the output and a compact guide table.
- **Added contributor documentation guidance**: added
  `docs/dev/documentation-style.md`, linked it from `CONTRIBUTING.md` and
  `docs/dev/api-quality.md`, and included `docs/**/*.css` in `MANIFEST.in` and
  source-distribution tests.

## v13.4.1

### Remove standalone `varcode-genes` console script and enable strict MkDocs builds

- **Consolidated console scripts onto `varcode` (`#785`)**: removed the
  redundant standalone `varcode-genes` entry point from `[project.scripts]` in
  `pyproject.toml`. Use `varcode genes` instead; the `varcode.cli.genes_script`
  module remains intact for Python callers.
- **Enabled `strict: true` in `mkdocs.yml`** so documentation builds fail on
  warnings and broken links.

## v13.4.0

### Fold `HypothesisLimit` into `Unresolved`

- **Removed `HypothesisLimit` as a separate effect class**: when phase or splice
  outcomes exceed `max_hypotheses`, annotators now return a plain
  `Unresolved(..., mechanism="hypothesis_limit", details={"max_hypotheses": ..., "phase": ...})`
  with the same `short_description` (`"unresolved-hypothesis-limit"`), `reason`,
  `reference_effect`, and severity ranking (`priority_class`).
- **Added optional `details: Mapping[str, Any] | None = None` to `Unresolved`**
  for structured mechanism-specific context, with hashable `Unresolved.__hash__`.
- **Preserved downstream and archive compatibility**:
  - `to_proteome()` still emits `status="hypothesis_limit"` and
    `limits={"max_hypotheses": ...}` and `orf._effect()` still exports
    `max_hypotheses`.
  - Pre-13.4 flat and effect-graph `HypothesisLimit` JSON archives decode cleanly
    into `Unresolved(mechanism="hypothesis_limit", details=...)`.
  - Removed `HypothesisLimit` from `__all__` and `docs/effect_types.md`, while
    keeping a compatibility `__getattr__` alias returning `Unresolved` on
    `varcode`, `varcode.effects`, and `varcode.effects.effect_classes` so
    downstream class allowlists (such as `vaxrank/native_serialization.py`)
    continue working without breaking.

## v13.3.0

### Modularize transforms, splice builders, and germline phasing; expand mypy & SPDX packaging

- **Split `varcode/transforms/__init__.py`** (1,356 lines) into focused domain
  submodules (`breakends.py`, `indels.py`, `cis_snvs.py`) with
  `varcode/transforms/__init__.py` as a clean public barrel.
- **Split `varcode/splice_outcomes.py`** (1,611 lines) into
  `splice_outcomes.py` (`SpliceOutcomeSet`, `enumerate_splice_outcomes`),
  `splice_exon_builders.py` (mechanism ordering, normal splicing, exon skipping),
  and `splice_intron_builders.py` (intron retention and cryptic splice builders)
  with clean public cross-module helpers (zero private cross-module imports).
- **Split `varcode/germline.py`** (1,169 lines) into `germline.py`
  (`GermlineContext`, `Completeness`, windowing/overlap) and
  `germline_phasing.py` (`PhaseHypothesis`, `PhasePartition`,
  `partition_germline_by_phase`, `enumerate_phase_hypotheses`,
  `classify_against_patient_baseline`, `predict_germline_aware_effect`),
  preserving all `varcode.germline` re-exports and legacy archive keys in
  `structural_serialization.py`.
- **Expanded static type checking (24 → 31 mypy files)**: added
  `mutant_transcript.py`, `phasing.py`, `rna_evidence.py`,
  `structural_variant.py`, and all `varcode/transforms/*.py` modules to
  `[tool.mypy]` in `pyproject.toml`, fixing real typing gaps in
  `structural_variant.py` and `phasing.py`.
- **PEP 639 SPDX license metadata**: replaced the deprecated license classifier
  in `pyproject.toml` with `license = "Apache-2.0"` and `license-files = ["LICENSE"]`
  (requiring `setuptools>=77.0.3`), eliminating setuptools deprecation warnings
  on build.

## v13.2.0

### Modular effect class layout, slop reduction, and 13.x documentation alignment

- **Split the 2,333-line `varcode/effects/effect_classes.py` monolith by domain**
  into four focused, mypy-checked modules with a flat dependency graph on `base.py`:
  - `varcode/effects/base.py` — base hierarchy (`MutationEffect`,
    `MultiOutcomeEffect`, `TranscriptMutationEffect`, `Exonic`, `Intronic`,
    `Unresolved`, `HypothesisLimit`, UTR/noncoding/incomplete/failure effects)
  - `varcode/effects/splice_effects.py` — splice-signal and splice-mechanism effects
  - `varcode/effects/coding_effects.py` — coding-sequence and amino-acid effects
  - `varcode/effects/structural_effects.py` — structural, haplotype, and phase effects
  - `varcode/effects/effect_classes.py` remains a public barrel re-exporting all
    43 classes with explicit `__all__`, and `structural_serialization.py` retains
    legacy `("varcode.effects.effect_classes", Name)` archive keys so pre-13.2
    JSON and pickle archives load losslessly.
- **Slop & stale-pattern cleanup**: replace `getattr(effect, "candidates", ())`
  patterns across code and docs with direct `effect.candidates`, refresh stale
  `MutantTranscript` docstrings, and switch documentation examples off
  deprecated `annotator="protein_diff"`.
- **Documentation accuracy**: fix stale pre-13 claims in `docs/conventions.md`
  (default annotator is `"dna"`), `docs/transcript_models.md` (extra-ORF JSON is
  natively supported; document `MutantTranscript` splice junctions and open
  rearrangement `template_sequence()`), `docs/effect_annotation.md`,
  `docs/experimental_annotators.md`, `docs/structural_variants.md`, `docs/api.md`,
  and `docs/dev/api-quality.md`.

## v13.1.0

### Clean unified candidate API on `MutationEffect` and `EffectCandidate.outcomes`

- **Lift candidate accessors onto `MutationEffect`**: every effect now exposes
  `.candidates`, `.effects`, `.most_likely_candidate`, `.most_likely_effect`,
  `.highest_priority_candidate`, `.highest_priority_effect`, and public
  `.add_candidates(...)` directly (returning `()` / `None` for bare `"fast"`
  effects), eliminating post-hoc monkey-patching in `DNAEffectAnnotator` and
  `TranscriptModelEffectAnnotator` and duplicate serialized candidate copies.
  `effect.most_likely_candidate is effect.candidates[0]` now holds before and
  after JSON round-trip.
- **Promote `EffectCandidate.outcomes` to a public serialized field**: remove
  the `object.__setattr__(ec, "_paired_outcomes", ...)` hack on frozen
  `EffectCandidate` instances and encode/decode `outcomes` in
  `structural_effect_to_dict` / `structural_effect_from_dict`, so
  `to_proteome()`, `discover_created_orfs()`, and
  `apply_rna_evidence_to_effects()` work identically before and after JSON
  round-trip.
- **Remove private candidate plumbing on effect classes**: delete
  `_extra_candidates`, `_combine_with_extra_candidates`, `_attached`,
  `MutationEffect.__reduce__`, `_cryptic_candidates`, `_splice_candidates`,
  `_attach_primary_effects`, `_attach_cryptic_candidates`,
  `_attach_splice_outcomes`, `_candidates_raw`, and `_hypotheses`. Expose
  public `StructuralVariantEffect.primary_effects` / `.add_primary_effects()`,
  `PhaseCandidateSet.candidate_effects` / `.hypotheses`, and a setter on
  `MutationEffect.original_protein_sequence`.
- **Full archive backwards-compatibility**: `structural_effect_from_dict`
  continues to decode pre-13.1 archives carrying legacy `_extra_candidates`,
  `_splice_candidates`, `_cryptic_candidates`, `most_likely_candidate`, and
  `highest_priority_candidate` attachment keys.

## v13.0.3

### Fix effect-graph serialization for default `"dna"` SNVs and remove `_effect_graph_fields` (#778)

- Remove the duplicate `MutationEffect._effect_graph_fields` field whitelist in
  `varcode/effects/effect_classes.py` and replace it with
  `needs_effect_graph_serialization(effect)` in
  `varcode/effects/structural_serialization.py`, derived directly from the
  single authoritative `_ATTACHED_FIELDS` registry (minus each effect class's
  constructor fields).
- Plain coding SNVs produced by the default `"dna"` annotator (e.g. BRAF V600E
  `Substitution` carrying `candidates`) now round-trip losslessly through
  `to_dict()` / `from_dict()` and `to_json()` / `from_json()` while bare
  `annotator="fast"` effects keep their flat dict schema.
- Encode and decode `EffectCandidate.phase` (germline `(Variant, state)` tuples)
  through the effect-graph reference table in `structural_effect_to_dict` /
  `structural_effect_from_dict`.

## v13.0.2

### Preserve RNA observation evidence & fast-path RNA refinement on `"dna"` annotator (#776)

- Preserve `rna_observation` and `rna_support` in `EffectCandidate.evidence`
  when `DNAEffectAnnotator` flattens `RealizedEffectCandidate` outcomes into
  `EffectCandidate` wrappers.
- Route fast-path `"dna"` coding effects (`source="varcode.dna"`, non-SV)
  through `refine_transcript_model_effect` in `apply_phase_resolver_to_effects`
  and `apply_rna_evidence_to_effects`, so supplied partial RNA windows append
  an explicit `Unresolved` observed-RNA candidate (`original_protein_sequence=None`)
  instead of overwriting the DNA effect's `mutant_transcript`.

## v13.0.1

### Complete mapped partial SV sequence-change interpretation (#466)

- Extend `_partial_sequence_changes` in `varcode/effects/sequence_change.py` so
  mapped partial observations of a fusion's 3′ partner establish coding/protein
  changes when the reading frame is anchored in-frame on the 5′ partner
  (`initiator != transcript`):
  - In-frame N-terminal fusion extensions into the 3′ partner's start codon or
    5′ UTR (`k < 0` reading continuously into `k >= 0` with unambiguous ACGT
    codons) now report `(True, True)`.
  - Out-of-frame 3′-partner fusions (where no 3′-partner codon is in frame) now
    compare the unambiguous translated codons and peptide against all
    codon-aligned windows of the 3′ reference CDS/protein instead of returning
    `(None, None)`.
- Document and test the scientific policy for same-transcript upstream 5′ UTR
  ATGs (`k < 0` with `initiator == transcript`): an observed upstream ATG in a
  partial fragment (`partial_end`) does not establish translation initiation, so
  `k < 0` stays unresolved unless a downstream CDS change is observed.
- Restore and expand regression coverage in `tests/test_sv_sequence_changes.py`
  on both strands (`+` and `-`), including junctions into partner/unmapped
  sequence, split segments, frameshift/in-frame indels, pre-anchor frameshifts,
  inverted tails, stop-codon deletions, bases after observed stops, upstream
  5′ UTR ATGs, and 3′-partner fusion cases.

## v13.0.0

### Minimal 3-noun DNA API (`MutationEffect`, `EffectCandidate`, `MutantTranscript`)

- Collapse the 5 temporary proper nouns introduced in `12.3.x`/`12.4.0`
  (`DNAHypothesis`, `DNASearchAnchor`, `GenomicSpliceJunction`,
  `build_dna_search_anchor`, `UnifiedDNAEffectAnnotator`, and the `"unified"`
  annotator alias) directly onto Varcode's 3 existing core types (shrinking
  `varcode.__all__` from 133 to 128 exports):
  - **`EffectCandidate`** is now the single flat candidate wrapper returned by
    the default `"dna"` annotator across point, splice, germline/phase, and
    structural variants — gaining 3 optional fields with empty defaults
    (`mechanisms`, `phase`, `uncertainty`) while keeping all sequence access
    on `candidate.effect` and `candidate.effect.mutant_transcript`.
  - **`MutantTranscript`** now unifies closed predictions and open rearrangement
    search templates, adding `is_complete`, `novel_junctions` (1-based ascending
    `(contig, intron_start, intron_end, strand)` tuples for direct BAM CIGAR `N`
    matching on `+` and `-` strands), `back_junctions` (tandem-duplication
    back-junction spans such as `EGFR`-KDD exon 25 → exon 18),
    `wildtype_junctions`, `mate_region`, `exit_frame`, and
    `template_sequence(sequence_provider)` (materializing oriented 5′→3′
    mutant pre-mRNA templates for large insertions and oriented
    gene-to-intergenic translocations).
- Rename internal module `varcode/unified.py` → `varcode/dna_annotator.py`
  (`DNAEffectAnnotator`, registered as default `"dna"`).

## v12.4.0

### Default `dna` annotator & `protein_diff` deprecation

- Rename `UnifiedDNAEffectAnnotator` (`"unified"`) to `DNAEffectAnnotator`
  (`"dna"`) and promote `"dna"` to Varcode's default annotator:
  - Ordinary `variant.effects()` and `variant.effect_on_transcript()` calls
    now use `"dna"` by default, combining the guarded interior-exon coding
    fast-path with flat `DNAHypothesis` candidates, 1-based ascending
    `GenomicSpliceJunction` intron coordinates, and deterministic
    `DNASearchAnchor` search geometry on structural rearrangements and large
    insertions.
  - `UnifiedDNAEffectAnnotator` and `annotator="unified"` remain as deprecated
    aliases for 12.3.x callers (`DeprecationWarning` on string lookup; listed
    under `registered_annotators(include_deprecated=True)`).
  - `annotator="transcript_model"` (nested `RealizedEffectCandidate` graphs)
    and `annotator="fast"` (Varcode 10 compatibility/speed oracle) remain
    registered as explicit opt-in annotators.
  - Deprecate `annotator="protein_diff"` (`ProteinDiffEffectAnnotator`,
    superseded by `"dna"` / `"transcript_model"`; still registered and
    accessible under `include_deprecated=True`).
- Wire `MultiOutcomeEffect.candidates` to retain `_extra_candidates` alongside
  attached `DNAHypothesis` tuples, and support `DNAHypothesis` paired outcomes
  in `apply_rna_evidence_to_effects` / `refine_transcript_model_effect` /
  `phasing.py` so `rna_resolver=` works seamlessly under the default `"dna"`
  annotator.
- Treat `{"dna", "unified", "transcript_model", "realized"}` as a compatible
  DNA consequence lineage in CSV `warn_on_version_drift`, and recognize
  `"dna"` / `"varcode.dna"` as built-in Varcode provenance in `to_proteome()`.
- Update user guides (`docs/splice_variants.md`, `docs/phasing.md`,
  `docs/germline.md`, `docs/experimental_annotators.md`,
  `docs/api_annotators.md`, `docs/api.md`) to showcase flat `DNAHypothesis`
  access by default.

## v12.3.1

### Unified DNA annotator Phase-2 hardening & speedups

- Fix `build_dna_search_anchor` crashing with `ValueError` on mitochondrial and
  poly-A-completed stop-codon transcripts (such as `MT-ND1`,
  `ENST00000361390`) that lack an annotated `stop_codon` GTF feature.
- Fix `Silent.mutant_protein_sequence` under `UnifiedDNAEffectAnnotator`'s
  fast-path so it matches `transcript_model` (`transcript.protein_sequence`)
  byte-for-byte across all 179 clinical osteosarc variants (0 diffs).
- Extend `UnifiedDNAEffectAnnotator`'s guarded interior-exon fast-path with a
  weak-key per-transcript safety cache, O(1) `NoncodingTranscript` /
  `IncompleteTranscript` short-circuits, and local translation +
  `classify_from_protein_diff` for interior coding MNVs and small indels
  (`<20` bp) — delivering `2.6×` speedup over `transcript_model` on real
  clinical osteosarc variants and `3.8×–5.3×` speedup on interior coding
  SNVs, MNVs, in-frame indels, and frameshifts while keeping 100% parity.
- Interoperate `DNAHypothesis` natively with `effect_priority()` /
  `EffectCollection.filter_by_effect_priority()`, `to_proteome()` (recognizing
  `"unified"` / `"varcode.unified"` as built-in Varcode provenance), and
  `discover_created_orfs()`.
- Add full 179-variant osteosarc parity, `+`/`-` strand MNV/indel fast-path
  parity, and `effect_priority` / `to_proteome` / `discover_created_orfs` /
  `MT-ND1` poly-A regression tests to `tests/test_unified_annotator.py`.

## v12.3.0

### Unified DNA annotator & deterministic structural search anchors

- Add opt-in `UnifiedDNAEffectAnnotator` (registered as `annotator="unified"`,
  keeping `transcript_model` as the default and `fast` intact as a speed and
  parity oracle):
  - Exposes a single flat `DNAHypothesis` candidate record across point,
    splice, germline/phase, and structural consequences with explicit
    `uncertainty` axes, `splice_mechanisms`, `phase`, `novel_junctions`, and
    canonical `MutantTranscript`.
  - Uses explicit 1-based ascending genomic intron coordinates
    (`GenomicSpliceJunction`, `intron_start <= intron_end` on both `+` and `-`
    strands) for direct downstream BAM CIGAR `N` junction matching in Isovar.
  - Adds a safe interior-exon SNV fast-path inside `UnifiedDNAEffectAnnotator`
    (strictly guarded against splice windows, start/stop codons, germline/phase
    context, selenocysteine, non-standard genetic codes, circular origins, and
    reference mismatches).
- Add `DNASearchAnchor` and `build_dna_search_anchor(variant, transcript)`
  (automatically attached as `effect.dna_search_anchor` on structural variants
  and large insertions under `annotator="unified"`), exposing the deterministic
  5' anchor exon, skip-fallback exon, exit reading frame, 3' re-entry exon or
  oriented mate search region, wild-type competing junctions, and
  `materialize_template(sequence_provider)` mutant pre-mRNA builder for
  downstream RNA reconciliation without guessing deep splicing from DNA alone.
- Allowlist `DNAHypothesis`, `GenomicSpliceJunction`, `DNASearchAnchor`, and
  `dna_search_anchor` in the finite safe JSON effect codec.
- Add `EGFR` exon 20 intra-exonic ITD (`p.770insSVD`) and multi-exon
  `EGFR`-KDD (exons 18–25 kinase-domain tandem duplication, verifying its
  diagnostic exon 25 → exon 18 back-junction) to `tests/test_cancer_hard_cases.py`.

## v12.2.4

### Bug fixes and tests

- Fix intra-exonic tandem duplications (such as `FLT3`-ITD) tripping
  `HypothesisLimit` under the default `transcript_model` annotator (#769):
  `build_exon_runs` in `varcode/transcript_layout.py` now merges contiguous
  fragments of the same exon when there is no intervening intron, rather than
  splitting original and duplicated segments into bogus internal splice sites.
- Add Phase-0 canonical cancer driver, fusion oncogene, and adversarial
  hard-case regression suite in `tests/test_cancer_hard_cases.py` covering
  `EML4--ALK` inversion, `KIAA1549--BRAF` tandem duplication, `TMPRSS2--ERG`
  5′UTR deletion fusion, `BCR--ABL1` p190 (intronic vs. exonic breakpoint
  insertions), `MET` exon 14 skipping, `TP53` minus-strand splice site, `BRAF`
  V600K MNV vs. cis/trans SNVs, `EGFR` exon 19 deletion, `NPM1` type A
  frameshift, `FLT3`-ITD (`DUP` vs. insertion), compound frameshift rescue,
  exonic splice-boundary guards, and distinct patient-baseline preservation.

## v12.2.3

### Documentation

- Backfill missing `v12.1.1` (#752) and `v12.2.0` (#754) release notes in
  `CHANGELOG.md`.
- Add the remaining 19 public root exports from `varcode.__all__` to the
  generated API reference: created-ORF discovery symbols in `docs/api_orfs.md`,
  `CandidatePath` and splice-effect classes in `docs/api_effects.md`, and
  index links in `docs/api.md`.
- Remove stale anchors for removed `Variant.ensembl` and `RNAReadPhasingSource`
  in `docs/api.md`, document the `12.2.0` module removals and updated `#653`
  typing coverage in `docs/conventions.md`, and note the `12.2.0` removal of
  `sample_identity` in `docs/dev/api-quality.md`.

## v12.2.2

### Maintenance

- Add `.pytest_cache/`, `.mypy_cache/`, and `.ruff_cache/` to `.gitignore`
  (and include `.gitignore` in the source distribution) so `./deploy.sh`'s
  post-test cleanliness check passes without external cache-directory overrides
  (#766).

## v12.2.1

### Tests and documentation

- Complete shared checksum-pinned osteosarc RNA test-asset adoption (#464) in
  `tests/test_osteosarc_rna_effects.py`, scoped to Varcode's library role
  (`ReadPhasingSource` / `MolecularPhaseResolver`, without BAM parsing in
  Varcode or any runtime dependency on `osteosarc` or `vaxrank`):
  - Verify `openvax-v2` RNA phasing member completeness, RNA source URL
    provenance, offline cache reuse (`OfflineError` on empty cache), and
    tamper rejection (`IntegrityError` on an isolated copy of the bundle).
  - Re-enable independent NCBI RefSeq protein/cDNA verification against
    `tests/data/sid_rna_effect_references.json` for NTF3 (cis/trans/unknown),
    EXOC4 (unresolved phase), and MAP2 (cis/unknown complex allele and
    non-conflation of competing DNA alleles), confirming all unphased DNA
    predictions remain preserved.
- Clean up stale references to the removed `varcode[rna]` extra and
  `RNAReadPhasingSource` in `README.md`, `CONTRIBUTING.md`, `tests/README.md`,
  and `pyproject.toml`.

## v12.2.0

### Breaking / scope cleanup

- Prune five out-of-scope modules with zero callers across the OpenVax and
  PIRL-UNC ecosystems (#754):
  - Removed `varcode.rna_read_phasing` (`RNAReadPhasingSource`) and the
    `varcode[rna]` optional extra; RNA-seq BAM phasing lives in Isovar
    (`IsovarReadPhasing` → `MolecularPhaseResolver`, see `docs/library_roles.md`).
  - Removed donor mix-up QC (`varcode.sample_identity`, `varcode.sample_vcf`,
    `varcode.cli.sample_checks`, and the `varcode check-samples` subcommand).
  - Removed `varcode.sv_comparison`, `varcode.exacto`, and
    `varcode.reference_completion`, along with their root exports, docs pages,
    and dedicated test suites.

## v12.1.1

### Maintenance

- Drop unused `gtfparse` and `memoized_property` runtime dependencies from
  `requirements.txt` and replace `@memoized_property` with stdlib
  `functools.cached_property` (#752).
- Replace `np.isnan` in `varcode.nucleotides` with `math.isnan`, remove a
  duplicate `IncompleteTranscript` entry in `varcode.effects.__all__`, remove
  unused helpers, deduplicate `complement`/`reverse_complement`, and defer CLI
  logging configuration from import time into `main()`.

## v12.1.0

### Reference genomes

- Delegate `varcode.pinned_references` (T2T-CHM13v2.0 / `hs1` / `GCA_009914755.4`
  aliases, UCSC/GenBank/RefSeq contig mapping, contig lengths, mitochondrion
  disambiguation, and pinned genome loading) directly to `pyensembl>=2.36.0`
  (openvax/pyensembl#541), with an offline backwards-compatibility fallback to
  existing local `orfdata` genome caches.
- Allowlist `pyensembl.PinnedGenome` in `varcode.effects.structural_serialization`.

## v12.0.2

### Maintenance

- Adopt `pyensembl>=2.35.0` (native `species` and `assembly_accession` on base
  `pyensembl.Genome`, openvax/pyensembl#540) and `orfdata>=0.53.0`
  (`load_genome` returns plain `pyensembl.Genome` instances and publicly
  exports legacy `PinnedEnsemblGenome`, openvax/orfdata#210/#213).
- Remove all private `orfdata._pinned_genome` imports from
  `varcode/effects/structural_serialization.py` and test fixtures while keeping
  `PinnedEnsemblGenome` in the finite serialization allowlist so pre-0.53
  saved archives still decode cleanly.

## v12.0.1

### Bug fixes

- Stop `varcode.cli.variant_args.make_variants_parser` from unconditionally
  registering `--version`, which broke downstream CLIs (`isovar`, `vaxrank`)
  inheriting from `make_variants_parser(parents=[...])` or defining their own
  `--version` option (#759). Opt in via `add_version=True` (used by
  `varcode effects` and `varcode genes`).

## v12.0.0

### Breaking changes

- Remove legacy compatibility aliases and shims deprecated in 11.x (#693, #735):
  - Remove `load_vcf_fast` — use `load_vcf`.
  - Remove `detect_loh` — use `detect_germline_overlap` for allele matching.
  - Remove the `ensembl=` keyword on `Variant`, `StructuralVariant`,
    `varcode.util.random_variants`, and `variant_kwargs["ensembl"]` in
    `dataframes_to_variant_collection`, plus the `Variant.ensembl` property —
    use `genome=` / `Variant.genome`.
  - Remove `StopLoss.extended_protein_sequence` — use `StopLoss.aa_alt`.
  - Remove the `varcode.realized_effects` module (`RealizedEffectAnnotator`,
    `predict_realized_effect`) and the `"realized"` annotator registry alias —
    use `"transcript_model"`, `TranscriptModelEffectAnnotator`, and
    `predict_transcript_model_effect`.
  - Remove the `varcode.uorf` compatibility module (`UORFAnnotation`,
    `ORFTranscript`, `load_uorf_catalog`, `annotate_uorf_variants`,
    `annotate_uorf_product`, `predict_uorf_effects`) — use `varcode.orf`
    (`ORFAnnotation`, `record.bind(transcript)`, `load_orf_catalog` /
    `orfdata.load_uorf_catalog`, `annotate_orf_variants`,
    `annotate_orf_rna_product`, `predict_orf_effects`).

### Preserved archive compatibility

- Saved `Variant` JSON archives storing the reference under the legacy
  `"ensembl"` key continue to load silently.
- Saved effect archives referencing legacy `varcode.uorf` class names
  (`UORFAnnotation`, `ORFTranscript`) and saved CSV/proteome provenance
  referencing `"realized"` continue to decode cleanly.

## Earlier releases

Release notes prior to `v12.0.0` (`v0.4.2`–`v11.21.0`) are archived in
[CHANGELOG_ARCHIVE.md](https://github.com/openvax/varcode/blob/main/CHANGELOG_ARCHIVE.md).
