# Change Log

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

## v11.21.0

- Complete typed collection traversal, structural transcript/gene protocols, and
  effect-model typing contracts (#653):
  - Add structural `GeneLike` and `TranscriptLike` protocols in
    `varcode.protocols` (exported at the package root and documented in
    `docs/api_effects.md`) covering PyEnsembl objects, `ORFTranscriptView`,
    offline archive snapshots, and custom RNA transcript adapters without
    narrowing to one concrete base class.
  - Complete subclass-preserving (`Self`) and element-typed annotations across
    `VariantCollection` (`union`, `intersection`, `difference`, `groupby_gene*`,
    `gene_counts`, expression filters, genotype/sample filters, `from_csv`,
    `to_dataframe`) and `EffectCollection` (`groupby_*`, `gene_counts`,
    expression/priority filters, `top_priority_effect_per_*`,
    `effect_expression`, `top_expression_effect`, `orf_annotations`,
    `to_dataframe`, `from_csv`), plus `Variant.transcripts`/`genes`/
    `effect_on_transcript`.
  - Reconcile `MutationEffect` and subclass property overrides
    (`short_description`, `gene`, `transcript`, `reference_transcript`,
    `modifies_coding_sequence`, `modifies_protein_sequence`,
    `mutant_protein_sequence`, `aa_mutation_start_offset`,
    `aa_mutation_end_offset`, `mutant_transcript`, `MultiOutcomeEffect.candidates`)
    while preserving read-only `NormalSplicing` delegation and JSON archiving of
    explicitly assigned change flags; add `varcode/protocols.py`,
    `varcode/effects/effect_classes.py`, and `varcode/transforms/__init__.py`
    to `[tool.mypy]` (19 checked source files, 0 issues).
  - Expand `tests/typing/api_inputs.py` with end-to-end typed workflow checks
    and negative `# type: ignore` assertions, plus runtime behavioral tests in
    `tests/test_typed_collections_and_protocols.py`.

## v11.20.0

- Add provenance-preserving `combine_cis_snvs` collection transform (#368):
  - Ship `varcode.transforms.combine_cis_snvs(vc, phase_resolver=None, *, sample=None)`
    (also exported at the package root) to combine 2–3 cis SNVs in the same
    CDS codon and single exon into a single MNV with `source_variants` and
    merged metadata provenance (`combined_from_cis_snvs`, `original_starts`,
    `source_ids`, `source_metadata`).
  - Require an explicit `phase_resolver` or `sample` scope; evaluate cis/trans
    through the resolver's allele- and sample-aware `in_cis` result rather than
    raw `PS` equality alone.
  - Compute codon membership relative to annotated CDS start
    (`spliced_offset - transcript.first_start_codon_spliced_offset`) on both
    strands, decline split codons across exon-exon junctions (never absorbing
    introns), decline overlapping transcripts with incompatible CDS frames
    (e.g. `CDKN2A` p16INK4a vs p14ARF) without lex-first tie-breaking, decline
    multi-sample phase conflicts and mixed hom+het merges that would drop a
    haplotype, skip same-position multi-allelic alternatives, and validate
    reference/gap bases via `reference_range`.
- Retain VCF `*` spanning-deletion placeholder provenance (#264):
  - Add `SpanningDeletionRecord` (exported at the package root) and attach
    `VariantCollection.spanning_deletion_records` plus
    `VariantCollection.spanning_deletions_dataframe()`.
  - Keep `*` excluded as an independently annotatable `Variant` (no protein
    consequence and no `max_variants` count), while preserving original VCF
    row/sample/ALT-index metadata for both placeholder-only and mixed-ALT rows.
  - Link `upstream_deletion` only when source positional and sample/phase
    evidence uniquely resolves a loaded deletion (`"resolved"`, `"unresolved"`,
    or `"ambiguous"`). Preserve records through JSON/pickle serialization,
    CSV metadata header accounting, set operations, and collection transforms.

## v11.19.0

- Add bounded multi-candidate DNA cryptic splice-boundary enumeration with
  explicit policy limits and preserved baseline/mutant coupling (#675):
  - Add `CrypticSplicePolicy(scan_flank=50, max_sites_per_junction=1, min_score=0.0)`
    at the package root and `enumerate_cryptic_boundaries()` in
    `varcode.transcript_layout`.
  - Accept `cryptic_policy=` on `predict_transcript_model_effect()`,
    `enumerate_layout_splice_plans()`, `enumerate_paired_splice_plans()`, and
    `realize_splice_plan()`. Distinct cryptic boundaries are represented as
    graph-valid `SpliceOption` choices bounded by `max_hypotheses`, couple on
    shared disrupted splice sites by genomic boundary position so baseline and
    mutant never cross-couple distinct cryptic sites, and carry explicit
    `cryptic_search_policy` and `discovery_status="heuristic_dna_motif"`
    evidence (never labeled experimentally observed).
  - Add mouse `Ap2s1 del17` (`ENSMUST00000086112`, `GRCm39 chr7:16477295 T>C`,
    PMID 29479578) regressions covering default DNA-discovery limitations,
    independent observed-RNA retention, and bounded multi-candidate cryptic
    enumeration discovering the 51 nt / 17 aa (`p.V35_E51del`) deletion.

## v11.18.0

- Clean up CLI output streams, tables, and CSV columns (#432):
  - Route CLI logging to `stderr` with `WARNING` defaults for `varcode`,
    `pyensembl`, and `datacache`, and configure logging lazily after argument
    parsing.
  - Stop printing the `Varcode / Version / Path` banner above `--help` and
    argument errors; expose `--version` on `varcode`, `varcode effects`,
    `varcode genes` (`varcode-genes`), and `varcode check-samples`.
  - Write full unindexed aligned tables on a TTY (or CSV when piped) to
    `stdout` when `--output-csv` is omitted instead of logging truncated
    Python reprs.
  - Align `varcode genes` CLI CSV columns with `varcode effects` (`contig`,
    `start`, `ref`, `alt` with trimmed allele normalization, plus reference
    provenance columns).
- Add shell tab completion (`argcomplete>=3`), lazy PEP 562 package imports,
  and shared single-hue cyan terminal help styling (#697):
  - Make `varcode/__init__.py` lazy via PEP 562 `__getattr__` (preserving
    `__all__` and static `TYPE_CHECKING` types for `mypy`) and defer heavy
    imports inside CLI command handlers so parser construction stays
    import-light without loading `pandas`, `numpy`, `pyarrow`, `pyensembl`, or
    `orfdata`.
  - Add `# PYTHON_ARGCOMPLETE_OK` and `argcomplete.autocomplete()` to the
    `varcode` and `varcode-genes` CLI entry modules, plus `varcode/cli/help.py`
    matching the shared OpenVax help formatter and color rules.

## v11.17.1

- Remove tautological `Protocol` `isinstance()`, subclass-declaration, and
  `hasattr` tests and replace the `VCFPhaseResolver` / `ReadPhaseResolver`
  attribute survey with a behavioral cis/trans parity test (#479).
- Clean up historical `CHANGELOG.md` sections: separate `v2.3.1–v4.24.1` and
  `v5.0.0–v5.0.6` from the `v6.0.0` block, fold unpublished `v6.0.2` notes into
  `v7.0.0`, tighten essay-length `v6.0.0` entries, and remove broken `tree/`
  links for untagged historical releases (#411).

## v11.17.0

- Expose a finite reviewed class registry and safe typed JSON codec for native
  effect graphs, plus a public annotator listing API (#674):
  - Add `effect_serialization_classes()`, `EffectReference`, `AssembledAllele`,
    `effect_to_json()`, `effect_from_json()`, `effect_from_serializable_repr()`,
    `effect_collection_to_json()`, `effect_collection_from_json()`, and
    `effect_collection_from_serializable_repr()` at the package root. Archives
    preserve ordinary, phased, germline, structural, and ORF graph cycles,
    baselines, and candidate provenance while rejecting unreviewed classes and
    arbitrary function metadata without dynamic module imports, and continue
    reading legacy `_EffectReference` / `_AssembledAllele` / `_ORFTranscript` /
    `_ReferenceGenome` / `_Feature` / `_ReferenceTranscript` /
    `_default_effect_sort_key` names.
  - Route `MutationEffect.from_json()`, `EffectCollection.from_json()`, and
    `EffectCollection.from_csv()` `effect_json` restoration through the safe
    finite-allowlist decoders, and promote `default_effect_sort_key`.
  - Add `registered_annotators(*, include_deprecated=False)` to list registered
    annotator names without reading private registry state.
- Eliminate all cross-module underscore imports and split
  `varcode/effects/structural.py` by responsibility (#692):
  - Promote cross-module helpers to documented public functions and classes in
    their owning modules (`contigs`, `mutant_transcript`, `orf`,
    `orf_serialization`, `genome_sequence`, `germline`, `reference`,
    `rna_evidence`, `structural_variant`, `sv_allele_parser`,
    `transcript_model`, `vcf`, `vcf_parsing`, `effects/classify`,
    `effects/effect_prediction`, `sample_vcf`), enforced by an AST lint test.
  - Split `varcode/effects/structural.py` into `structural_models.py`,
    `structural_fusions.py`, `structural_candidates.py`, and `structural.py`,
    and break the two-way private import cycle between `structural` and
    `sequence_change` via `structural_variant.affected_span` and
    `mutant_transcript.retained_cds_start`.

## v11.16.1

- Fix and expand non-standard genetic code consequence handling (#701):
  - Initiate fused structural-variant proteins (`_translate_fused_cdna`) with
    `initiator_as_met` and complete poly(A)-terminated 3' partners so fusions
    starting at alternative NCBI initiators (such as human `MT-ND2` `ATT`) read
    codon 1 as `M` and fusions ending in polyadenylated mitochondrial genes
    complete their terminal stop codon.
  - Use `has_complete_coding_sequence` and terminal `poly_a_completion` in
    `structural_sequence_changes` so identity, local rearrangement, and fusion
    models on polyadenylated mitochondrial transcripts (`MT-ND1`, `MT-ND2`,
    `MT-CO3`, `MT-ND3`, `MT-ND4`, `MT-CYB`) establish `modifies_coding_sequence`
    and `modifies_protein_sequence` without treating partial fragments as
    complete.
  - Document vertebrate mitochondrial terminal `AGA`/`AGG` (`MT-CO1` and
    `MT-ND6`) static table-2 decoding in `docs/effect_annotation.md`, and add
    independent Biotite-backed consequence tests covering all 23 non-standard
    supported NCBI genetic codes, frameshifts, stop-loss/readthrough, local and
    fusion mitochondrial SVs, and cis haplotypes.

## v11.16.0

- Deprecate the legacy `realized` and `uorf` compatibility shims for removal in
  12.0 (#735, alongside #693):
  - `RealizedEffectAnnotator`, `predict_realized_effect` (`varcode.realized_effects`),
    and the `"realized"` annotator registry name now emit `DeprecationWarning`
    pointing to `TranscriptModelEffectAnnotator`, `predict_transcript_model_effect`,
    and `"transcript_model"`. Saved provenance naming `"realized"` continues to
    be accepted without warning.
  - `UORFAnnotation`, `ORFTranscript`, `load_uorf_catalog`, `annotate_uorf_variants`,
    `annotate_uorf_product`, and `predict_uorf_effects` (`varcode.uorf`) now emit
    `DeprecationWarning` pointing to `varcode.orf` and `orfdata.load_uorf_catalog`,
    and `varcode.uorf` defines an explicit `__all__` instead of re-exporting
    private helpers.
  - Migrate internal tests to `varcode.orf` and `transcript_model`, and remove
    the stale `orf`/`uorf` extras reference from `docs/uorf_annotations.md`.

## v11.15.3

- `test.sh` now defaults to `--dist=worksteal` when `pytest-xdist` is active
  (unless `--dist` or `-d` is already supplied) and sets `COVERAGE_CORE=sysmon`
  on Python 3.12+ when unset, avoiding single-worker tail stalls and `CTracer`
  overhead on whole-cohort somatic benchmarks in CI and `deploy.sh` (#747).

## v11.15.2

- Complete offline restoration and inspection of saved transcript consequences
  against unindexed custom reference bundles (#746, following #744; upstream
  transcript truthiness tracked in openvax/pyensembl#534):
  - Check `is not None` rather than truthiness on transcript and gene attributes
    so `transcript_id`, `transcript_name`, `original_protein_sequence`, and
    `str()` do not invoke `Transcript.__len__()` and open the `exon` SQLite
    table.
  - Archive `aa_ref` on `StartLoss` and `AlternateStartCodon` (preserving fallback
    to `transcript.protein_sequence[0]` for older archives) and render
    `StartLoss.short_description` from `aa_ref` so neither queries `Genome.db`
    during `from_json()` or formatting.
  - Read `gene_id` from `reference_transcript.gene_id` before resolving the full
    `Gene` object while preserving explicit `effect.gene` overrides, enabling
    `effect.gene_id`, `groupby_gene_id()`, `top_priority_effect_per_gene_id()`,
    and `filter_by_gene_expression()` offline.
  - Skip an unused `transcript.protein_sequence` lookup on fragment SV models
    with no cDNA or protein sequence during `drop_silent_and_noncoding()`.
  - Hash `MultiOutcomeEffect` and model-bearing effects (`SpliceOutcomeSet`,
    `HaplotypeEffect`, `SpliceMechanismEffect`, `StartGain`) by identity fields
    so `hash()` and `EffectCollection(..., distinct=True)` do not fail on
    embedded evidence dicts or assembled alleles.

## v11.15.1

- Restoring ordinary transcript effects and their retained candidate graphs no
  longer opens the annotation database just to resolve a gene (#744). The full
  gene object is loaded on first access, with the same lookup errors and writable
  override behavior as before. This also applies to `Failure` effects and lets
  downstream consumers replay saved consequences from an unindexed custom
  reference bundle without rerunning annotation.

## v11.15.0

- Variants in six human mitochondrial genes now have a protein effect instead
  of `IncompleteTranscript` (#731). MT-ND1, MT-ND2, MT-CO3, MT-ND3, MT-ND4 and
  MT-CYB end their reading frame in `T` or `TA`, and polyadenylation adds the
  rest of a `TAA` stop codon (NCBI NC_012920.1). Ensembl annotates no stop
  codon for them, so PyEnsembl's `complete` is False and every variant stopped
  there. The affected variants included two of the three primary LHON
  mutations: m.3460G>A in MT-ND1 is now `p.A52T` and m.11778G>A in MT-ND4 is
  `p.R340H`.
  - A change to the encoded `T` or `TA` reads the last partial codon with the
    `A`s that finish it, and that is all: MT-ND1 m.4261T>C is `CAA`, a
    `StopLoss` `p.*319Q`, and m.4262A>G is `TGA`, Trp in the mitochondrial
    code, `p.*319W`. No longer tail is invented.
  - The default `transcript_model` annotator, `fast` and `protein_diff` agree
    on these variants, as do exon-skipping and structural-variant products on
    the same transcript.
  - `varcode.effects.transcript_helpers.has_complete_coding_sequence` is
    PyEnsembl's `complete` or a stop that polyadenylation completes; it
    replaces the bare `transcript.complete` checks.
  - This needs PyEnsembl 2.34.1, which adds
    `Transcript.stop_codon_completed_by_polyadenylation`; the requirement is
    now `pyensembl>=2.34.1`. An earlier PyEnsembl installed anyway leaves
    these genes `IncompleteTranscript`, as before.
  - `tests/test_t2t_reference.py` now expects `p.A52T` for m.3460G>A on the
    rCRS under T2T, where it pinned `IncompleteTranscript`.

## v11.14.3

- UCSC chicken names now reach PyEnsembl's assemblies (#737). `galGal6`,
  `galGal5` and `galGal4` named `Gallus_gallus_6.0`, `Gallus_gallus_5.0` and
  `Gallus_gallus_4.0`, which PyEnsembl does not register (it has `GRCg6a`,
  `Gallus_gallus-5.0` and `Galgal4`), so `load_vcf(path, genome="galGal6")`
  or a VCF with `##reference=galGal5` raised "Failed to infer genome assembly
  name".
- Zebrafish (`danRer11`, `danRer10`) and pig (`susScr11`, `susScr3`) names are
  enabled, now that PyEnsembl has GRCz11, GRCz10, Sscrofa11.1 and Sscrofa10.2.
- `canFam1` and `canFam2` are removed from `ucsc_to_ensembl_reference_names`:
  PyEnsembl's dog assemblies start at CanFam3.1, so they could never reach a
  genome. `is_ucsc_reference_name("canFam2")` is now False, and a VCF naming
  them raises "Failed to infer genome assembly name" at inference, not later.
- A test checks that every alias value is an assembly PyEnsembl registers, so
  the table cannot drift again.
- The empty module `varcode/ucsc_reference_names.py` is deleted. The aliases
  have lived in `varcode/reference.py` since 2019 and nothing imported it.

## v11.14.2

- CI no longer runs the starter-template flake8 step or installs the unused
  `coveralls` package (#734). `./lint.sh` (Ruff and mypy) is the one linter,
  so CI and local linting now agree. The stale TODO header in the workflow is
  gone.

## v11.14.1

- A genome you build and name by a T2T-CHM13v2.0 alias, such as
  `reference_name="hs1"` or `"chm13v2.0"`, now gets the same assembly rules as
  one named `T2T-CHM13v2.0` (#730). Before, only the canonical name did, and
  `load_vcf(..., genome=hs1_genome)` accepted a VCF whose `##contig` lengths
  were GRCh38's. The rules that were skipped:
  - the `##contig` length check;
  - the choice of mitochondrion from the file name;
  - the UCSC, GenBank and RefSeq contig spellings (`CP068277.2` is `1`);
  - pairing a T2T FASTA's contigs with the annotation's;
  - the mitochondrion note.

  `is_pinned_assembly` and the other pinned lookups read the name through
  `pinned_assembly`, the one reader of a genome's name as an assembly, instead
  of comparing it to ORFdata's canonical name. Other versions of T2T, such as
  `T2T-CHM13v1.0`, stay unpinned.

## v11.14.0

- `ContigResolver` no longer pairs hg19's mitochondrion with the rCRS under
  GRCh37 (#733). `chrM` and `M` are hg19's NC_001807; `MT` and `chrMT` are
  the rCRS, whose positions are offset from it (#707). The resolver matched
  them by spelling, so a GRCh37 `MT` variant resolved to an hg19 BAM's
  `chrM`, and the reverse. Isovar resolves every alignment lookup through
  it. Other assemblies still pair every mitochondrial spelling, and
  `normalize_contig_name` still only matches spellings.
- `ContigResolver` and `resolve_contig_name` take `contig_lengths`. A GRCh37
  `chrM` or `M` of 16,569 bp is the rCRS, as in GENCODE's GRCh37 (#710), so
  it matches `MT` and not `chrM`. Pass `dict(zip(bam.references, bam.lengths))`.
  A name without a length is read by its spelling. Isovar should pass the
  lengths (openvax/isovar#718): until it does, an `MT` variant no longer
  finds a GENCODE GRCh37 BAM's rCRS `chrM`.
- `RNAReadPhasingSource` finds a variant's BAM contig with `ContigResolver`
  instead of its own candidate list, so a UCSC accession name such as
  `chr1_KI270706v1_random` (varcode's `KI270706.1`) resolves instead of
  being reported absent. `Genome`'s FASTA lookup reads a FASTA's mitochondrial
  lengths into the same resolver, replacing its own copy of the GRCh37 rule.

## v11.13.1

- `VariantCollection.original_reference_names()` no longer returns another
  collection's answer (#736). The method was memoized in a global dict keyed
  by the collection, and collections that compare equal share a key. A
  collection loaded from an hg19 VCF and an equal one loaded from a GRCh37
  VCF therefore got each other's `{"hg19"}` / `{"GRCh37"}`. The same dict
  also kept every collection alive for the life of the process.
  `reference_names()` is no longer memoized either, and both are now a plain
  set comprehension over the variants.
- The three string-keyed lookups in `varcode.reference` use
  `functools.cache`, and `varcode.common.memoize` is removed. Nothing in
  Isovar, Vaxrank, Topiary, osteosarc or mhctools imports it.
- A test no longer assumes `object()` has no portable form. serializable 1.5.0
  (2026-11-13) serializes classes that take no constructor arguments, so
  `test_unknown_extension_fields_survive_and_nonportable_values_fail` failed
  on every fresh install, including CI. It now uses an instance of a class
  defined inside the test, which no module can look up by name, and which
  1.4.0 and 1.5.0 both refuse.

## v11.13.0

- Every name deprecated for 12.0 now warns with `DeprecationWarning` (#693).
  New warnings:
  - `ensembl=` on `Variant`, `StructuralVariant` and `random_variants`;
  - the `"ensembl"` key of `dataframes_to_variant_collection`'s
    `variant_kwargs`;
  - `Variant.ensembl`;
  - `StopLoss.extended_protein_sequence`.

  Use `genome=`, `Variant.genome` and `aa_alt` instead. `load_vcf_fast` and
  `detect_loh` already warned. Each name warns once per call, from the
  caller's line: `StructuralVariant(ensembl=...)` passes `genome=` on to
  `Variant`, and `variant_kwargs` warns once, not once per row. Saved
  Variant JSON with the old `"ensembl"` key still loads, without a warning.
- The libraries that used these names have moved off them:
  - Vaxrank 3.54.2 (openvax/vaxrank#821);
  - Topiary 5.113.1 (openvax/topiary#599);
  - osteosarc 0.15.7 (iskandr/osteosarc#122);
  - Isovar (openvax/isovar#691).
- The test suite makes these warnings errors outside
  `tests/test_deprecated_aliases.py`, so varcode can't start calling a
  deprecated name again unnoticed. `cryptic_exons` no longer falls back to
  `variant.ensembl`.
- The `test` dependency group requires osteosarc 0.15.7: older versions'
  `Variants.to_varcode` passes `ensembl=`, which the suite now treats as an
  error.

## v11.12.0

- `load_vcf(path, genome=...)` refuses a VCF whose `##reference` file name
  names another assembly when either is a genome ORFdata pins (#669).
  Examples are a GRCh38 VCF (`GRCh38`, `Homo_sapiens_assembly38.fasta`,
  `hg38.fa`) read as T2T-CHM13v2.0, a T2T-CHM13v1.0 VCF read as v2.0, and a
  T2T VCF read as GRCh38. Before, the explicit genome won silently, and the
  variants were recorded as T2T. 11.11.0's `##contig` length check misses
  VCFs without `##contig` lines. Only the file name counts, not its
  directories, and only when it names one assembly; a header naming none
  isn't checked, and `reference_vcf_key=None` ignores a wrong one. A genome
  named by a T2T alias, such as a PyEnsembl `Genome` called `hs1`, counts as
  T2T-CHM13v2.0.
- `##contig` lengths outweigh `##reference`. bcftools `+liftover` writes the
  target's `##contig` lines but keeps the source's `##reference`, so a GRCh38
  VCF lifted to T2T that way is read as T2T, and a T2T VCF lifted to GRCh38
  as GRCh38.
- T2T-CHM13v1.0 spelled with a separator before its version
  (`T2T-CHM13-v1.0.fa`, `T2T-CHM13 v1.0`, `t2t-chm13.v1.0.fa`) is refused as
  v1.0. In 11.11.0 these matched ORFdata's genome name `t2t-chm13` and were
  read as v2.0. `T2T-CHM13-v2.0.fa` now names v2.0.
- On a T2T load, the header's reference is no longer passed through
  inference just to learn which mitochondrion the file holds. A path like
  `/home/rob38/genome.fa` used to warn that GRCh38 was the best match.
- `docs/native_references.md` separates three things varcode doesn't do
  itself: Ensembl's projection of GRCh38 models onto CHM13, ORFdata's
  chain-file lift of ORF catalogues, and variant liftover (#243). It also
  lists what is refused on T2T: the headers above, `##contig` lengths, REF
  mismatches and GRCh38-only contigs.
- Tests cover these negative controls: REF mismatches on both strands,
  GRCh38's unplaced scaffolds and EBV, and the identity a T2T export records.
- When `T2T-CHM13v2.0` isn't installed, the error no longer says
  "T2T-CHM13v2.0 is T2T-CHM13v2.0".

## v11.11.1

- `top_priority_effect()` and `top_priority_effect_per_variant()` no longer
  raise `AttributeError` on a transcript without a name (#727). Annotations
  without `transcript_name` hit this, including the CHM13 test genome. Since
  2024 (f4df354), the helper behind the transcript-name tie-breakers returned
  `""` for named transcripts and `None` for unnamed ones. The documented tie-breakers
  now apply again: when two effects tie on effect class, biotypes,
  completeness, CDS length, transcript length and exon count, `TP53-201`
  beats `TP53-206`, then the lower number wins. Before, such ties went to
  whichever effect came first.

## v11.11.0

- Infer T2T-CHM13v2.0 from the names its files go by and load ORFdata's pinned
  annotation (#723). `load_vcf` (from `##reference`), `genome=`, `Variant` and
  `varcode.Genome` accept every name ORFdata lists for it
  (`orfdata.reference_names()`, from openvax/orfdata#204), so the two packages
  accept the same names. These include `T2T-CHM13v2.0`, `hs1`,
  `GCA_009914755.4`, `GCF_009914755.1`, the T2T Consortium's `chm13v2.0`,
  `_maskedY`, `_noY` and `_maskedY_rCRS` analysis sets, and T2T-CHM13v1.1.
  Each failed with "Failed to infer genome assembly name".
  - The longest name in a file name wins, so `chm13v2.0_maskedY_rCRS.fa` is
    the rCRS set. `hs1` counts only as a whole word. Bare `chm13` selects
    nothing, and T2T-CHM13v1.0 and older drafts raise, because their
    coordinates differ.
  - Each name opens `orfdata.load_genome(...)`, offline. When the genome isn't
    installed, ORFdata's `NotInstalledError` gives the
    `orfdata genomes install t2t-chm13` command, and varcode adds which name
    it found. `T2T-CHM13v2.0:2022_07` selects the pinned annotation; any other
    release raises.
  - Contigs convert by ORFdata's table, so `chr1`, `CP068277.2` and
    `NC_060925.1` are all `1`. `original_reference_name` keeps the file's
    name, so a written VCF reads back the same way.
  - When a VCF's `##contig` lengths disagree with T2T-CHM13v2.0's, as a GRCh38
    VCF's do (chr1 is 248,956,422 bp, not 248,387,328), `load_vcf` raises
    instead of annotating GRCh38 positions on T2T transcripts.
- Annotate the rCRS `chrM` of T2T's `_rCRS` analysis set (#722). That chrM is
  the rCRS (NC_012920.1), GRCh38's MT, not CHM13's own mitochondrion
  (CP068254.1), whose numbering starts at the rCRS's 577. ORFdata 0.52
  annotates the rCRS with Ensembl GRCh38's MT genes on contig `NC_012920.1`
  (openvax/orfdata#206). A `_rCRS` file's `chrM` goes there and gets
  GRCh38's MT consequences: 8993T>G is MT-ATP6 p.L156R. `chrm_is_rcrs` is set
  from the file name, or can be passed. Any other T2T file's `chrM` is
  CHM13's own, `MT`, which Ensembl doesn't annotate. Its variants are kept as
  failures, and the one missing-contig warning now says why, as it does for
  hg19's `chrM`.
- `varcode.Genome(fasta=...)` also uses ORFdata's table for T2T, so NCBI's
  accession-named FASTAs are read too. A FASTA's `chrM` serves `MT` or
  `NC_012920.1` when its file name says which mitochondrion it is: the
  `_rCRS` set's serves `NC_012920.1`, and `hs1`'s and the other sets' serve
  `MT`. A file whose name doesn't say still never pairs its `chrM` (11.10.0).
- Requires ORFdata 0.52.

## v11.10.0

- `varcode.Genome(genome, fasta=...)` reads a FASTA whose contig names are
  spelled differently from the annotation's, such as UCSC's `chr22` for
  Ensembl's `22` (#721). It read each contig by the annotation's name. Such a
  FASTA therefore gave no DNA and no warning: `sequence()` returned `""`, and
  `reference_base` and `reference_range` fell back to cDNA. This affected
  `hg38.fa` with Ensembl GRCh38, and the usual T2T setup: the consortium's
  `chm13v2.0*.fa` or UCSC's `hs1.fa` with Ensembl's annotation. In-memory
  readers named that way were rejected at construction as not supporting
  `fa[contig][start:end]`.
  - A name the FASTA lists is read as is. Otherwise varcode reads the FASTA's
    one spelling of that contig, as `ContigResolver` matches them, and doesn't
    guess between ambiguous spellings.
  - A respelled mitochondrion is read only when it is the annotation's. Under
    GRCh37, that means a `chrM` of the rCRS length, because hg19's own chrM is
    offset from the rCRS (#707). Under T2T-CHM13 it is never read, because its
    FASTAs hold either CHM13's own mitochondrion or the rCRS (#722).
  - With `verify=True`, the default, a FASTA that lists its names but names
    none of the annotation's contigs triggers a warning, as the cDNA
    spot-check does for a FASTA of another build. NCBI's accession-named
    FASTAs are an example. A FASTA of only unannotated contigs still serves
    variants on them. The cDNA spot-check now reads respelled FASTAs too.

## v11.9.5

- `./test.sh` gives each run its own pytest temporary directory,
  `$TMPDIR/varcode-pytest.XXXXXX`, instead of pytest's shared
  `$TMPDIR/pytest-of-$USER`. pytest keeps only the three newest runs there, so
  other test runs on the same machine during a long suite could delete its
  `tmp_path` directories, and tests failed at setup with `FileNotFoundError`
  (#718). `deploy.sh` runs `./test.sh`, so releases get the same isolation.
  The directory is removed when the tests pass and kept, with its path logged,
  when they fail. A `--basetemp` given as an argument or in `PYTEST_ADDOPTS`
  is used instead.

## v11.9.4

- Recognize `canFam4`, `canFam5` and `canFam6`, UCSC's names for the
  UU_Cfam_GSD_1.0 (German Shepherd), UMICH_Zoey_3.1 (Great Dane) and
  Dog10K_Boxer_Tasha (Boxer) dog assemblies, as genome names, in a VCF
  `##reference` header and in a reference path. They failed with "Failed to
  infer genome assembly name". Like `canFam3`, they select their Ensembl
  assembly and convert `chr` contig names; a release that lacks the assembly,
  such as `canFam4:105`, is an error. The mapping is from UCSC's genome list,
  and each `chr1` is the length of Ensembl's `1`. `chrM` becomes `MT`, which
  Ensembl's builds of these three don't contain.

## v11.9.3

- `load_vcf` recognizes the build in common reference FASTA names that contain
  no assembly name (#712). It failed with "Failed to infer genome assembly
  name" for them, so `genome=` had to be passed by hand. The same goes for
  `load_vcf_samples` and `varcode check-samples`, which no longer need
  `--assembly` for these files. Checked against each source's FASTA index:
  - `hs37d5` and bwa-kit's `hs37` (1000 Genomes), `human_g1k_v37` (1000
    Genomes phase 1) and `Homo_sapiens_assembly19` (Broad/GATK b37) are
    GRCh37, with contigs named `1` and `MT`.
  - `Homo_sapiens_assembly38` (Broad/GATK) and bwa-kit's `hs38`, `hs38a` and
    `hs38DH` are GRCh38 with UCSC contig names (`chr1`, `chrM`), so they are
    read as `hg38`, as a `ucsc.hg38.fa` path is. `Variant("chr1", ...,
    genome="Homo_sapiens_assembly38.fasta")` converts `chr1` to `1`.
  - A path that names a build only in a directory (such as the Broad's
    `.../hg19/v0/Homo_sapiens_assembly19.fasta` or `/refs/GRCh38/hs38DH.fa`)
    no longer warns, and the file name decides. The assembly is unchanged,
    but the first is now labelled `GRCh37` instead of `hg19`, because that
    FASTA's contigs are named `1` and `MT`; the second is now `hg38`, not `GRCh38`.
  - Explicit annotation releases on these aliases use the same separators
    and assembly checks as existing names; incompatible releases are rejected
    instead of silently ignored (#717).

## v11.9.2

- Varcode no longer calls its own deprecated names (#693). Library code reads
  `variant.genome` instead of `variant.ensembl`, `StopLoss.short_description`
  uses `aa_alt` instead of `extended_protein_sequence`, and the test suite
  uses `genome=` throughout. `tests/test_deprecated_aliases.py` checks that
  each old name still works. `load_vcf_fast` had no test before.
  - `varcode.util.random_variants` takes `genome=`; `ensembl=` stays as its
    old name, and passing both raises `ValueError`.
  - API conventions list the deprecated names, their replacements, and
    which ones warn, in one "Deprecated names" table. All are removed in the
    next major release.
  - `ensembl=` and `Variant.ensembl` don't warn yet: vaxrank, isovar, topiary
    and osteosarc still use them, and topiary turns warnings into test errors.
  - `load_vcf_fast`'s warning now points at the caller's line.
  - The internal `as_str` helper, which was `str()`, is gone.
- Removed the Python 2 `from __future__ import print_function, division,
  absolute_import` lines from four modules (#696).
- `notes/` keeps only the 2026-09-24 audit (#694). The genetic-code and native
  reference fixture builders moved to `scripts/`. The finished plans were
  deleted: their issues are closed or the work has shipped, and the PRs and
  this file are their record. One was a byte-identical copy of another.
  `tests/benchmark_vcf_load.py` drops its `--pyvcf` option, which ran the
  same loader.

## v11.9.1

- `load_vcf_samples` and `varcode check-samples` read VCFs with varcode's own
  rules instead of a private copy of them (#691):
  - Contigs are named as `load_vcf` names them. hg38's `chrM` was read as `M`
    while GRCh38's `MT` stayed `MT`, so the same mitochondrial variant in the
    two VCFs was not counted as shared between tumors. hg19's `chrM` still
    never matches `MT`, unless the header gives `chrM` the rCRS length.
  - The assembly is recognized as `load_vcf` recognizes it, and must be
    GRCh37 or GRCh38. A header naming another build, such as NCBI36, is now
    reported as unsupported, and contradicts an explicit assembly. A
    reference naming both GRCh37 and GRCh38 now warns and uses GRCh38, as
    `load_vcf` does, instead of failing.
  - GT strings are parsed with `parse_gt_string`, and alleles are trimmed with
    `trim_shared_flanking_strings`, as `Variant` trims them.

## v11.9.0

- New effect `TranslocationToUnannotatedContig`, a subclass of
  `TranslocationToIntergenic`, for a breakend whose mate is on a contig the
  annotation lacks: a decoy, EBV, an unplaced or alt scaffold, or hg19's
  `chrM` under GRCh37 (#709). Such mates were called intergenic, though
  nothing showed that; a fusion there isn't ruled out. `partner_contig` names
  the contig, and the effect ranks just above `TranslocationToIntergenic`.
  Code that checks `isinstance(effect, TranslocationToIntergenic)` still
  matches it, and reference completion keeps the subclass. Allowlists of exact
  classes, such as vaxrank's native serialization, need to add it.
  - A breakend with its mate on hg19's `chrM` now gets this effect on its own
    side instead of failing with `InvalidContigError` (11.8.0). Collection
    `effects()` no longer turns such a variant into a `Failure` or warns
    about it.
- `Variant` and `StructuralVariant` take `chrm_is_rcrs=True` for an input
  whose `chrM` (or `M`) is the rCRS, as in GENCODE's GRCh37 (#710). Under
  GRCh37, UCSC conversion then names it `MT`, as for hg38, instead of keeping
  it as hg19's `chrM`. It is stored in JSON only when set.
  - `load_vcf` sets it under GRCh37 when the header declares `chrM` at the
    rCRS length (`##contig=<ID=chrM,length=16569>`). hg19's chrM is 16,571 bp
    and stays refused, as does a `chrM` with no declared length. MAFs have no
    such header.
  - `variants_to_vcf` declares such a `chrM` at the rCRS length, so the VCF it
    writes loads back as `MT`. `pair_breakends` and `left_align_indels` keep
    the flag.
- RNA phasing tells a GRCh37 BAM's `chrM` (or `M`) apart by its header
  length: at 16,569 bp it is the rCRS and holds `MT` variants (including a
  declared rCRS `chrM`); otherwise it is hg19's and holds only hg19 `chrM`
  variants. 11.8.0 never paired it with `MT` and always with an hg19 `chrM`
  variant, whatever its length.
- The `test` dependency group includes `setuptools`, which
  `tests/test_source_distribution.py` needs to build an sdist; a fresh
  `uv venv` doesn't have it.

## v11.8.0

Behaviour change: hg19 `chrM` variants are no longer annotated as rCRS `MT`.

- Under GRCh37 (`hg19`), UCSC name conversion no longer renames `chrM` or `M`
  to `MT`; it leaves them `chrM` (#707). hg19's chrM is NC_001807, not the
  rCRS (NC_012920) that Ensembl names MT, and its positions are offset from it
  (hg19 chrM:12995 is rCRS MT:12994). Renaming annotated other bases, caught
  only when the base at the shifted position differed from the variant's ref.
  - This applies to `Variant`, `load_vcf`, `load_maf`, the CLI, breakend mates
    and the ORF contig matching.
  - RNA phasing no longer reads an hg19 BAM's `chrM` for a GRCh37 `MT`
    variant, or the reverse; its BAM contig cache is now per build.
  - Annotating such a variant raises `InvalidContigError` saying why; in
    collections it is a `Failure` with the usual summary warning. If your
    `chrM` already is the rCRS, as in GENCODE's GRCh37, rename it `MT`.
  - A breakend whose mate is on hg19's `chrM` keeps its own side's genes and
    transcripts, but its effects fail the same way instead of calling the
    partner intergenic. In collection `effects()` it is a `Failure` with a
    warning that names it, instead of failing the call. A genome that really
    has a `chrM` contig is unaffected.
  - Structural-variant JSON written by 11.7 stored such a mate as `MT`; it
    now loads with the mate the ALT names, `chrM`.
  - hg38's `chrM` and the rCRS name `chrMT` still become `MT`.
    `ContigResolver` is unchanged: it matches spellings, not sequences, as
    documented.
  - The osteosarc hg19 `MT_ND5` target now fails with `InvalidContigError`
    instead of `ReferenceMismatchError`.
- `gene_counts()`, `groupby_gene()`, `groupby_gene_name()`,
  `groupby_gene_id()`, `detailed_string()` and the transcript/gene expression
  filters now follow `effects()`'s missing-contig policy. A variant on a contig
  absent from the annotation overlaps no genes and is named in one warning,
  instead of the whole call raising `InvalidContigError`. hg19 VCFs often have
  `chrM` calls, which would otherwise break these calls.
- `load_maf` converts UCSC contig names to Ensembl's, as `load_vcf` and the
  CLI's `--variant` already did (#680). GDC GRCh38 MAFs write `chr7` and
  `chrM`; those variants kept the UCSC names and failed annotation with
  `InvalidContigError` (found through isovar on osteosarcoma data). They now
  become `7` and `MT`. Variant JSON records each variant's conversion setting,
  so JSON written from a MAF by an earlier version still holds `chr7` with
  conversion off; reload the MAF to fix it.
- Empty MAF cells are `None` in variant metadata instead of `NaN`, so a
  MAF-loaded collection can be saved with `to_json` (#704). Before, nearly
  every GDC MAF and the bundled TCGA fixture failed with "Out of range float
  values are not JSON compliant". An empty tumor allele is no longer taken as
  the alt.
- A MAF missing required columns now names them, in the order of the spec, and
  lists the columns it found (#681). The old message gave only the counts and
  a pandas `Index` repr.
- A missing required column always raises `ValueError`, in both `load_maf`
  and `load_maf_dataframe` (#708). With `raise_on_error=False`, `load_maf`
  used to log a warning and then crash with `AttributeError`. So does an
  unrecognised `NCBI_Build`, once for the file.
- With `raise_on_error=False`, `load_maf` skips with a warning each row that
  has an empty build, contig, position or reference allele, no tumor allele
  that differs from the reference, or an invalid allele. Several of these
  used to abort the whole load.
- Numeric `NCBI_Build` and `Chromosome` values read the same whether pandas
  sees them as integers, floats (as it does when a column has an empty cell:
  `37.0`, `7.0`) or strings (`"37"` beside `"GRCh37"`). Required columns that
  differ only in case are found wherever they are, not only in their spec
  position.

## v11.7.1

- Tests only. The test that times annotation no longer fails on a heavily
  loaded machine (#702). Its throughput budget was already on CPU time (#679),
  but the guard on its whole subprocess was 120 s of wall-clock time, which a
  healthy child exceeded at a load average of 166 and stopped a deploy. The
  guard is now 120 s of the child's own CPU time (it normally uses about 7 s),
  via a shared `run_with_cpu_limit` test helper. The CLI and reference-fixture
  subprocess tests, which had 60 s and 30 s wall-clock timeouts, use it too. A
  10-minute wall-clock backstop still stops a child that blocks without using
  CPU, for example on the network.

## v11.7.0

- `rna` is now the only extra. The empty `orf` and `uorf` extras are removed;
  ORFdata has been a core dependency since 11.6.0, and `pip install
  'varcode[orf]'` still installs Varcode, with a warning that the extra no
  longer exists.
- The `test-data` and `lint` extras move to `test` and `lint` dependency
  groups (PEP 735). They are for working on Varcode and are not published as
  extras. With pip 25.1 or later: `pip install -e '.[rna]' --group test --group
  lint`. CI, CONTRIBUTING and the test README use them.
- Tests that need osteosarc, pysam or PyEnsembl now fail when it is missing
  instead of being skipped, so an incomplete test environment can't silently
  skip them. The `test` group installs all three.

## v11.6.3

- Every supported NCBI genetic code is checked against Biotite's
  independent copy of NCBI's tables: each codon's meaning, the stops and the
  starts, translation of all 64 codons (upper and lower case) and of every
  ambiguous codon (IUPAC codes and X; one meaning, or X), and alternative
  starts read as Met only at the initiator. Codes 27, 28 and 31 stay refused
  (part of #640).
- Biotite's tables lack codes 32 and 33 and omit GTG from code 3's starts, and
  Biotite 1.6 (Python 3.11) still reads CTG as Ala in codes 27-30. The test
  corrects these from NCBI's gc.prt 4.6, which Varcode's packaged snapshot
  matches (same SHA-256), rather than trusting either copy.
- Follow-up to 11.6.1: the tests' `translate_to_stop` helper now stops at the
  first stop codon, as Biopython's `to_stop` did, so bases after it (such as
  an N in a 3' UTR) are never read. Before the stop, Biotite rejects an
  ambiguous base, where Biopython read a uniquely determined residue (GCN as
  Ala) or X. The complement helpers document that they return upper case,
  and the canine fixture README says its translations use Biotite.
- Outdated Biopython references are gone from docstrings, comments and docs,
  since Varcode no longer uses Biopython: parameter types no longer say
  `Bio.Seq`, porting notes are dropped, the transcript-models guide
  points at `translate_sequence` instead of Biopython's documentation, and the
  internal `bio_seq_to_str` helper is renamed `as_str` (no behaviour change).
- The `varcode.effects.translate` module docstring now describes how a
  transcript's genetic code is chosen. It said every non-mitochondrial
  transcript uses table 1.
- The new genetic-code test no longer repeats the refusal check for codes 27,
  28 and 31, which `test_species_genetic_codes` already covers.
- Remove `examples/varcode-quick_start.ipynb`, a Python 2-era notebook that
  nothing linked to. Its useful content moved into the docs, where the
  documentation tests run it: Getting started shows a change in its protein
  context (`aa_mutation_start_offset`), and the effect-annotation guide gains
  "Filter and group a collection" (`gene_counts`, `groupby_gene_name`,
  `top_priority_effect_per_gene_id`, `filter_by_effect_priority`).
- `EffectCollection.filter_by_effect_priority`'s docstring said it keeps
  effects below the given class; it keeps those at least as severe.

## v11.6.2

- pysam stays an optional dependency (`varcode[rna]`), and the reason is now
  recorded with the extra: pysam has no Windows build, and only
  `RNAReadPhasingSource` uses it (part of #640). Without pysam,
  `RNAReadPhasingSource` raises an `ImportError` that gives the install
  command and says pysam does not support Windows; the README, phasing
  guide and the class's docstring say the same.
- A pysam that is installed but fails to load now raises its own import
  error instead of the install hint.
- The `test-data` extra declares Biotite, which the tests import directly.
  ORFdata 0.49.1 (released 2026-11-05) no longer installs it, so the 11.6.1
  test suite fails in a fresh environment without it; Varcode's runtime does
  not use Biotite.
- CI installs the `rna` extra explicitly, rather than relying on Osteosarc to
  bring pysam, and a test checks that Varcode and every module in it import
  without pysam.

## v11.6.1

- Tests only. The independent checks that translate or complement a sequence
  use Biotite, which ORFdata already installs, instead of Biopython, and the
  `test-data` extra no longer installs Biopython (part of #640). Biotite
  rejects an ambiguous base such as N rather than translating it to X.

## v11.6.0

- ORFdata is now a dependency, so `pip install varcode` can annotate
  noncanonical ORFs (`extra_orfs`, `orf_effects`, `to_proteome`) without an
  extra. The `varcode[orf]` and `varcode[uorf]` extras remain, empty, so
  existing install commands keep working (part of #640).
- `extra_orfs` uses only the ORFdata data that is installed. When some of a
  genome's catalogues or chain files are missing, it uses the installed
  catalogues; when none reaches the genome, variants get their ordinary
  effects. Either way it warns, naming what is missing and the `orfdata`
  command that installs it. Before, any missing catalogue was an error.
- Require pandas 3 (`pandas>=3,<4`), PyEnsembl 2.32.3+ and ORFdata 0.44+.
  ORFdata itself requires this pandas and PyEnsembl. CI no longer tests
  pandas 2 (#612).

## v11.5.1

- Recognize `mm39`, UCSC's name for GRCm39, as a genome name, in a VCF
  `##reference` header and in a reference path (#668). It selects the GRCm39
  annotation and converts `chr` contig names, as `mm10` does for GRCm38. An
  explicit GRCm38 release such as `mm39:95` is an error, not a substitute.
- `mm9` selects NCBIM37, the build UCSC's mm9 is. It pointed at "GRCm37",
  which is not an assembly name, so it failed (#690).
- Mouse assembly accessions select their own build: the GenBank and RefSeq
  accessions of NCBIM37, each GRCm38 patch and GRCm39, as listed by NCBI
  Assembly. Before, `GCA_000001635.9` (GRCm39) and `GCA_000001635.8`
  (GRCm38.p6) were read as "GRCm38, Ensembl release 9" and "release 8" and
  failed, and the GRCm38.p5/p6 and GRCm39 RefSeq accessions were unknown.
  The unversioned `GCA_000001635` names the whole series of mouse builds, so
  it no longer means GRCm38 (#690).

## v11.5.0

- `varcode` is now one command with subcommands `effects`, `genes` and
  `check-samples`. `varcode` with no subcommand still means `varcode effects`,
  and `varcode-genes` keeps working as another name for `varcode genes`.
- `varcode --help` now lists the subcommands; the annotation options it used to
  show are under `varcode effects --help`. Each subcommand's usage and error
  messages name it, as in `usage: varcode genes ...`.
- New: `varcode --version`, and `-o`/`--output` as synonyms for `--output-csv`.
- The README and getting-started guide use the subcommands.

## v11.4.2

- Documentation only. Reorganize the README into Install, Quick start (with
  real output), Command line, Documentation, Development and License, and say
  where Varcode sits among PyEnsembl, Isovar, Topiary and Vaxrank.
- Correct the minimum PyEnsembl version in the getting-started guide (2.30.0,
  matching `requirements.txt`), document the `varcode[rna]` extra needed by
  `RNAReadPhasingSource`, and add a one-line summary to the API reference and
  maintainer pages that lacked one.

## v11.4.1

- The annotation throughput test budgets CPU time instead of wall-clock time,
  so other processes on the machine, including the suite's own parallel
  workers, can no longer fail `./test.sh` or a deploy (#679). Annotation is
  CPU-bound once warm. Under 20 competing processes on 10 cores, wall-clock
  time rose 2.8× and CPU time 1.2×. CI no longer runs the test separately
  before the suite.

## v11.4.0

- Annotate transcripts joined across the origin of a circular contig, such as
  hepatitis B polymerase (`join(2307..3215,1..1623)`), in the transcript's own
  frame (#686). The default annotator laid them out in coordinate order. It
  called every variant after the origin `FivePrimeUTR` and truncated the
  protein for variants before it. Both annotators treated the origin as a
  splice junction.
- Structural variants on such transcripts are read on the circle:
  - deletions, duplications and inversions on either side of the origin;
  - deletions that take both of the transcript's ends;
  - deletions across the origin, written past the contig's end or as a
    breakend junction that skips it;
  - fusions with the circle at either end.
- Exons meeting at an origin are one exon for exon skipping.
- Variants, breakends and germline alleles between an origin-joined
  transcript's 3' and 5' ends are outside it. `Variant.transcripts`, `genes`,
  `gene_ids` and `gene_names`, and fusion-partner lookups, agree on this.
- Exon order is shared by the layout, ORF, fusion-mapping and
  reference-completion code. They follow annotated order across an origin and
  coordinate order along the strand otherwise.

## v11.3.3

- Stop warning that a reference is ambiguous when its file name matches only
  one assembly under its Ensembl and UCSC names, such as `CanFam3.1`,
  `CanFam3.1.dna.toplevel.fa` or `GRCh37_hg19.fa`. The chosen assembly is
  unchanged.
- Assert the warnings tests trigger on purpose (skipped symbolic and REF == ALT
  alleles, ambiguous reference paths, unoriented HCC1395 translocations), and
  ignore the once-per-genome no-FASTA cryptic-exon warning across the suite.

## v11.3.2

- Type VCF compression as the literal values pandas accepts, and pin
  pandas-stubs in the lint extra so mypy checks pandas calls the same way in
  every environment.

## v11.3.1

- Stop renaming MAF columns in place, which pandas has deprecated for removal.
- Replace deprecated pytest generator parameters and instance-method
  class-scoped fixtures in the test suite.

## v11.3.0

- Add opt-in bounded discovery of newly created initiation codons over paired
  transcript-model or explicitly mapped RNA products (#583). Preserve phase,
  source paths, base ancestry, search limits, unavailable comparisons and partial
  peptides. Coordinate shifts alone never establish a new start.
- Expose conditional StartGain effects through the shared host/sequence fields,
  with a distinct discovered-ORF model rather than a fabricated reference ORF.
  Keep baseline initiation, mutant translation and downstream regulation unknown.
- Preserve discovery models and reference identities through JSON, pickle, CSV
  and Proteome, including mapped RNA without a focal DNA allele. Validate the
  published CDKN2A c.-34G>T start gain against independent pinned RefSeq sequence.

## v11.2.0

- Type collection iteration, indexing, filtering, cloning and grouping while
  retaining native metadata; repair exact record comparison (#670).
- Pin assembly, species, annotation name/release and accession in variant/effect
  tables and validate CSV imports. Preserve resolved genomes and filesystem DNA
  in JSON/pickle archives (#673).
- Add 100 public native GRCm39, ROS_Cfam and CHM13 variant/transcript cases,
  independent protein expectations, actual intronic DNA and complete source
  audits. Cover mouse cis/mitochondrial alleles, dog splice products, and CHM13
  duplicated/newly resolved loci and controlled structural products. Six further
  cases cover public mouse/dog deletions and separately pinned dog mitochondrial
  variants, retaining reference and source-annotation discrepancies.
- Document installation through CHM13 annotation and add a native-reference
  correctness/speed benchmark. Require ORFdata 0.43+ for pinned taxonomy and
  explicit chromosome DNA. Coordinate liftover remains explicit (#243).
- Verify unified ncORF candidate fields with distinct phased patient baselines;
  retain the known Ap2s1 cryptic-site discovery limitation (#675).

## v11.1.0

- Add typed public candidate traversal for ordinary transcript-model results
  and legacy outcome sets (#653). Preserve original wrappers, patient baselines,
  phase and RNA evidence on distinct paths; expose identity-deduplicated terminal
  effects separately for filtering. Self-candidates terminate once, while empty
  sets and longer cycles remain explicitly unknown.
- Expose `classification_priority` for ranking a concrete comparison separately
  from the candidate-aware `effect_priority`. Share immediate child enumeration
  with sequence-change filtering and proteome export. Keep the selected effect's
  own sequence/change properties unchanged.

## v11.0.0

- Make the shared transcript model the default: ordinary effects now compose
  germline baselines, known-cis groups, local structural edits and splice
  alternatives through one sequence/classification path (#421).
- Preserve every graph-valid baseline splice alternative, coupling unchanged
  active sites without conflating differently edited motifs. Do not call
  unchanged annotated noncanonical splice sites disrupted (#662).
- Preserve existing nonlocal fusion candidates and junction insertions; restore
  genomic reference-mismatch diagnostics and number frameshifts from the first
  changed amino acid (#663). Avoid repeated locus queries for unedited splice
  coordinates and reuse the selected transcript when genomic DNA is absent.
  Keep insertion/stop and synonymous-codon details, and retain protein-changing
  alternatives during collection filtering and priority ranking. Include full
  nucleotide alleles crossing transcript bounds; reject cryptic sites without
  a usable exon segment and retained splice partner.
- Translate valid IUPAC reference codons to a uniquely determined residue or
  `X`, preserving uncertain residues in complete transcript products (#664).
  Invalid symbols still raise errors.
- Record baseline splice plans in existing hypotheses; retain full baseline
  and mutant products, unknown sequence, and uncalibrated probabilities.
- Reuse one phase/RNA model adapter and remove duplicate collection processing.
  Read alignment and assembly remain upstream in Isovar.
- Breaking default result change: use candidate effects and their transcript
  accessors. Explicit `annotator="fast"` retains the Varcode 10 implementation
  and its splice/phase/haplotype/SV wrapper types. Existing imports and archives
  remain supported; see the annotation migration guide.
- Align generated API documentation and compatibility docstrings with the
  shared default. Enable the existing resource-aware parallel test runner in
  CI without reducing public-cohort or Python/pandas coverage (#666).
- Measure the existing default-annotation throughput benchmark in a fresh,
  untraced interpreter, retaining its 100 ms/variant limit and normal functional
  test coverage. Use a monotonic timer and deterministic warmup; check throughput
  before the full CI suite as well as within it (#667).

## v10.23.0

- Retain the actual baseline and mutant transcript models on composed effects,
  including inherited amino acids outside the somatic change. Use patient
  protein lengths and offsets for stop/frameshift classification; preserve
  models and shared variant identity through JSON/pickle (#659).
- Centralize transcript-model interval assembly and translation. Unresolved
  retention/cryptic paths have unavailable sequences instead of borrowing the
  canonical transcript (#421, #659).
- Collect transcript-model germline evidence across the full transcript span
  and merge only identical full-product comparisons, preserving distant
  sequence differences and unknown phase (#660).
- Reconcile RNA through existing transcript-model candidates: exact full-cDNA
  matches support compatible hypotheses; partial/unmapped observations retain
  their sequences as unresolved comparisons. Preserve alternatives and source
  evidence without inventing phase, reference completion or probabilities.
  The default annotator and its local germline lookup remain unchanged.

## v10.22.4

- Reject malformed consumed SV INFO scalar types and incomplete or reversed
  CIPOS/CIEND pairs with actionable ValueError messages (#657). Preserve valid
  signed intervals and singleton scalar lists without mutating source metadata.
- Retain confidence intervals on paired and single breakends. Select per-ALT
  confidence-interval pairs during VCF loading while retaining
  the complete original INFO mapping and ALT indexes in record metadata.

## v10.22.3

- Keep failed cis germline/somatic comparisons explicitly unresolved instead
  of silently returning a reference-only consequence (#421). This includes
  splice edits the cDNA builder cannot compose, conflicting edits and missing
  baseline/joint proteins. Preserve phase alternatives and a labeled
  `reference_effect` for inspection and severity ranking; unresolved protein
  sequences and change flags remain unavailable/unknown.
- Preserve existing all-trans and supported patient-baseline predictions,
  including germline-aware start-loss codon details.
- Fix native serialization of ordinary germline phase candidates (#655),
  including unresolved comparisons and their diagnostic reference evidence.

## v10.22.2

- Make chromosome resolver and missing-contig exception exports explicit for
  strict type-checking consumers (#651). Type the core annotation return paths
  and annotator protocol/registry, including explicit unsupported results and
  concrete plugin identity, without changing runtime selection rules.
- Describe base effect sequences and offsets as optional and change flags as
  three-state values, so typed callers do not mistake default None/False
  attributes for the only results a subclass can provide.
- Extend consumer checks to cover annotation, filtering, ranking, and custom
  annotators; reject invalid plugin returns and arguments statically.
- Expand the public API reference for ORFs, sample identity, sequence access,
  result models, and compatibility names. Correct stale error/installation
  guidance and document empty ranking results and process-global overrides.
- Record the API quality audit and contributor conventions, including the
  remaining collection, effect-model, and optional-integration typing work.

## v10.22.1

- Resolve canonical `chr`/mitochondrial case aliases such as `CHRM` and `CHR1`
  with exact-name precedence and explicit alias ambiguity (#650).
- Accept the valid external reference name `0` without preventing unrelated
  BAM/FASTA lookups. Variant/annotation chromosome validation is unchanged.
  Verify mixed viral, decoy, alternative-locus and custom names against an
  indexed BAM; do not infer viral synonyms or collapse accession versions.

## v10.22.0

- Expose `normalize_contig_name`, `resolve_contig_name`, `ContigResolver` and
  immutable `ContigResolution` results for annotation/BAM/FASTA vocabularies
  (#645). Preserve exact target spellings, reject ambiguous aliases, distinguish
  missing contigs from unavailable reference names, and retain accession versions.
  Index a vocabulary once for repeated lookups without a global dataset cache.
- Share existing UCSC naming rules across Variant, structural breakend mates and
  ORF checks, including hg19 unversioned GL aliases and versioned hg38 scaffolds.
  Preserve original names and conversion flags. Name resolution neither validates
  sequence/assembly equivalence nor changes annotation failures to intergenic calls.
- Resolve point-edit contigs against realized transcript-layout names (#648).
  ORFs retaining a source name such as `chr1` now accept a variant using `1`;
  layout source names and original variant provenance remain intact, and ambiguous
  aliases cannot select a segment silently.

## v10.21.3

- Restore full deleted amino-acid sequences in default protein deletion labels
  while retaining corrected one-based positions: CFTR is `p.RSP3del` (#646).
  Use `effect.format_short_description(deletion_notation="range")` for the
  optional endpoint form `p.R3_P5del`; collection DataFrame and CSV exports
  accept the same option. Formatting leaves model coordinates, sequences,
  normalization and archived effects unchanged.

## v10.21.2

- Describe pure protein deletions with one-based residue numbers and inclusive
  first/last residue ranges (#643): `p.K404del` becomes `p.K405del` for the
  reported GOLGA5 deletion, and CFTR `p.RSP2del` becomes `p.R3_P5del`.
  Preserve zero-based effect offsets, deleted residues, mutant protein sequences
  and existing normalization to the most C-terminal equivalent deletion.

## v10.21.1

- Translate recognized alternative initiators as methionine when building
  germline baselines and joint haplotypes. A supplied germline ATG→CTG followed
  by a cis somatic CTG→CCG now reports `StartLoss`, rather than `p.L1P` (#634).
  Preserve patient codons, resolved edits, phase alternatives and the unknown
  protein after start loss. Initiation follows the transcript's genetic code
  and source declarations; internal codon decoding is unchanged. Missing
  germline information remains unavailable.

## v10.21.0

- Accept annotated and source-defined TranscriptORFs through the ordinary
  `extra_orfs` API without requiring catalogue records. Preserve source/host
  identities, distinct starts and placements, native evidence and offline
  effect/proteome graphs (#638; orfdata#61).
- Calculate local small-variant products for incomplete ORFs with a validated
  reading frame. Preserve exact fragment extent and unavailable start/stop/full
  product calculations. Unknown frames, partial-codon edits and unsupported
  recoding, circular, splice, structural or germline cases retain the reference
  and an explicit unavailable result (orfdata#64).
- Record the actual Varcode producer method/version for low-level ORF
  annotations before export (#639). Annotated CDS products remain reference CDSs
  even when carried on another gene's transcript.
- Require ORFdata 0.39.0 in the optional ORF extras. Add native Ensembl/UniProt
  cases for partial CDSs, non-AUG/multiple starts and bicistronic placements.

## v10.20.2

- Compare source ORF contigs using PyEnsembl's normalization, so yeast `Mito`
  records accept normalized `MITO` variants and RNA origins. Preserve source
  spelling, explicit genetic codes and reference evidence while rejecting
  genuinely different contigs (#636, orfdata#57).

## v10.20.1

- Preserve transcript-oriented reference/alternate codons, cDNA coordinates,
  resolved nucleotide edits and available mutant cDNA on `StartLoss` (#206).
  Deleted, unmapped and ambiguous starts retain explicit context status.
  Literal alternate-codon decoding uses the transcript's genetic code; the
  initiated protein remains unknown and the start-loss summary is unchanged.
- Retain start-loss details and transcript/ORF provenance in native JSON and
  CSV archives; expose codon context in dataframe summaries. Reuse realized
  transcript products and patient baselines rather than reconstructing a
  compound outcome from its primary variant alone.

## v10.20.0

- Add `transcript_filter` to variant and collection annotation, including
  additional ORF placements and phased joint effects. Select reference
  transcripts by ID, biotype or caller criteria before prediction, while
  preserving default consequences and genuine transcript-free overlaps
  (#195). Selection does not broaden the ordinary coding-biotype policy.

## v10.19.1

- Preserve mechanism coordinates, fusion roles and transcript-model evidence
  in proteome event identities so standalone alternatives do not collide.
  Conflicting output sequences under the same source identity still raise
  (#631).
- Retain single-hypothesis germline phase state and nearby germline variants
  in native serialization and proteome provenance, distinguishing known phase
  evidence from absent context (#631).
- Deduplicate fusion transcript aliases by reference-scoped transcript identity
  so native JSON round trips keep event keys and protein accessions stable
  (#631).

## v10.19.0

- Require ORFdata 0.36 for stable source identities across exporters, unknown
  source taxa, and complete available producer metadata in FASTA headers
  (orfdata#124, orfdata#125, orfdata#126).
- Add `to_proteome()` for native effects, candidates and standalone ORF
  annotations. Preserve every supplied full product, baseline comparison,
  hypothesis, source context and omitted outcome in ORFdata's shared collection
  and offline producer graph. Equal sequences retain their distinct sources;
  FASTA deduplication remains explicit (#620).
- Add `effects.to_proteome()` and direct single-result export for a shared
  annotation/export workflow using ORFdata's ncORF sources and collection API.
- Preserve phase-candidate constructor state, transcript-free gene identities,
  capped ORF statuses and distinct ORF outcome sources during proteome export
  (#630).
- Retain native splice mechanism and fusion model evidence in comparison
  identities, and use ORFdata's reference taxonomy consistently for dog and
  strain-specific genomes. Validate partial source metadata against the
  resolved reference (#630).
- Keep legacy duck-typed genome providers compatible with the mypy gate when
  using current published PyEnsembl typing metadata (#628).

## v10.18.5

- Remove direct imports of the undeclared `typechecks` dependency. Accept
  text `os.PathLike` inputs in VCF/MAF loaders and preserve URL/compressed VCF
  loading. Unsupported Variant comparisons now follow Python's reflected
  comparison protocol (#580).
- Publish inline typing metadata and introduce a gradual mypy gate for input
  and comparison APIs in local linting and CI (#580).
- Honor the documented NaN-as-empty nucleotide option before validating
  string input, while rejecting other non-string values clearly (#626).

## v10.18.4

- Honor explicitly unset reference genetic-code tables from PyEnsembl and
  compatible providers: raise a clear error instead of silently selecting a
  species default. Preserve source-declared tables, normal scaffold and
  organelle assignments, and fallback for older providers (#623).
- Require ORFdata 0.35 or later for optional ORF annotations so PyEnsembl's
  reference strain IDs remain distinct from species IDs during binding (#625).

## v10.18.3

- Accept concrete annotation dates in reference strings, including
  `GRCh38:2026_04`, `GRCh37:2013_09` and `ROS_Cfam_1.0:2020_10`, in the API
  and CLI. Resolve and validate assemblies through PyEnsembl's shared
  selector, retaining historical cache identities and numbered releases (#616).
- Reject malformed explicit dates instead of silently selecting another
  release. Require PyEnsembl 2.30 or later for assembly-aware selection.
- Retain explicit numbered and dated UCSC releases when loading VCFs,
  and use assembly metadata for historical UCSC aliases and scaffolds (#622).

## v10.18.2

- Add native ROS_Cfam_1.0 canine lymphoma variants and a matched-normal,
  ddPCR-validated melanoma SPTBN1 frameshift. Pin the current Ensembl dog
  annotation (2020_10), source publications and genomic reference windows;
  compare published coding positions and independent peptide translation (#617).
- Preserve the older CanFam3.1 benchmark and distinguish below-threshold
  candidates from stronger somatic evidence. Document current dog reference
  selection without converting or relabeling legacy variant coordinates.
- Declare assembly identities in synthetic ORF test fixtures and test assembly
  and annotation mismatches separately for current PyEnsembl compatibility (#619).

## v10.18.1

- Bundle complete pinned HCC1395/COLO829 SEQC2, NYGC and Lancet2 small-variant
  benchmarks and published structural-variant sets, with source checksums,
  reproducible extraction and full loading/annotation checks in CI (#614).
- Validate the complete published canine osteosarcoma table against CanFam3.1
  / Ensembl 99. Independently check 1,954 protein changes, a stop-loss and a
  splice consequence; retain an uncertain initiation outcome and 184 records
  affected by the existing partial-transcript/biotype limitation (#195).
- Install the additional pinned human and dog reference releases in CI and
  document local provisioning. Public fixtures travel with source releases.

## v10.18.0

- Use configured genome DNA automatically for noncanonical ORF intronic,
  splice and local SV consequences, preserving explicit sequence providers
  and validated transcript exons (#610).
- Select genetic codes from explicit source models or offline NCBI
  species/compartment assignments. Support unambiguous NCBI codes including
  yeast and invertebrate mitochondria; reject unknown assignments and
  context-dependent stop codes explicitly (#611).
- Add `--genome-fasta` and `--extra-orfs` CLI options with input validation
  and a single documented reference setup path.
- Round-trip extra-ORF effects, reference RNA snapshots, source evidence,
  failed bindings and all alternative products in versioned JSON graphs.
  ORF-containing CSVs carry full effect archives beside summary columns,
  preventing reconstruction against the canonical CDS (#593).
- Require ORFdata 0.34 or later for optional ORF functionality.

## v10.17.3

- Read reference ranges from contiguous exon slices and reject gaps in combined
  transcript coverage before scanning bases. This avoids repeated coordinate
  mapping during structural variant annotation without a chromosome FASTA
  (#407), preserving ranges covered jointly by several transcripts, transcript
  precedence, strand handling, and the existing adapter fallback.
- Avoid loading transcript FASTA for ranges whose endpoint offsets already
  establish an intervening intron.

## v10.17.2

- Require Python 3.11 or later and test Python 3.11–3.14 in CI. Continue
  testing pandas 2 and 3 on Python 3.11; Python 3.12–3.14 use pandas 3.

## v10.17.1

- Cancel superseded Tests workflow runs for the same pull request (#604).
  Independent PRs and every main push retain separate test runs.

## v10.17.0

- Preserve complete `SpliceOutcomeSet` objects during top-priority selection,
  including `--one-per-variant`, and list every current candidate in summaries
  and CSV descriptions (#436). Exonic sets retain the ranking of their coding
  effect conditional on normal splicing. Call `effect_if_splicing_unchanged`
  explicitly when that single conditional consequence is wanted.
- Add `splice_signal` to effect tables containing splice sets so the affected
  signal is reported separately from the container's `effect_type`.
- Skip reference-identical VCF ALT alleles with a counted warning, preserving
  original allele indices and excluding these entries from `max_variants`.
- Describe single-base deletions without a repeated coordinate, and explicit
  no-change variants with `=` over the original interval.
- Install CI annotation data from the canonical sources used by the tests,
  matching PyEnsembl 2.27.5's source-specific cache identities
  (openvax/pyensembl#470).
- Check optional ATM test data availability without downloading missing
  annotation data during test collection (#605).

## v10.16.4

- Show genomic forward-strand alleles and the checked interval in reference
  mismatch errors, including minus-strand transcripts and ORF annotations
  (#434, #601). Preserve the existing transcript-oriented error fields and expose
  explicit `genomic_expected_ref` and `genomic_observed_ref` fields.
- Report CLI reference mismatches on one stderr line with a `--skip-errors`
  hint; retained failure rows carry the same corrected diagnostic.

## v10.16.3

- Report CLI input and output path mistakes on one stderr line with exit status
  1. Validate `--variant` positions before annotation, including zero and
  negative coordinates (#431, #599). Keep annotation errors and retained
  `Failure` effects on their existing paths.

## v10.16.2

- Remove unused lint, coverage, and changelog-generator configuration files
  and their stale source-distribution references (#410, #600). The
  contributing guide already states the current Python minimum.

## v10.16.1

- Refresh annotator, fast-path, mutant-transcript, and germline documentation
  to describe the current implementation. Restore the fast-path regression
  test's comparison with the full effect pipeline (#409).

## v10.16.0

- `extra_orfs="all"`, an evidence name (`"ribosome"`, `"ms"`,
  `"proteomics"` or `"immunopeptidomics"`), a list of names for any of them,
  or an ORFdata rule such as
  `RiboSeq() & MS()` in `Variant.effects()` and `VariantCollection.effects()`
  uses ORFdata's ORFs for each variant's own genome. `True` raises, naming
  these choices, rather than guessing which ORFs are meant. ORFdata picks its species and assembly's catalogues, lifting them
  from another assembly when needed, so GRCh37, NCBI36, T2T-CHM13 and mouse
  (GRCm39, GRCm38) work as GRCh38 does. `False` means none. The `orf` extra
  now needs `orfdata>=0.28.0`.
  - Placements are made once per genome and reused: the last four genomes,
    and `"ms"` and `MS()` share them, as do one annotation's genomes however
    wrapped. `varcode.extra_orfs.clear_extra_orfs_cache()` drops them.
    Placements are indexed, so a variant adds about 2 ms on a warm cache,
    not a scan of every placement.
  - ORFs ORFdata could not place on the genome (an older annotation may lack
    their transcript) are left out, never an error.
    `varcode.extra_orfs.prepare_extra_orfs("all").excluded(genome)` lists
    them. An explicit ORFdata collection still reports them, now naming the
    ORF.
  - A bad `extra_orfs` value raises before any variant is annotated.
  - Pickled and copied effects keep their `orf_annotation`.
  - Each annotation carries the catalogue's identity and provenance, not its
    per-record lists, so a mouse annotation's JSON is about 90 KB, not 900 KB.

## v10.15.2 (2026-10-15)

- Preserve source-declared non-AUG initiation in extra ORF variant, haplotype,
  splice and mapped RNA-product translation. Downstream variants in GTG/ACG
  ORFs now retain the reference protein and receive coding consequences instead
  of false Silent effects with empty proteins (#597).
- Keep initiation specific to the source coding model, retain ordinary internal
  codon translation, and preserve conditional-translation evidence and explicit
  start-change/loss behavior.

## v10.15.1 (2026-10-14)

- Preserve transcript-model candidates, hypotheses, realized baseline/mutant
  products, evidence and ranking in versioned effect JSON graphs, including
  shared references back to their owning effects (#574).
- Convert UCSC accession-bearing unplaced/random/alternate contig names while
  preserving accession versions. Batch annotation and both CLIs retain missing
  contigs as explicit failures with one summary warning; collection
  `raise_on_error=True` remains strict, and unrelated errors still raise by
  default (#435).

## v10.15.0 (2026-10-13)

- Accept `extra_orfs=` in `Variant.effects()` and `VariantCollection.effects()`
  for additive catalogue or bound-reference ORF consequences (#592). Preserve
  ordinary effects and expose each added effect's `orf`, `reference_transcript`
  and `orf_annotation`, with native outcomes in `collection.orf_annotations`.
- Reuse the ORF transcript-model engine for germline hypotheses and known-cis
  collection products. Preserve input scope, generator inputs and catalogue
  binding failures; never attach a canonical observed protein to an extra frame.
- Preserve original RNA IDs for grouping and expression lookup, and namespace
  internal ORF identities across sources. Label ORF dataframe/CSV rows and
  prevent generic serialization from silently losing their coding models (#593).

## v10.14.1 (2026-10-13)

- Reorganize the README and user guides, move maintainer audits to `notes/`,
  and repair their links to the CSV/VCF and germline documentation.

## v10.14.0 (2026-10-13)

- Expose native `ORFAnnotation.outcomes`, with `ORFOutcome` effects/hypotheses
  and baseline/mutant `ORFProduct` objects. Read sequences and initiation
  contexts through attributes without serializing the annotation (#589).
- Add `annotate_orf_rna_product` returning an `ORFProductAnnotation`. Preserve
  `annotate_orf_product` dictionary returns for existing RNA JSON exporters.
- Preserve annotation JSON exports and the `.data` export alias. Direct
  `ORFAnnotation` construction now accepts native fields instead of a serialized
  `data` dictionary. Examples explicitly select an ORF ID or iterate over ORFs.

## v10.13.0 (2026-10-12)

- Use ORFdata's reference-context validation for RNA product overlays, accepting
  valid dog aliases while rejecting incompatible taxa, strains and annotations
  (#586). Retain reference identities and sequence fingerprints in exports.
- Accept explicit contexts for custom Genome bindings; validate versioned source
  transcript IDs after lookup and reject ambiguous supplied transcript IDs.
- Require ORFdata 0.2 in the optional ORF/uORF extras.
- Preserve a structured unresolved annotation when binding fails, instead of
  crashing while constructing a transcript effect without a transcript (#587).

## v10.12.0 (2026-10-11)

- Add optional species-scoped orfdata reference evidence and additive `Variant.orf_effects()`
  annotations using validated upstream transcript frames, reference peptide
  retention and explicit phase/splice products (#583). Keep canonical effects.
- Accept bound PyEnsembl ReferenceORFs with separate model and evidence objects,
  including ORFs on noncoding RNAs. Preserve all duplicated native peptide copies.
- Annotate mapped RNA ORF products, including Sid TPST1–CRCP, without promoting
  native MS observations into mutant translation or presentation evidence.
- Use nucleotide-frame provenance to distinguish coding frameshifts from
  stop-loss when protein prefixes coincide (#584).

## [v10.11.10](https://github.com/openvax/varcode/tree/v10.11.10) (2026-10-08)

- Allow osteosarc 0.15.x in the optional `test-data` extra and the snapshot
  fixture's version check (`>=0.14.4,<0.16`), fixing five dataset tests that
  errored during setup with osteosarc 0.15.5 (#581).

## [v10.11.9](https://github.com/openvax/varcode/tree/v10.11.9) (2026-10-06)

- Require gtfparse 3.0.2+ across the supported Python/pandas matrix, coordinated
  with Topiary 5.94.2's gtfparse 3 migration (openvax/topiary#484).

## [v10.11.8](https://github.com/openvax/varcode/tree/v10.11.8) (2026-10-06)

- Require PyEnsembl 2.24.1+ and gtfparse 2.9.1+, with explicit coverage of
  gtfparse 3.0.2+. Support pandas 2.2.2+ and 3.x, retaining Python 3.9/3.10
  and existing Topiary dependency compatibility.
- Explicitly test pandas 2 and 3 on Python 3.11, plus pandas 3 on Python 3.12,
  including the installed source distribution and cross-annotator parity.

## [v10.11.7](https://github.com/openvax/varcode/tree/v10.11.7) (2026-10-06)

- Cache RNA variant support counts under the variant key, keeping it separate
  from sequencing-template keys (#575). Verify count accuracy, reuse of zero
  and missing-contig results, haplotype cache invalidation, and caching on real
  Sid RNA templates without changing the allele or fragment filtering rules.

## [v10.11.6](https://github.com/openvax/varcode/tree/v10.11.6) (2026-10-05)

- Exercise real Sid RNA evidence through `VariantCollection.effects()` for
  NTF3 compound codons and MAP2 complex haplotypes (#464). Pin independent
  NCBI coding/protein references, retain complete available sequencing
  templates, and verify individual predictions, phase uncertainty and joint
  effect provenance. Keep corrected, deletion-only and historical MAP2
  alleles distinct; RNA support does not replace their DNA predictions.

## [v10.11.5](https://github.com/openvax/varcode/tree/v10.11.5) (2026-10-05)

- Test RNA read phasing and molecular phase resolution on real Sid RNA
  templates from the verified `openvax-v2` bundle (#528). Cover short-read
  and ONT cis evidence, trans evidence, insufficient shared coverage and
  fragment thresholds; verify that mates and supplementary records are kept.

## [v10.11.4](https://github.com/openvax/varcode/tree/v10.11.4) (2026-10-02)

- Ship test helpers, bounded fixtures, provenance/checksums and the docs,
  examples and scripts required to run tests from the source distribution
  (#509). Existing fixture payloads are unchanged; large shared RNA assets
  remain external.
- Verify archive contents and fixture integrity, and run the CI test matrix
  and parity checks from an installed, unpacked source archive.

## [v10.11.3](https://github.com/openvax/varcode/tree/v10.11.3) (2026-10-01)

- Guard deployment with a clean main/master checkout synchronized with live
  origin, matching version, unused tag, lint/tests and distribution checks
  (#414). Publish the merged version and push its tag only after upload;
  `--dry-run` validates and builds without publishing or changing Git history.
- Preserve each attempt's release artifacts for publication verification and
  recovery. Keep version bumps in PRs and align the release instructions.

## [v10.11.2](https://github.com/openvax/varcode/tree/v10.11.2) (2026-10-01)

- Pin bare GRCh38 references during pytest to the existing Ensembl 81 fixture
  (#493). Remove the installed-release scan that could download missing data
  while probing `EnsemblRelease.db`. Test reference selection leaves the cache
  untouched and preserves explicit release choices; library behavior is unchanged.

## [v10.11.1](https://github.com/openvax/varcode/tree/v10.11.1) (2026-09-30)

- Compose mixed inherited/somatic cis groups in the experimental transcript
  model (#500). Inherited alleles anchor the patient baseline and are edited
  once; only novel alleles contribute new somatic edits. Repeated normalized
  alleles are deduplicated without losing the supplied group membership.
- Resolve germline phase through any member of a known-cis group, preserving
  uncertainty for unlinked alleles and phase provenance on each hypothesis.

## [v10.11.0](https://github.com/openvax/varcode/tree/v10.11.0) (2026-09-29)

- `Genome(native_genome)` inherits optional native PyEnsembl reference DNA
  instead of hiding it (#488), enabling intronic/intergenic reference lookups.
  Construction and rewrapping remain lazy; explicit `fasta=` takes precedence.
- Native `sequence()` preserves PyEnsembl's errors for uninstalled DNA and
  invalid intervals. Tiered reference lookups retain their cDNA fallback.
  Reads never download DNA. `close()` closes only explicit path readers opened
  by that wrapper, leaving native genomes and borrowed readers usable.
- Preserve the identity of supplied genome objects during inference (#565).
  Equal annotation genomes can carry different DNA; caching them by equality
  could silently select the wrong reference file.

## [v10.10.0](https://github.com/openvax/varcode/tree/v10.10.0) (2026-09-29)

- Add `reference_completion_hypotheses` for mapped Exacto and other RNA
  observations (#499). Explicitly requested hypotheses prepend/append compatible
  reference sequence, retaining the original observation and producer peptide.
  Alternative reference isoforms remain separate; evidence distinguishes
  observed bases, assumed spans and the original read support.
- Completion respects known RNA ends and predicts from the retained annotated
  start using existing genetic-code/selenocysteine rules. Missing starts,
  ambiguous coding sequence and missing stops remain explicit. Completion does
  not establish RNA coverage, initiation, translation or expression.

## [v10.9.0](https://github.com/openvax/varcode/tree/v10.9.0) (2026-09-28)

- Map Exacto's verified sense exonic runs to reference-transcript segments,
  retaining other bases as observed sequence and preserving producer ORFs and
  source rows (#499). Native mismatch and insertion flanks no longer cause
  valid linear imports to be rejected as overlapping paths (#558).
- Partial structural observations can establish local coding/protein changes
  across junctions and indels from an in-frame reference anchor (#466). Missing
  coverage alone remains unresolved. This adds sequence comparisons, without
  completing transcript ends or inferring initiation at new start codons.

## [v10.8.0](https://github.com/openvax/varcode/tree/v10.8.0) (2026-09-28)

- A breakend junction with both ends in one gene is annotated, on that gene's
  transcripts, as the local DEL, DUP or INV its kept sides describe (#551).
  Before, those transcripts got `TranslocationToIntergenic` with a retained
  fragment, although the junction's other end is in the same gene. A transcript
  read across the junction carries exactly that local event, and it is what
  `pair_breakends` types a caller-labeled pair as. So a single record now
  annotates as its labeled pair does, while its effects still report the
  record, with `sv_type="BND"` and `junction_event` in their evidence.
- Example: openvax-v2's ATP5MG--KMT2A junction is exactly intron 1 of Ensembl's
  ATP5MG-KMT2A readthrough transcript AP001267.5-202, which is now `Intronic`.
  AP001267.5-201 loses its 3' end, as the equivalent DEL gives, and the ATP5MG
  isoforms still fuse with KMT2A.
- The local models read their span from a small event object, so the effects
  of a span record are unchanged. `structural_variant.junction_span_details`
  gives the DEL/DUP/INV span of a single junction.

## [v10.7.0](https://github.com/openvax/varcode/tree/v10.7.0) (2026-09-28)

- A structural effect gains `GeneFusion` candidates for 3' partners that start
  just past a junction end, rather than spanning it (#550). When the annotated
  transcript keeps its 5' end and the junction continues into the 10 kb
  (`MAX_UPSTREAM_PARTNER_DISTANCE`) before a protein-coding transcript on the
  strand it reads, the fused cDNA joins that transcript's second exon, because
  its first has no splice acceptor. This is LINX's rule, with LINX's limit for
  fusions other than known pairs. Each model records
  `three_prime_breakend="upstream"` and `three_prime_upstream_distance`.
- These fusions follow the primary classification and never replace it, since
  RNA need not splice that way. openvax-v2's GABBR1--SLC29A1 junction lands 597
  bases before SLC29A1. There, Isovar's long reads run from GABBR1 intronic
  sequence into the intergenic stretch and end in poly(A) before SLC29A1. So
  that breakend stays `TranslocationToIntergenic`, whose priority is its own,
  with one candidate per SLC29A1 isoform. A DEL, DUP or INV gains the same
  candidates behind its local consequence. Its `most_likely_effect` is
  unchanged, but its priority follows its most disruptive candidate, as for any
  structural effect set, so it can rise to `GeneFusion`.

## [v10.6.3](https://github.com/openvax/varcode/tree/v10.6.3) (2026-09-28)

- A directly constructed BND `StructuralVariant` takes `mate_contig`,
  `mate_start` and `mate_orientation` from its breakend ALT when they aren't
  passed, as `parse_symbolic_alt` and `load_vcf` already did (#553). Before,
  `StructuralVariant("5", 116474281, "BND", alt="[chr4:75037126[C")` had no
  junction, so SEMA6A's side of this fusion was reported as
  `TranslocationToIntergenic` with no warning. A passed mate field the ALT
  contradicts now raises `ValueError`; contigs compare by their Ensembl-style
  names, so `pair_breakends` can still pass a converted `mate_contig` with the
  caller's ALT text.

## [v10.6.2](https://github.com/openvax/varcode/tree/v10.6.2) (2026-09-28)

- Test all seven fusion targets in `openvax-v2`, the OpenVax libraries' shared
  Sid test data (part of #528), in `tests/test_osteosarc_shared_fusions.py`.
  Each junction is built from the recipe's breakends; where only `orientation`
  is given, the kept side comes from the strand the fusion follows
  (iskandr/osteosarc#96). The five junctions esvee called match its records.
  ATP5MG--KMT2A and TPST1--CRCP fuse every coding isoform of the 5' gene, and
  ATP5MG--KMT2A's fusion protein is MAQFVRNLVEKTPALVNG, as Isovar translates
  from its junction reads. The other five have no sense-oriented coding
  partner and keep the 5' fragment. Filed #550 (a 3' breakend just upstream of
  the partner gene, as in GABBR1--SLC29A1) and #551 (a junction with both ends
  in one gene is labeled `TranslocationToIntergenic`). No library code
  changes.

## [v10.6.1](https://github.com/openvax/varcode/tree/v10.6.1) (2026-09-28)

- Test against `openvax-v2`, the OpenVax libraries' current shared Sid test
  data (osteosarc 0.14.4), instead of `openvax-v1`. Varcode's three junction
  members and all 187 small-variant targets are identical in both, so no
  expectation changes. The `test-data` extra requires osteosarc
  `>=0.14.4,<0.15`, the first release that resolves `openvax-v2`, and the
  osteosarc test corpus was re-collected with 0.14.4; only its recorded version
  changed.

## [v10.6.0](https://github.com/openvax/varcode/tree/v10.6.0) (2026-09-27)

- `RNAReadPhasingSource.in_cis` decides from which allele combinations are
  really present, not from the smaller mixed arm (#547). 10.5.16's rule could
  call a pair cis from read errors: with a variant that isn't expressed, two of
  200 other-variant fragments showing its allele by error were cis. Each
  combination (both alts, either alone, neither) now counts only with at least
  `min_alt_reads` fragments and more than errors would leak into it, by a
  one-sided binomial test at the new `phasing_error_rate` (0.01) and
  `max_p_value_for_phasing` (0.05). The pair is cis when both alts are
  together and not each alone, trans when each is alone and not together, and
  unknown otherwise, including four-gamete tables. This is the four-gamete
  test, as in Isovar 1.39.7 (openvax/isovar#410); nested-subclone and germline
  pairs stay cis (#527). The rule is also available as
  `varcode.rna_read_phasing.four_gamete_phase`.

## [v10.5.17](https://github.com/openvax/varcode/tree/v10.5.17) (2026-09-27)

- A deletion that contains a whole coding transcript is `ExonLoss` of every
  exon, whether or not the transcript is annotated complete (#541). A complete
  transcript used to come out as `StartLoss` (`p.M1?`), which implies the rest
  of the transcript remains, while an incomplete one was `ExonLoss`. On the
  public osteosarc SV0055 deletion (chr9:22510296-35428808, Ensembl 95), 185
  of the 242 protein-coding transcripts wholly inside it were `StartLoss` and
  57 `ExonLoss`; all are now `ExonLoss`. `ExonLoss` ranks above `StartLoss`, so
  such deletions now lead with it. Partial deletions are unchanged: losing the
  start codon while keeping later exons is still `StartLoss`.

## [v10.5.16](https://github.com/openvax/varcode/tree/v10.5.16) (2026-09-27)

- `RNAReadPhasingSource.in_cis` no longer calls a cis pair trans when one
  variant is germline or arose first in a larger clone (#527). Trans evidence
  was the sum of reads showing either variant's alt allele with the other's
  reference, but a cis pair fills one of those combinations from cells carrying
  only the earlier (or germline) variant. Trans evidence is now the smaller of
  the two, following the infinite-sites argument (Nik-Zainal et al. 2012,
  *Cell* 149:994) that Isovar also uses (openvax/isovar#409). A pair with only
  one of those combinations seen is now unknown (`None`) instead of trans.

## [v10.5.15](https://github.com/openvax/varcode/tree/v10.5.15) (2026-09-27)

- Splice outcomes no longer propose skipping a transcript's first or last exon
  (#543). Skipping joins the donor before an exon to the acceptor after it, so
  a terminal exon can't be skipped. For a donor variant in exon 1, or an
  acceptor variant in the last exon, intron retention now leads the candidates.
  Example: BRCA1's exon 1 donor (17:43125270 C>A) was headlined
  `splice-set:exon-skip`, also as the variant's top effect. CFTR's exon 1
  donor and last-exon acceptor offered `p.M1fs` and `p.V1415_L1480del` skips.
  Internal exons are unchanged.

## [v10.5.14](https://github.com/openvax/varcode/tree/v10.5.14) (2026-09-27)

- Test the six openvax-v1 SV targets Varcode's esvee tests lacked (#528). The
  somatic esvee records for SV0055, SV0175, SV0402, SV0461, SV0499 and Isovar's
  DLG5 deletion (IPISRC044_tumor_T2_ucla, each with its mate) are in
  `tests/data/osteosarc_esvee_shared_svs.vcf`. They load as mated breakends and
  pair into the caller's DEL/DUP/INV events. Every record and event annotates
  without failure. The genes Varcode finds at each breakend agree with LINX's.
  The DLG5 deletion removes DLG5-201's start codon and 5' end, leaving its
  product unresolved, as Isovar concludes. Whole transcripts inside these
  deletions are classified inconsistently (#541).

## [v10.5.13](https://github.com/openvax/varcode/tree/v10.5.13) (2026-09-27)

- Test every small variant the OpenVax libraries share (#528). A new test reads
  the targets from openvax-v1's recipe and annotates all 187 with both
  annotators, which must agree on every transcript. That is the 179 current
  catalogue alleles, confirmed identical to the ready alleles of
  `tests/data/osteosarc_variants.json`, plus the 8 other libraries depend on:
  the historical MAP2 deletion, NTF3's compound, the ACSL6/EPPK1/KTN1
  count-export indels, NR2F2 on GRCh37 and MT_ND5 in rCRS and hg19
  coordinates. The hg19 `chrM` coordinate is refused with
  `ReferenceMismatchError`, since hg19's chrM is not rCRS. Before 10.5.12 the
  CABLES1 insertion failed this test (#538).

## [v10.5.12](https://github.com/openvax/varcode/tree/v10.5.12) (2026-09-27)

- `protein_diff` no longer calls every coding variant `StartLoss` on a
  transcript whose annotated start codon isn't ATG (#537). It reads a
  recognised start codon (e.g. CTG, TTG) at the CDS start as Met in both the
  reference and the mutant protein. Ensembl writes such initiators as Met in
  some proteins and literally in others (91 complete transcripts in Ensembl
  115, among them FGF2, VEGFA and WT1). For example, BAG1-210 (CTG start)
  chr9:33262750 C>G is `p.E178Q`, as `fast` reports, and CTG→CAG at such a
  start is `StartLoss` under either convention. The default annotator (`fast`)
  was not affected.
- `fast` places an in-frame insertion within a run of identical residues at
  its HGVS 3'-most position, as it already did for deletions (#321), and so
  agrees with `protein_diff` (#538). For example, two alanines inserted into
  CABLES1's poly-alanine stretch are `p.8insAA`, not `p.1insAA`; the mutant
  protein is unchanged.

## [v10.5.11](https://github.com/openvax/varcode/tree/v10.5.11) (2026-09-27)

- The `test-data` extra requires osteosarc `>=0.14.0,<0.15`, in step with
  Isovar, Topiary and Vaxrank. The osteosarc test corpus was re-collected with
  0.14.0 from the same snapshot, and every entry is unchanged (179 ready, 3
  unresolved). Its `source.corrections` now lists only the corrections that
  change the variant sources (21 of the snapshot's 35), as osteosarc does since
  0.13.1; the 14 it no longer lists edit BAM, specimen, event and bucket
  metadata, not variants.

## [v10.5.10](https://github.com/openvax/varcode/tree/v10.5.10) (2026-09-26)

- The `test-data` extra requires osteosarc `>=0.13.0,<0.14`, in step with
  Isovar, Topiary and Vaxrank. The osteosarc test corpus was re-collected with
  0.13.0 from the same snapshot; only its recorded osteosarc version changed.

## [v10.5.9](https://github.com/openvax/varcode/tree/v10.5.9) (2026-09-26)

- The `test-data` extra requires osteosarc `>=0.12.0,<0.13`, in step with
  Isovar, Topiary and Vaxrank. The osteosarc test corpus was re-collected with
  0.12.0 from the same snapshot; only its recorded osteosarc version changed.
- The observed-junction check reads its openvax-v1 members with
  `osteosarc.bundle_file`, which exports them into the osteosarc cache once,
  instead of exporting them into a temporary directory on every run.

## [v10.5.8](https://github.com/openvax/varcode/tree/v10.5.8) (2026-09-26)

- Check the three observed-junction fixtures against their ONT reads in
  `openvax-v1`, the OpenVax libraries' shared Sid test data (#528). Varcode
  keeps no read copies; the new test confirms each record's read name, source
  sequence hash and junction window. It runs with the `test-data` extra and
  downloads the bundle (28 MB) once.

## [v10.5.7](https://github.com/openvax/varcode/tree/v10.5.7) (2026-09-26)

- The `test-data` extra requires osteosarc `>=0.11.1,<0.12`, in step with
  Isovar, Topiary and Vaxrank. The osteosarc test corpus was re-collected with
  0.11.1 from the same snapshot; only its recorded osteosarc version changed.

## [v10.5.6](https://github.com/openvax/varcode/tree/v10.5.6) (2026-09-25)

- List Vaxrank 3.24 in the compatible versions: it accepts Isovar 1.38.1 and
  later 1.38 releases, so it can use Isovar's germline trans calls.

## [v10.5.5](https://github.com/openvax/varcode/tree/v10.5.5) (2026-09-25)

- The `test-data` extra requires osteosarc `>=0.9.0,<0.10`, in step with
  Isovar, Topiary and Vaxrank. The osteosarc test corpus was re-collected with
  0.9.0 from the same snapshot; only its recorded osteosarc version changed.

## [v10.5.4](https://github.com/openvax/varcode/tree/v10.5.4) (2026-09-25)

- Document Isovar 1.38's germline phase calls: fragments carrying the somatic
  alt allele now show a matched germline variant in cis or trans, instead of
  only cis from the assembled RNA. Update the compatible versions for Vaxrank
  3.23 and Isovar 1.37.2 and later, and drop the stale shared-osteosarc note.

## [v10.5.3](https://github.com/openvax/varcode/tree/v10.5.3) (2026-09-25)

- Generate the osteosarc test corpus with osteosarc 0.7.0 (#524). Re-collected
  offline from the same pinned snapshot, it has 179 ready and 3 unresolved
  entries instead of 177 and 5: 0.7.0's curation resolves `COL3A1-Splice` and
  `FAM157A-p_W70_Q71ins_14` and adds transcript, source and count corrections.
  All ready alleles annotate without errors under both implementations. The
  `test-data` extra now requires osteosarc `>=0.7.0,<0.8`, together with
  Isovar, Vaxrank and Topiary.

## [v10.5.2](https://github.com/openvax/varcode/tree/v10.5.2) (2026-09-25)

- A release after a dot, as in Ensembl's file names (`"GRCh38.93"`), or
  after `_`, `-` or a space, now chooses that release like `"GRCh38:93"`.
  In 10.5.0 only the colon worked; the other spellings still silently gave
  the most recent release (#512). A release after one of these separators
  is read only when what precedes it is exactly a known assembly name or
  alias, so `"GRCh38.p13"` and `"Felis_catus_9.0"` keep their meaning.

## [v10.5.1](https://github.com/openvax/varcode/tree/v10.5.1) (2026-09-25)

- Document Isovar as an RNA phase source (`IsovarReadPhasing` with
  `MolecularPhaseResolver`, Isovar ≥1.36), what it can and cannot resolve, and
  compatible Varcode/Isovar/Vaxrank versions. Remove the stale note that
  Vaxrank's DNA fallback collapses fusion candidates.

## [v10.5.0](https://github.com/openvax/varcode/tree/v10.5.0) (2026-09-25)

- A reference name can choose an Ensembl release: `"GRCh38:93"`, or
  `--genome GRCh38:93` on the command line, gives Ensembl 93. Previously the
  release was silently dropped and the most recent release used instead
  (#512). The release must provide the assembly, so `"GRCh38:75"` (a GRCh37
  release) is an error. UCSC names work too (`"hg19:75"`). Names without a
  release, and paths in VCF headers, resolve as before. This also serves
  Isovar, Vaxrank and other tools that take Varcode's `--genome`
  (openvax/isovar#122).

## [v10.4.2](https://github.com/openvax/varcode/tree/v10.4.2) (2026-09-25)

- Allow osteosarc `>=0.2.3,<0.3` in the `test-data` extra, the range Isovar and
  Vaxrank also require. The 0.7.0 pin in 10.3.1 made a development environment
  with Varcode's test data and Isovar impossible to install. The snapshot check
  accepts any version in the range, so osteosarc patch releases no longer
  break it.

## [v10.4.1](https://github.com/openvax/varcode/tree/v10.4.1) (2026-09-25)

- Ranking a structural candidate set that lists itself as a candidate, for
  example through attached RNA evidence, no longer recurses without end. The
  self-candidate ranks as the set's own class. Found while running Vaxrank on
  Varcode 10.

## [v10.4.0](https://github.com/openvax/varcode/tree/v10.4.0) (2026-09-25)

- `MolecularPhaseResolver` no longer reports trans from a source's partner
  lists (#517). Variants that are not co-observed are unknown (`None`) unless
  the source implements its own `in_cis` from fragments that show one alt
  allele with the other's reference allele. Previously a germline variant
  outside an RNA source's input, which the source never examined, was
  reported as trans and collapsed germline-aware annotation to the
  reference-relative result. Co-observation still establishes cis, so
  haplotype grouping is unchanged.

## [v10.3.1](https://github.com/openvax/varcode/tree/v10.3.1) (2026-09-25)

- Pin the optional `test-data` extra to osteosarc 0.7.0, the current release.
  The bundled snapshot checks pass unchanged on it; the 0.2.3 pin made them
  fail in any environment with a newer osteosarc.

## [v10.3.0](https://github.com/openvax/varcode/tree/v10.3.0) (2026-09-24)

- Unenumerated phase no longer becomes a precise all-cis consequence (#503).
  When germline phase needs more hypotheses than the cap, the default path and
  the experimental `transcript_model` return a new `HypothesisLimit` effect (a
  kind of `Unresolved`). It records the phase partition and the effect without
  germline context, ranks as that effect would in top-priority selection, and
  round-trips through JSON.
- New public helpers: `partition_germline_by_phase` returns a `PhasePartition`
  whose `hypotheses()` enumerates only what is unknown. Homozygous germline
  variants are always cis, phase follows through germline-to-germline answers,
  and variants phased to each other flip as one block, so partial evidence is
  kept and impossible combinations are not generated. `query_in_cis` gives
  every caller one policy for asking a resolver (NumPy booleans accepted;
  resolver errors logged and treated as unknown). Exceeding the cap raises a
  picklable `HypothesisLimitError`; `enumerate_phase_hypotheses` now raises it
  instead of returning an all-cis placeholder.
- The phase cap is `GermlineContext.max_phase_hypotheses` (default 8), so
  `effects(germline=...)` can raise it. Caps must be positive integers (NumPy
  integers accepted). `transcript_model` uses the context's cap through
  `effects()`, and its combined phase/splice overflow now returns
  `HypothesisLimit` instead of raising.
- `PhaseCandidateSet` now ranks as its most severe candidate instead of below
  every other effect. Noncoding and incompletely annotated transcripts skip
  phase enumeration, and haplotype labels depend only on the cis set.

## [v10.2.1](https://github.com/openvax/varcode/tree/v10.2.1) (2026-09-24)

- Documentation readability pass: the README and docs home now describe what
  Varcode does and how to read its results (per-transcript predictions,
  severity vs. likelihood, `None` as unknown). Getting started gains a
  glossary of the main objects.
- Reorganize troubleshooting, sample identity checks, VCF export, SV results,
  and RNA imports around plain-language summaries, with status/threshold tables
  and collapsible notes for edge cases.
- Remove stale limitations already fixed in #437 and #449, note that
  genotype set operations treat uncalled normals as absent, and move the dated
  quality audit out of the user reference section.
## [v10.2.0](https://github.com/openvax/varcode/tree/v10.2.0) (2026-09-24)

- Add `varcode check-samples` and a Python API for pairwise donor genotype
  concordance and somatic tumor overlap (#510), with explicit sample roles,
  matched-normal evidence, expected identity flags, JSON and TSV reports.
- Report sparse or uninformative evidence as inconclusive; never infer reference
  genotypes from missing records. Tolerate tumor LOH and partial somatic overlap
  with documented, configurable screening heuristics and provenance/QC counts.
- Include reproducible synthetic VCF builders and checks for swaps, mixed
  tumor/normal inputs, missing quality, allele ordering and precise SV matching.

## [v10.1.3](https://github.com/openvax/varcode/tree/v10.1.3) (2026-09-24)

- Preserve sample identities, per-sample FORMAT values, missing samples, and
  original multi-allelic ALT order during VCF export (#502).
- Write INFO/FORMAT declarations, accept original field definitions, and reject
  incomplete/ambiguous ALT reconstructions before writing output.
- Support generator/empty exports, numeric position ordering, missing list
  elements, and per-sample filters; add independent identity round-trip tests.

## [v10.1.2](https://github.com/openvax/varcode/tree/v10.1.2) (2026-09-24)

- Enforce VCF allele limits across simple and structural calls and retain
  structural ALT indexes; propagate parser failures instead of silently
  truncating input (#504).
- Isolate default collection metadata (#505), preserve transcript failure
  diagnostics (#506), and run pytest with the interpreter used to probe
  optional plugins (#490).
- Enable undefined-name lint checks, remove mutable parser defaults and
  deprecated logging calls, and preserve column order during MAF normalization.
- Update developer/release instructions, fixture provenance guidance,
  Osteosarc compatibility, API navigation, and documented export/phase limits.

## [v10.1.1](https://github.com/openvax/varcode/tree/v10.1.1) (2026-09-24)

- Do not infer protein truncation from an internal-Met reference suffix when
  an observed transcript's 5′ completeness is unknown (#467). Preserve the
  start-to-stop ORF, its evidence and mapped local changes, while retaining
  full comparisons for predictions with a mapped annotated initiator.

## [v10.1.0](https://github.com/openvax/varcode/tree/v10.1.0) (2026-09-23)

- Report identical inherited alleles as `GermlineAlleleOverlap`, without
  manufacturing a new somatic sequence change or claiming LOH (#454).
- Add `detect_germline_overlap`; deprecate the allele-only `detect_loh` query,
  which now returns `None` (not assessed). LOH needs independent allelic-state
  evidence. Mixed inherited/somatic transcript-model groups remain unresolved.

## [v10.0.4](https://github.com/openvax/varcode/tree/v10.0.4) (2026-09-23)

- Leave overlapping DUP/INV events unresolved in the experimental transcript
  model when their junctions exceed its finite layout, instead of classifying
  a clipped allele as a UTR-only or unchanged product (#449). Preserve supplied
  assemblies and fully represented local rearrangements.

## [v10.0.3](https://github.com/openvax/varcode/tree/v10.0.3) (2026-09-23)

- Archive structural effects as versioned graphs so self candidates, fusion
  partners, primary/cryptic/splice/external candidates, mutant transcript
  models, and annotation provenance survive JSON round trips (#438).

## [v10.0.2](https://github.com/openvax/varcode/tree/v10.0.2) (2026-09-23)

- Load structural variants from both CLIs, normalize explicit chr contigs,
  report filtered VCF record counts, and add `--include-filtered` (#433).
- Add `--skip-errors` with retained Failure rows and error details, including
  failed initial annotation lookups and failures alongside coding filters.

## [v10.0.1](https://github.com/openvax/varcode/tree/v10.0.1) (2026-09-23)

- Reconstruct inserted junction bases in local DEL/DUP transcripts on both
  strands, including insertions at exon anchors flanking a deleted intron (#491).
  Protein consequences now use the net spliced edit with the retained insert.
- Share insertion-retention rules with fusion models: retain exonic inserts,
  exclude intronic inserts under reference splicing, and preserve uncertainty
  for mixed retention or conflicting/unreadable reciprocal alleles.

## [v10.0.0](https://github.com/openvax/varcode/tree/v10.0.0) (2026-09-23)

**Changed**
- Classify local SV transcript models by their protein consequence (#420):
  start loss, in-frame deletion/insertion, frameshift, and other changes now
  replace event-type labels. Preserve conditional consequences in candidate
  sets with splice assumptions, event provenance, and mutant sequences.
- Return unresolved candidates for unspecified insertion/CNV structure,
  unmaterialized inversions, and unmapped assemblies. Keep fusion consequences
  and legacy class imports; callers should read DNA type from `variant.sv_type`.
- Map retained CDS starts on both strands and preserve selenocysteine/SECIS
  uncertainty and independent coding/protein change flags.

## [v9.5.0](https://github.com/openvax/varcode/tree/v9.5.0) (2026-09-23)

**Added**
- Compare SV call tables across samples and callers with a reusable API and
  command. Preserve every input record, distinguish exact reported alleles
  from nearby candidates, and export breakpoint/insertion disagreements,
  source IDs, unresolved calls, and reproducible run provenance.

## [v9.4.2](https://github.com/openvax/varcode/tree/v9.4.2) (2026-09-23)

**Fixed**
- Retain inserted junction bases when translating exonic breakend fusions
  (#485), with strand-correct sequence from either reciprocal record and
  paired structural events. Mixed exon/intron insertion retention and
  conflicting or unreadable inserted alleles remain explicitly unresolved.
- Record the reference-splicing assumption when an insertion between two
  intronic breakpoints is excluded from the predicted fusion transcript.

## [v9.4.1](https://github.com/openvax/varcode/tree/v9.4.1) (2026-09-22)

**Testing**
- Bundle the verified historical Osteosarc metadata snapshot and run the
  native 0.1.4 adapter checks in CI on Python 3.10+. A fresh checkout with
  `.[test-data]` now runs these tests offline without a manually prepared
  cache or local sibling repository (#483).

## [v9.4.0](https://github.com/openvax/varcode/tree/v9.4.0) (2026-09-22)

**Fixed**
- Delegate known-cis groups to the selected annotator's optional
  `annotate_haplotype` method (#437). Retain unsupported groups as unresolved
  effects instead of silently dropping them or predicting with another backend.
- Route experimental transcript-model joint effects through its existing
  multi-variant engine, including patient germline context from every member's
  window and separately retained observed RNA models. The default retains
  point-edit haplotypes and explicitly declines joint germline composition.

**Testing**
- Update the optional `test-data` extra to Osteosarc 0.1.4, retaining Python 3.10+
  compatibility and the historical fixture's package/snapshot provenance (#478).

## [v9.3.7](https://github.com/openvax/varcode/tree/v9.3.7) (2026-09-21)

**Testing**
- Collect 177 real site variants and five unresolved entries from the pinned
  osteosarc snapshot into a portable fixture. Ordinary offline tests now
  annotate every ready allele with `fast` and `protein_diff`, including the
  mitochondrial variant and corrected MAP2 complex allele (#464).
- Add an explicit offline regeneration command and native test-variant loader,
  preserving original alleles, reference identity, correction notes, and
  source hashes. Optional snapshot checks verify byte-for-byte regeneration.

## [v9.3.6](https://github.com/openvax/varcode/tree/v9.3.6) (2026-09-19)

**Fixed**
- The `fast` and `transcript_model` annotators now classify an insertion
  immediately before the retained CDS start on a reverse-strand transcript
  as 5′ UTR. The insertion no longer produces a false coding- or
  protein-sequence-change flag; all three annotators agree (#474).

## [v9.3.5](https://github.com/openvax/varcode/tree/v9.3.5) (2026-09-19)

**Fixed**
- Genomic-layout translation only recodes an annotated selenocysteine when
  all three codon origins remain contiguous. Insertions or deletions that
  create a new TGA from part of that codon now terminate translation (#473).
- `protein_diff` inspects the mutant start codon at the same mapped CDS
  offset used for translation. An insertion immediately before the retained
  start codon is classified as 5′ UTR, without a false alternate-start or
  coding-sequence-change call (#473).

**Testing**
- Optional offline corpus checks use `osteosarc==0.1.0` and a pinned public
  snapshot, preserving native alleles and provenance and distinguishing the
  corrected MAP2 complex allele from the older deletion (#464).

## [v9.3.4](https://github.com/openvax/varcode/tree/v9.3.4) (2026-09-18)

**Fixed**
- Predicted proteins no longer stop at selenocysteine (#470). Mutant
  transcripts, splice outcomes, fusions and the experimental `transcript_model`
  layouts now read an annotated Sec UGA (`U` in the Ensembl reference protein)
  as Sec when no edit touches it and some selenoprotein 3′ UTR (SECIS) remains.
  Where none remains, as in a fusion downstream of Sec, UGA still terminates.
  Across the 60 complete selenoprotein transcripts in Ensembl 81, `protein_diff`
  had called most coding variants `PrematureStop` (176 of 240 probes), and
  `transcript_model` had called Sec→Trp a stop loss and missense changes after
  Sec silent (112 of 240). Both now agree with the default annotator on all 240.
  Opaque RNA imports without reference coordinates are still translated
  literally. When the 3′ UTR is only partly kept, the SV change flags ignore a
  supplied protein and stay unresolved.
- Joint translation of several edits (germline context, phasing, splice
  outcomes) now finds the CDS start after a 5′ UTR indel instead of reading
  the wrong frame (#471).
- `translate_sequence` accepts `selenocysteine=` offsets of TGA codons to
  read as `U`.

## [v9.3.3](https://github.com/openvax/varcode/tree/v9.3.3) (2026-09-18)

**Fixed**
- SV sequence-change flags no longer call unchanged selenoproteins
  protein-changing (#468). A TGA mapped onto an annotated selenocysteine
  (`U` in the Ensembl reference protein) is read as Sec where the model keeps
  that transcript through its 3′ end, which holds the SECIS element. It is read
  as a stop where no selenoprotein 3′ UTR remains (for example a fusion
  downstream of Sec, or a deletion of the whole 3′ UTR, which truncates the
  protein). When the SECIS may be only partly lost (a 3′ UTR deletion or
  duplication, a fusion in the 3′ UTR, or an unmapped import), the protein flag
  is reported only if both readings agree; otherwise it is `None`. The coding
  flag compares CDS bases and does not depend on Sec decoding. A supplied
  protein that ends exactly at a Sec residue no longer counts as a truncation,
  and partial observations continue past a decoded Sec codon. All 60 complete
  selenoprotein transcripts in Ensembl 81 now read unchanged for a
  reference-identical model.
- Complete-ORF comparisons read any start codon as the initiator methionine
  on both sides. Ensembl writes CTG/TTG initiators as `L`, so the 68 complete
  non-ATG transcripts in Ensembl 81 were previously called protein-changing
  when unchanged.

## [v9.3.2](https://github.com/openvax/varcode/tree/v9.3.2) (2026-09-18)

**Fixed**
- SV sequence-change flags no longer call a partial observation
  (`protein_completeness` of `partial_start`, `partial_end`, `partial_both`, or
  an explicit unknown) protein-changing just because it is shorter than the
  full reference protein (#462). Missing sequence is neither unchanged nor a
  truncation: these flags are `True` only when ORF bounds and reference-transcript
  segments place an observed codon in frame on a differing reference CDS codon,
  including premature stops and stop loss, and otherwise stay `None`.
  Only `start_to_stop`, or no label, permits a whole-protein comparison or
  the complete-ORF fallback; any other label fails closed. Exacto partial
  peptides, which have no reference coordinates, remain unresolved. Complete
  predictions and 9.3.0 candidate aggregation/filtering are unchanged.

## [v9.3.1](https://github.com/openvax/varcode/tree/v9.3.1) (2026-09-18)

**Documentation**
- Explain the shared Varcode / Isovar / Vaxrank responsibility split and evidence
  handoffs, with short README links and a focused integration guide. Distinguish
  available functionality from planned RNA/SV reconciliation (Isovar #305) and
  remaining downstream candidate-selection limits. No annotation behavior changed.

## [v9.3.0](https://github.com/openvax/varcode/tree/v9.3.0) (2026-09-18)

**Fixed**
- Structural effects now report coding/protein changes from available sequence
  and retained reference ORFs, rather than inheriting `False` (#418). Compare
  every candidate; retain a set if any alternative predicts a protein change.
  Coding deletions and the seven audited CPEB2–FAM193A fusion proteins survive
  filtering, while unchanged and synonymous proteins do not.

**Changed**
- SV sequence-change flags can now be `None` for unknown, distinct from `False`
  for unchanged. `Unresolved` and unclassified cryptic-exon candidates also use
  `None`. `drop_silent_and_noncoding()` retains unknowns by default; pass
  `keep_unresolved=False` to require a positive protein-change prediction.
  Candidate ordering, evidence, effect classes, and stored proteins are unchanged.

## [v9.2.8](https://github.com/openvax/varcode/tree/v9.2.8) (2026-09-18)

**Fixed**
- Retain all compatible fusion partner isoforms and junctions as candidates
  instead of selecting only the first (#406). Each carries its predicted
  protein when available; missing transcript sequence stays unresolved.
  Preserve the primary ordering and existing span/splice/RNA candidates, with
  no arbitrary count cap and no merging of distinct isoforms by protein alone.
- Add the audited CPEB2–FAM193A 1,541/1,500-aa alternatives, a 257-isoform case,
  and strand, provenance, assembly, and missing-sequence regressions. These
  are annotated-isoform predictions, not exhaustive splice/phase hypotheses
  or evidence of expression.

## [v9.2.7](https://github.com/openvax/varcode/tree/v9.2.7) (2026-09-17)

**Documentation**
- Split structural annotation, SV reference rules, and observed RNA imports;
  separate germline setup from phasing workflows. Replace the long API page
  with an index and five topic references, without duplicate object headings.
- Group effect definitions by family, simplify headings, and move transform
  contributor notes out of the user guide. Preserve existing section links.
- Correct the phased-VCF resolver example and cover it with executable tests.
  No annotation behavior or public APIs changed (#457, #458).

## [v9.2.6](https://github.com/openvax/varcode/tree/v9.2.6) (2026-09-17)

**Documentation**
- Shorten the effect annotation guide and split splice variants, transcript
  models, and experimental annotators into separate pages. Consolidate plugin
  instructions and provenance, use specific headings, and update navigation
  and example tests. Existing section links still lead to the relevant guides.
  No annotation behavior or public APIs changed.

## [v9.2.5](https://github.com/openvax/varcode/tree/v9.2.5) (2026-09-17)

**Documentation**
- Make the README a short introduction and add a reproducible getting-started
  guide. Group navigation into everyday tasks, advanced workflows, and reference;
  move implementation details behind usage examples (#415, #453).
- Correct germline examples and resolver descriptions (#413), stale splice and
  serialization explanations, and the missing Genome API link (#451).
- Lead the annotation guide with ordinary `effects()` usage. Explain optional
  implementations, supported-input limits, partial transcript models, sequence
  and candidate access, legacy aliases, and current haplotype ownership in an
  advanced section. No annotation behavior or public APIs changed.

## [v9.2.4](https://github.com/openvax/varcode/tree/v9.2.4) (2026-09-17)

**Fixed**
- BND fallbacks retain only the strand/orientation-correct reference cDNA
  prefix or suffix, not the entire transcript (#447). Single breakends retain
  their known local side; unknown local orientation leaves the model unresolved.
  Fragments are explicitly labeled partial, full cDNA/protein remain unknown,
  and supplied assemblies and existing coding-fusion predictions are preserved.

## [v9.2.3](https://github.com/openvax/varcode/tree/v9.2.3) (2026-09-17)

**Fixed**
- DUP/INV events with junction ends outside the selected transcript no longer
  fabricate a local duplicated/inverted transcript (#405). The DNA event class
  remains, but its unresolved mutant transcript is None. Existing fusion
  predictions and explicitly supplied allele assemblies are preserved.

## [v9.2.2](https://github.com/openvax/varcode/tree/v9.2.2) (2026-09-17)

**Fixed**
- Structural variants expose their actual REF/ALT, not the constructor's
  temporary nucleotide placeholders; small-edit flags are always false (#417).
- Mixed/SV tables include type, endpoint, mate and affected-span columns;
  point-only and empty table schemas remain unchanged. Structural CSV import
  raises explicitly instead of reconstructing misleading point variants.

## [v9.2.1](https://github.com/openvax/varcode/tree/v9.2.1) (2026-09-17)

**Fixed**
- Parsed symbolic DEL/DUP/INV/CNV spans exclude the retained VCF padding
  base from exon and mutant-cDNA annotation (#404). POS and junctions are
  unchanged; direct constructors retain their explicit affected-span defaults.
- Symbolic span records with missing/non-increasing END raise instead of
  being interpreted as a one-base event at the padding position.

## [v9.2.0](https://github.com/openvax/varcode/tree/v9.2.0) (2026-09-16)

**Added**
- `RNAReadPhasingSource.register_haplotype` tests an explicitly supplied local
  allele combination against anchored, quality-filtered RNA sequence. Equivalent
  deletion, splice-gap and split-gap alignments can support a known sequence
  without treating arbitrary RNA skips as DNA deletions (#441).
- `load_exacto_fusions(..., primary_structures_path=...)` imports native Exacto
  peptide predictions, including separate ORFs and partial proteins. Codons and
  coordinates are checked against observed RNA; original per-base provenance and
  completeness remain explicit. Prediction is not evidence of translation.

**Fixed**
- RNA read support and pair grouping use `(RG, QNAME)`, preventing unrelated
  libraries with reused names from creating false cis evidence or being
  collapsed into one supporting fragment (#443).

## [v9.1.0](https://github.com/openvax/varcode/tree/v9.1.0) (2026-09-16)

**Added**
- `load_exacto_fusions` imports selected SV-linked transcript structures and
  DNA/RNA integration rows without guessing an ORF or choosing one isoform.
  Original oriented sequence, splice/path rows, model IDs, and variant links
  remain available on existing `MutantTranscript`/effect candidates (#259, #261).
- `RNAEvidence` is a small concrete resolver for imported candidates;
  `make_fusion_outcome` imports a caller-specified observed sequence using
  existing structural effects. Partial and antisense/intergenic observations
  need not be promoted to coding fusions. Translation requires an explicit,
  complete start-to-stop ORF and is labeled prediction, not protein evidence.
- `MutantTranscript.from_sequence` shares external-sequence construction with
  the existing assembled-SV path, removing the duplicate sequence wrapper.

**Fixed**
- RNA observations attached to single-outcome structural predictions such as
  `Intronic` are retained alongside the DNA prediction. Deterministic
  point-variant behavior and default annotation remain unchanged.

## [v9.0.0](https://github.com/openvax/varcode/tree/v9.0.0) (2026-09-15)

**Breaking changes**
- Removed `StructuralVariantAnnotator`, the `varcode.annotators.structural_variant`
  module, and `annotator="structural_variant"`. Use `effects()` or
  `annotator="fast"` for both point variants and SVs; direct callers can use
  `FastEffectAnnotator().annotate_on_transcript(variant, transcript)`.
- Removed `UnsupportedVariantError` and its package/registry exports. Partial
  annotators return `NotImplemented`; public prediction APIs expose an
  `Unresolved` effect without silently selecting another annotator.
- Pickles referring to classes in the removed structural-annotator module or
  to `UnsupportedVariantError` must be read with varcode 8 before migrating.

**Changed**
- The default annotator calls internal structural prediction helpers directly,
  without instantiating another annotator. The experimental transcript model
  shares those helpers for fusion prediction. Classification, sequence assembly,
  candidates, and existing provenance are unchanged.
- `fast` remains the default; `protein_diff` and `transcript_model` remain
  experimental. Joint haplotype construction is unchanged (tracked in #437).

## [v8.0.3](https://github.com/openvax/varcode/tree/v8.0.3) (2026-09-15)

**Fixed**
- Contig validation now uses the actual Genome annotation dataset instead of
  sharing a cache by assembly name. Subsets, custom annotations and releases
  named GRCh38 no longer accept or reject chromosomes based on loading order
  (#402).
- Suppressed gene/transcript lookup errors return an empty `EffectCollection`
  with annotator provenance, rather than a plain list, and log the error.

## [v8.0.2](https://github.com/openvax/varcode/tree/v8.0.2) (2026-09-15)

**Fixed**
- `varcode` and `varcode-genes` no longer fail at startup when `pkg_resources`
  is unavailable. Both commands load their packaged logging configuration with
  the standard library's `importlib.resources`, including from zipped packages.
- Added subprocess regression tests for both commands with `pkg_resources`
  imports blocked, so older setuptools in a test environment cannot mask the
  missing runtime dependency.

## [v8.0.1](https://github.com/openvax/varcode/tree/v8.0.1) (2026-09-15)

**Changed**
- Renamed the experimental `realized` annotator to `transcript_model`, with
  `TranscriptModelEffectAnnotator` and `predict_transcript_model_effect` in
  `varcode.transcript_model`. The old registry name, class, function and module
  imports remain compatibility aliases. New annotation provenance uses
  `transcript_model`, including when selected through the old alias.
- The transcript model remains experimental and opt-in. The `fast` default,
  biological model, candidate ordering and unsupported-input behavior are
  unchanged.

## [v8.0.0](https://github.com/openvax/varcode/tree/v8.0.0) (2026-09-15)

**Changed**
- One built-in default annotator (`fast`) now owns point-edit and structural
  routing. Explicit `annotator="fast"` handles SVs just like `effects()`.
  Single-transcript APIs accept annotator and germline context and honor the
  same scoped selection as collection annotation.
- Partial experimental annotators return `NotImplemented` for unsupported
  inputs, without declaring `supports`. Public APIs expose those results as
  `Unresolved` with a reason and retain the selected annotator's provenance;
  they never silently substitute another annotator. `None` is an invalid
  plugin result. `UnsupportedVariantError` remains a compatibility import.
- Nonempty germline context requires `annotate_with_context`. The default
  retains established germline point-edit prediction; SV/germline composition
  remains experimental in `realized`. `protein_diff` declines SVs before
  reading placeholder nucleotide alleles. Realized-layout limitations return
  explicit unknowns without swallowing other errors.
- `protein_diff` and `realized` remain optional experiments; shared protein
  comparison helpers and point-edit parity tests remain in use. This release
  changes the annotator contract, not the default biological model or ranking.

**Fixed**
- The registry-default test now restores the prior annotator rather than
  leaking `protein_diff` into later tests.

## v7.3.0 (2026-09-15)

**Added**
- Added the opt-in `realized` effect annotator and
  `predict_realized_effect`. It composes unknown germline phase, splice-site
  choices, point variants and local structural variants on one genomic
  layout, realizes the patient baseline and mutant product, classifies their
  protein difference, merges identical comparisons, and returns an ordinary
  top effect with ordered alternatives in `effect.candidates`.
- Added graph-native exon projection and splicing on forward and reverse
  strands. Canonical and exon-skip products resolve without a FASTA; with
  genomic sequence, intron-retention and cryptic-site products are translated
  from the mutated haplotype. Sequence-dependent tier-0 branches are reported
  as `Unresolved`.
- Added BND support to the realized annotator through the independently
  validated fusion assembler, including translated cross-gene products.

**Fixed**
- Splice choices whose required exon was removed by another choice are no
  longer enumerated, including the impossible combination of retaining an
  intron while skipping the exon that terminates it.
- The 64-hypothesis safety limit now applies to the combined phase × splice
  product instead of separately to each phase branch.
- Exonic alleles excluded from a realized mRNA are reported as `Silent` with
  `excluded_from_mrna=True`, rather than being mislabeled as genomic
  `Intronic` variants.
- Structural effects now expose the protein on their realized
  `mutant_transcript` through `effect.mutant_protein_sequence`.

## v7.2.0 (2026-09-15)

**Added**
- Added the internal coordinate-aware genomic-layout foundation for the
  realized effect engine. Layouts preserve base origins through point edits,
  deletions, duplications, inversions, reverse strands, and cross-contig
  breakend joins without expanding large introns into per-base objects.
- Added composable phase/splice hypothesis and realized-product types.
  Splice hypotheses are validated as graph rewrites, rule preferences remain
  ordinal unless a calibrated probability is supplied, and candidate merging
  now keys on both the patient baseline and mutant product.

## v7.1.2 (2026-09-15)

**Fixed**
- Cryptic splice-site scans now score the mutated allele and use one
  interbase boundary convention across donors, acceptors, and both strands.
  A destroyed canonical donor can no longer nominate itself as a cryptic
  replacement.
- FASTA-backed cryptic-splice and intron-retention outcomes now realize the
  originating exonic or intronic allele on the same mutant transcript instead
  of constructing the splice mechanism from reference sequence alone.

## v7.1.1 (2026-09-14)

**Fixed**
- Four regression tests no longer silently skip. Three splice-outcome tests
  now inspect the always-on `SpliceOutcomeSet` wrapper and assert its
  `disrupted_signal_class`; the explicit 50-base deletion test now derives
  its coordinates from the pinned CFTR transcript instead of using a
  position one base before the intended exon.

## v7.1.0 (2026-09-11)

**Changed**
- Structural-variant fusion annotation follows breakend orientation. The
  side of each breakpoint that's kept, with transcript strand, decides
  which transcript is the 5' and which the 3' partner, and a partner has
  to be in another gene and join sense-to-sense. `GeneFusion` is reported
  on either partner
  (`GeneFusion.transcript` can be the 3' partner) and carries
  `five_prime_transcript` / `three_prime_transcript`. A breakend whose
  ALT keeps the wrong sides for a fusion now gives
  `TranslocationToIntergenic`.
- A `DEL` / `DUP` / `INV` with one end in a transcript and a
  sense-to-sense partner at the other end gives a `GeneFusion` (e.g. the
  TMPRSS2-ERG deletion). The deletion, duplication or inversion of that
  transcript's exons follows the fusion in its `candidates`.
- `pair_breakends` builds a typed `DEL` / `DUP` / `INV` from a breakend
  pair that carries that `SVTYPE` (esvee, GRIDSS) when both halves agree
  on the label and their kept sides fit it, so `effects()` covers the
  whole span. Each record still loads as the breakend it is, so
  annotating an unpaired collection doesn't report the event twice.
- `StructuralVariant.junctions` exposes the novel adjacencies a variant
  creates as pairs of `Breakend` ends (position plus the side kept), and
  `breakpoints` lists their positions. Fusion assembly, transcript
  containment and cryptic-exon scanning all read from them.
- The reverse-complement orientation warning is replaced by a warning
  when a breakend with a mate has no breakend ALT to read orientation
  from.

**Fixed**
- VCF single breakends (`.ACGT` / `ACGT.`) no longer crash `load_vcf`;
  they load as `BND`s with no mate.
- SVs from `load_vcf` use the genome and contig-name settings passed to
  it. Previously they fell back to the default GRCh38 and kept `chr`
  names, so `effects()` raised on UCSC-named VCFs.
- `StructuralVariant.mate_contig` is normalized like `contig`, and
  `Variant._convert_ucsc_contig_name_to_ensembl` converts its argument
  rather than the variant's own contig.
- `StructuralVariant` equality compares every field the record carries
  (type, span, ALT, mate, assembled allele and confidence intervals), so
  `load_vcf(distinct=True)` no longer merges different SV records at the
  same position.
- `StructuralVariant.to_dict` covers every SV field, so JSON and pickle
  round-trip SVs (pickling one previously raised `TypeError`).
- A fusion keeps the base at each breakpoint, so a breakpoint inside an
  exon no longer drops one base from the 5' partner (and frameshifts the
  predicted protein).
- A fusion partner must be in a gene that doesn't span both ends of the
  junction, so an event inside one gene isn't reported as a fusion with a
  nested or antisense gene at its far end.
- A `GeneFusion` reported on its 3' partner carries a mutant transcript
  whose `reference_transcript` is the transcript being annotated.
- `reference_range` reads a range with one locus query instead of one
  per position when no single transcript spans it, which is the path
  cryptic-exon scoring takes on a genome with no chromosome FASTA.

**Added**
- A structural variant annotation guide (`docs/structural_variants.md`)
  covering which transcripts are annotated, how strand and kept sides
  decide fusion direction, every breakend combination, deletions,
  duplications and inversions by strand, and where a breakpoint lands.
- Fusion regression tests from the public osteosarc.com osteosarcoma
  dataset, validated against LINX (`tests/test_osteosarc_fusions.py`,
  `tests/data/osteosarc_esvee_somatic.vcf`).

## [v7.0.0](https://github.com/openvax/varcode/tree/v7.0.0) (2026-07-08)

**Changed**
- The default effect annotator is now **`fast`** (the offset-based
  classifier varcode has shipped since 2.0.0) instead of `protein_diff`.
  `Variant.effects()` / `VariantCollection.effects()` with no explicit
  `annotator=` now route through `fast`. This is a behavior change for
  callers that relied on the default: for SNVs / indels / MNVs the two
  annotators are fully reconciled (see `tests/test_protein_diff_parity.py`,
  `tests/test_annotator_parity_adversarial.py`, and
  `tests/test_annotator_divergence_scenarios.py`), so nearly all output is
  unchanged, but any residual divergence now resolves to `fast`'s
  classification. `protein_diff` stays available via
  `annotator="protein_diff"` or `varcode.use_annotator("protein_diff")`, and
  remains the substrate the `MutantTranscript` / splice-outcome / germline
  machinery builds on. Rationale: `fast` is the more battle-tested path —
  during the `protein_diff` bring-up it was effectively the correctness oracle
  `protein_diff` was reconciled against
  ([#318](https://github.com/openvax/varcode/issues/318)–[#321](https://github.com/openvax/varcode/issues/321)),
  and it has the cleaner bug history
  ([#397](https://github.com/openvax/varcode/issues/397)). Major version bump
  because default behavior changes.

**Added**
- Regression pins in `tests/test_annotator_divergence_scenarios.py` for the
  frameshift coincidental-shared-suffix class
  ([#396](https://github.com/openvax/varcode/pull/396) /
  [#397](https://github.com/openvax/varcode/issues/397)): a frameshift whose
  novel C-terminus coincidentally ends with the reference protein's terminal
  residue(s) must retain the full tail under **both** annotators (CFTR
  `p.L127fs` on the + strand, BRCA1 `p.R71fs` on the − strand).

**Fixed**
- `classify_from_protein_diff` no longer truncates a frameshift or stop-loss
  novel C-terminus when its final residue(s) coincidentally match the reference
  C-terminus (superseding the unpublished `v6.0.2` commit;
  [#396](https://github.com/openvax/varcode/pull/396),
  [#397](https://github.com/openvax/varcode/issues/397)).

## [v6.0.1](https://github.com/openvax/varcode/tree/v6.0.1) (2026-06-18)

**Fixed**
- In-frame deletions removing the stop codon of a transcript with an empty 3'
  UTR now classify as a C-terminal `Deletion` across both `fast` and
  `protein_diff` instead of raising on an invalid empty `StopLoss`
  ([#394](https://github.com/openvax/varcode/issues/394)).

## [v6.0.0](https://github.com/openvax/varcode/tree/v6.0.0) (2026-05-26)

**Breaking**
- Made `SpliceOutcomeSet` always-on for splice-disrupting variants, removed the
  `splice_outcomes=` flag, made `SpliceOutcomeSet` a `TranscriptMutationEffect`
  with `modifies_protein_sequence = True`, and added
  `effect_if_splicing_unchanged` ([#391](https://github.com/openvax/varcode/issues/391),
  [#392](https://github.com/openvax/varcode/pull/392)).
- Unified multi-outcome effects around `MultiOutcomeEffect.candidates`
  (`tuple[EffectCandidate, ...]`), `.effects`, `.most_likely_candidate` /
  `.most_likely_effect`, and `.highest_priority_candidate` /
  `.highest_priority_effect`; removed `MultiOutcomeEffect.most_likely`,
  `.outcomes`, `SpliceCandidate`, and `SpliceOutcome`; promoted
  `SpliceMechanismEffect` subclasses (`NormalSplicing`, `ExonSkipping`,
  `IntronRetention`, `CrypticDonor`, `CrypticAcceptor`) to first-class
  `MutationEffect` types; renamed `StructuralVariantEffect(..., candidates=)` to
  `primary_effects=` ([#382](https://github.com/openvax/varcode/issues/382)).

## v5.0.0–v5.0.6 (2026-05-15 – 2026-05-22)

*Combined summary for the `5.0.x` releases (originally collected under a single
`[Unreleased]` block before `v6.0.0`).*

**Added**
- Added `RNAReadPhasingSource` (optional `varcode[rna]` / `pysam` dependency)
  and `MolecularPhaseResolver`, retaining `ReadPhaseResolver` as a compatibility
  name.
- Exported `SpliceSite`, `SpliceDonor`, `SpliceAcceptor`, `IntronicSpliceSite`,
  and `ExonicSpliceSite` at the package root, added the generated Effect Types
  reference page, and refreshed the README Effect Types tables.

**Fixed**
- Refused abutting insertions in `apply_variants_to_transcript` to avoid
  order-dependent joint cDNA, and used the full IUPAC reverse-complement table
  in `mutant_transcript`.

## v2.3.1–v4.24.1 (2026-04-13 – 2026-05-15)

*Combined summary for the 43 releases between `v2.3.0` and `v5.0.0`, which did
not have individual changelog sections written at release time.*

**Added & Changed**
- Renamed the offset-based annotator to `fast`, introduced `protein_diff`,
  `MutantTranscript` / `ReferenceSegment`, `StructuralVariant` (with opt-in VCF
  parsing, cryptic-exon enumeration, and SV breakpoint splice candidates), and
  FASTA-backed exon-skipping / intron-retention / cryptic splice materialization
  ([#252](https://github.com/openvax/varcode/issues/252),
  [#269](https://github.com/openvax/varcode/issues/269),
  [#296](https://github.com/openvax/varcode/issues/296),
  [#305](https://github.com/openvax/varcode/issues/305),
  [#329](https://github.com/openvax/varcode/pull/329),
  [#331](https://github.com/openvax/varcode/pull/331)–[#353](https://github.com/openvax/varcode/pull/353)).
- Dropped the Biopython dependency, migrated dataclass serialization to
  `DataclassSerializable` (removing the pre-#305 `_ExonSkipFrameshiftEffect`
  shim), and deferred PyVCF3 import
  ([#293](https://github.com/openvax/varcode/issues/293),
  [#343](https://github.com/openvax/varcode/issues/343),
  [#346](https://github.com/openvax/varcode/pull/346)).
- Renamed `Outcome` → `EffectCandidate`, `PhaseAmbiguousEffect` →
  `PhaseCandidateSet`, and generalized phasing protocols into
  `ReadPhasingSource` / `MutantTranscriptSource` / `ReadPhaseResolver`
  ([#376](https://github.com/openvax/varcode/pull/376),
  [#378](https://github.com/openvax/varcode/issues/378)).

## v2.3.0 (2026-04-13)

**Added**
- Per-sample genotype / zygosity access ([#267](https://github.com/openvax/varcode/issues/267)).
  `Genotype` frozen dataclass, `Zygosity` enum (`ABSENT`/`HETEROZYGOUS`/`HOMOZYGOUS`/`MISSING`),
  new `VariantCollection` methods `.samples`, `.genotype(variant, sample)`,
  `.zygosity(variant, sample)`, `.for_sample(name)`, `.heterozygous_in(name)`,
  `.homozygous_alt_in(name)`. Multi-allelic aware: each split Variant
  reports zygosity relative to its own alt.
- `varcode.SampleNotFoundError(KeyError)` raised on typoed sample names.

## v2.2.1 (2026-04-13)

**Fixed**
- Ref-vs-genome mismatches now raise a dedicated
  `varcode.ReferenceMismatchError` (subclass of `ValueError`) with an
  actionable message naming the likely causes and pointing at
  `raise_on_error=False` ([#215](https://github.com/openvax/varcode/issues/215),
  [#246](https://github.com/openvax/varcode/issues/246)).

## v2.2.0 (2026-04-12)

**Added**
- `from_csv` now accepts either `chr` or `contig` as the contig column
  name on both `VariantCollection` and `EffectCollection`, so CSVs are
  interchangeable between the two types
  ([#274](https://github.com/openvax/varcode/issues/274)).
- `from_csv` warns on major `varcode_version` drift recorded in the
  CSV header ([#275](https://github.com/openvax/varcode/issues/275)).

**Changed**
- `from_csv` docstrings now point users at `from_json` for byte-for-byte
  round-trip or larger collections
  ([#276](https://github.com/openvax/varcode/issues/276)).

## v2.1.0 (2026-04-12)

**Added**
- `VariantCollection.from_csv` and `EffectCollection.from_csv` for
  round-trip deserialization ([#273](https://github.com/openvax/varcode/pull/273)).
- `to_csv` prepends a `# key=value` metadata header by default
  (`varcode_version`, `reference_name`); `from_csv` reads it so the
  `genome` argument becomes optional. Pass `include_header=False` for
  legacy consumers.

**Fixed**
- `VariantCollection.variants` and `EffectCollection.effects` now
  match the collection's iteration order instead of holding the raw
  pre-sort / pre-dedup input list
  ([#220](https://github.com/openvax/varcode/issues/220)).

## v2.0.0 (2026-04-11)

Major release — several backward-incompatible fixes. See
[#263](https://github.com/openvax/varcode/pull/263) and
[#265](https://github.com/openvax/varcode/pull/265) for full details.

**Breaking**
- `Silent.short_description` returns HGVS `p.{ref}{pos}=` (e.g.
  `p.R6=`) instead of the literal `"silent"`
  ([#217](https://github.com/openvax/varcode/issues/217)).
- `Silent.aa_pos` no longer includes the shared-prefix offset; it now
  points at the actual synonymous codon
  ([#208](https://github.com/openvax/varcode/issues/208)).
- `PrematureStop.short_description` returns `p.{pos}ins{alt}*` when
  `aa_ref` is empty instead of the ambiguous `p.{pos}{alt}*`
  ([#216](https://github.com/openvax/varcode/issues/216)).
- `EffectCollection` is sorted by effect priority (most severe first)
  by default. Pass `sort_key=False` to disable or a custom callable
  to override ([#227](https://github.com/openvax/varcode/issues/227)).
- Intronic splice classification is sequence-aware: variants at
  `+1`/`+2` or `-1`/`-2` with a non-canonical reference base are
  classified as `IntronicSpliceSite` rather than
  `SpliceDonor`/`SpliceAcceptor`
  ([#262](https://github.com/openvax/varcode/issues/262)).

**Fixed**
- SNV in the stop codon with a stop-prefixed 3' UTR is correctly
  classified as `StopLoss` instead of `Insertion`
  ([#250](https://github.com/openvax/varcode/issues/250),
  [#205](https://github.com/openvax/varcode/issues/205)).
- Insertion before the stop codon that produces an identical protein
  is correctly classified as `Silent`
  ([#201](https://github.com/openvax/varcode/issues/201)).
- `changes_exonic_splice_site` now applies the mutation before
  checking the splice pattern ([#262](https://github.com/openvax/varcode/issues/262)).
- VCF loader skips symbolic alleles (`<DEL>`, `<CN0>`, `<INS:ME:ALU>`,
  ...) and breakend notation with a visible warning instead of
  crashing ([#88](https://github.com/openvax/varcode/issues/88)).
  Full SV support is tracked in [#264](https://github.com/openvax/varcode/issues/264).

## v0.6.0–v1.3.2 (2017–2025)

*Historical releases between `v0.5.15` and `v2.0.0` did not have changelog
entries written at release time.*

## [v0.5.15](https://github.com/hammerlab/varcode/tree/v0.5.15) (2017-04-28)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.5.14...v0.5.15)

**Closed issues:**

- Allow contig to be empty to allow parsing of MAF with faulty mutation\(s\) [\#210](https://github.com/hammerlab/varcode/issues/210)

**Merged pull requests:**

- Fixes to load\_maf [\#223](https://github.com/hammerlab/varcode/pull/223) ([tavinathanson](https://github.com/tavinathanson))
- added raise\_on\_error option to load\_maf and load\_maf\_dataframe [\#221](https://github.com/hammerlab/varcode/pull/221) ([iskandr](https://github.com/iskandr))
- Optionally allow duplicated mutations when using load\_vcf or load\_maf. Fixes \#211  [\#212](https://github.com/hammerlab/varcode/pull/212) ([tuomastik](https://github.com/tuomastik))

## [v0.5.14](https://github.com/hammerlab/varcode/tree/v0.5.14) (2017-04-05)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.5.13...v0.5.14)

**Merged pull requests:**

- Adding 'distinct' as a parameter to load\_vcf. [\#222](https://github.com/hammerlab/varcode/pull/222) ([julia326](https://github.com/julia326))

## [v0.5.13](https://github.com/hammerlab/varcode/tree/v0.5.13) (2017-04-01)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.5.12...v0.5.13)

**Closed issues:**

- Effect prediction throws error \(even if raise\_on\_error=False\) [\#213](https://github.com/hammerlab/varcode/issues/213)
- Optionally allow duplicated mutations when using load\_vcf or load\_maf [\#211](https://github.com/hammerlab/varcode/issues/211)

**Merged pull requests:**

- install ensembl 87 on travis [\#219](https://github.com/hammerlab/varcode/pull/219) ([iskandr](https://github.com/iskandr))
- Allow user to affect the sorting of variants when loading a VCF or MAF. [\#218](https://github.com/hammerlab/varcode/pull/218) ([tuomastik](https://github.com/tuomastik))

## [v0.5.12](https://github.com/hammerlab/varcode/tree/v0.5.12) (2017-01-18)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.5.11...v0.5.12)

**Closed issues:**

- Make Varcode correctly infer genome for b37-decoy string [\#207](https://github.com/hammerlab/varcode/issues/207)
- Longer indels in random variants [\#47](https://github.com/hammerlab/varcode/issues/47)
- Predict coding sequence of StartLoss mutations [\#4](https://github.com/hammerlab/varcode/issues/4)

**Merged pull requests:**

- Add optional\_cols list to load\_maf [\#209](https://github.com/hammerlab/varcode/pull/209) ([tavinathanson](https://github.com/tavinathanson))

## [v0.5.11](https://github.com/hammerlab/varcode/tree/v0.5.11) (2016-12-05)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.5.10...v0.5.11)

**Fixed bugs:**

- Varcode noncoding variant in a drop\_silent\_and\_noncoding\(\) list [\#200](https://github.com/hammerlab/varcode/issues/200)

**Merged pull requests:**

- Adding aa\_ref argument to StopLoss for variants which delete codons before stop [\#203](https://github.com/hammerlab/varcode/pull/203) ([iskandr](https://github.com/iskandr))

## [v0.5.10](https://github.com/hammerlab/varcode/tree/v0.5.10) (2016-10-19)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.5.9...v0.5.10)

**Fixed bugs:**

- Variant pickling won't work for not-human and non-EnsemblRelease Genomes [\#147](https://github.com/hammerlab/varcode/issues/147)

**Closed issues:**

- Link on PyPI badge broken [\#191](https://github.com/hammerlab/varcode/issues/191)
- Reference incorrectly inferred when "b36" in reference file path [\#181](https://github.com/hammerlab/varcode/issues/181)
- Premature stop codon error [\#166](https://github.com/hammerlab/varcode/issues/166)

**Merged pull requests:**

- explicit args to \_\_init\_\_ of Intronic splice effects fixes serialization [\#199](https://github.com/hammerlab/varcode/pull/199) ([iskandr](https://github.com/iskandr))
- Update RELEASING.md, fixing tagging instructions [\#198](https://github.com/hammerlab/varcode/pull/198) ([julia326](https://github.com/julia326))

## [v0.5.9](https://github.com/hammerlab/varcode/tree/v0.5.9) (2016-10-11)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.5.8...v0.5.9)

**Fixed bugs:**

- StopLoss pickling is broken [\#188](https://github.com/hammerlab/varcode/issues/188)

**Closed issues:**

- One logger per module [\#196](https://github.com/hammerlab/varcode/issues/196)
- SNV results in deletion [\#193](https://github.com/hammerlab/varcode/issues/193)

**Merged pull requests:**

- One logger per module. [\#197](https://github.com/hammerlab/varcode/pull/197) ([julia326](https://github.com/julia326))
- Fix edge case where PrematureStop in last amino acid got interpreted as a Deletion  [\#194](https://github.com/hammerlab/varcode/pull/194) ([iskandr](https://github.com/iskandr))
- Fix inferred-reference-bug [\#182](https://github.com/hammerlab/varcode/pull/182) ([jburos](https://github.com/jburos))

## [v0.5.8](https://github.com/hammerlab/varcode/tree/v0.5.8) (2016-09-28)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.5.7...v0.5.8)

**Merged pull requests:**

- changed Markdown image links to HTML [\#192](https://github.com/hammerlab/varcode/pull/192) ([iskandr](https://github.com/iskandr))

## [v0.5.7](https://github.com/hammerlab/varcode/tree/v0.5.7) (2016-09-28)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.5.3...v0.5.7)

## [v0.5.3](https://github.com/hammerlab/varcode/tree/v0.5.3) (2016-09-28)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.5.2...v0.5.3)

**Merged pull requests:**

- Use conda to install pypandoc [\#189](https://github.com/hammerlab/varcode/pull/189) ([arahuja](https://github.com/arahuja))
- Ensure README.md is packaged [\#186](https://github.com/hammerlab/varcode/pull/186) ([arahuja](https://github.com/arahuja))
- Upgrade serializable dependency with tests [\#185](https://github.com/hammerlab/varcode/pull/185) ([arahuja](https://github.com/arahuja))
- Add pypi badge [\#184](https://github.com/hammerlab/varcode/pull/184) ([arahuja](https://github.com/arahuja))

## [v0.5.2](https://github.com/hammerlab/varcode/tree/v0.5.2) (2016-09-28)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.5.1...v0.5.2)

**Closed issues:**

- Make sure `Variant` works with any Genome \(not just a human EnsemblRelease\) [\#127](https://github.com/hammerlab/varcode/issues/127)

**Merged pull requests:**

- Move extraneous variables to properties for normalization [\#190](https://github.com/hammerlab/varcode/pull/190) ([tavinathanson](https://github.com/tavinathanson))
- Use is\_protein\_coding property of pyensembl.Transcript and pyensembl.Gene [\#180](https://github.com/hammerlab/varcode/pull/180) ([iskandr](https://github.com/iskandr))

## [v0.5.1](https://github.com/hammerlab/varcode/tree/v0.5.1) (2016-09-16)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.5.0...v0.5.1)

**Merged pull requests:**

- Add MutationEffect to \_\_init\_\_.py [\#178](https://github.com/hammerlab/varcode/pull/178) ([timodonnell](https://github.com/timodonnell))

## [v0.5.0](https://github.com/hammerlab/varcode/tree/v0.5.0) (2016-09-13)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.4.19...v0.5.0)

**Implemented enhancements:**

- Support collection.as\_dataframe\(\) [\#128](https://github.com/hammerlab/varcode/issues/128)

**Closed issues:**

- Substitution mis-annotated as stop-loss [\#176](https://github.com/hammerlab/varcode/issues/176)
- Wrong aa\_mutation\_end\_offset for insertion of stop codon [\#175](https://github.com/hammerlab/varcode/issues/175)
- Wrong aa\_ref for insertion of stop codon [\#174](https://github.com/hammerlab/varcode/issues/174)
- Insertions after the stop codon annotated as plain Insertions [\#172](https://github.com/hammerlab/varcode/issues/172)
- Mutations before the stop codon confused as StopLosses [\#171](https://github.com/hammerlab/varcode/issues/171)
- StopLosses do not translate into 3' UTR [\#170](https://github.com/hammerlab/varcode/issues/170)
- Insertion of stop codon is annotated as simple Insertion and not PrematureStop [\#169](https://github.com/hammerlab/varcode/issues/169)
- Synonimous FrameShift over stop codon not annotated as silent  [\#168](https://github.com/hammerlab/varcode/issues/168)
- Wrong offset for insertion of StopCodon [\#167](https://github.com/hammerlab/varcode/issues/167)
- Document release process [\#154](https://github.com/hammerlab/varcode/issues/154)
- compare variants that use different references [\#83](https://github.com/hammerlab/varcode/issues/83)
- Annotate with predicted pathogenicity [\#46](https://github.com/hammerlab/varcode/issues/46)

**Merged pull requests:**

- Reorganize effect prediction code, fixed annotation bugs/issues [\#173](https://github.com/hammerlab/varcode/pull/173) ([iskandr](https://github.com/iskandr))

## [v0.4.19](https://github.com/hammerlab/varcode/tree/v0.4.19) (2016-09-12)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.4.18...v0.4.19)

**Fixed bugs:**

- original\_start doesn't get pickled [\#141](https://github.com/hammerlab/varcode/issues/141)

**Closed issues:**

- replace `load\_vcf` with `load\_vcf\_fast` ? [\#144](https://github.com/hammerlab/varcode/issues/144)
- Add `annotate\_random\_variants` commandline script [\#49](https://github.com/hammerlab/varcode/issues/49)
- support filtering a variant collection to variants overlapping specified gene names [\#32](https://github.com/hammerlab/varcode/issues/32)
- Use SPANR to identify splicing misregulation [\#2](https://github.com/hammerlab/varcode/issues/2)

## [v0.4.18](https://github.com/hammerlab/varcode/tree/v0.4.18) (2016-08-08)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.4.17...v0.4.18)

**Closed issues:**

- vcf unit tests broken in python 3 \(?\) [\#164](https://github.com/hammerlab/varcode/issues/164)
- maximum recursion depth exceeded when loading a vcf from a URL [\#163](https://github.com/hammerlab/varcode/issues/163)

**Merged pull requests:**

- In load\_vcf, when passed a URL download it first to a local file then… [\#165](https://github.com/hammerlab/varcode/pull/165) ([timodonnell](https://github.com/timodonnell))
- Removed Collection from varcode, moved to separate 'sercol' repo instead [\#162](https://github.com/hammerlab/varcode/pull/162) ([iskandr](https://github.com/iskandr))

## [v0.4.17](https://github.com/hammerlab/varcode/tree/v0.4.17) (2016-08-05)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.4.16...v0.4.17)

**Merged pull requests:**

- Commandline interface, simplified serialization, merging VariantCollections [\#161](https://github.com/hammerlab/varcode/pull/161) ([iskandr](https://github.com/iskandr))

## [v0.4.16](https://github.com/hammerlab/varcode/tree/v0.4.16) (2016-07-30)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.4.15...v0.4.16)

## [v0.4.15](https://github.com/hammerlab/varcode/tree/v0.4.15) (2016-07-15)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.4.14...v0.4.15)

**Fixed bugs:**

- Fix clone\_with\_new\_elements for VariantCollection [\#159](https://github.com/hammerlab/varcode/pull/159) ([tavinathanson](https://github.com/tavinathanson))

**Closed issues:**

- load\_vcf\_fast fails when sample names contain spaces [\#158](https://github.com/hammerlab/varcode/issues/158)

**Merged pull requests:**

- Fix load\_vcf\_fast for sample names containing a space character [\#160](https://github.com/hammerlab/varcode/pull/160) ([timodonnell](https://github.com/timodonnell))

## [v0.4.14](https://github.com/hammerlab/varcode/tree/v0.4.14) (2016-06-07)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.4.12...v0.4.14)

**Merged pull requests:**

- Don't memoize so much [\#157](https://github.com/hammerlab/varcode/pull/157) ([iskandr](https://github.com/iskandr))

## [v0.4.12](https://github.com/hammerlab/varcode/tree/v0.4.12) (2016-05-28)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.4.13...v0.4.12)

## [v0.4.13](https://github.com/hammerlab/varcode/tree/v0.4.13) (2016-05-28)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.4.11...v0.4.13)

**Merged pull requests:**

- Fix versioneer prefix format [\#155](https://github.com/hammerlab/varcode/pull/155) ([armish](https://github.com/armish))

## [v0.4.11](https://github.com/hammerlab/varcode/tree/v0.4.11) (2016-05-27)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.4.10...v0.4.11)

## [v0.4.10](https://github.com/hammerlab/varcode/tree/v0.4.10) (2016-05-27)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.4.9...v0.4.10)

## [v0.4.9](https://github.com/hammerlab/varcode/tree/v0.4.9) (2016-05-27)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.4.8...v0.4.9)

**Closed issues:**

- Add serialization for EffectCollection and VariantCollection [\#71](https://github.com/hammerlab/varcode/issues/71)

**Merged pull requests:**

- Reorganized coding effects to use KnownAminoAcidChange base class [\#153](https://github.com/hammerlab/varcode/pull/153) ([iskandr](https://github.com/iskandr))

## [v0.4.8](https://github.com/hammerlab/varcode/tree/v0.4.8) (2016-05-27)
[Full Changelog](https://github.com/hammerlab/varcode/compare/v0.4.2...v0.4.8)

**Fixed bugs:**

- Potentially wrong translated sequence from frameshift on mm10 [\#151](https://github.com/hammerlab/varcode/issues/151)

**Closed issues:**

- ExonicSpliceSite mutations are classified as Noncoding [\#136](https://github.com/hammerlab/varcode/issues/136)
- Filter field is not saved after loading a VCF [\#89](https://github.com/hammerlab/varcode/issues/89)
- investigate porting read evidence module to use impala [\#69](https://github.com/hammerlab/varcode/issues/69)
- Attach genotypes and other sample information to Variants [\#30](https://github.com/hammerlab/varcode/issues/30)
- support determining the evidence for a variant in a bam [\#26](https://github.com/hammerlab/varcode/issues/26)

**Merged pull requests:**

- Added unit tests for Klf6 frameshift, fix bug in frameshift translation [\#152](https://github.com/hammerlab/varcode/pull/152) ([iskandr](https://github.com/iskandr))
- Add as\_dataframe to EffectCollection [\#150](https://github.com/hammerlab/varcode/pull/150) ([arahuja](https://github.com/arahuja))
- Use versioneer to manage version number [\#149](https://github.com/hammerlab/varcode/pull/149) ([arahuja](https://github.com/arahuja))
- Fix pyvcf error from passing \_parse\_samples a tuple instead of a list [\#148](https://github.com/hammerlab/varcode/pull/148) ([timodonnell](https://github.com/timodonnell))
- Fix variant pickling [\#146](https://github.com/hammerlab/varcode/pull/146) ([tavinathanson](https://github.com/tavinathanson))
- Parse and expose sample info, including for multisample VCFs [\#145](https://github.com/hammerlab/varcode/pull/145) ([timodonnell](https://github.com/timodonnell))
- Preserve contig name [\#140](https://github.com/hammerlab/varcode/pull/140) ([iskandr](https://github.com/iskandr))
- Quotes around nucleotides in Variant representation [\#139](https://github.com/hammerlab/varcode/pull/139) ([iskandr](https://github.com/iskandr))
- added is\_deletion, is\_insertion, and is\_indel properties to variants [\#138](https://github.com/hammerlab/varcode/pull/138) ([iskandr](https://github.com/iskandr))

## [v0.4.2](https://github.com/hammerlab/varcode/tree/v0.4.2) (2016-02-25)
**Implemented enhancements:**

- VariantCollection.high\_priority\_effect != Variant.top\_effect [\#58](https://github.com/hammerlab/varcode/issues/58)
- Improves the documentation for varcode [\#110](https://github.com/hammerlab/varcode/pull/110) ([armish](https://github.com/armish))
- Convert effect-type section into a sorted table [\#104](https://github.com/hammerlab/varcode/pull/104) ([armish](https://github.com/armish))
- Start highlighting Python syntax in README [\#103](https://github.com/hammerlab/varcode/pull/103) ([armish](https://github.com/armish))

**Fixed bugs:**

- Varcode requires pandas \>= 0.13.1, however it uses 0.15 functionality \#12 [\#92](https://github.com/hammerlab/varcode/issues/92)
- Varcode version 0.3.10 cannot be imported when installed through pip [\#90](https://github.com/hammerlab/varcode/issues/90)
- pip installing Varcode doesn't seem to work lately [\#84](https://github.com/hammerlab/varcode/issues/84)
- AttributeError: 'FrameShiftTruncation' object has no attribute 'aa\_alt' [\#70](https://github.com/hammerlab/varcode/issues/70)
- Use find\_packages correctly [\#85](https://github.com/hammerlab/varcode/pull/85) ([tavinathanson](https://github.com/tavinathanson))

**Closed issues:**

- memoize a bit less [\#131](https://github.com/hammerlab/varcode/issues/131)
- Intragenic variants do not have a short\_description field [\#129](https://github.com/hammerlab/varcode/issues/129)
- move read\_evidence module and Locus class to varlens [\#124](https://github.com/hammerlab/varcode/issues/124)
- Support Structural Variants [\#122](https://github.com/hammerlab/varcode/issues/122)
- PrematureStop called as Silent [\#116](https://github.com/hammerlab/varcode/issues/116)
- PrematureStop called as a Deletion [\#111](https://github.com/hammerlab/varcode/issues/111)
- UnboundLocalError in in\_frame\_coding\_effect.py [\#107](https://github.com/hammerlab/varcode/issues/107)
- Double mutations in a MAF file cause error [\#105](https://github.com/hammerlab/varcode/issues/105)
- varcode.load\_vcf\_fast used 0.16.1 Pandas options [\#101](https://github.com/hammerlab/varcode/issues/101)
- Configuring datacache default cache directory [\#98](https://github.com/hammerlab/varcode/issues/98)
- Improve the README to include some examples of working with Varcode in IPython [\#95](https://github.com/hammerlab/varcode/issues/95)
- support loading VCFs over HTTP [\#91](https://github.com/hammerlab/varcode/issues/91)
- Travis should include setup.py testing [\#86](https://github.com/hammerlab/varcode/issues/86)
- Make Variants pickle-able [\#77](https://github.com/hammerlab/varcode/issues/77)
- modifies\_coding\_sequence is always false [\#64](https://github.com/hammerlab/varcode/issues/64)
- AssertionError: aa\_ref and aa\_alt can't both be empty string [\#63](https://github.com/hammerlab/varcode/issues/63)
- Too many open files on error on getting top effect [\#62](https://github.com/hammerlab/varcode/issues/62)
- KeyError: 'reference' in load\_vcf [\#60](https://github.com/hammerlab/varcode/issues/60)
- Issue with n\_skip? [\#56](https://github.com/hammerlab/varcode/issues/56)
- Optional random seed argument for generating random variants [\#48](https://github.com/hammerlab/varcode/issues/48)
- An argument for using == and not \>= for requirements? [\#43](https://github.com/hammerlab/varcode/issues/43)
- deploy a test coverage tool [\#38](https://github.com/hammerlab/varcode/issues/38)
- Replace raise\_on\_error parameter to property of VariantCollection [\#36](https://github.com/hammerlab/varcode/issues/36)
- assertion error in infer\_coding\_effect [\#33](https://github.com/hammerlab/varcode/issues/33)
- add a memoized "highest\_priority\_effect" property to Variant [\#31](https://github.com/hammerlab/varcode/issues/31)
- support deep reloading varcode module [\#25](https://github.com/hammerlab/varcode/issues/25)
- handle multiallelic variants [\#22](https://github.com/hammerlab/varcode/issues/22)
- vcf.load\_vcf should provide an option to load all variants, regardless of whether filter is PASS [\#21](https://github.com/hammerlab/varcode/issues/21)
- empty variant collection when loading strelka vcf [\#16](https://github.com/hammerlab/varcode/issues/16)
- Incorrect handling of variants which run past the beginning/end of an exon's boundary [\#14](https://github.com/hammerlab/varcode/issues/14)
- Reference amino acid sequence sometimes empty for coding variants [\#12](https://github.com/hammerlab/varcode/issues/12)
- handle single-sample VCFs with INFO fields containing list values of size \> 1 [\#9](https://github.com/hammerlab/varcode/issues/9)
- Do FrameShift \(or StopGain\) mutations affect splicing? [\#6](https://github.com/hammerlab/varcode/issues/6)
- What to do with mutations that span the 5' UTR / CDS boundary? [\#5](https://github.com/hammerlab/varcode/issues/5)
- Annotate essential splice site mutations [\#1](https://github.com/hammerlab/varcode/issues/1)

**Merged pull requests:**

- Modest change to filtering of coding mutations include ExonicSpliceSite  [\#137](https://github.com/hammerlab/varcode/pull/137) ([iskandr](https://github.com/iskandr))
- Version bump [\#135](https://github.com/hammerlab/varcode/pull/135) ([tavinathanson](https://github.com/tavinathanson))
- Fix conda install on Travis [\#134](https://github.com/hammerlab/varcode/pull/134) ([iskandr](https://github.com/iskandr))
- Don't memoize EffectCollection.top\_priority\_effect\(\) [\#132](https://github.com/hammerlab/varcode/pull/132) ([timodonnell](https://github.com/timodonnell))
- All effects should have a default `short\_description` field [\#130](https://github.com/hammerlab/varcode/pull/130) ([armish](https://github.com/armish))
- Remove read\_evidence and locus modules [\#125](https://github.com/hammerlab/varcode/pull/125) ([timodonnell](https://github.com/timodonnell))
- Include a link to the iPython notebook in README.md [\#121](https://github.com/hammerlab/varcode/pull/121) ([armish](https://github.com/armish))
- Add varcode to Travis [\#120](https://github.com/hammerlab/varcode/pull/120) ([tavinathanson](https://github.com/tavinathanson))
- Minor problem in Variant.\_\_init\_\_ [\#119](https://github.com/hammerlab/varcode/pull/119) ([iskandr](https://github.com/iskandr))
- Update Varcode to work with new multi-species PyEnsembl  [\#118](https://github.com/hammerlab/varcode/pull/118) ([iskandr](https://github.com/iskandr))
- Fix \#116 and call PrematureStop when stop codon is added in the middle of an insertion [\#117](https://github.com/hammerlab/varcode/pull/117) ([leekaiinthesky](https://github.com/leekaiinthesky))
- Warn when variants in MAF file have wrong end position [\#115](https://github.com/hammerlab/varcode/pull/115) ([iskandr](https://github.com/iskandr))
- Bump pyensembl/varcode version [\#114](https://github.com/hammerlab/varcode/pull/114) ([tavinathanson](https://github.com/tavinathanson))
- fix logic for determining whether the protein length decreases [\#112](https://github.com/hammerlab/varcode/pull/112) ([leekaiinthesky](https://github.com/leekaiinthesky))
- decreasing 3' splice site to distance 3 from boundary [\#109](https://github.com/hammerlab/varcode/pull/109) ([iskandr](https://github.com/iskandr))
- fixed typo in effect inference, added breaking variant to unit tests [\#108](https://github.com/hammerlab/varcode/pull/108) ([iskandr](https://github.com/iskandr))
- Allow Varcode to work with mouse data via Genome [\#106](https://github.com/hammerlab/varcode/pull/106) ([tavinathanson](https://github.com/tavinathanson))
- Manually set compression in read\_vcf\_into\_dataframe [\#102](https://github.com/hammerlab/varcode/pull/102) ([timodonnell](https://github.com/timodonnell))
- Added examples to README [\#100](https://github.com/hammerlab/varcode/pull/100) ([iskandr](https://github.com/iskandr))
- depend on pandas \>= 0.15 [\#99](https://github.com/hammerlab/varcode/pull/99) ([iskandr](https://github.com/iskandr))
-  Faster VCFs loading, support HTTP, and refactored variant metadata [\#94](https://github.com/hammerlab/varcode/pull/94) ([timodonnell](https://github.com/timodonnell))
- Support for regular varcode variant instances in read evidence module [\#87](https://github.com/hammerlab/varcode/pull/87) ([timodonnell](https://github.com/timodonnell))
- Read and write json files [\#82](https://github.com/hammerlab/varcode/pull/82) ([iskandr](https://github.com/iskandr))
- JSON serialization for VariantCollection. [\#81](https://github.com/hammerlab/varcode/pull/81) ([timodonnell](https://github.com/timodonnell))
- Add short\_description field to intergenic variants [\#80](https://github.com/hammerlab/varcode/pull/80) ([timodonnell](https://github.com/timodonnell))
- Speed up PileupCollection.group\_by\_allele [\#79](https://github.com/hammerlab/varcode/pull/79) ([timodonnell](https://github.com/timodonnell))
- Variant serialization [\#78](https://github.com/hammerlab/varcode/pull/78) ([timodonnell](https://github.com/timodonnell))
- added option for genome name in load\_vcf [\#76](https://github.com/hammerlab/varcode/pull/76) ([iskandr](https://github.com/iskandr))
- Fix variant.effects\(\) to always return an EffectCollection [\#75](https://github.com/hammerlab/varcode/pull/75) ([timodonnell](https://github.com/timodonnell))
- Bump pysam dependency [\#74](https://github.com/hammerlab/varcode/pull/74) ([timodonnell](https://github.com/timodonnell))
- Cufflinks RNA filtering [\#73](https://github.com/hammerlab/varcode/pull/73) ([iskandr](https://github.com/iskandr))
- Read evidence tweaks [\#72](https://github.com/hammerlab/varcode/pull/72) ([timodonnell](https://github.com/timodonnell))
- Filter effect collection by expression [\#67](https://github.com/hammerlab/varcode/pull/67) ([iskandr](https://github.com/iskandr))
- Created EpitopeCollection, refactored effects, fix assertion failure while annotating silent stop codon [\#66](https://github.com/hammerlab/varcode/pull/66) ([iskandr](https://github.com/iskandr))
- Created EpitopeCollection, refactored effects [\#65](https://github.com/hammerlab/varcode/pull/65) ([iskandr](https://github.com/iskandr))
- include substitution in high priority effects [\#61](https://github.com/hammerlab/varcode/pull/61) ([arahuja](https://github.com/arahuja))
- don't annotate StopLoss variants that are immediately followed by another stop codon [\#57](https://github.com/hammerlab/varcode/pull/57) ([iskandr](https://github.com/iskandr))
- Refactor coding effect [\#55](https://github.com/hammerlab/varcode/pull/55) ([iskandr](https://github.com/iskandr))
- Add read\_evidence module [\#53](https://github.com/hammerlab/varcode/pull/53) ([timodonnell](https://github.com/timodonnell))
- Use transcript protein sequence [\#45](https://github.com/hammerlab/varcode/pull/45) ([iskandr](https://github.com/iskandr))
- Add contributing md [\#41](https://github.com/hammerlab/varcode/pull/41) ([iskandr](https://github.com/iskandr))
- Small coding effect refactoring and fixes [\#39](https://github.com/hammerlab/varcode/pull/39) ([iskandr](https://github.com/iskandr))
- Test problematic variants [\#37](https://github.com/hammerlab/varcode/pull/37) ([iskandr](https://github.com/iskandr))
- Typechecks and test fixes [\#35](https://github.com/hammerlab/varcode/pull/35) ([timodonnell](https://github.com/timodonnell))
- Fix maf parsing [\#34](https://github.com/hammerlab/varcode/pull/34) ([iskandr](https://github.com/iskandr))
- parse multiple alleles into distinct Variant records [\#29](https://github.com/hammerlab/varcode/pull/29) ([iskandr](https://github.com/iskandr))
- PEP8 & pyflakes fixes [\#28](https://github.com/hammerlab/varcode/pull/28) ([iskandr](https://github.com/iskandr))
- Remove pyfaidx [\#27](https://github.com/hammerlab/varcode/pull/27) ([iskandr](https://github.com/iskandr))
- Variant collection tweaks [\#24](https://github.com/hammerlab/varcode/pull/24) ([timodonnell](https://github.com/timodonnell))
- Improved vcf parsing [\#23](https://github.com/hammerlab/varcode/pull/23) ([timodonnell](https://github.com/timodonnell))
- Associate EnsemblRelease with each Variant object [\#20](https://github.com/hammerlab/varcode/pull/20) ([iskandr](https://github.com/iskandr))
- Variant collection filtering [\#19](https://github.com/hammerlab/varcode/pull/19) ([iskandr](https://github.com/iskandr))
- added IntronicSpliceSite, SpliceDonor, SpliceAcceptor effects [\#17](https://github.com/hammerlab/varcode/pull/17) ([iskandr](https://github.com/iskandr))
- collect effect annotation errors in dictionary, only look up overlapping... [\#13](https://github.com/hammerlab/varcode/pull/13) ([iskandr](https://github.com/iskandr))
- don't flatten INFO dictionary of VCF, lists are part of the field format [\#11](https://github.com/hammerlab/varcode/pull/11) ([iskandr](https://github.com/iskandr))
- Small fixes [\#10](https://github.com/hammerlab/varcode/pull/10) ([timodonnell](https://github.com/timodonnell))
- Add support for Python 3 [\#8](https://github.com/hammerlab/varcode/pull/8) ([timodonnell](https://github.com/timodonnell))
- Refactor core logic [\#7](https://github.com/hammerlab/varcode/pull/7) ([iskandr](https://github.com/iskandr))
- Classes for protein/transcript variant effects [\#3](https://github.com/hammerlab/varcode/pull/3) ([iskandr](https://github.com/iskandr))



\* *This Change Log was automatically generated by [github_changelog_generator](https://github.com/skywinder/Github-Changelog-Generator)*
