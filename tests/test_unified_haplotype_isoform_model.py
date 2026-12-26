"""Tests for the unified molecule-level haplotype/isoform model and trimmed root API."""

from types import SimpleNamespace

import pytest
from pyensembl import Genome as PyEnsemblGenome, cached_release

import varcode
from varcode import (
    CrypticSplicePolicy,
    DNAEffectAnnotator,
    GermlineContext,
    MutantTranscript,
    ReferenceSegment,
    StructuralVariant,
    Variant,
    VariantCollection,
    effect_from_json,
    effect_to_json,
    load_vcf,
    make_fusion_outcome,
    transcript_consequence,
)
from varcode.effects import (
    FrameShift,
    GeneFusion,
    NoncodingTranscript,
    PrematureStop,
    Substitution,
)
from varcode.genome import Genome as VarcodeGenome
from varcode.transcript_model import predict_transcript_model_effect


# =====================================================================
# Helpers: lightweight offline synthetic multi-gene genome with FASTA
# =====================================================================


def _make_synthetic_genome(tmp_path):
    """Build a 3-gene multi-exon genome on chr1 (+), chr2 (+), chr3 (+) and chr4 (-).

    All transcripts have exact known 1-based genomic coordinates and in-memory
    chromosome FASTA sequences so splicing, cis phasing, ML cryptic splice
    extensions, and 2- and 3-gene fusions are deterministic and fast.
    """
    # Construct 1200 bp chromosomes with clean coding codons and canonical GT..AG introns.
    # Gene A on chr1 (+):
    #   Exon 1: 101..130 (30 bp) -> ATG + 9 codons (10 aa)
    #   Intron 1: 131..200 (70 bp): starts with GT, ends with AG;
    #     contains an intronic cryptic donor site at 142 (last exonic base = 142 -> GT at 143..144)
    #     extending exon 1 by 12 bp (4 in-frame codons!).
    #   Exon 2: 201..260 (60 bp) -> 20 codons (positions 10..29)
    #   Intron 2: 261..330 (70 bp): GT..AG
    #   Exon 3: 331..390 (60 bp) -> 19 codons + TAA stop at 388..390
    chr1 = ["C"] * 1200
    ex1_a = "ATG" + "GCT" * 9  # M + A*9 (30 bp)
    int1_a = "GT" + "CCG" * 3 + "C" + "GT" + "A" * 55 + "AG"  # len=2+9+1+2+55+2=71? let's make exact 70
    int1_a = "GT" + "CCG" * 3 + "C" + "GT" + "A" * 54 + "AG"  # 2+9+1+2+54+2 = 70
    # Note: 131..142 = int1_a[0:12] = "GTCCGCCGCCGC" (12 bp = 4 codons: V, R, R, R)
    # Followed by 143..144 = "GT" (cryptic donor dinucleotide!)
    ex2_a = "GAA" * 20  # E*20 (60 bp)
    int2_a = "GT" + "A" * 66 + "AG"  # 70 bp
    ex3_a = "CTG" * 19 + "TAA"  # L*19 + * (60 bp)
    chr1[100:130] = list(ex1_a)
    chr1[130:200] = list(int1_a)
    chr1[200:260] = list(ex2_a)
    chr1[260:330] = list(int2_a)
    chr1[330:390] = list(ex3_a)
    seq1 = "".join(chr1)

    # Gene B on chr2 (+):
    #   Exon 1: 101..130 (30 bp): ATG + TTT*9 (M + F*9)
    #   Intron 1: 131..200 (70 bp): GT..AG
    #   Exon 2: 201..260 (60 bp): GGT*20 (G*20)
    #   Intron 2: 261..330 (70 bp): GT..AG
    #   Exon 3: 331..390 (60 bp): AAA*19 + TAA (K*19 + *)
    chr2 = ["C"] * 1200
    chr2[100:130] = list("ATG" + "TTT" * 9)
    chr2[130:200] = list("GT" + "A" * 66 + "AG")
    chr2[200:260] = list("GGT" * 20)
    chr2[260:330] = list("GT" + "A" * 66 + "AG")
    chr2[330:390] = list("AAA" * 19 + "TAA")
    seq2 = "".join(chr2)

    # Gene C on chr3 (+):
    #   Exon 1: 101..130 (30 bp): ATG + TAT*9 (M + Y*9)
    #   Intron 1: 131..200 (70 bp): GT..AG
    #   Exon 2: 201..260 (60 bp): GAT*19 + TAA (D*19 + *)
    chr3 = ["C"] * 1200
    chr3[100:130] = list("ATG" + "TAT" * 9)
    chr3[130:200] = list("GT" + "A" * 66 + "AG")
    chr3[200:260] = list("GAT" * 19 + "TAA")
    seq3 = "".join(chr3)

    # Gene D on chr4 (-): minus-strand 2-exon transcript for SpliceAI strand check.
    #   Transcript 5'->3' on '-' strand:
    #   Exon 1 (higher coords): 301..330 (30 bp, revcomp -> ATG + GCT*9)
    #   Intron 1: 231..300 (70 bp, revcomp -> GT + CCG*3 + C + GT + A*54 + AG)
    #   Exon 2 (lower coords): 171..230 (60 bp, revcomp -> GAA*19 + TAA)
    from varcode.nucleotides import reverse_complement

    chr4 = ["C"] * 1200
    chr4[300:330] = list(reverse_complement("ATG" + "GCT" * 9))
    chr4[230:300] = list(reverse_complement(int1_a))
    chr4[170:230] = list(reverse_complement("GAA" * 19 + "TAA"))
    seq4 = "".join(chr4)

    gtf_lines = []

    def _add_gene(contig, gene_id, gene_name, tx_id, biotype, strand, exons, cds_bounds):
        g_start = min(s for s, _ in exons)
        g_end = max(e for _, e in exons)
        attrs_gene = (
            f'gene_id "{gene_id}"; gene_name "{gene_name}"; '
            f'gene_biotype "{biotype}";'
        )
        gtf_lines.append(
            f"{contig}\ttest\tgene\t{g_start}\t{g_end}\t.\t{strand}\t.\t{attrs_gene}\n"
        )
        attrs_tx = (
            f'{attrs_gene} transcript_id "{tx_id}"; transcript_name "{gene_name}-001"; '
            f'transcript_biotype "{biotype}";'
        )
        gtf_lines.append(
            f"{contig}\ttest\ttranscript\t{g_start}\t{g_end}\t.\t{strand}\t.\t{attrs_tx}\n"
        )
        for num, (s, e) in enumerate(exons, 1):
            ex_attr = f'{attrs_tx} exon_id "{tx_id}.e{num}"; exon_number "{num}";'
            gtf_lines.append(
                f"{contig}\ttest\texon\t{s}\t{e}\t.\t{strand}\t.\t{ex_attr}\n"
            )
            if cds_bounds is not None:
                cds_attr = f'{ex_attr} protein_id "P{tx_id}";'
                gtf_lines.append(
                    f"{contig}\ttest\tCDS\t{s}\t{e}\t.\t{strand}\t0\t{cds_attr}\n"
                )
        if cds_bounds is not None:
            sc_s, sc_e, st_s, st_e = cds_bounds
            gtf_lines.append(
                f"{contig}\ttest\tstart_codon\t{sc_s}\t{sc_e}\t.\t{strand}\t0\t{attrs_tx}\n"
            )
            gtf_lines.append(
                f"{contig}\ttest\tstop_codon\t{st_s}\t{st_e}\t.\t{strand}\t0\t{attrs_tx}\n"
            )

    _add_gene("1", "GA", "GENEA", "TXA", "protein_coding", "+",
              [(101, 130), (201, 260), (331, 390)], (101, 103, 388, 390))
    _add_gene("2", "GB", "GENEB", "TXB", "protein_coding", "+",
              [(101, 130), (201, 260), (331, 390)], (101, 103, 388, 390))
    _add_gene("3", "GC", "GENEC", "TXC", "protein_coding", "+",
              [(101, 130), (201, 260)], (101, 103, 258, 260))
    _add_gene("4", "GD", "GENED", "TXD", "protein_coding", "-",
              [(301, 330), (171, 230)], (328, 330, 171, 173))

    gtf_path = tmp_path / "synthetic.gtf"
    gtf_path.write_text("".join(gtf_lines))

    # Build transcript cDNA + protein FASTA matching the synthetic chromosome DNA.
    tx_cdna_a = ex1_a + ex2_a + ex3_a
    tx_cdna_b = ("ATG" + "TTT" * 9) + ("GGT" * 20) + ("AAA" * 19 + "TAA")
    tx_cdna_c = ("ATG" + "TAT" * 9) + ("GAT" * 19 + "TAA")
    tx_cdna_d = ("ATG" + "GCT" * 9) + ("GAA" * 19 + "TAA")

    cdna_fasta = tmp_path / "cdna.fa"
    cdna_fasta.write_text(
        f">TXA\n{tx_cdna_a}\n>TXB\n{tx_cdna_b}\n>TXC\n{tx_cdna_c}\n>TXD\n{tx_cdna_d}\n"
    )
    prot_fasta = tmp_path / "prot.fa"
    prot_fasta.write_text(
        f">PTXA transcript:TXA\nM{'A'*9}{'E'*20}{'L'*19}\n"
        f">PTXB transcript:TXB\nM{'F'*9}{'G'*20}{'K'*19}\n"
        f">PTXC transcript:TXC\nM{'Y'*9}{'D'*19}\n"
        f">PTXD transcript:TXD\nM{'A'*9}{'E'*19}\n"
    )
    genome_fasta = tmp_path / "genome.fa"
    genome_fasta.write_text(
        f">1\n{seq1}\n>2\n{seq2}\n>3\n{seq3}\n>4\n{seq4}\n"
    )

    pyensembl_genome = PyEnsemblGenome(
        reference_name="SYNTH",
        annotation_name="synth",
        gtf_path_or_url=str(gtf_path),
        transcript_fasta_paths_or_urls=str(cdna_fasta),
        protein_fasta_paths_or_urls=str(prot_fasta),
        cache_directory_path=str(tmp_path),
    )
    pyensembl_genome.index()
    wrapped = VarcodeGenome(pyensembl_genome, fasta=str(genome_fasta))
    return wrapped, {"1": seq1, "2": seq2, "3": seq3, "4": seq4}


# =====================================================================
# 0. API surface area reduction
# =====================================================================


def test_retired_symbols_and_direct_imports_stay_out_of_the_public_api():
    retired_symbols = (
        "ProteinDiffEffectAnnotator",
        "FastEffectAnnotator",
        "TranscriptModelEffectAnnotator",
        "MultiOutcomeEffect",
        "SpliceSite",
        "SpliceDonor",
        "SpliceAcceptor",
        "IntronicSpliceSite",
        "ExonicSpliceSite",
        "SpliceMechanismEffect",
        "NormalSplicing",
        "ExonSkipping",
        "IntronRetention",
        "CrypticDonor",
        "CrypticAcceptor",
        "predict_germline_aware_effect",
        "summarize_phase",
        "query_effect_outcomes",
        "refine_effect",
        "discover_splice_events",
    )
    dir_names = set(dir(varcode))
    for name in retired_symbols:
        assert name not in varcode.__all__
        assert name not in dir_names
        assert not hasattr(varcode, name)

    removed_from_root_all = (
        "score_donor",
        "score_acceptor",
        "enumerate_cryptic_exon_candidates",
        "enumerate_from_structural_variant",
        "summarize_effect",
        "reference_base",
        "reference_range",
        "apply_germline_to_transcript",
        "default_germline_window",
        "detect_germline_overlap",
        "enumerate_phase_hypotheses",
        "partition_germline_by_phase",
        "partition_local_phase_blocks",
        "query_in_cis",
        "parse_symbolic_alt",
        "candidates_from_effects",
        "apply_variant_to_transcript",
        "apply_variants_to_transcript",
        "effect_from_serializable_repr",
        "effect_collection_from_serializable_repr",
        "annotate_transcript_with_context",
        "predict_transcript_model_effect",
        "effect_priority",
        "top_priority_effect",
    )
    for name in removed_from_root_all:
        assert name not in varcode.__all__
        assert name not in dir_names
        assert getattr(varcode, name) is not None

    # Public submodules resolve consistently via varcode.<submodule>.
    for submod in (
        "cli",
        "collection",
        "dna_annotator",
        "effect_summary",
        "genomic_layout",
        "exon_context",
        "sequence_equivalence",
        "protein_completeness",
        "provenance",
        "transcript_layout",
    ):
        assert getattr(varcode, submod).__name__ == f"varcode.{submod}"


def test_transcript_id_cache_releases_temporary_genomes():
    import gc
    import weakref
    import varcode.util as varcode_util

    assert isinstance(varcode_util._transcript_ids_cache, weakref.WeakKeyDictionary)

    class _TempGenome:
        def transcript_ids(self):
            return []

    temp_genome = _TempGenome()
    varcode_util._transcript_ids_cache[temp_genome] = []
    assert temp_genome in varcode_util._transcript_ids_cache
    ref = weakref.ref(temp_genome)
    del temp_genome
    gc.collect()
    assert ref() is None


# =====================================================================
# 1. Stage 4: Disjoint altered protein intervals for distant cis edits
# =====================================================================


def test_disjoint_altered_protein_intervals_distant_cis_missenses(tmp_path):
    genome, _ = _make_synthetic_genome(tmp_path)
    tx = genome.transcript_by_id("TXA")
    # Residue 2 (0-based idx 2: pos 107..109 GCT->GTT A->V)
    # and Residue 35 (0-based idx 35: exon 3 codon 5, pos 346..348 CTG->CCG L->P)
    v1 = Variant("1", 108, "C", "T", genome=genome)
    v2 = Variant("1", 347, "T", "C", genome=genome)
    effect = predict_transcript_model_effect((v1, v2), tx)
    assert effect.altered_protein_interval == (2, 36)
    assert effect.altered_protein_intervals == ((2, 3), (35, 36))
    assert effect.mutant_protein_sequence[2] == "V"
    assert effect.mutant_protein_sequence[35] == "P"
    # Interior wild-type residues 3..34 are unchanged and excluded.
    assert effect.mutant_protein_sequence[3:35] == effect.original_protein_sequence[3:35]


def test_disjoint_altered_protein_intervals_missense_plus_frameshift(tmp_path):
    genome, _ = _make_synthetic_genome(tmp_path)
    tx = genome.transcript_by_id("TXA")
    # Upstream missense at codon 2 (108 C>T) + downstream 1bp deletion in exon 3 at 346 C>""
    v_missense = Variant("1", 108, "C", "T", genome=genome)
    v_fs = Variant("1", 346, "C", "", genome=genome)
    effect = predict_transcript_model_effect((v_missense, v_fs), tx)
    assert isinstance(effect, FrameShift)
    intervals = effect.altered_protein_intervals
    assert len(intervals) == 2
    assert intervals[0] == (2, 3)
    fs_start, fs_end = intervals[1]
    assert fs_start >= 35
    assert fs_end == len(effect.mutant_protein_sequence)
    assert effect.mutant_protein_sequence[3:fs_start] == effect.original_protein_sequence[3:fs_start]


def test_disjoint_altered_protein_intervals_missense_plus_deletion_and_nonsense(tmp_path):
    genome, _ = _make_synthetic_genome(tmp_path)
    tx = genome.transcript_by_id("TXA")
    # Upstream missense at codon 2 (108 C>T) + in-frame 3bp deletion at exon 3 codon 35 (346..348)
    v_missense = Variant("1", 108, "C", "T", genome=genome)
    v_del = Variant("1", 346, "CTG", "", genome=genome)
    effect_del = predict_transcript_model_effect((v_missense, v_del), tx)
    assert effect_del.altered_protein_intervals == ((2, 3), (35, 35))

    # Upstream missense at codon 2 (108 C>T) + premature stop in exon 2 (codon 20, pos 231 G>T: GAA->TAA)
    v_stop = Variant("1", 231, "G", "T", genome=genome)
    effect_stop = predict_transcript_model_effect((v_missense, v_stop), tx)
    assert isinstance(effect_stop, PrematureStop)
    assert effect_stop.altered_protein_intervals == ((2, 3), (20, 20))


def test_disjoint_altered_protein_intervals_single_edit_and_unchanged(tmp_path):
    genome, _ = _make_synthetic_genome(tmp_path)
    tx = genome.transcript_by_id("TXA")
    v_sub = Variant("1", 108, "C", "T", genome=genome)
    eff_sub = v_sub.effect_on_transcript(tx)
    assert eff_sub.altered_protein_intervals == (eff_sub.altered_protein_interval,) == ((2, 3),)

    # Silent SNV at wobble base (109 T>C: GCT->GCC both Ala)
    v_sil = Variant("1", 109, "T", "C", genome=genome)
    eff_sil = v_sil.effect_on_transcript(tx)
    assert eff_sil.altered_protein_interval is None
    assert eff_sil.altered_protein_intervals == ()


# =====================================================================
# 2. Stage 2: ML splice evidence (SpliceAI VCF + pluggable scorer) + cis phasing
# =====================================================================


def test_vcf_spliceai_deep_intronic_donor_gain_on_both_strands(tmp_path):
    genome, _ = _make_synthetic_genome(tmp_path)
    # Deep-intronic SNV on chr1 (+) at pos 145 (A>G) with SpliceAI DG at pos 142 (DP_DG = -3, DS_DG = 0.85).
    # Exon 1 normally ends at 130; cryptic donor at 142 extends exon 1 by 12 bp (4 codons: V, R, R, R)!
    # Also deep-intronic SNV on chr4 (-) at pos 286 (T>C) with SpliceAI DG at pos 289 (DP_DG = +3, DS_DG = 0.88).
    # Remember Illumina SpliceAI DP is ALWAYS genomic forward: 286 + 3 = 289 (last exonic base of extended
    # minus-strand exon 1 = 301..330 extended down to 289 -> 12 bp = 4 codons V, R, R, R!).
    vcf_path = tmp_path / "spliceai.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=SpliceAI,Number=.,Type=String,Description="SpliceAIv1.3 prediction">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t145\t.\tA\tG\t.\tPASS\tSpliceAI=G|GENEA|0.00|0.00|0.85|0.00|0|0|-3|0\n"
        "4\t286\t.\tT\tC\t.\tPASS\tSpliceAI=C|GENED|0.00|0.00|0.88|0.00|0|0|3|0\n"
    )
    vc = load_vcf(vcf_path, genome=genome)
    effects = vc.effects()

    eff_a = next(e for e in effects if e.transcript_id == "TXA")
    # High delta (>= 0.5) ranks the ML cryptic donor insertion candidate first!
    assert eff_a.mutant_protein_sequence == "M" + "A" * 9 + "VRRR" + "E" * 20 + "L" * 19
    assert eff_a.mutant_transcript.evidence["discovery_status"] == "ml_splice_prediction"
    assert eff_a.mutant_transcript.evidence["splice_source"] == "spliceai"
    assert eff_a.mutant_transcript.evidence["splice_delta_score"] == pytest.approx(0.85)
    # Normal intronic splicing remains preserved as an alternative candidate.
    assert len(eff_a.candidates) == 2

    # Minus-strand gene D: DP_DG = +3 -> genomic_pos = 286 + 3 = 289 -> same 4-codon extension!
    eff_d = next(e for e in effects if e.transcript_id == "TXD")
    assert eff_d.mutant_protein_sequence == "M" + "A" * 9 + "VRRR" + "E" * 19
    assert eff_d.mutant_transcript.evidence["discovery_status"] == "ml_splice_prediction"

    # JSON round-trip preserves ML splice candidate & provenance.
    restored = effect_from_json(effect_to_json(eff_a))
    assert restored.mutant_protein_sequence == eff_a.mutant_protein_sequence
    assert restored.mutant_transcript.evidence["discovery_status"] == "ml_splice_prediction"


def test_pluggable_ml_splice_scorer_composes_with_cis_germline_and_somatic(tmp_path):
    genome, _ = _make_synthetic_genome(tmp_path)
    tx = genome.transcript_by_id("TXA")
    # Cis germline SNP inside the cryptic extension at pos 135 (G>T: CGC->CTC, R->L at residue 11)
    # + deep-intronic somatic SNV at pos 145 (A>G) triggering ML cryptic donor gain at 142
    # + distant cis somatic missense in exon 3 at pos 347 (T>C: L->P)
    g_snp = Variant("1", 135, "G", "T", genome=genome)
    s_intronic = Variant("1", 145, "A", "G", genome=genome)
    s_exonic = Variant("1", 347, "T", "C", genome=genome)

    def custom_scorer(variant, transcript, layout):
        if variant == s_intronic and transcript.id == "TXA":
            return [{
                "side": "donor",
                "kind": "gain",
                "genomic_position": 142,
                "delta_score": 0.91,
                "source": "pangolin",
            }]
        return ()

    policy = CrypticSplicePolicy(min_splice_delta=0.2, splice_scorer=custom_scorer)
    annotator = DNAEffectAnnotator(cryptic_policy=policy)
    germline_ctx = GermlineContext.from_variants([g_snp])
    phaser = SimpleNamespace(in_cis=lambda v1, v2, transcript=None: True, phase_source="long_read")

    vc = VariantCollection([s_intronic, s_exonic])
    effects = vc.effects(
        annotator=annotator,
        germline=germline_ctx,
        phase_resolver=phaser,
        collapse_cis=True,
    )
    joint = next(e for e in effects if e.transcript_id == "TXA" and len(getattr(e, "variants", ())) == 2)
    # Cryptic extension has cis germline R->L at offset 11 (VLRR instead of VRRR)
    # AND distant cis somatic L->P at offset 39 (35 + 4 inserted cryptic residues)!
    expected_prot = "M" + "A" * 9 + "VLRR" + "E" * 20 + "L" * 5 + "P" + "L" * 13
    assert joint.mutant_protein_sequence == expected_prot
    assert joint.mutant_transcript.evidence["splice_source"] == "pangolin"
    assert joint.altered_protein_intervals == ((10, 14), (39, 40))

    # Policy itself serializes cleanly despite carrying a Python callable splice_scorer.
    restored = effect_from_json(effect_to_json(joint))
    assert restored.mutant_protein_sequence == expected_prot


def test_pluggable_ml_donor_loss_triggers_exon_skipping_from_interior_exon(tmp_path):
    genome, _ = _make_synthetic_genome(tmp_path)
    tx = genome.transcript_by_id("TXA")
    # Interior exon 2 SNV at pos 230 (far from canonical splice motif!) that an ML scorer flags
    # as disrupting exon 2's donor at pos 260 (delta=0.75 -> high-confidence loss -> exon skip!).
    v_ese = Variant("1", 230, "A", "T", genome=genome)

    def ese_scorer(variant, transcript, layout):
        if variant == v_ese:
            return [{
                "side": "donor",
                "kind": "loss",
                "genomic_position": 260,
                "delta_score": 0.75,
                "source": "spliceai",
            }]
        return ()

    annotator = DNAEffectAnnotator(
        cryptic_policy=CrypticSplicePolicy(splice_scorer=ese_scorer)
    )
    eff = v_ese.effect_on_transcript(tx, annotator=annotator)
    # Exon 2 (20 Glu residues) is skipped in the top candidate!
    assert eff.mutant_protein_sequence == "M" + "A" * 9 + "L" * 19
    assert any("exon_skip" in c.mechanisms for c in eff.candidates)
    assert any("normal" in c.mechanisms for c in eff.candidates)


# =====================================================================
# 3. Stage 3: Complete-CDS coding consequences for noncanonical biotypes (#195)
# =====================================================================


@pytest.mark.parametrize(
    "transcript_id,expected_biotype",
    [
        ("ENST00000013894", "nonsense_mediated_decay"),
        ("ENST00000430694", "IG_C_gene"),
        ("ENST00000610416", "TR_C_gene"),
        ("ENST00000375726", "polymorphic_pseudogene"),
    ],
)
def test_noncanonical_complete_cds_biotypes_opt_in_coding_annotation(
    transcript_id, expected_biotype
):
    genome = cached_release(81)
    tx = genome.transcript_by_id(transcript_id)
    assert tx.biotype == expected_biotype
    assert not tx.is_protein_coding
    assert tx.complete

    # Pick an interior coding base in the 2nd codon of this transcript and mutate it
    # to a nonsynonymous base.
    cds_start = min(tx.start_codon_spliced_offsets)
    # Walk codons until we find a genomic position where changing the 2nd codon base alters the AA.
    variant = None
    for codon_idx in range(2, min(15, len(tx.protein_sequence) - 1)):
        cdna_off = cds_start + 3 * codon_idx + 1
        ref_base_tx = str(tx.sequence[cdna_off]).upper()
        # Locate genomic coordinate of cdna_off
        g_pos = None
        seen_off = 0
        for exon in tx.exons:
            ex_len = exon.end - exon.start + 1
            if seen_off <= cdna_off < seen_off + ex_len:
                within = cdna_off - seen_off
                g_pos = (exon.end - within) if tx.on_backward_strand else (exon.start + within)
                break
            seen_off += ex_len
        if g_pos is None:
            continue
        from varcode.nucleotides import reverse_complement
        g_ref = reverse_complement(ref_base_tx) if tx.on_backward_strand else ref_base_tx
        g_alt = "G" if g_ref != "G" else "T"
        variant = Variant(tx.contig, g_pos, g_ref, g_alt, genome=genome)
        break
    assert variant is not None

    # Default behavior is unchanged: NoncodingTranscript.
    default_eff = variant.effect_on_transcript(tx)
    assert isinstance(default_eff, NoncodingTranscript)

    # Opt-in on DNAEffectAnnotator classifies coding consequences
    # and preserves transcript biotype provenance.
    ann = DNAEffectAnnotator(annotate_noncanonical_coding=True)
    eff = variant.effect_on_transcript(tx, annotator=ann)
    assert not isinstance(eff, NoncodingTranscript)
    assert eff.transcript.id == transcript_id
    assert eff.transcript.biotype == expected_biotype
    assert eff.mutant_protein_sequence is not None
    assert eff.mutant_transcript is not None
    assert eff.mutant_transcript.evidence["transcript_biotype"] == expected_biotype


def test_noncanonical_without_complete_cds_remains_noncoding(tmp_path):
    # A lncRNA (or NMD lacking complete CDS) still stays NoncodingTranscript even with opt-in.
    gtf = tmp_path / "lnc.gtf"
    gtf.write_text(
        '1\ttest\tgene\t100\t200\t.\t+\t.\tgene_id "G1"; gene_name "LNC1"; gene_biotype "lncRNA";\n'
        '1\ttest\ttranscript\t100\t200\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; transcript_biotype "lncRNA";\n'
        '1\ttest\texon\t100\t200\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; exon_id "E1"; exon_number "1";\n'
    )
    genome = PyEnsemblGenome(
        reference_name="SYNTH", annotation_name="lnc",
        gtf_path_or_url=str(gtf), cache_directory_path=str(tmp_path),
    )
    genome.index()
    v = Variant("1", 150, "A", "G", genome=genome)
    eff = v.effects(annotator=DNAEffectAnnotator(annotate_noncanonical_coding=True))[0]
    assert isinstance(eff, NoncodingTranscript)


# =====================================================================
# 4. Stage 1: Phased cis fusions and multi-gene (>2 partner) SV paths (#252)
# =====================================================================


def test_same_path_consequence_distinguishes_skipped_from_unplaced(tmp_path):
    from varcode import compare_transcript_products

    genome, _ = _make_synthetic_genome(tmp_path)
    tx = genome.transcript_by_id("TXA")
    v = Variant("1", 202, "A", "C", genome=genome)
    full = transcript_consequence(tx, variants=[v])
    assert full.paths[0].altered_protein_intervals == ((10, 11),)
    skipped = transcript_consequence(tx, variants=[v], skip_exons=[2])
    difference, = skipped.paths
    assert difference.product.protein_sequence == skipped.normals[0].protein_sequence
    assert difference.altered_protein_intervals == ()
    assert difference.product.evidence["skipped_variants"] == (v,)
    assert difference.product.evidence["unresolved_variants"] == ()
    other, = compare_transcript_products([difference.product], normals=full.normals).paths
    assert other.altered_protein_intervals == ((10, 10),)

    partial = MutantTranscript.from_sequence(tx.sequence[:30], reference_transcript=tx,
                                             evidence={"partial_sequence": True})
    unknown, = transcript_consequence(partial, variants=[v]).paths
    assert unknown.product.evidence["skipped_variants"] == ()
    assert unknown.product.evidence["unresolved_variants"] == (v,)
    assert unknown.ambiguous_bases == ((0, 30),)
    assert unknown.product.protein_sequence is None

    missing_call = MutantTranscript.from_sequence(
        "ATGN", reference_transcript=tx, evidence={
            "genomic_positions": (101, 102, 103, 104), "start_codon_offset": 0,
            "partial_sequence": True})
    snv = Variant("1", 104, "G", "T", genome=genome)
    unresolved, = transcript_consequence(missing_call, variants=[snv]).paths
    assert unresolved.product.evidence["unresolved_variants"] == (snv,)
    assert unresolved.ambiguous_bases == ((3, 4),)
    assert unresolved.product.protein_sequence is None


def test_supplied_ordered_path_with_edits_on_both_partners(tmp_path):
    genome, _ = _make_synthetic_genome(tmp_path)
    a, b = (genome.transcript_by_id(t) for t in ("TXA", "TXB"))
    model = MutantTranscript.from_segments([
        ReferenceSegment(a, 0, 30), ReferenceSegment(b, 30, len(b.sequence))])
    g = Variant("1", 108, "C", "T", genome=genome)
    s = Variant("2", 347, "A", "G", genome=genome)
    result = transcript_consequence(model, variants=[s], germline_variants=[g])
    assert [p.transcript.id for p in result.normals] == ["TXA", "TXB"]
    difference, = result.paths
    assert difference.altered_protein_intervals == ((10, 10), (35, 36))
    assert difference.product.evidence["source_path"] is model
    assert difference.product.base_origins[29:31] == (("1", 130, "+"), ("2", 201, "+"))
    assert difference.product.evidence["start_codon_offset"] == 0
    assert model.mutant_protein_sequence is None
    assert model.cdna_sequence == a.sequence[:30] + b.sequence[30:]
    supplied = difference.product.to_mutant_transcript()
    observed, = transcript_consequence(supplied, variants=[s], germline_variants=[g]).paths
    assert observed.product.evidence["already_present_variants"] == (g, s)
    assert observed.product.cdna_sequence == difference.product.cdna_sequence
    assert observed.altered_protein_intervals == difference.altered_protein_intervals
    inherited, = transcript_consequence(model, germline_variants=[s]).paths
    assert inherited.altered_protein_intervals == ((10, 10),)


def test_path_allele_revisited_on_opposite_strand_and_missing_start(tmp_path):
    genome, _ = _make_synthetic_genome(tmp_path)
    tx = genome.transcript_by_id("TXA")
    model = MutantTranscript.from_segments([
        ReferenceSegment(tx, 6, 9), ReferenceSegment(tx, 6, 9, strand="-")])
    v = Variant("1", 108, "C", "T", genome=genome)
    change, = transcript_consequence(model, variants=[v]).paths
    p = change.product
    assert p.cdna_sequence[1] == "T" and p.cdna_sequence[4] == "A"
    assert p.base_origins[1] == ("1", 108, "+")
    assert p.base_origins[4] == ("1", 108, "-")
    assert p.protein_sequence is None and not change.altered_protein_intervals
    with pytest.raises(ValueError, match="Overlapping"):
        transcript_consequence(model, variants=[v, Variant("1", 108, "C", "A", genome=genome)])
    with pytest.raises(ValueError, match="conflicts"):
        transcript_consequence(model, variants=[Variant("1", 108, "G", "T", genome=genome)])
    with pytest.raises(ValueError, match="slice"):
        MutantTranscript.from_segments([ReferenceSegment(tx, 0, len(tx.sequence) + 1)])


def test_path_allele_keeps_distinct_synonymous_predictions(tmp_path):
    from varcode import compare_transcript_products
    from varcode.mutant_transcript import apply_variant_to_transcript

    genome, _ = _make_synthetic_genome(tmp_path)
    tx = genome.transcript_by_id("TXA")
    variants = [Variant("1", 109, tx.sequence[8], alt, genome=genome)
                for alt in "ACGT" if alt != tx.sequence[8]]
    results = [transcript_consequence(apply_variant_to_transcript(v, tx), variants=[v]) for v in variants]
    predictions = [result.paths[0].product for result in results]
    assert [p.evidence["already_present_variants"] for p in predictions] == [(v,) for v in variants]
    comparison = compare_transcript_products(predictions, normals=results[0].normals)
    assert comparison.groups("protein") == ((0, 1, 2),)
    assert comparison.groups("cdna") == ((0,), (1,), (2,))


def test_phased_fusion_with_cis_germline_and_somatic_variants_across_partners(tmp_path):
    from varcode import iter_transcript_outcomes

    genome, _ = _make_synthetic_genome(tmp_path)
    tx_a = genome.transcript_by_id("TXA")
    tx_b = genome.transcript_by_id("TXB")

    # Fusion joining GeneA exon 1 (intron 1 pos 150 keeps left) -> GeneB exon 2..3 (intron 1 pos 150 keeps right)
    # Fused protein without point edits: M + A*9 (from TXA ex1) + G*20 (TXB ex2) + K*19 (TXB ex3)
    sv_ab = StructuralVariant(
        "1", 150, "BND", alt="N[2:150[",
        mate_contig="2", mate_start=150, genome=genome,
    )
    # Cis germline SNP on 5' partner TXA exon 1 codon 2 (pos 108 C>T: A->V)
    g_5p = Variant("1", 108, "C", "T", genome=genome)
    # Cis somatic SNV on 3' partner TXB exon 3 codon 35 (pos 347 A>G: AAA->AGA, K->R)
    # (3' exon 2 is 20 aa -> fused residues 10..29; exon 3 starts at fused residue 30 -> pos 347 is codon 5 of ex3 -> fused idx 35!)
    s_3p = Variant("2", 347, "A", "G", genome=genome)

    # Case 1: Known-cis germline + somatic SNV on 3' partner
    phaser_cis = SimpleNamespace(in_cis=lambda v1, v2, transcript=None: True, phase_source="long_read")
    germline_ctx = GermlineContext.from_variants([g_5p])
    vc = VariantCollection([sv_ab, s_3p])
    effects = vc.effects(germline=germline_ctx, phase_resolver=phaser_cis)
    joint = next(
        e for e in effects
        if isinstance(e, GeneFusion) and len(getattr(e, "variants", ())) == 2
    )
    assert joint.five_prime_transcript.id == tx_a.id
    assert joint.three_prime_transcript.id == tx_b.id
    expected_prot = "M" + "A" + "V" + "A" * 7 + "G" * 20 + "K" * 5 + "R" + "K" * 13
    assert joint.mutant_protein_sequence == expected_prot
    # Disjoint altered_protein_intervals: germline SNP at idx 2 is in 5' baseline (NOT marked somatic!),
    # fusion junction is (10, 10), and distant 3' somatic missense is (35, 36)!
    assert joint.altered_protein_intervals == ((10, 10), (35, 36))

    # Case 2: Unphased heterozygous germline SNP on 5' partner produces BOTH cis and trans fusion candidates!
    unphased = sv_ab.effect_on_transcript(tx_a, germline=germline_ctx)
    assert isinstance(unphased, GeneFusion)
    candidate_proteins = {c.effect.mutant_protein_sequence for c in unphased.candidates}
    assert candidate_proteins == {
        "M" + "A" + "V" + "A" * 7 + "G" * 20 + "K" * 19,  # cis germline
        "M" + "A" * 9 + "G" * 20 + "K" * 19,              # trans germline
    }
    assert any("phasing" in c.uncertainty for c in unphased.candidates)
    pairs = list(iter_transcript_outcomes(unphased))
    assert len(pairs) == 2
    for outcome, path in pairs:
        assert outcome.hypothesis.phase == path[0].phase
        inherited = (g_5p, "cis") in outcome.hypothesis.phase
        expected = "V" if inherited else "A"
        assert outcome.baseline.protein_sequence[2] == outcome.mutant.protein_sequence[2] == expected
        assert outcome.mutant.base_origins[29][0] == "1"
        assert outcome.mutant.base_origins[30][0] == "2"

    # JSON round-trip succeeds cleanly.
    restored = effect_from_json(effect_to_json(joint))
    assert isinstance(restored, GeneFusion)
    assert restored.mutant_protein_sequence == expected_prot
    assert restored.mutant_transcript.evidence["fusion_path_transcript_ids"] == ("TXA", "TXB")
    for prediction in (joint, restored):
        (outcome, _), = iter_transcript_outcomes(prediction)
        comparison = transcript_consequence(outcome)
        assert {p.transcript.id for p in comparison.normals} == {"TXA", "TXB"}
        change, = comparison.paths
        assert change.source is outcome
        (inherited_allele, phase), = outcome.hypothesis.phase
        assert (inherited_allele.short_description, phase) == (g_5p.short_description, "cis")
        assert change.altered_protein_intervals == ((10, 10), (35, 36))


def test_inherited_insertion_shifts_partner_boundary_only_on_cis_copy(tmp_path):
    from varcode import iter_transcript_outcomes, product_coordinate_map

    genome, _ = _make_synthetic_genome(tmp_path)
    tx = genome.transcript_by_id("TXA")
    ins = Variant("1", 108, "", "TTA", genome=genome)
    sv = StructuralVariant("1", 150, "BND", alt="N[2:150[", mate_contig="2", mate_start=150, genome=genome)
    effect = sv.effect_on_transcript(tx, germline=GermlineContext.from_variants([ins]))
    copies = {o.hypothesis.phase[0][1]: o for o, _ in iter_transcript_outcomes(effect)}
    assert copies["trans"].mutant.base_origins[30] == ("2", 201, "+")
    cis = copies["cis"]
    assert cis.mutant.cdna_sequence[:33] == cis.baseline.cdna_sequence[:33]
    assert cis.mutant.cdna_sequence[8:11] == "TTA"
    assert cis.mutant.base_origins[8:11] == (None, None, None)
    assert cis.mutant.base_origins[33] == ("2", 201, "+")
    assert product_coordinate_map(cis.baseline, cis.mutant)[8:11] == ((8,), (9,), (10,))


def test_fusion_three_prime_upstream_germline_indel_preserves_altered_intervals(tmp_path):
    """Regression for #993: germline indel upstream of 3' breakpoint must not shift 3' baseline."""
    genome, _ = _make_synthetic_genome(tmp_path)
    tx_a = genome.transcript_by_id("TXA")
    tx_b = genome.transcript_by_id("TXB")
    # 3-bp in-frame germline deletion in TXB exon 1 (upstream of 3' fusion breakpoint 2:150).
    # TXB exon 1 starts at 2:101; deleting 3 bases at 2:107..109 shortens TXB's baseline protein
    # upstream of exon 2 without changing the retained fusion protein (TXA ex1 + TXB ex2..3).
    del_bases = str(tx_b.sequence[6:9])
    g_3p_upstream_del = Variant("2", 107, del_bases, "", genome=genome)
    sv_ab = StructuralVariant(
        "1", 150, "BND", alt="N[2:150[",
        mate_contig="2", mate_start=150, genome=genome,
    )
    phaser_cis = SimpleNamespace(in_cis=lambda v1, v2, transcript=None: True, phase_source="long_read")
    germline_ctx = GermlineContext.from_variants([g_3p_upstream_del])
    effect = sv_ab.effect_on_transcript(tx_a, germline=germline_ctx, phase_resolver=phaser_cis)
    assert isinstance(effect, GeneFusion)
    assert effect.mutant_protein_sequence == "M" + "A" * 9 + "G" * 20 + "K" * 19
    # Only the novel fusion junction at residue 10 should be marked altered, NOT the entire 3' partner!
    assert effect.altered_protein_intervals == ((10, 10),)


def test_three_gene_ordered_fusion_chain_with_cis_point_variant(tmp_path):
    genome, _ = _make_synthetic_genome(tmp_path)
    tx_a = genome.transcript_by_id("TXA")
    tx_b = genome.transcript_by_id("TXB")
    tx_c = genome.transcript_by_id("TXC")

    # 3-gene fusion chain:
    #   sv1: GeneA intron 1 (1:150 left) -> GeneB intron 1 (2:150 right)   [keeps TXA ex1: M + A*9]
    #   sv2: GeneB intron 2 (2:290 left) -> GeneC intron 1 (3:150 right)   [keeps TXB ex2: G*20, TXC ex2: D*19*]
    #   s_mid: cis somatic SNV on middle partner GeneB exon 2 codon 2 (2:208 G>A: GGT->GAT, G->D at fused idx 12!)
    sv1 = StructuralVariant(
        "1", 150, "BND", alt="N[2:150[",
        mate_contig="2", mate_start=150, genome=genome,
    )
    sv2 = StructuralVariant(
        "2", 290, "BND", alt="N[3:150[",
        mate_contig="3", mate_start=150, genome=genome,
    )
    s_mid = Variant("2", 208, "G", "A", genome=genome)
    phaser = SimpleNamespace(in_cis=lambda v1, v2, transcript=None: True, phase_source="long_read")

    vc = VariantCollection([sv1, sv2, s_mid])
    effects = vc.effects(phase_resolver=phaser)
    chain_effect = next(
        e for e in effects
        if isinstance(e, GeneFusion) and len(getattr(e, "variants", ())) == 3
    )
    assert chain_effect.five_prime_transcript.id == tx_a.id
    assert chain_effect.three_prime_transcript.id == tx_c.id
    segs = chain_effect.mutant_transcript.reference_segments
    assert len(segs) == 3
    assert [s.label for s in segs] == ["5p_partner", "internal_partner", "3p_partner"]
    assert [s.source.id for s in segs] == [tx_a.id, tx_b.id, tx_c.id]
    assert chain_effect.mutant_transcript.evidence["fusion_path_transcript_ids"] == (
        "TXA", "TXB", "TXC"
    )
    assert len(chain_effect.mutant_transcript.evidence["fusion_junctions"]) == 2
    expected_prot = "M" + "A" * 9 + "GGD" + "G" * 17 + "D" * 19
    assert chain_effect.mutant_protein_sequence == expected_prot

    # JSON serialization round-trip preserves all 3 segments, protein, and junction provenance.
    restored = effect_from_json(effect_to_json(chain_effect))
    assert isinstance(restored, GeneFusion)
    assert restored.mutant_protein_sequence == expected_prot
    assert len(restored.mutant_transcript.reference_segments) == 3
    assert restored.mutant_transcript.evidence["fusion_path_transcript_ids"] == (
        "TXA", "TXB", "TXC"
    )


def test_make_fusion_outcome_supports_multi_segment_reference_segments(tmp_path):
    genome, _ = _make_synthetic_genome(tmp_path)
    tx_a = genome.transcript_by_id("TXA")
    tx_b = genome.transcript_by_id("TXB")
    tx_c = genome.transcript_by_id("TXC")
    sv = StructuralVariant(
        "1", 150, "BND", alt="N[2:150[",
        mate_contig="2", mate_start=150, genome=genome,
    )
    segs = (
        ReferenceSegment(tx_a, 0, 30, label="5p_partner"),
        ReferenceSegment(tx_b, 30, 90, label="internal_partner"),
        ReferenceSegment(tx_c, 30, 90, label="3p_partner"),
    )
    seq = str(tx_a.sequence[:30]) + str(tx_b.sequence[30:90]) + str(tx_c.sequence[30:90])
    cand = make_fusion_outcome(
        sv,
        tx_a,
        sequence=seq,
        transcript_model_id="iso_abc_1",
        partner_transcript=tx_c,
        cds_start=0,
        reference_segments=segs,
    )
    assert isinstance(cand.effect, GeneFusion)
    assert len(cand.effect.mutant_transcript.reference_segments) == 3
    assert cand.effect.mutant_protein_sequence == "M" + "A" * 9 + "G" * 20 + "D" * 19
    assert cand.effect.mutant_transcript.evidence["fusion_path_transcript_ids"] == (
        "TXA", "TXB", "TXC"
    )
    restored = effect_from_json(effect_to_json(cand.effect))
    assert len(restored.mutant_transcript.reference_segments) == 3
    assert restored.mutant_protein_sequence == cand.effect.mutant_protein_sequence
