"""Mapped comparisons on real GRCh38 transcripts, Ensembl 81."""

from dataclasses import replace
import json

from pyensembl import cached_release
import pytest

from varcode import (
    EffectCollection, RealizedTranscriptProduct, Variant, compare_transcript_products,
    parse_symbolic_alt, predict_transcript_model_effect, transcript_consequence, transcript_product,
)
from varcode.cli.main import main


def vps13b():
    return cached_release(81).transcript_by_id("ENST00000357162")


@pytest.mark.parametrize("edit", [
    (99013811, "C", "G"), (99013814, "", "GCC"), (99013811, "CAAT", ""),
])
def test_mapped_path_edit_applied_once_on_real_vps13b(edit):
    tx = vps13b()
    v = Variant("8", *edit, genome=81)
    expected = transcript_product(tx, variants=[v])
    for original in (transcript_product(tx), expected):
        supplied = original.to_mutant_transcript()
        change, = transcript_consequence(supplied, variants=[v]).paths
        assert change.product.cdna_sequence == expected.cdna_sequence
        assert change.product.base_origins == expected.base_origins
        assert change.product.protein_sequence == expected.protein_sequence
        assert change.product.evidence["already_present_variants"] == ((v,) if original is expected else ())
        assert supplied.cdna_sequence == original.cdna_sequence


def test_vps13b_join_without_new_residues_and_exact_peptide_screen():
    # HCC1395 call 7619 lies in the preceding intron. This omission is hypothetical.
    tx = vps13b()
    normal = transcript_product(tx)
    skip = transcript_product(tx, skip_exons=(3,))
    assert skip.cdna_sequence == tx.sequence[:258] + tx.sequence[402:]
    assert skip.protein_sequence == tx.protein_sequence[:49] + tx.protein_sequence[97:]
    assert skip.junction_signature == (("8", 99013935, "8", 99096312),)
    path, = compare_transcript_products([skip], normals=[normal]).paths
    assert path.novel_bases == path.novel_residues == path.shifted_residues == ()
    assert path.absent_intervals == (((258, 402),),)
    assert path.novel_junctions == (258,)
    assert path.altered_protein_intervals == ((49, 49),)
    assert len(path.peptides) == 8
    assert all(w.junctions == (258,) for w in path.peptides)
    assert all(not w.novel_residues and not w.shifted_residues for w in path.peptides)
    assert [w.sequence for w in path.peptides if w.status == "shared"] == ["QDDHESCGS"]
    assert path.peptides[-1].normal_matches == (0,)
    assert path.peptides[0].sequence == "LKLDVLEQD"
    assert sum(w.status == "novel" for w in path.peptides) == 7
    # If a second normal isoform already joins these exons, the join is familiar.
    alt, = compare_transcript_products([skip], normals=[normal, skip]).paths
    assert not alt.novel_junctions and not alt.peptides


def test_negative_strand_multi_exon_omission_moves_frame_through_stop():
    tx = cached_release(81).transcript_by_id("ENST00000269305")  # TP53
    skip = transcript_product(tx, skip_exons=[3, 4])
    path, = compare_transcript_products([skip], normals=[transcript_product(tx)]).paths
    assert skip.junction_signature == (("17", 7676521, "17", 7675236),)
    assert path.novel_junctions == (264,)
    assert path.absent_intervals == (((264, 565),),)
    assert path.shifted_residues == path.novel_residues == ((24, 68),)
    assert path.altered_protein_intervals == ((24, 68),)
    assert path.peptides[-1].start == 59
    assert not path.peptides[-1].junctions
    assert sum(bool(w.junctions) for w in path.peptides) == 9  # split codon


def test_patient_haplotype_explains_substitution_and_anchored_insertion():
    tx = vps13b()
    ref = transcript_product(tx)
    snv = Variant("8", 99013811, "C", "G", genome=81)
    inherited = transcript_product(tx, variants=[snv])
    insertion = Variant("8", 99013814, "", "GCC", genome=81)
    candidate = transcript_product(tx, variants=[snv, insertion])
    change, = compare_transcript_products([inherited], normals=[ref]).paths
    assert change.novel_residues == ((7, 8),)
    assert change.novel_bases == ((133, 134),)
    path, = compare_transcript_products([candidate], normals=[ref, inherited]).paths
    assert path.novel_bases == ((137, 140),)
    assert path.novel_junctions == (137, 140)
    assert not path.shifted_residues
    assert path.product.evidence["variants"] == (snv, insertion)
    shared, = compare_transcript_products([candidate], normals=[ref, candidate]).paths
    assert not (shared.novel_bases or shared.novel_junctions or shared.peptides)


def test_paired_phase_alternatives_preserve_sources_through_archive():
    tx = cached_release(81).transcript_by_id("ENST00000003084")
    inv = parse_symbolic_alt("7", 117531096, "N", "<INV>", {"END": 117531104}, genome=81)
    donor = Variant("7", 117531115, "G", "A", genome=81)
    inherited = Variant("7", 117531100, "T", "A", genome=81)
    effect = predict_transcript_model_effect((inv, donor), tx, germline_variants=[inherited])
    restored = EffectCollection.from_json(EffectCollection([effect]).to_json())[0]
    outcomes = [o for c in restored.candidates for o in c.outcomes]
    result = compare_transcript_products(outcomes, peptide_lengths=())
    assert len(result.paths) == len(result.normals) == len(outcomes)
    assert any(o.mutant.evidence.get("inverted_intervals") for o in outcomes)
    start = tx.spliced_offset(117531097)
    for i, o in enumerate(outcomes):
        path = result.paths[i]
        assert path.source is o and result.normals[i] is o.baseline
        if o.mutant.evidence.get("inverted_intervals"):
            assert path.product.base_origins[start:start+2] == (("7", 117531104, "-"), ("7", 117531103, "-"))
            assert path.novel_bases == ((start, start+8),)
            assert path.novel_junctions == (start, start+8)
    for level in ("cdna", "protein"):
        groups = result.groups(level)
        assert len(groups) == len(outcomes) - 1
        pair, = [group for group in groups if len(group) == 2]
        assert {outcomes[i].hypothesis.phase[0][1] for i in pair} == {"cis", "trans"}
        assert all(outcomes[i].mutant.junction_signature for i in pair)


def test_incomplete_normal_blocks_negative_peptide_lookup_but_retains_match():
    tx = vps13b()
    skip = transcript_product(tx, skip_exons=(3,))
    incomplete = tx.genome.transcript_by_id("ENST00000521559")
    untranslated = transcript_product(incomplete)
    assert untranslated.cdna_sequence == incomplete.sequence
    assert untranslated.protein_sequence is None
    result = compare_transcript_products([skip], normals=[transcript_product(tx), untranslated])
    assert result.incomplete_normal_proteins == (1,)
    path, = result.paths
    assert path.novel_junctions == (258,)
    assert [p.status for p in path.peptides] == ["ambiguous"] * 7 + ["shared"]


def test_unknown_origin_and_sequence_gaps_do_not_prove_change_or_equivalence():
    tx = vps13b()
    ref = transcript_product(tx)
    fragment = RealizedTranscriptProduct(
        tx, "AAGC", None, evidence={"genomic_positions": (99013760, None, 99013762, 99013763),
                                    "partial_sequence": True})
    unavailable = RealizedTranscriptProduct(tx, None, None)
    result = compare_transcript_products([fragment, fragment, unavailable, unavailable], normals=[ref])
    assert result.groups("cdna") == result.groups("protein") == ((0,), (1,), (2,), (3,))
    path = result.paths[0]
    assert path.ambiguous_bases == ((1, 2),)
    assert path.ambiguous_junctions == (1, 2)
    assert path.absent_intervals == (None,)
    assert not path.peptides
    skip = transcript_product(tx, skip_exons=[3])
    blocked, = compare_transcript_products([skip], normals=[ref, unavailable]).paths
    assert blocked.ambiguous_junctions == (258,)
    assert not blocked.novel_junctions


def test_equal_spelling_preserves_each_origin_and_source():
    tx = vps13b()
    normal = transcript_product(tx)
    positions = normal.evidence["genomic_positions"]
    moved = replace(normal, evidence={**normal.evidence, "genomic_positions": (
        *positions[:10], 99034000, *positions[11:]), "sample": "other"})
    result = compare_transcript_products([normal, moved], normals=[normal])
    assert result.groups("cdna") == result.groups("protein") == ((0, 1),)
    assert result.paths[0].novel_junctions == ()
    assert result.paths[1].novel_junctions == (10, 11)
    assert result.paths[1].product.evidence["sample"] == "other"


def test_errors_and_empty_predictions():
    tx = vps13b()
    normal = transcript_product(tx)
    assert compare_transcript_products([], normals=[normal]).paths == ()
    with pytest.raises(ValueError, match="normal"):
        compare_transcript_products([normal])
    with pytest.raises(ValueError, match="lengths"):
        compare_transcript_products([normal], normals=[normal], peptide_lengths=(0,))
    with pytest.raises(ValueError, match="reference"):
        other = replace(normal, transcript=cached_release(75).transcript_by_id(tx.id))
        compare_transcript_products([other], normals=[normal])
    with pytest.raises(ValueError, match="origin"):
        compare_transcript_products([replace(normal, cdna_sequence="AC")], normals=[normal])
    with pytest.raises(ValueError, match="Inserted"):
        compare_transcript_products(
            [replace(normal, evidence={**normal.evidence, "inserted_base_offsets": (5,)})], normals=[normal])
    for invalid in ([0], [1000], [1, 1], [True]):
        with pytest.raises(ValueError, match="exon"):
            transcript_product(tx, skip_exons=invalid)


def test_compare_products_command_on_same_exon_path(capsys):
    args = ["compare-products", "--release", "81", "--transcript", vps13b().id,
            "--variant", "8", "99013811", "C", "G", "--skip-exons", "3"]
    assert main(args) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["baseline"] == "same_exon_path"
    assert result["reference_isoforms"] == [vps13b().id]
    assert result["novel_junctions"] == []
    assert result["altered_protein_intervals"] == [[7, 8]]
    with pytest.raises(SystemExit):
        main(args + ["--germline-vcf", "normal.vcf"])


def test_compare_products_command(capsys):
    assert main(["compare-products", "--release", "81", "--transcript", vps13b().id,
                 "--skip-exons", "3", "--peptide-lengths", "9"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["novel_junctions"] == [258]
    assert result["hypothetical_skipped_exons"] == [3]
    assert len(result["peptides"]) == 8
    assert result["peptides"][-1]["sequence"] == "QDDHESCGS"
    assert result["peptides"][-1]["status"] == "shared"


def test_incomplete_normal_encodings_preserve_frame_and_are_not_protein_matches():
    tx = vps13b()
    normal = transcript_product(tx)
    skipped = transcript_product(tx, skip_exons=[3])
    # Two copies of the first junction window, in different forward frames.
    codons = skipped.cdna_sequence[234:261]
    fragment = RealizedTranscriptProduct(
        tx, "A" + codons + "T" + codons, None, evidence={"partial_sequence": True})
    result = compare_transcript_products([skipped], normals=[normal, fragment])
    first = result.paths[0].peptides[0]
    assert first.cdna_interval == (234, 261)
    assert first.ambiguous_junctions == (258,)
    assert first.junctions == ()
    assert first.normal_matches == ()
    assert first.possible_encodings == ((1, 1), (1, 29))
    assert first.ambiguity_reasons == ("incomplete_normal_protein",)
    assert first.status == "ambiguous"
    assert result.unresolved_normal_cdna == (1,)
    assert result.paths[0].peptides[1].possible_encodings == ()
    # An unknown sequence cannot supply negative evidence.
    missing = RealizedTranscriptProduct(tx, None, None)
    result = compare_transcript_products([skipped], normals=[normal, missing])
    assert result.unresolved_normal_cdna == (1,)
    assert result.paths[0].peptides[0].status == "ambiguous"


def test_split_codon_and_frameshift_support_intervals():
    tx = cached_release(81).transcript_by_id("ENST00000269305")
    product = transcript_product(tx, skip_exons=[3, 4])
    path, = compare_transcript_products([product], normals=[transcript_product(tx)]).paths
    crossing = [w for w in path.peptides if w.junctions]
    assert len(crossing) == 9
    for w in crossing:
        lo, hi = w.cdna_interval
        assert hi - lo == 27 and lo < 264 < hi and (264 - lo) % 3
        assert product.base_origins[263:265] == (("17", 7676521, "-"), ("17", 7675236, "-"))
    assert path.peptides[-1].cdna_interval[0] > 264
    assert path.peptides[-1].shifted_residues == ((0, 9),)
    assert crossing[0].novel_residues == ((8, 9),)


def normal_vcf(tmp_path, rows):
    from varcode import GermlineContext

    path = tmp_path / "normal.vcf"
    path.write_text(
        "##fileformat=VCFv4.3\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tN\n" +
        "".join(f"8\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT:PS\t{gt}\n"
                for pos, ref, alt, gt in rows))
    return GermlineContext.from_germline_vcf(path, genome=81, distinct=False)


@pytest.mark.parametrize("gt,copies", [
    ("0|1:8", {(99013811, 99013814), ()}),
    ("1|0:8", {(99013811,), (99013814,)}),
    ("1|0:9", {(99013811,), (99013814,), (), (99013811, 99013814)}),
    ("0/1:8", {(99013811,), (99013814,), (), (99013811, 99013814)}),
])
def test_germline_products_respect_slot_order_and_phase_sets(tmp_path, gt, copies):
    from varcode import germline_transcript_products

    tx = vps13b()
    ctx = normal_vcf(tmp_path, [(99013811, "C", "G", "0|1:8"), (99013814, "T", "C", gt)])
    paths = germline_transcript_products(tx, ctx, skip_exons=(3,))
    assert {tuple(v.start for v in p.evidence["variants"]) for p in paths} == copies
    for p in paths:
        assert p.evidence["phase_uncertain"] == (len(copies) == 4)
        assert p.evidence["sample"] == "N"
        assert p.junction_signature == (("8", 99013935, "8", 99096312),)
        for v in p.evidence["variants"]:
            assert p.cdna_sequence[tx.spliced_offset(v.start)] == v.alt


def test_germline_products_multiallelic_and_homozygous_calls(tmp_path):
    from varcode import germline_transcript_products

    ctx = normal_vcf(tmp_path, [(99013811, "C", "G,A", "1/2:."),
                                (99013814, "T", "C", "1/1:."), (99013816, "T", "A", "0/0:.")])
    tx = vps13b()
    paths = germline_transcript_products(tx, ctx)
    assert len(paths) == 2
    assert {p.cdna_sequence[133:137] for p in paths} == {"GAAC", "AAAC"}
    candidate = transcript_product(tx, variants=[Variant("8", 99013811, "C", "G", genome=81)])
    path, = compare_transcript_products([candidate], normals=paths).paths
    assert path.novel_bases == ((136, 137),)


def test_missing_phase_coverage_and_invalid_germline_are_explicit(tmp_path):
    from varcode import Completeness, GermlineContext, germline_transcript_products
    from varcode.errors import HypothesisLimitError

    tx = vps13b()
    with pytest.raises(ValueError, match="nonempty"):
        germline_transcript_products(tx, GermlineContext.empty())
    for gt in ("./1:.", "0/0/1:."):
        with pytest.raises(ValueError, match="haploid or diploid"):
            germline_transcript_products(tx, normal_vcf(tmp_path, [(99013811, "C", "G", gt)]))
    ctx = normal_vcf(tmp_path, [(99013811, "C", "G", "0/1:."), (99013814, "T", "C", "0/1:.")])
    with pytest.raises(HypothesisLimitError):
        germline_transcript_products(tx, replace(ctx, max_phase_hypotheses=2))
    with pytest.raises(ValueError, match="reference"):
        germline_transcript_products(tx, replace(ctx, reference_name="GRCh37"))
    with pytest.raises(ValueError, match="internal"):
        germline_transcript_products(tx, normal_vcf(tmp_path, [(99013935, "GG", "A", "0/1:.")]))
    normals = germline_transcript_products(tx, replace(ctx, completeness=Completeness.SPARSE))
    path, = compare_transcript_products([transcript_product(tx, skip_exons=[3])], normals=normals).paths
    assert path.ambiguous_junctions == (258,) and not path.novel_junctions
    assert all(w.status == "ambiguous" and "incomplete_germline" in w.ambiguity_reasons
               for w in path.peptides)


def test_compare_products_germline_cli_keeps_all_copies_and_junction_coordinates(tmp_path, capsys):
    normal_vcf(tmp_path, [(99013811, "C", "G", "0/1:.")])
    args = ["compare-products", "--release", "81", "--transcript", vps13b().id,
            "--skip-exons", "3", "--germline-vcf", str(tmp_path / "normal.vcf")]
    assert main(args) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["sample"] == "N" and result["germline_completeness"] == "sparse"
    assert len(result["normal_copies"]) == len(result["reference_isoforms"])
    assert sorted(len(p["variants"]) for p in result["paths"]) == [0, 1]
    for path in result["paths"]:
        assert path["junction_flanks"] == [
            {"cut": 258, "left": ["8", 99013935, "+"], "right": ["8", 99096312, "+"]}]
        assert path["peptides"][0]["cdna_interval"] == [234, 261]
        assert path["peptides"][0]["ambiguous_junctions"] == [258]


def test_whole_peptide_match_can_depend_on_phase_with_known_origins(tmp_path):
    from varcode import germline_transcript_products

    tx = vps13b()
    rows = [(99013811, "C", "G", "0/1:."), (99013814, "T", "C", "0/1:.")]
    normals = germline_transcript_products(tx, normal_vcf(tmp_path, rows))
    candidate, = [p for p in normals if len(p.evidence["variants"]) == 2]

    # The substitutions at residues 7 and 8 occur separately in one assignment
    # and together in the other. Only 9-mers spanning both depend on phase.
    for panel in (normals, normals[::-1]):
        path, = compare_transcript_products([candidate], normals=panel).paths
        assert not path.novel_residues and not path.ambiguous_residues
        assert [w.start for w in path.peptides] == list(range(8))
        for window in path.peptides:
            assert window.status == "ambiguous"
            assert window.ambiguity_reasons == ("uncertain_phase",)
            assert window.normal_matches == (panel.index(candidate),)

    # A jointly phased call establishes an exact match on a single copy.
    phased = [(pos, ref, alt, "0|1:8") for pos, ref, alt, _ in rows]
    known = germline_transcript_products(tx, normal_vcf(tmp_path, phased))
    assert not compare_transcript_products([candidate], normals=known).paths[0].peptides


def test_only_phase_dependent_peptide_matches_remain_ambiguous(tmp_path):
    from varcode import germline_transcript_products

    tx = vps13b()
    ctx = normal_vcf(tmp_path, [(99013811, "C", "G", "0/1:."), (99013814, "T", "C", "0/1:.")])
    normals = germline_transcript_products(tx, ctx)
    assert sorted(p.evidence["phase_assignment"] for p in normals) == [0, 0, 1, 1]
    candidate, = [p for p in normals if len(p.evidence["variants"]) == 2]
    # Unknown origins nominate two windows for comparison. Only the first
    # requires both substitutions on the same chromosome.
    positions = list(candidate.evidence["genomic_positions"])
    positions[133] = positions[245] = None
    supplied = replace(candidate, evidence={**candidate.evidence, "genomic_positions": tuple(positions)})
    path, = compare_transcript_products([supplied], normals=normals).paths
    hit = next(w for w in path.peptides if w.start == 3)
    assert len(hit.normal_matches) == 1
    assert hit.status == "ambiguous" and hit.ambiguity_reasons == ("uncertain_phase",)
    shared = next(w for w in path.peptides if w.start == 41)
    assert shared.status == "shared" and len(shared.normal_matches) == 4


def test_repeated_genotypes_do_not_duplicate_or_conceal_edits(tmp_path):
    from varcode import GenotypeConflictError, germline_transcript_products

    tx = vps13b()
    rows = [(99013811, "C", "G", "0/1:."), (99013811, "C", "G", "1/0:.")]
    paths = germline_transcript_products(tx, normal_vcf(tmp_path, rows))
    assert sorted(len(p.evidence["variants"]) for p in paths) == [0, 1]
    with pytest.raises(GenotypeConflictError):
        germline_transcript_products(tx, normal_vcf(tmp_path, rows + [(99013811, "C", "G", "0/0:.")]))


def test_inherited_peptide_comparison_leaves_ordinary_dna_effect_unchanged(tmp_path):
    from varcode import germline_transcript_products

    tx = vps13b()
    variant = Variant("8", 99013811, "C", "G", genome=81)
    ctx = normal_vcf(tmp_path, [(99013811, "C", "G", "1/1:.")])
    candidate = transcript_product(tx, variants=[variant])
    panels = ([transcript_product(tx)], germline_transcript_products(tx, ctx))
    reference, patient = (compare_transcript_products([candidate], normals=panel).paths[0]
                          for panel in panels)
    assert reference.novel_residues == ((7, 8),)
    assert reference.peptides[0].novel_residues == ((7, 8),)
    assert patient.novel_residues == () and not patient.peptides
    effect, = [e for e in variant.effects() if e.transcript.id == tx.id]
    assert effect.short_description == "p.P8R"
    assert effect.mutant_protein_sequence == candidate.protein_sequence
