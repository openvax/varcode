"""Mapped comparisons on real GRCh38 transcripts, Ensembl 81."""

from dataclasses import replace
import json

from pyensembl import cached_release
import pytest

from varcode import (
    EffectCollection, RealizedTranscriptProduct, Variant, compare_transcript_products,
    parse_symbolic_alt, predict_transcript_model_effect, transcript_product,
)
from varcode.cli.main import main


def vps13b():
    return cached_release(81).transcript_by_id("ENST00000357162")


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
    assert len(path.peptides) == 8
    assert all(w.junctions == (258,) for w in path.peptides)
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


def test_compare_products_command(capsys):
    assert main(["compare-products", "--release", "81", "--transcript", vps13b().id,
                 "--skip-exons", "3", "--peptide-lengths", "9"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["novel_junctions"] == [258]
    assert result["hypothetical_skipped_exons"] == [3]
    assert len(result["peptides"]) == 8
    assert result["peptides"][-1]["sequence"] == "QDDHESCGS"
    assert result["peptides"][-1]["status"] == "shared"
