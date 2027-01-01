"""Proposed translation start sites on DNA-predicted products, GRCh38 Ensembl 81."""

from dataclasses import replace

import pytest
from pyensembl import cached_release

from varcode import (
    StructuralVariant, Variant, compare_transcript_products, iter_transcript_outcomes, parse_symbolic_alt,
    product_coordinate_map, compare_translation_start_sites, translation_start_sites,
)
from varcode.effects import StartLoss

from .test_created_orfs import host, product


def test_mlh1_start_loss_retains_both_proposed_downstream_products():
    # https://pmc.ncbi.nlm.nih.gov/articles/PMC4041856/ (c.1A>G)
    genome = cached_release(81)
    tx = genome.transcript_by_id("ENST00000231790")
    effect = Variant("3", 36993548, "A", "G", genome=genome).effect_on_transcript(tx)
    (outcome, path), = iter_transcript_outcomes(effect)
    assert isinstance(effect, StartLoss)
    assert outcome is path[-1].outcomes[0]
    ref, alt = outcome.baseline, outcome.mutant
    assert ref.cdna_sequence[216:219] == "ATG"
    assert alt.cdna_sequence[216:219] == "GTG" and not alt.start_codon_present
    offsets = product_coordinate_map(ref, alt)
    assert offsets[216:219] == ((216,), (217,), (218,))
    with pytest.raises(ValueError, match="initiation codon"):
        alt.translate_from(216)
    residual = alt.translate_from(216, start_codon="GTG")
    assert residual.protein_sequence == ref.protein_sequence
    short, long = (alt.translate_from(216 + c - 1) for c in (89, 103))
    assert short.protein_sequence == "MLSKR"
    assert long.protein_sequence == tx.protein_sequence[34:]
    assert len(long.protein_sequence) == 722
    assert short.cdna_sequence is long.cdna_sequence is alt.cdna_sequence
    assert short.evidence["stop_codon_offset"] == 319
    assert long.evidence["stop_codon_offset"] == 2484
    assert long.evidence["conditional_translation"]
    assert alt.evidence["start_codon_offset"] == 216
    comparison = compare_translation_start_sites(ref, alt)
    assert comparison.lost_annotated_start.alt_codon == "GTG"
    assert comparison.pair_for_alt(304).alt_candidate.aa_length == 5
    assert comparison.leading_initiation.primary_offset == comparison.frame_preserving.best_offset == 318
    assert comparison.alternate.transcript.provenance == "varcode.dna"
    assert comparison.canonical_output.fold_change is None
    assert comparison.alternate.translate(comparison.alternate.candidate_at(318)) == long.protein_sequence
    assert isinstance(effect, StartLoss) and not alt.start_codon_present
    diff, = compare_transcript_products([long], normals=[ref]).paths
    assert not diff.novel_residues and not diff.shifted_residues


def test_brca2_skip_is_one_hypothesis_and_moves_both_candidate_sites():
    # c.67+3A>G. The c.323 and c.370 starts survive the loss of exon 2.
    genome = cached_release(81)
    tx = genome.transcript_by_id("ENST00000380152")
    effect = Variant("13", 32316530, "A", "G", genome=genome).effect_on_transcript(tx)
    pairs = [o for o, _ in iter_transcript_outcomes(effect)]
    assert any(o.mutant.cdna_sequence == tx.sequence for o in pairs)
    missing = next(o for o in pairs if o.mutant.cdna_sequence is None)
    with pytest.raises(ValueError, match="cDNA"):
        product_coordinate_map(missing.baseline, missing.mutant)
    skip, = [o for o in pairs if isinstance(o.effect, StartLoss)]
    assert skip.hypothesis.splice_plan is not None
    assert skip.mutant.evidence["start_codon_offset"] is None
    offsets = product_coordinate_map(skip.baseline, skip.mutant)
    assert (233,) not in offsets
    assert offsets[449] == (233 + 322,)
    assert offsets[496] == (233 + 369,)
    assert len(skip.mutant.translate_from(449).protein_sequence) == 12
    long = skip.mutant.translate_from(496)
    assert long.protein_sequence == tx.protein_sequence[123:]
    assert len(long.protein_sequence) == 3295
    comparison = compare_translation_start_sites(skip.baseline, skip.mutant)
    assert comparison.lost_annotated_start.status == "lost_deleted"
    assert comparison.leading_initiation.primary_offset == 449
    assert comparison.frame_preserving.best_offset == 496
    assert comparison.alternate.transcript.junction_offsets[0] == tx.exons[0].end - tx.exons[0].start + 1
    for pos in (449, 496):
        site = comparison.pair_for_alt(pos)
        assert site.route_changed and site.noderer_delta.delta == 0
    rows = list(translation_start_sites(effect))
    assert {r.path_index for r in rows} == set(range(len(pairs)))
    missing_rows = [r for r in rows if r.status == "unavailable"]
    assert len(missing_rows) == 2
    assert all(r.reason == "missing_transcript_sequence" and r.canonical_output is None for r in missing_rows)


def test_brca1_frameshift_changes_the_first_stop_and_retains_downstream_starts():
    # c.68_69delAG. Met128 and Met297 are distinct hypotheses.
    # https://pmc.ncbi.nlm.nih.gov/articles/PMC4966309/
    genome = cached_release(81)
    tx = genome.transcript_by_id("ENST00000357654")
    effect = Variant("17", 43124028, "CT", "", genome=genome).effect_on_transcript(tx)
    (outcome, _), = iter_transcript_outcomes(effect)
    ref, alt = outcome.baseline, outcome.mutant
    offsets = product_coordinate_map(ref, alt)
    assert alt.evidence["start_codon_offset"] == ref.evidence["start_codon_offset"] == 119
    assert offsets[119:122] == ((119,), (120,), (121,))
    short = alt.translate_from(119)
    assert short.protein_sequence == effect.mutant_protein_sequence
    assert len(short.protein_sequence) == 38
    assert short.evidence["stop_codon_offset"] == 233
    site = next(s for s in translation_start_sites(effect) if s.alt_start == 119)
    assert site.status == "retained" and site.stop_changed and site.alt_stop == 233
    assert site.alt_aa_length == 38 and site.alt_start_bases == site.ref_start_bases
    assert site.alt_stop_bases != site.ref_stop_bases
    assert all(base.endswith(":-") for base in site.alt_stop_bases.split("|"))
    assert ref.translate_from(119).evidence["stop_codon_offset"] == 119 + 3 * len(tx.protein_sequence)
    for methionine, start in [(128, 498), (297, 1005)]:
        assert offsets[start] == (start + 2,)
        assert alt.translate_from(start).protein_sequence == tx.protein_sequence[methionine - 1:]
        assert alt.base_origins[start] == ref.base_origins[start + 2]
        assert alt.base_origins[start][2] == "-"


@pytest.mark.parametrize("position,ref,alt,changed", [
    (36993545, "A", "T", False),  # -3 in the initiation context
    (36993551, "T", "G", True),   # +4 also changes the next codon
])
def test_fast_path_preserves_leader_and_coding_changes(position, ref, alt, changed):
    genome = cached_release(81)
    tx = genome.transcript_by_id("ENST00000231790")
    v = Variant("3", position, ref, alt, genome=genome)
    effect = v.effect_on_transcript(tx)
    (outcome, path), = iter_transcript_outcomes(effect)
    assert path[-1].effect is effect
    assert outcome.baseline.cdna_sequence == tx.sequence
    assert outcome.mutant.cdna_sequence[216 + position - 36993548] == alt
    assert (outcome.mutant.protein_sequence != outcome.baseline.protein_sequence) == changed
    assert outcome.mutant.evidence["start_codon_offset"] == 216
    site = next(s for s in translation_start_sites(effect) if s.ref_start == 216)
    assert site.kozak_changed and site.coding_flank_changed == changed
    assert site.noderer_delta != 0 and site.frame_start == 216
    if changed:
        assert site.canonical_output == "unknown"


def test_tmprss2_erg_start_in_partner_leaves_the_join_untranslated():
    # https://pmc.ncbi.nlm.nih.gov/articles/PMC3589450/ uses exon 4 for
    # the 218-base ERG exon numbered 2 in this Ensembl transcript.
    genome = cached_release(81)
    five = genome.transcript_by_id("ENST00000332149")
    three = genome.transcript_by_id("ENST00000288319")
    v = parse_symbolic_alt("21", 41507581, "N", "]21:38446121]N", genome=genome)
    alternatives = list(iter_transcript_outcomes(v.effect_on_transcript(five)))
    assert len(alternatives) > 1
    fusion, = [o for o, _ in alternatives if o and o.effect.partner_transcript.id == three.id]
    assert fusion.baseline.cdna_sequence == five.sequence
    p = fusion.mutant
    assert p.base_origins[78:80] == (("21", 41508081, "-"), ("21", 38445621, "-"))
    start = 79 + 78
    translated = p.translate_from(start)
    assert translated.protein_sequence.startswith("MTASSSSD")
    assert translated.base_origins[start] == ("21", 38445543, "-")
    assert translated.evidence["stop_codon_offset"] == 1498
    assert not p.protein_sequence
    comparison = compare_translation_start_sites(fusion.baseline, p)
    assert 79 in comparison.alternate.transcript.junction_offsets
    assert comparison.leading_initiation.primary_offset == start
    assert comparison.pair_for_alt(start).alt_candidate.stop_offset == 1498


def test_origin_lookup_distinguishes_repeated_inserted_and_unknown_bases():
    tx = host("ATGAAATAA")
    ref = product(tx, tx.sequence)
    origins = ref.base_origins
    twice = product(tx, tx.sequence * 2, origins * 2)
    assert product_coordinate_map(twice, ref)[1] == (1, 10)
    inserted = product(tx, "ACTGAAATAA", (origins[0], None, *origins[1:]), inserted_base_offsets=(1,))
    assert product_coordinate_map(ref, inserted)[:3] == ((0,), (), (1,))
    assert product_coordinate_map(inserted, inserted)[1] == (1,)
    unknown = product(tx, inserted.cdna_sequence, inserted.base_origins)
    assert product_coordinate_map(ref, unknown)[1] is None
    clipped = replace(ref, evidence={**ref.evidence, "partial_sequence": True})
    assert product_coordinate_map(clipped, inserted)[1] is None
    assert product_coordinate_map(clipped, inserted)[2] == (1,)
    with pytest.raises(ValueError, match="ambiguous_base_origin"):
        compare_translation_start_sites(twice, ref)
    with pytest.raises(ValueError, match="ambiguous_base_origin"):
        compare_translation_start_sites(ref, unknown)
    assert compare_translation_start_sites(ref, twice).coordinate_map.map_ref_to_all_alts(1) == (1, 10)


def test_join_and_inserted_start_keep_three_individual_origins():
    tx = host("ACCCTGAAATAA")
    ref = product(tx, tx.sequence)
    origins = ref.base_origins
    joined = product(tx, "ATGAAATAA", (origins[0], *origins[4:]))
    inserted = product(tx, "ATGAAATAA", (origins[0], None, *origins[5:]), inserted_base_offsets=(1,))
    assert joined.translate_from(0).protein_sequence == inserted.translate_from(0).protein_sequence == "MK"
    assert product_coordinate_map(ref, joined)[:3] == ((0,), (4,), (5,))
    assert product_coordinate_map(ref, inserted)[:3] == ((0,), (), (5,))
    for mutant in (joined, inserted):
        site = compare_translation_start_sites(ref, mutant).pair_for_alt(0)
        assert site.start_gained and site.origin_kind == "crosses_join"
        assert site.alt_candidate.stop_offset == 6


def test_explicit_start_requires_a_complete_sense_triplet_and_preserves_code():
    seq = "ATGTGATAA"
    for table, expected in ((1, "M"), (2, "MW")):
        p = product(host(seq, table=table), seq)
        result = p.translate_from(0)
        assert result.protein_sequence == expected
        assert result.evidence["translation_table"] == table
        assert result.evidence["stop_codon_offset"] == 3 * len(expected)
        site = compare_translation_start_sites(p, p).pair_for_alt(0)
        assert site.alt_candidate.stop_offset == result.evidence["stop_codon_offset"]
        if table == 2:
            assert site.noderer_delta.delta is None
        with pytest.raises(ValueError, match="stop"):
            p.translate_from(6, start_codon="TAA")
        with pytest.raises(ValueError, match="triplet"):
            p.translate_from(-1)
    partial = product(host("ATGAAA"), "ATGAAA", partial_sequence=True).translate_from(0)
    assert partial.evidence["partial_sequence"]
    assert partial.evidence["stop_codon_offset"] is None
    assert partial.evidence["protein_completeness"] == "partial_end"
    with pytest.raises(ValueError, match="Ambiguous"):
        product(host("ATGNNN"), "ATGNNN").translate_from(0)


def test_mapping_requires_consistent_annotations_and_origin_counts():
    reference = product(host("ATGTAA"), "ATGTAA")
    other = product(host("ATGTAA"), "ATGTAA")
    other.transcript.genome.metadata["annotation_version"] = "2"
    with pytest.raises(ValueError, match="reference and annotation"):
        product_coordinate_map(reference, other)
    with pytest.raises(ValueError, match="one origin"):
        product_coordinate_map(reference, replace(reference, evidence={"base_origins": ()}))


def test_hr_loses_the_inhibitory_u2hr_start_on_reverse_strand():
    # Wen et al., PMID 19122663. U2HR 2T>C.
    g = cached_release(81)
    tx = g.transcript_by_id("ENST00000381418")
    effect = Variant("8", 22130707, "A", "G", genome=g).effect_on_transcript(tx)
    site, = [s for s in translation_start_sites(effect) if s.ref_start == 1160]
    assert (site.ref_codon, site.alt_codon, site.ref_aa_length) == ("ATG", "ACG", 34)
    assert site.start_lost and site.canonical_output == "increased"
    assert site.ref_start_bases == "8:22130708:-|8:22130707:-|8:22130706:-"


def test_hpr_gained_aug_and_upstream_stop_shift_have_conflicting_effects():
    # Plassmeyer et al., PMC12859497. Retain the two distinct mechanisms.
    g = cached_release(81)
    tx = g.transcript_by_id("ENST00000356967")
    effect = Variant("16", 72073929, "C", "T", genome=g).effect_on_transcript(tx)
    (pair, _), = iter_transcript_outcomes(effect)
    result = compare_translation_start_sites(pair.baseline, pair.mutant)
    assert result.pair_for_alt(68).start_gained
    previous = result.pair_for_ref(27)
    assert previous.stop_changed and previous.alt_candidate.stop_offset == 69
    assert result.canonical_output.direction == "unknown"
    assert "multiple_conflicting_mechanisms" in result.canonical_output.mechanisms


def test_nsd2_gained_aug_and_clipped_unannotated_leader():
    # Short leader in Plassmeyer et al., PMC12859497, excludes the main start.
    g = cached_release(81)
    tx = g.transcript_by_id("ENST00000382888")
    effect = Variant("4", 1952809, "G", "A", genome=g).effect_on_transcript(tx)
    (pair, _), = iter_transcript_outcomes(effect)
    result = compare_translation_start_sites(pair.baseline, pair.mutant)
    gained = result.pair_for_alt(184)
    assert gained.start_gained and (gained.ref_codon, gained.alt_codon) == ("GTG", "ATG")
    fragment = slice(73, 223)
    ref, alt = [product(tx, p.cdna_sequence[fragment], p.base_origins[fragment],
                        five_prime_complete=False, three_prime_complete=False)
                for p in (pair.baseline, pair.mutant)]
    clipped = compare_translation_start_sites(ref, alt)
    assert clipped.alternate.transcript.five_prime_complete is False
    assert clipped.reference.transcript.cds_start is None
    assert clipped.leading_initiation.uncertain_access
    assert clipped.canonical_output.direction == "unknown"
    assert clipped.pair_for_alt(111).start_gained


def test_existing_site_imports_and_saved_rows_match_the_new_names():
    import pickle
    from varcode import InitiationSite, TranslationStartSite, compare_initiation, initiation_sites

    genome = cached_release(81)
    tx = genome.transcript_by_id("ENST00000231790")
    effect = Variant("3", 36993548, "A", "G", genome=genome).effect_on_transcript(tx)
    (pair, _), = iter_transcript_outcomes(effect)
    old = compare_initiation(pair.baseline, pair.mutant)
    assert old == compare_translation_start_sites(pair.baseline, pair.mutant)
    rows = list(translation_start_sites(effect))
    assert list(initiation_sites(effect)) == rows
    # Protocol 0 global reference used by existing pickles of site records.
    old_type = pickle.loads(b"cvarcode.initiation\nInitiationSite\n.")
    assert old_type is InitiationSite is TranslationStartSite
    assert old_type(*rows[0]) == rows[0]


def test_translation_start_sites_csv_links_each_retained_effect_and_preserves_default_annotation(tmp_path):
    import csv
    from varcode.cli.effects_script import main

    args = ["--genome", "GRCh38:81", "--variant", "3", "36993548", "A", "G"]
    normal, reported, sites = [tmp_path / f"{name}.csv" for name in ("normal", "reported", "sites")]
    main([*args, "--output-csv", str(normal)])
    main([*args, "--output-csv", str(reported), "--translation-start-sites-csv", str(sites)])
    with normal.open() as f, reported.open() as g:
        effects = list(csv.DictReader(f))
        assert effects == list(csv.DictReader(g))
    with sites.open() as f:
        rows = list(csv.DictReader(f))
    assert "ref_titer_context" not in rows[0] and "score_deltas" not in rows[0]
    assert {int(r["effect_index"]) for r in rows} == set(range(len(effects)))
    expected = next(i for i, e in enumerate(effects) if e["transcript_id"] == "ENST00000231790")
    site, = [r for r in rows if int(r["effect_index"]) == expected and r["ref_start"] == "216"]
    assert site["effect"] == "StartLoss" and site["start_lost"] == "True"
    assert site["leading_start"] == "318" and site["noderer_delta"] == ""
    previous = tmp_path / "previous.csv"
    main([*args, "--output-csv", str(reported), "--initiation-csv", str(previous)])
    assert previous.read_bytes() == sites.read_bytes()
    with pytest.raises(SystemExit):
        main([*args, "--output-csv", str(normal), "--translation-start-sites-csv", str(normal)])


def test_titer_csv_preserves_paired_units_missing_scores_and_model_conflicts(tmp_path, monkeypatch):
    import csv
    from orfdata import translation_initiation
    from varcode.cli.effects_script import main

    # Replay MLH1 scores from the 505e01a ensemble without distributing weights.
    loads = []

    def load_scorer(*, weights_dir, download):
        loads.append((weights_dir, download))

        def score(sequence, offset, codon, translation_table):
            if offset == 216 and codon == "GTG":
                return translation_initiation.SiteScore(
                    "titer_context", None, "titer_context_score",
                    applicable=False, unavailable_reason="non_aug_codon",
                )
            values = {216: 0.899072, 304: 0.595583 if sequence[216] == "G" else 0.455943, 318: 0.271155}
            if offset in values and codon == "ATG":
                return translation_initiation.SiteScore("titer_context", values[offset], "titer_context_score")

        return score

    monkeypatch.setattr(translation_initiation, "titer_site_scorer", load_scorer)
    sites = tmp_path / "sites.csv"
    main(["--genome", "GRCh38:81", "--variant", "3", "36993548", "A", "G",
          "--translation-start-sites-csv", str(sites), "--output-csv", str(tmp_path / "effects.csv"),
          "--titer-weights-dir", str(tmp_path)])
    assert loads == [(tmp_path, False)]
    with sites.open() as stream:
        rows = {r["alt_start"]: r for r in csv.DictReader(stream) if r["transcript_id"] == "ENST00000231790"}
    lost, short, long = (rows[str(pos)] for pos in (216, 304, 318))
    assert lost["ref_titer_context"] == "0.899072"
    assert lost["alt_titer_context"] == lost["titer_context_delta"] == ""
    assert lost["titer_unavailable_reason"] == "codon_changed"
    assert short["alt_noderer"] == "51" and long["alt_noderer"] == "92"
    assert float(short["titer_context_delta"]) == pytest.approx(0.139640)
    assert float(long["titer_context_delta"]) == 0
    assert long["selection_status"] == "unresolved_alternatives" and long["leading_start"] == ""
    assert long["frame_start"] == "318" and "titer_context" in long["model_conflicts"]


def test_titer_requires_site_output_and_verifies_weights_before_writing(tmp_path, capsys):
    from varcode.cli.effects_script import main

    args = ["--variant", "3", "36993548", "A", "G"]
    with pytest.raises(SystemExit):
        main([*args, "--titer-download"])
    assert "requires --translation-start-sites-csv" in capsys.readouterr().err
    sites = tmp_path / "sites.csv"
    sites.write_text("previous results")
    (tmp_path / "bestmodel_0.hdf5").write_bytes(b"truncated")
    with pytest.raises(SystemExit):
        main([*args, "--translation-start-sites-csv", str(sites), "--titer-weights-dir", str(tmp_path)])
    assert "bestmodel_0" in capsys.readouterr().err
    assert sites.read_text() == "previous results"


def test_local_titer_ensemble_brca2_unchanged_context_and_changed_route():
    from orfdata.translation_initiation import titer_site_scorer

    pytest.importorskip("h5py")
    try:
        scorer = titer_site_scorer()
    except FileNotFoundError:
        pytest.skip("No local TITER weights")
    genome = cached_release(81)
    tx = genome.transcript_by_id("ENST00000380152")
    effect = Variant("13", 32316530, "A", "G", genome=genome).effect_on_transcript(tx)
    rows = {r.alt_start: r for r in translation_start_sites(effect, extra_scorers=(scorer,)) if r.effect == "StartLoss"}
    for offset, expected in ((449, 0.222911), (496, 0.325485)):
        site = rows[offset]
        score = site.score_delta("titer_context")
        assert score.units == "titer_context_score"
        assert score.ref_value == pytest.approx(expected, abs=1e-5)
        assert score.alt_value == pytest.approx(score.ref_value, abs=1e-6)
        assert site.route_changed and site.frame_start == 496
        assert site.model_conflicts == (
            "experimental_model_conflict:noderer2014_favors_449_vs_titer_context_favors_496",
        )
        assert site.leading_start == 449


def test_unsupported_genetic_code_does_not_silently_use_standard():
    seq = "ATGTGATAA"
    p = product(host(seq, table=4), seq)
    with pytest.raises(ValueError, match="unsupported_genetic_code"):
        compare_translation_start_sites(p, p)


def test_translation_starts_imports_without_orfdata_deprecation_warning():
    import os
    import subprocess
    import sys
    from pathlib import Path

    repo_root = str(Path(__file__).resolve().parents[1])
    env = dict(os.environ)
    env["PYTHONPATH"] = (
        f"{repo_root}{os.pathsep}{env['PYTHONPATH']}" if env.get("PYTHONPATH") else repo_root
    )
    code = (
        "import warnings\n"
        "with warnings.catch_warnings(record=True) as caught:\n"
        "    warnings.simplefilter('always', DeprecationWarning)\n"
        "    import varcode.translation_starts\n"
        "    import varcode.cli.effects_script\n"
        "bad = [str(w.message) for w in caught if 'orfdata.models' in str(w.message)]\n"
        "assert not bad, bad\n"
    )
    proc = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr


def test_loss_of_all_exons_has_an_empty_product_instead_of_a_missing_sequence():
    genome = cached_release(81)
    tx = genome.transcript_by_id("ENST00000231790")
    deletion = StructuralVariant("3", tx.start - 15, "DEL", end=tx.end + 15, genome=genome)
    row, = translation_start_sites(deletion.effect_on_transcript(tx))
    assert row.effect == "ExonLoss"
    assert row.status == "unavailable" and row.reason == "empty_mutant_sequence"
    assert row.leading_start is None and row.canonical_output is None
