"""Allele-only and genotype-bearing regressions for unsupported LOH claims."""

import pytest
from pyensembl import cached_release

from varcode import (
    Completeness, EffectCollection, GermlineAlleleOverlap, GermlineContext,
    Variant, detect_germline_overlap,
)
from varcode.effects import Substitution
from varcode.transcript_model import predict_transcript_model_effect


@pytest.fixture
def allele():
    return Variant("7", 117531101, "T", "C", genome=81)


@pytest.mark.parametrize("normal_gt,tumor_gt", [("0/1", "0/1"), ("1/1", "1/1"), ("0/1", "1/1")])
def test_genotype_calls_do_not_manufacture_loh(allele, normal_gt, tumor_gt, tmp_path):
    # Fixture construction is shipped with the test, including both genotypes.
    path = tmp_path / "paired.vcf"
    path.write_text(
        '##fileformat=VCFv4.2\n##reference=GRCh38\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOR\n'
        f'7\t117531101\t.\tT\tC\t.\tPASS\t.\tGT\t{normal_gt}\t{tumor_gt}\n')
    context = GermlineContext.from_multi_sample_vcf(
        str(path), sample="NORMAL", completeness=Completeness.COMPLETE)
    effect = next(e for e in allele.effects(germline=context)
                  if e.transcript_id == "ENST00000003084")
    assert isinstance(effect, GermlineAlleleOverlap)
    assert effect.is_germline_overlap
    assert effect.is_loh is None and effect.loh_status == "not_assessed"
    assert effect.modifies_coding_sequence is False
    assert effect.modifies_protein_sequence is False
    assert effect.mutant_protein_sequence is None
    restored = EffectCollection.from_json(EffectCollection([effect]).to_json())[0]
    assert restored.is_germline_overlap and restored.is_loh is None


def test_missing_genotype_still_only_establishes_overlap(allele):
    context = GermlineContext.from_variants([allele])
    effects = allele.effects(germline=context)
    assert effects
    assert all(isinstance(e, GermlineAlleleOverlap) for e in effects)
    assert all(e.is_loh is None for e in effects)


def test_cftr_baseline_uses_only_the_called_allele(tmp_path):
    path = tmp_path / "normal.vcf"
    path.write_text(
        '##fileformat=VCFv4.2\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\n'
        '7\t117531100\t.\tT\tA\t.\tPASS\t.\tGT\t0/0\n'
        '7\t117531101\t.\tT\tG,C\t.\tPASS\t.\tGT\t2|2\n')
    ctx = GermlineContext.from_germline_vcf(path, genome=81)
    somatic = Variant("7", 117531100, "T", "A", genome=81)
    effect = somatic.effect_on_transcript(
        cached_release(81).transcript_by_id("ENST00000003084"), germline=ctx)
    assert isinstance(effect, Substitution)
    assert effect.short_description == "p.S159T"


def test_overlap_requires_matching_build_and_alleles(allele):
    assert detect_germline_overlap(allele, [allele])
    for kwargs in ({"genome": 75}, {"alt": "G"}, {"ref": "A"}, {"start": 117531102}):
        args = dict(contig="7", start=117531101, ref="T", alt="C", genome=81)
        args.update(kwargs)
        assert not detect_germline_overlap(allele, [Variant(**args)])


def test_mixed_group_does_not_apply_inherited_allele_twice(allele):
    transcript = cached_release(81).transcript_by_id("ENST00000003084")
    novel = Variant("7", 117531100, "T", "A", genome=81)
    effect = predict_transcript_model_effect(
        (novel, allele), transcript, germline_variants=(allele,))
    assert isinstance(effect, Substitution)
    assert effect.short_description == "p.S159T"
    outcome, = effect.candidates[0].outcomes
    assert outcome.hypothesis.phase == ((allele, "cis"),)
    assert outcome.baseline.protein_sequence[158] == "S"
    assert outcome.mutant.protein_sequence[158] == "T"


def test_phase_conflicts_use_the_same_local_edit_for_both_formats(allele):
    from varcode import parse_symbolic_alt
    from varcode.germline import partition_germline_by_phase
    from varcode.germline_conflicts import has_cis_conflict

    literal = Variant("7", 117531103, "ATC", "", genome=81)
    symbolic = parse_symbolic_alt("7", 117531102, "N", "<DEL>", {"END": 117531105}, genome=81)
    snv = Variant("7", 117531105, "C", "T", genome=81)
    assert not has_cis_conflict([literal, symbolic])
    for deletion in (literal, symbolic):
        phase = partition_germline_by_phase(allele, [deletion, snv])
        assert {h.cis for h in phase.hypotheses()} == {(deletion,), (snv,)}
