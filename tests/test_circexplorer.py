import pytest

from varcode import (
    MutantTranscript, Variant, effect_from_json, effect_to_json, import_circexplorer,
    make_rna_outcome, transcript_consequence,
)
from varcode.effects import Unresolved

# Constructed native rows using the exact exon boundaries of Ensembl release 81.
TP53 = ("chr17\t7673700\t7674290\tcircular_RNA/4\t0\t-\t7673700\t7673700\t0,0,0\t"
        "2\t137,110\t0,480\t4\tcircRNA\tTP53\tENST00000269305\t8,7\tNone|None")
CFTR = ("chr7\t117530898\t117534365\tcircular_RNA/3\t0\t+\t117530898\t117530898\t0,0,0\t"
        "2\t216,90\t0,3377\t3\tcircRNA\tCFTR\tENST00000003084\t4,5\tNone|None")


def test_backsplice_retains_every_matching_isoform_without_dna_or_translation():
    models = import_circexplorer(TP53, genome=81)
    assert len(models) > 1
    assert len({m.reference_transcript.id for m in models}) == len(models)
    for model in models:
        assert model.evidence["read_count"] == 4
        assert model.evidence["backsplice"] == ("17", 7673701, 7674290, "-")
        assert model.evidence["record"] == TP53
        assert len(model.cdna_sequence) == 247
        assert model.mutant_protein_sequence is None
    restored = MutantTranscript.from_json(models[0].to_json())
    assert restored.evidence == models[0].evidence
    assert restored.reference_transcript.id == "ENST00000269305"
    v = Variant("17", 7674220, "C", "T", genome=81)
    product = transcript_consequence(restored, variants=[v]).paths[0].product
    assert product.cdna_sequence[70] == "A"
    assert product.base_origins[109:111] == (("17", 7674181, "-"), ("17", 7673837, "-"))
    assert product.evidence["source_path"].evidence["backsplice"] == restored.evidence["backsplice"]
    assert product.protein_sequence is None


def test_backsplice_and_dna_remain_separate_in_effect_archive():
    model = import_circexplorer(CFTR, genome=81)[0]
    assert model.evidence["backsplice"] == ("7", 117534365, 117530899, "+")
    assert len(model.cdna_sequence) == 306
    somatic = Variant("7", 117531100, "T", "A", genome=81)
    inherited = Variant("7", 117534280, "T", "G", genome=81)
    effect = somatic.effect_on_transcript(model.reference_transcript)
    uncertain = Unresolved(somatic, model.reference_transcript, "backsplice")
    uncertain.mutant_transcript = model
    effect.add_candidates([make_rna_outcome(uncertain, source=model.annotator_name, extra_evidence=model.evidence)])
    restored = effect_from_json(effect_to_json(effect))
    assert restored.short_description == "p.L159M"
    candidate = restored.candidates[-1]
    assert candidate.source == "CIRCexplorer2" and candidate.probability is None
    observed = candidate.effect.mutant_transcript
    assert observed.evidence == model.evidence
    assert observed.cdna_sequence == model.cdna_sequence
    assert [s.length for s in observed.reference_segments] == [216, 90]
    product = transcript_consequence(observed, variants=[somatic], germline_variants=[inherited]).paths[0].product
    assert product.cdna_sequence[201] == "A"
    assert product.cdna_sequence[220] == "G"
    assert product.evidence["germline_variants"] == (inherited,)
    assert product.protein_sequence is None


@pytest.mark.parametrize("bad", [
    TP53.replace("circRNA", "ciRNA"), TP53.replace("137,110", "137,111"),
    TP53.replace("8,7", "7,8"), TP53.replace("0,480", "0,481"),
    TP53.replace("chr17", "chr7"), TP53.replace("TP53", "CFTR"), TP53.replace("137,110", "136,110"),
])
def test_incompatible_backsplice_is_explicit(bad):
    with pytest.raises(ValueError):
        import_circexplorer(bad, genome=81)
