"""External transcript interpretations remain distinct from computed effects."""

import json
from pathlib import Path

import pytest

from varcode import EffectCollection, Variant, import_vep_json
from varcode.effects import Unresolved

RECORD = (Path(__file__).parent / "data/real_callers/vep_tp53.jsonl").read_text()


def test_vep_import_reverse_strand_two_transcripts_and_native_scores():
    variant = Variant("17", 7674220, "C", "T", genome=81)
    imported = import_vep_json(variant, RECORD, release=81)
    restored = EffectCollection.from_json(imported.to_json())
    assert restored.annotator == "ensembl.vep"
    assert [e.transcript_id for e in restored] == ["ENST00000269305", "ENST00000504290"]
    for index, effect in enumerate(restored):
        assert isinstance(effect, Unresolved)
        candidate, = effect.candidates
        assert candidate.source == "ensembl.vep" and candidate.effect is effect
        assert candidate.probability is None and candidate.evidence["evidence_kind"] == "external_annotation"
        assert candidate.evidence["record"] == RECORD and candidate.evidence["row_index"] == index
        row = candidate.evidence["transcript_consequence"]
        assert row["sift_score"] == 0.02 and row["protein_start"] == (248, 116)[index]
        assert row["consequence_terms"] == ["missense_variant"]
        independent = variant.effect_on_transcript(effect.transcript)
        assert independent.short_description == ("p.R248Q", "p.R116Q")[index]


@pytest.mark.parametrize("changes", [
    {"gene_id": "ENSG00000001626"}, {"transcript_id": "ENST00000003084"},
    {"strand": 1}, {"cdna_start": 624}, {"protein_end": 248}, {"amino_acids": "R/L"},
    {"codons": "CGT/CAT"}, {"variant_allele": "A"}, {"consequence_terms": []},
])
def test_incompatible_second_vep_row_rejects_whole_record(changes):
    record = json.loads(RECORD)
    record["transcript_consequences"][1].update(changes)
    with pytest.raises(ValueError):
        import_vep_json(Variant("17", 7674220, "C", "T", genome=81), json.dumps(record), release=81)


def test_vep_rejects_assembly_allele_and_reference_inconsistencies():
    variant = Variant("17", 7674220, "C", "T", genome=81)
    for data in ({"assembly_name": "GRCh37"}, {"allele_string": "A/T"}, {"end": 7674221},
                 {"transcript_consequences": []}):
        with pytest.raises(ValueError):
            import_vep_json(variant, json.dumps(dict(json.loads(RECORD), **data)), release=81)
    with pytest.raises(ValueError, match="release"):
        import_vep_json(variant, RECORD, release=95)
    bad = Variant("17", 7674220, "A", "T", genome=81)
    with pytest.raises(ValueError, match="reference sequence"):
        import_vep_json(bad, RECORD.replace("C/T", "A/T"), release=81)
