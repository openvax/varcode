"""One effect collection retains ordinary and additional coding consequences."""

from dataclasses import replace
from types import SimpleNamespace

import orfdata
import pytest
from pyensembl import cached_release

from varcode import Genome, Variant, VariantCollection
from varcode.effects import Failure, Substitution
from varcode.germline import GermlineContext
from .test_uorf import Transcript


@pytest.fixture(scope="module")
def native():
    catalog = orfdata.load_catalog()
    record = catalog.get("c7riboseqorf56")
    genome = cached_release(95)
    transcript = genome.transcript_by_id(record.transcript_id)
    variant = Variant("7", 66205486, "C", "G", genome=genome)
    return variant, record.bind(transcript), orfdata.ORFCatalog([record], catalog.metadata)


@pytest.mark.parametrize("input_kind", ["catalog", "bound", "iterable"])
def test_native_utr_and_coding_consequences_in_one_call(native, input_kind):
    variant, reference, catalog = native
    supplied = {"catalog": catalog, "bound": reference, "iterable": [reference]}[input_kind]
    ordinary = variant.effects()
    effects = variant.effects(extra_orfs=supplied)
    assert [(type(e), e.transcript_id) for e in effects if e.orf_annotation is None] == [
        (type(e), e.transcript_id) for e in ordinary]
    extra = [e for e in effects if e.orf is not None]
    assert len(extra) == 1
    effect = extra[0]
    assert isinstance(effect, Substitution)
    assert effect.short_description == "p.P2A"
    assert effect.reference_transcript is effect.orf.transcript
    assert effect.reference_transcript.id == reference.transcript.id
    assert effect.transcript_id == reference.transcript.id
    assert "orf_id=c7riboseqorf56" in str(effect)
    assert ":orf:" not in str(effect)
    assert effect.reference_transcript.protein_sequence == reference.transcript.protein_sequence
    assert effects.top_priority_effect() is effect
    assert effects.annotator == ordinary.annotator
    assert effects.annotator_version == ordinary.annotator_version
    assert effect in effects.drop_silent_and_noncoding()
    assert effects.orf_annotations == (effect.orf_annotation,)
    outcome = effect.orf_annotation.outcomes[0]
    assert outcome.mutant.protein_sequence.startswith("MASRRR")
    assert outcome.mutant.reference_evidence["mutant_translation_evidence"] == "not_assessed"
    assert effect.orf_annotation.to_dict()["model"]["orf_id"] == "c7riboseqorf56"
    assert effect.annotator == "transcript_model"
    assert effect in effects.groupby_transcript_id()[reference.transcript.id]
    assert effect in effects.filter_by_transcript_expression({reference.transcript.id: 10})
    assert hash(effect) == hash(variant.effects(extra_orfs=supplied).top_priority_effect())


def synthetic(reverse=False, split=False):
    transcript = Transcript(reverse=reverse, split=split)
    transcript.genome = cached_release(95)
    transcript.biotype = "lncRNA"
    transcript.is_protein_coding = False
    return transcript


@pytest.mark.parametrize("orf_type", ["uORF", "uoORF", "intORF", "dORF", "doORF", "lncRNA", "processed_transcript"])
@pytest.mark.parametrize("reverse,split", [(False, False), (True, False), (False, True), (True, True)])
def test_source_classes_and_noncoding_hosts_share_the_same_path(orf_type, reverse, split):
    transcript = synthetic(reverse, split)
    record = replace(transcript.record(), biotype=orf_type)
    reference = record.bind(transcript)
    variant = transcript.variant(6, "A", "G")
    result = variant.effects(extra_orfs=[reference])
    annotation = result.orf_annotations[0]
    assert annotation.reference is reference
    assert annotation.outcomes[0].mutant.protein_sequence == "MEPG"
    assert not transcript.is_protein_coding
    assert annotation.effect.reference_transcript is transcript


def test_two_overlapping_orfs_and_duplicate_inputs():
    transcript = synthetic()
    transcript.sequence = "CCCATGATGCCCGGGTAAATGAAATAA"
    first = replace(transcript.record(), protein_sequence="MMPG")
    second = replace(first, orf_id="second", coding_blocks=((106, 117),), protein_sequence="MPG")
    references = [first.bind(transcript), second.bind(transcript)]
    result = transcript.variant(9, "C", "G").effects(extra_orfs=[*references, references[0]])
    assert {a.orf_id for a in result.orf_annotations} == {first.orf_id, second.orf_id}
    assert len(result.orf_annotations) == 2
    assert {a.outcomes[0].mutant.protein_sequence for a in result.orf_annotations} == {"MMAG", "MAG"}


def test_collection_reuses_generator_for_every_variant(native):
    variant, reference, _ = native
    partner = Variant("7", 66205487, "C", "T", genome=variant.genome)
    result = VariantCollection([variant, partner]).effects(extra_orfs=iter([reference]))
    assert len(result.orf_annotations) == 2
    assert {a.variants[0] for a in result.orf_annotations} == {variant, partner}
    assert len(result.groupby_variant()) == 2


@pytest.mark.parametrize("collection", [False, True])
@pytest.mark.parametrize("input_kind", ["catalog", "bound", "iterable"])
def test_transcript_selection_applies_to_original_orf_placements(native, collection, input_kind):
    variant, reference, catalog = native
    supplied = {"catalog": catalog, "bound": reference, "iterable": [reference]}[input_kind]
    target = VariantCollection([variant]) if collection else variant
    seen = []

    def select(transcript):
        seen.append((transcript.id, transcript.biotype))
        assert ":orf:" not in transcript.id
        return transcript.id == reference.transcript.id

    result = target.effects(extra_orfs=supplied, transcript_filter=select)
    assert len(result.orf_annotations) == 1
    assert {e.transcript_id for e in result if e.transcript} == {reference.transcript.id}
    assert (reference.transcript.id, reference.transcript.biotype) in seen
    assert not target.effects(extra_orfs=supplied, transcript_filter=lambda t: False).orf_annotations


def test_filtered_orf_skips_binding_and_protein_prediction(native):
    variant, reference, catalog = native
    # Deliberately inconsistent protein: binding would fail if it ran.
    invalid = replace(reference.record, protein_sequence="A" * len(reference.record.protein_sequence),
                      peptides=())
    supplied = orfdata.ORFCatalog([invalid], catalog.metadata)
    with pytest.raises(ValueError):
        variant.effects(extra_orfs=supplied)
    assert not variant.effects(extra_orfs=supplied, transcript_filter=lambda t: False).orf_annotations


def test_unplaced_orf_failure_remains_visible_with_transcript_selection(native):
    variant, reference, catalog = native
    missing = replace(reference.record, transcript_id="ENST00000000000", initiation_context=None)
    supplied = orfdata.ORFCatalog([missing], catalog.metadata)
    result = variant.effects(extra_orfs=supplied, transcript_filter=lambda t: False,
                             raise_on_error=False)
    annotation, = result.orf_annotations
    assert annotation.reference is None and annotation.unresolved_reason
    assert isinstance(result[-1], Failure)


def test_orf_filter_error_obeys_error_policy(native):
    variant, reference, _ = native
    from varcode.extra_orfs import prepare_extra_orfs

    def select(transcript):
        raise ValueError("selection failed")

    prepared = prepare_extra_orfs(reference)
    with pytest.raises(ValueError, match="selection failed"):
        prepared.effects(variant, transcript_filter=select)
    failure, = prepared.effects(variant, transcript_filter=select, raise_on_error=False)
    assert isinstance(failure, Failure)
    assert failure.orf_annotation.reference is reference
    assert failure.orf_annotation.unresolved_reason == "selection failed"


def test_orf_haplotype_does_not_reintroduce_filtered_transcripts(native):
    variant, reference, _ = native
    partner = Variant("7", 66205487, "C", "T", genome=variant.genome)
    variants = VariantCollection([variant, partner])
    resolver = SimpleNamespace(in_cis=lambda *args, **kwargs: True)
    keep = lambda t: t.id == reference.transcript.id
    result = variants.effects(extra_orfs=[reference], phase_resolver=resolver,
                               transcript_filter=keep)
    assert len(result.orf_annotations) == 3
    assert any(len(a.variants) == 2 for a in result.orf_annotations)
    assert not variants.effects(extra_orfs=[reference], phase_resolver=resolver,
                                transcript_filter=lambda t: False)


def test_same_identifier_in_different_sources_keeps_distinct_cis_groups():
    transcript = synthetic()
    original = transcript.record()
    references = [replace(original, source=source).bind(transcript) for source in ("one", "two")]
    variants = VariantCollection([transcript.variant(6, "A", "G"), transcript.variant(7, "A", "C")])
    resolver = SimpleNamespace(in_cis=lambda *args, **kwargs: True)
    effects = variants.effects(extra_orfs=references, phase_resolver=resolver)
    joint = [a for a in effects.orf_annotations if len(a.variants) == 2]
    assert len(joint) == 2
    assert {a.reference.model.source for a in joint} == {"one", "two"}
    # A filtered collection can retain a joint effect for just one source.
    subset = effects.filter(lambda e: e.orf is not None and (e.orf.source == "one" or len(e.variants) == 1))
    kept = subset.collapse_cis_haplotypes().orf_annotations
    assert sorted((a.reference.source, len(a.variants)) for a in kept) == [
        ("one", 2), ("two", 1), ("two", 1)]


@pytest.mark.parametrize("second_source", ["panelA", "panelB"])
def test_cis_collapse_keeps_a_singleton_at_a_different_orf_start(second_source):
    # Choose two in-frame AUGs in TPST1. Only the longer model spans both edits.
    genome = cached_release(95)
    transcript = genome.transcript_by_id("ENST00000304842")
    models = [
        orfdata.TranscriptORF.at(transcript, 425, orf_id="orf1", source="panelA"),
        orfdata.TranscriptORF.at(transcript, 509, orf_id="orf1", source=second_source),
    ]
    variants = VariantCollection([
        Variant("7", 66240429, "G", "C", genome=genome),
        Variant("7", 66240513, "G", "C", genome=genome),
    ])
    resolver = SimpleNamespace(in_cis=lambda *args, **kwargs: True)
    effects = variants.effects(extra_orfs=models, phase_resolver=resolver)
    direct = variants.effects(extra_orfs=models, phase_resolver=resolver, collapse_cis=True)
    for result in (direct, effects.collapse_cis_haplotypes(), direct.collapse_cis_haplotypes()):
        assert sorted(
            (a.reference.start, a.reference.source, len(a.variants),
             a.outcomes[0].initiation_efficiency_delta)
            for a in result.orf_annotations
        ) == [(425, "panelA", 2, 29), (509, second_source, 1, 20)]


def test_scope_validation_includes_annotation_and_empty_collections(native):
    variant, reference, catalog = native
    # Releases 81 and 95 also differ in GRCh38 assembly patch. Hold the
    # assembly constant so this specifically exercises annotation validation.
    different_annotation = Genome(variant.genome)
    different_annotation.annotation_version = "different"
    earlier = Variant("7", variant.start, variant.ref, variant.alt, genome=different_annotation)
    with pytest.raises(ValueError, match="annotation_version"):
        earlier.effects(extra_orfs=[reference], raise_on_error=False)
    # A collection's context still matters when it contains no bound ORFs.
    class EmptyScoped:
        def __iter__(self):
            return iter(())
    empty = EmptyScoped()
    empty.reference = reference.context
    with pytest.raises(ValueError, match="annotation_version"):
        earlier.effects(extra_orfs=empty)
    different_assembly = Genome(variant.genome)
    different_assembly.assembly_accession = "GCA_000001405.18"
    other = Variant("7", variant.start, variant.ref, variant.alt, genome=different_assembly)
    with pytest.raises(ValueError, match="assembly_accession"):
        other.effects(extra_orfs=[reference], raise_on_error=False)
    wrong = orfdata.ORFCatalog([], {**catalog.metadata, "genome_build": "GRCh37"})
    with pytest.raises(ValueError, match="assembly"):
        variant.effects(extra_orfs=wrong)


def test_binding_failure_retains_source_record(native):
    variant, reference, catalog = native
    missing = replace(reference.record, transcript_id="ENST00000000000", initiation_context=None)
    supplied = orfdata.ORFCatalog([missing], catalog.metadata)
    with pytest.raises(ValueError):
        variant.effects(extra_orfs=supplied)
    effects = variant.effects(extra_orfs=supplied, raise_on_error=False)
    failures = [e for e in effects if e.orf_annotation is not None]
    assert len(failures) == 1 and isinstance(failures[0], Failure)
    annotation = failures[0].orf_annotation
    assert annotation.record is missing
    assert annotation.unresolved_reason
    assert annotation.reference is None and annotation.effect is None
    row = effects.to_dataframe().dropna(subset=["orf_id"]).iloc[0]
    assert row.orf_source == missing.source
    assert row.orf_initiation_deltas == "[]"


def test_collection_exclusions_remain_visible(native):
    variant, reference, catalog = native
    class Excluded:
        def __iter__(self):
            return iter(())
    supplied = Excluded()
    supplied.reference = reference.context
    supplied.catalog = catalog
    supplied.excluded = (SimpleNamespace(orf_id=reference.model.orf_id, reason="unavailable path"),)
    result = variant.effects(extra_orfs=supplied, raise_on_error=False)
    assert result.orf_annotations[0].unresolved_reason == "unavailable path"


def test_patient_baseline_keeps_unknown_phase_outcomes():
    transcript = synthetic()
    reference = transcript.record().bind(transcript)
    variant = transcript.variant(6, "A", "G")
    partner = transcript.variant(7, "A", "C")
    result = variant.effects(extra_orfs=[reference], germline=GermlineContext.from_variants([partner]))
    outcomes = result.orf_annotations[0].outcomes
    assert {o.mutant.protein_sequence for o in outcomes} == {"MAPG", "MEPG"}


def test_collection_cis_products_keep_original_rna_identity():
    transcript = synthetic()
    reference = transcript.record().bind(transcript)
    first, second = transcript.variant(6, "A", "G"), transcript.variant(7, "A", "C")
    class Phase:
        phase_source = "fixture"
        def in_cis(self, left, right, transcript=None):
            if transcript is not None:
                assert transcript is reference.transcript
            return True
    result = VariantCollection([first, second]).effects(extra_orfs=[reference], phase_resolver=Phase())
    joint = [a for a in result.orf_annotations if len(a.variants) == 2]
    assert len(joint) == 1
    assert joint[0].outcomes[0].mutant.protein_sequence == "MAPG"
    assert joint[0].effect.orf is reference


def test_observed_canonical_protein_is_not_attached_to_extra_orf(native):
    variant, reference, _ = native
    from varcode import MutantTranscript
    resolver = SimpleNamespace(mutant_transcript=lambda variant, transcript:
                               MutantTranscript.from_sequence("ATGAAATAA"))
    with pytest.raises(NotImplementedError, match="base origins"):
        variant.effects(extra_orfs=[reference], phase_resolver=resolver)
    result = variant.effects(extra_orfs=[reference], phase_resolver=resolver, raise_on_error=False)
    annotation = result.orf_annotations[0]
    assert annotation.unresolved_reason and annotation.reference is reference
    assert annotation.outcomes == ()


def test_no_extra_input_preserves_ordinary_api(native):
    variant, _, _ = native
    assert variant.effects().orf_annotations == ()
    assert variant.effects(extra_orfs=[]).orf_annotations == ()
    assert all(e.orf is None and e.reference_transcript is e.transcript for e in variant.effects())


def test_exports_cannot_silently_turn_an_orf_into_the_parent_cds(native, tmp_path):
    from varcode.effects import EffectCollection
    variant, reference, _ = native
    result = variant.effects(extra_orfs=[reference])
    restored = EffectCollection.from_json(result.to_json())
    assert restored.orf_annotations[0].to_dict() == result.orf_annotations[0].to_dict()
    effect = result.top_priority_effect()
    assert type(effect).from_json(effect.to_json()).orf_annotation.to_dict() == effect.orf_annotation.to_dict()
    frame = result.to_dataframe()
    row = frame[frame.orf_id.notna()].iloc[0]
    assert row.orf_id == "c7riboseqorf56"
    assert row.transcript_id == reference.transcript.id
    path = tmp_path / "effects.csv"
    result.to_csv(path)
    assert EffectCollection.from_csv(path).orf_annotations[0].to_dict() == result.orf_annotations[0].to_dict()
    frame.to_csv(path, index=False)  # A legacy summary still lacks its model.
    with pytest.raises(ValueError, match="reference coding models"):
        EffectCollection.from_csv(path, genome=variant.genome)


@pytest.mark.parametrize("value", ["all", "ms", "riboseq", "immunopeptidomics",
                                   ["proteomics", "immunopeptidomics"], "rule"])
def test_orfdata_orfs_for_the_variants_own_genome(native, value):
    variant, _, _ = native
    if value == "rule":
        value = orfdata.RiboSeq() & orfdata.MS()
    effects = variant.effects(extra_orfs=value)
    found = {(e.orf.orf_id, e.short_description) for e in effects if e.orf is not None}
    assert ("c7riboseqorf56", "p.P2A") in found
    # Ordinary effects are unchanged.
    assert [(type(e), e.transcript_id) for e in effects if e.orf_annotation is None] == [
        (type(e), e.transcript_id) for e in variant.effects()]


@pytest.fixture
def missing_catalogues(monkeypatch):
    """Make ORFdata report part of the default set missing; yield a setup taking the bundled state."""
    from varcode.extra_orfs import clear_extra_orfs_cache

    place = orfdata.extra_orfs
    calls = []

    def report(bundled_installed):
        statuses = [s if s.name != "bundled" or bundled_installed else replace(s, installed=None)
                    for s in orfdata.catalog_status()]

        def extra_orfs(genome, evidence=None, **kwargs):
            calls.append(kwargs.get("catalogs"))
            if kwargs.get("catalogs") is None:
                raise orfdata.NotInstalledError(
                    "homo_sapiens GRCh38 ORFs need the riborf-human catalogue. Or install everything "
                    "at once with 'orfdata setup --species homo_sapiens'")
            return place(genome, evidence, **kwargs)

        monkeypatch.setattr(orfdata, "extra_orfs", extra_orfs)
        monkeypatch.setattr(orfdata, "catalog_status", lambda: statuses)
        clear_extra_orfs_cache()
        return calls

    yield report
    clear_extra_orfs_cache()  # Placements made from the stand-ins must not outlive them.


def test_extra_orfs_use_the_installed_catalogues_when_others_are_missing(native, missing_catalogues):
    import warnings

    variant, _, _ = native
    calls = missing_catalogues(bundled_installed=True)
    with pytest.warns(UserWarning, match="installed ORFdata catalogues bundled only: .*orfdata setup"):
        effects = variant.effects(extra_orfs="all")
    assert calls == [None, ("bundled",)]
    assert ("c7riboseqorf56", "p.P2A") in {
        (e.orf.orf_id, e.short_description) for e in effects if e.orf is not None}
    # Placed once per genome, so later calls neither warn nor place again.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        variant.effects(extra_orfs="all")
    assert len(calls) == 2


def test_without_installed_catalogues_variants_get_their_ordinary_effects(native, missing_catalogues):
    from varcode.extra_orfs import prepare_extra_orfs

    variant, _, _ = native
    calls = missing_catalogues(bundled_installed=False)
    with pytest.warns(UserWarning, match="Annotating without extra ORFs: .*orfdata setup"):
        effects = variant.effects(extra_orfs="all")
    assert calls == [None]
    assert [(type(e), e.transcript_id) for e in effects] == [
        (type(e), e.transcript_id) for e in variant.effects()]
    assert not effects.orf_annotations
    assert prepare_extra_orfs("all").excluded(variant.genome) == ()
    from varcode import annotate_variants

    result = annotate_variants(VariantCollection([variant]), extra_orfs="all")
    scope = result.settings["references"][0]["extra_orfs"]
    assert scope["status"] == "unavailable"
    assert "orfdata setup" in scope["missing"]


def test_placements_are_made_once_per_genome_and_reused(native):
    from varcode.extra_orfs import prepare_extra_orfs

    variant, _, _ = native
    resolver = prepare_extra_orfs("ms")
    # "ms" is MS(): one rule, one set of placements.
    assert prepare_extra_orfs("ms") is resolver and prepare_extra_orfs(orfdata.MS()) is resolver
    assert prepare_extra_orfs(orfdata.RiboSeq()) is not resolver
    with pytest.raises(ValueError, match="Unknown evidence method"):
        prepare_extra_orfs("MS")
    assert resolver.for_genome(variant.genome) is resolver.for_genome(variant.genome)
    assert prepare_extra_orfs(False) is None
    assert prepare_extra_orfs("all").evidence is None and prepare_extra_orfs("all") is not resolver
    with pytest.raises(ValueError, match="doesn't say which ORFs: pass 'all'"):
        variant.effects(extra_orfs=True)
    # A list of names is any of them, sharing placements with the same rule; "riboseq" is "ribosome".
    either = prepare_extra_orfs({"immunopeptidomics", "proteomics"})
    assert either is prepare_extra_orfs(orfdata.MS(methods="proteomics") | orfdata.MS(methods="immunopeptidomics"))
    assert prepare_extra_orfs("riboseq") is prepare_extra_orfs("ribosome")
    assert len(variant.effects(extra_orfs=False)) == len(variant.effects())
    collection = VariantCollection([variant]).effects(extra_orfs="ms")
    assert any(e.orf is not None and e.orf.orf_id == "c7riboseqorf56" for e in collection)


def test_a_declared_near_cognate_start_initiates_its_orf():
    transcript = synthetic()
    transcript.sequence = "CCCGTGAAACCCGGGTAAATGAAATAA"  # GTG, read as methionine, as the source declares.
    reference = replace(transcript.record(), start_codon="GTG").bind(transcript)
    effect = transcript.variant(6, "A", "G").effects(extra_orfs=[reference]).orf_annotations[0].effect
    assert isinstance(effect, Substitution) and effect.short_description == "p.K2E"


def test_orfs_orfdata_could_not_place_never_fail_zero_config_effects(native):
    from varcode.extra_orfs import ExtraORFInput

    variant, reference, catalog = native

    class Placed:
        def __iter__(self):
            return iter(())
    placed = Placed()
    placed.reference, placed.catalog = reference.context, catalog
    placed.excluded = (SimpleNamespace(orf_id=reference.model.orf_id, reason="unavailable path"),)
    # An explicit collection reports it, naming the ORF; ORFdata's own placements leave it out.
    with pytest.raises(ValueError, match="Extra ORF c7riboseqorf56: unavailable path"):
        variant.effects(extra_orfs=placed)
    quiet = variant.effects(extra_orfs=ExtraORFInput(placed, report_excluded=False))
    assert quiet.orf_annotations == () and len(quiet) == len(variant.effects())


def test_annotations_carry_the_catalogue_summary_not_its_record_lists(native):
    from varcode.extra_orfs import _summary

    summary = _summary(orfdata.load_catalog())
    assert summary["source"] and summary["genome_build"] == "GRCh38"
    assert not {"unresolved", "catalog_manifest", "records"} & set(summary)


def test_pickled_and_copied_effects_keep_their_orf_annotation(native):
    import copy
    import pickle

    variant, _, _ = native
    effects = variant.effects(extra_orfs="all")
    for restored in (pickle.loads(pickle.dumps(effects)), copy.deepcopy(effects)):
        annotations = restored.orf_annotations
        assert [a.orf_id for a in annotations] == [a.orf_id for a in effects.orf_annotations]
        assert all(a.effect.orf_annotation is a for a in annotations)
        assert {e.short_description for e in restored if e.orf is not None} >= {"p.P2A"}


def test_a_bad_extra_orfs_value_raises_before_any_annotation(native, monkeypatch):
    import varcode.variant

    variant, _, _ = native

    def annotated(*args, **kwargs):
        raise AssertionError("annotated before extra_orfs was checked")
    monkeypatch.setattr(varcode.variant, "predict_variant_effects", annotated)
    for bad in (True, "MS", "riboseq "):
        with pytest.raises(ValueError):
            variant.effects(extra_orfs=bad)
        with pytest.raises(ValueError):
            VariantCollection([variant]).effects(extra_orfs=bad)


def test_placements_follow_the_annotation_however_it_is_wrapped(native):
    import numpy as np

    from varcode import Genome
    from varcode.extra_orfs import clear_extra_orfs_cache, prepare_extra_orfs

    variant, reference, _ = native
    resolver = prepare_extra_orfs("ms")
    placed = resolver.for_genome(variant.genome)
    assert resolver.for_genome(Genome(variant.genome)) is placed
    clear_extra_orfs_cache()
    assert resolver.for_genome(variant.genome) is not placed
    # An array is never compared to "all"; an array of bound ORFs is a collection, as before.
    effects = variant.effects(extra_orfs=np.array([reference, reference], dtype=object))
    assert {a.orf_id for a in effects.orf_annotations} == {"c7riboseqorf56"}


def test_cross_release_same_assembly_catalog_binding(native):
    """Records pinned to another annotation release of the same assembly bind cleanly (isovar#781)."""
    from varcode import bind_orf_reference, predict_orf_effects

    variant, reference, catalog = native
    transcript = reference.transcript
    base_record = reference.record
    pinned_other_release = orfdata.ReferenceContext(
        9606, "homo_sapiens", "GRCh38", "ensembl", "107"
    )

    # 1. Same assembly, different Ensembl release (107 -> 95), exact transcript ID
    cross_record = replace(base_record, reference_context=pinned_other_release)
    bound = bind_orf_reference(cross_record, transcript, "GRCh38")
    assert bound.orf_id == base_record.orf_id
    assert bound.transcript is transcript
    assert bound.context.annotation_version == "95"

    # Also works through Variant.effects(extra_orfs=catalog) and predict_orf_effects()
    cross_catalog = orfdata.ORFCatalog([cross_record], catalog.metadata)
    effects = variant.effects(extra_orfs=cross_catalog)
    extra = [e for e in effects if e.orf is not None]
    assert len(extra) == 1 and extra[0].short_description == "p.P2A"
    annotations = predict_orf_effects(variant, catalog=cross_catalog)
    assert len(annotations) == 1 and annotations[0].reference is not None

    # 2. Same assembly, different Ensembl release, bumped transcript version suffix
    # (e.g. ENST...2 in Ensembl 107 -> ENST...3 in Ensembl 115, as in TBC1D22A-DT)
    bumped_record = replace(
        cross_record,
        transcript_id="%s.999" % transcript.id,
    )
    bumped_bound = bind_orf_reference(bumped_record, transcript)
    assert bumped_bound.orf_id == base_record.orf_id
    assert not bumped_bound.on_source_transcript
    bumped_effects = variant.effects(
        extra_orfs=orfdata.ORFCatalog([bumped_record], catalog.metadata)
    )
    assert any(e.orf is not None and e.short_description == "p.P2A" for e in bumped_effects)

    # 3. Opt-out: allow_annotation_release_mismatch=False enforces strict pinned release
    with pytest.raises(ValueError, match="reference context mismatch"):
        bind_orf_reference(
            cross_record,
            transcript,
            "GRCh38",
            allow_annotation_release_mismatch=False,
        )
    strict_ann, = predict_orf_effects(
        variant,
        catalog=cross_catalog,
        allow_annotation_release_mismatch=False,
    )
    assert strict_ann.reference is None
    assert "reference context mismatch" in (strict_ann.unresolved_reason or "")

    # 4. Unrelated transcript ID is still rejected unless any_transcript=True
    wrong_id_record = replace(cross_record, transcript_id="ENST00000000000.1")
    with pytest.raises(ValueError, match="transcript identity mismatch"):
        bind_orf_reference(wrong_id_record, transcript, "GRCh38")
    assert bind_orf_reference(wrong_id_record, transcript, "GRCh38", any_transcript=True).orf_id == base_record.orf_id

    # 5. Conflicting assembly_accession, strain, or protein sequence still fails strictly
    wrong_accession = replace(
        base_record,
        reference_context=orfdata.ReferenceContext(
            9606, "homo_sapiens", "GRCh38", "ensembl", "107",
            assembly_accession="GCA_000001405.15",
        ),
    )
    with pytest.raises(ValueError, match="reference context mismatch"):
        bind_orf_reference(wrong_accession, transcript, "GRCh38")

    wrong_strain = replace(
        base_record,
        reference_context=orfdata.ReferenceContext(
            9606, "homo_sapiens", "GRCh38", "ensembl", "107",
            strain="other_strain",
        ),
    )
    with pytest.raises(ValueError, match="reference context mismatch"):
        bind_orf_reference(wrong_strain, transcript, "GRCh38")

    wrong_protein = replace(
        cross_record,
        protein_sequence="A" * len(cross_record.protein_sequence),
        peptides=(),
    )
    with pytest.raises(ValueError, match="protein/stop mismatch"):
        bind_orf_reference(wrong_protein, transcript, "GRCh38")
