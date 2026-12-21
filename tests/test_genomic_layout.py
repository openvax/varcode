"""Tests for the coordinate-aware realized-genome layout."""

from types import SimpleNamespace

import pytest

from varcode.genomic_layout import (
    GenomicLayout,
    LayoutSegment,
    SequenceUnavailable,
    UnsupportedLayoutEdit,
    join_breakends,
    project_intervals,
)
from varcode.structural_variant import Breakend


SEQUENCES = {
    "a": "AACCGGTTAACC",
    "b": "TTGGCCAATTGG",
}


def provider(contig, start, end):
    return SEQUENCES[contig][start - 1:end]


def point(contig, start, ref, alt):
    return SimpleNamespace(
        contig=contig,
        trimmed_base1_start=start,
        trimmed_base1_end=start + len(ref) - 1 if ref else start,
        trimmed_ref=ref,
        trimmed_alt=alt,
        is_structural=False)


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("keeps,cut,retained", [
    ("left", 3, False), ("left", 4, True), ("right", 3, True), ("right", 4, False),
])
def test_breakend_preserves_insertions_with_both_flanks(strand, keeps, cut, retained):
    layout = GenomicLayout.from_interval("a", 1, 6, strand, sequence_provider=provider)
    edited = layout.apply_point_variant(point("a", 3, "", "TTA"))
    side = edited.retain_genomic_side("a", cut, keeps)
    expected = layout.retain_genomic_side("a", cut, keeps)
    if retained:
        expected = expected.apply_point_variant(point("a", 3, "", "TTA"))
    assert side.materialize() == expected.materialize()


@pytest.mark.parametrize("source,query,reference", [
    ("chr1", "1", "GRCh38"),
    ("chrUn_gl000216", "GL000216.1", "GRCh37"),
    ("chrUn_KI270438v1", "KI270438.1", "GRCh38"),
])
@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("start,ref,alt,forward,reverse", [
    (3, "C", "T", "AATCGG", "CCGATT"),
    (3, "CC", "", "AAGG", "CCTT"),
    (2, "", "TA", "AATACCGG", "CCGGTATT"),
])
def test_point_edit_aliases_retain_layout_names_and_variant_provenance(
        source, query, reference, strand, start, ref, alt, forward, reverse):
    def sequence(contig, low, high):
        assert contig == source
        return "AACCGG"[low - 1:high]

    layout = GenomicLayout.from_interval(source, 1, 6, strand, sequence_provider=sequence)
    variant = point(query, start, ref, alt)
    variant.reference_name = reference
    result = layout.apply_point_variant(variant)
    assert result.materialize() == (forward if strand == "+" else reverse)
    assert all(segment.contig in (None, source) for segment in result.segments)
    if alt:
        changed = [segment for segment in result.segments if segment.source_variant is not None]
        assert changed
        assert all(segment.source_variant is variant for segment in changed)
    assert variant.contig == query
    assert layout.materialize() == ("AACCGG" if strand == "+" else "CCGGTT")


def test_point_edit_exact_name_wins_and_ambiguous_aliases_fail():
    layout = GenomicLayout((LayoutSegment("MT", 1, 2, sequence="AA"),
                            LayoutSegment("chrM", 1, 2, sequence="CC")))
    exact = layout.apply_point_variant(point("MT", 1, "A", "G"))
    assert exact.materialize() == "GACC"
    with pytest.raises(UnsupportedLayoutEdit, match="Ambiguous"):
        layout.apply_point_variant(point("M", 1, "A", "G"))


def test_point_edit_alias_resolution_does_not_substitute_accession_versions():
    layout = GenomicLayout((LayoutSegment("KI270438.2", 1, 2, sequence="AA"),))
    with pytest.raises(KeyError):
        layout.apply_point_variant(point("chrUn_KI270438v1", 1, "A", "G"))


def structural(kind, start, end, affected_start=None, affected_end=None,
               alt_assembly=None):
    return SimpleNamespace(
        contig="a",
        start=start,
        end=end,
        affected_start=(start if affected_start is None else affected_start),
        affected_end=(end if affected_end is None else affected_end),
        sv_type=kind,
        alt_assembly=alt_assembly,
        is_structural=True)


def test_layout_is_lazy_until_materialized():
    layout = GenomicLayout.from_interval("a", 1, 12)
    assert layout.length == 12
    with pytest.raises(SequenceUnavailable):
        layout.materialize()


def test_point_variants_preserve_origins_on_both_strands():
    forward = GenomicLayout.from_interval(
        "a", 1, 12, sequence_provider=provider)
    reverse = GenomicLayout.from_interval(
        "a", 1, 12, strand="-", sequence_provider=provider)
    variant = point("a", 3, "C", "T")

    forward_mutant = forward.apply_point_variant(variant)
    reverse_mutant = reverse.apply_point_variant(variant)

    assert forward_mutant.materialize() == "AATCGGTTAACC"
    assert reverse_mutant.materialize() == "GGTTAACCGATT"
    assert forward_mutant.origins()[2] == ("a", 3, "alternate")
    assert reverse_mutant.origins()[-3] == ("a", 3, "alternate")


def test_indels_have_explicit_inserted_and_deleted_origins():
    layout = GenomicLayout.from_interval(
        "a", 1, 12, sequence_provider=provider)
    inserted = layout.apply_point_variant(point("a", 4, "", "TA"))
    deleted = layout.apply_point_variant(point("a", 3, "CC", ""))

    assert inserted.materialize() == "AACCTA GGTTAACC".replace(" ", "")
    assert [origin[1] for origin in inserted.origins()][4:6] == [None, None]
    assert deleted.materialize() == "AAGGTTAACC"
    assert 3 not in [origin[1] for origin in deleted.origins()]
    assert 4 not in [origin[1] for origin in deleted.origins()]


def test_typed_deletion_does_not_remove_retained_padding_anchor():
    layout = GenomicLayout.from_interval(
        "a", 1, 12, sequence_provider=provider)
    deletion = structural(
        "DEL", start=2, end=6, affected_start=3, affected_end=6)

    mutant = layout.apply_structural_variant(deletion)

    assert mutant.materialize() == "AATTAACC"
    assert [origin[1] for origin in mutant.origins()][:3] == [1, 2, 7]


def test_duplication_and_inversion_work_in_transcript_order():
    forward = GenomicLayout.from_interval(
        "a", 1, 12, sequence_provider=provider)
    reverse = GenomicLayout.from_interval(
        "a", 1, 12, strand="-", sequence_provider=provider)

    forward_dup = forward.apply_structural_variant(structural("DUP", 3, 6))
    reverse_dup = reverse.apply_structural_variant(structural("DUP", 3, 6))
    inverted = forward.apply_structural_variant(structural("INV", 2, 5))

    assert forward_dup.materialize() == "AACCGGCCGGTTAACC"
    assert reverse_dup.materialize() == "GGTTAACCGGCCGGTT"
    assert inverted.materialize() == "ACGGTGTTAACC"
    assert {kind for _, _, kind in inverted.origins()[1:5]} == {"inverted"}


def test_different_paths_can_spell_the_same_dna_with_different_ancestry():
    layout = GenomicLayout.from_interval("a", 1, 12, sequence_provider=provider)
    duplicated = layout.apply_variants([structural("DUP", 3, 6)])
    inserted = layout.apply_variants([point("a", 6, "", "CCGG")])
    assert duplicated.materialize() == inserted.materialize() == "AACCGGCCGGTTAACC"
    assert duplicated.origins() != inserted.origins()
    assert layout.apply_variants([point("a", 6, "", "CCGA")]).materialize() != inserted.materialize()


def test_apply_variants_deletes_an_earlier_point_edit_on_same_haplotype():
    layout = GenomicLayout.from_interval(
        "a", 1, 12, sequence_provider=provider)
    variants = [
        structural("DEL", 2, 6, affected_start=3, affected_end=6),
        point("a", 4, "C", "T"),
    ]

    mutant = layout.apply_variants(variants)

    assert mutant.materialize() == "AATTAACC"
    assert all(kind != "alternate" for _, _, kind in mutant.origins())


def test_cross_contig_breakend_join_orients_retained_sides():
    left = GenomicLayout.from_interval(
        "a", 1, 12, sequence_provider=provider)
    right = GenomicLayout.from_interval(
        "b", 1, 12, strand="-", sequence_provider=provider)

    fusion = join_breakends(
        left,
        Breakend("a", 3, "left"),
        right,
        Breakend("b", 8, "right"))

    assert fusion.materialize() == "AACATTGG"
    assert fusion.endpoint_origin(first=False) == ("b", 12)
    assert fusion.origins()[2][:2] == ("a", 3)
    assert fusion.origins()[3][:2] == ("b", 8)


def test_project_intervals_keeps_duplicate_exon_occurrences():
    layout = GenomicLayout.from_interval(
        "a", 1, 12, sequence_provider=provider)
    duplicated = layout.apply_structural_variant(structural("DUP", 3, 6))

    runs = project_intervals(duplicated, (("a", 3, 6),))

    assert [run.materialize() for run in runs] == ["CCGG", "CCGG"]
    assert runs[0].segments[0].origin_kind == "reference"
    assert runs[1].segments[0].origin_kind == "duplicated"


def test_inserted_segment_requires_sequence():
    with pytest.raises(ValueError):
        LayoutSegment(None, None, None)


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize(
    "order",
    [
        (0, 1, 2),
        (1, 0, 2),
        (2, 1, 0),
        (0, 2, 1),
    ],
)
def test_apply_variants_reconciles_redundant_mnv_and_constituent_snvs(strand, order):
    """Redundant MNV + constituent SNVs realize the unambiguous haplotype (#836)."""
    layout = GenomicLayout.from_interval(
        "a", 1, 12, strand=strand, sequence_provider=provider)
    v1 = point("a", 3, "C", "T")
    vm = point("a", 3, "CC", "TT")
    v2 = point("a", 4, "C", "T")
    variants = [v1, vm, v2]
    ordered = [variants[i] for i in order]

    realized = layout.apply_variants(ordered)
    expected = layout.apply_point_variant(vm)

    assert realized.materialize() == expected.materialize()
    assert realized.origins() == expected.origins()


@pytest.mark.parametrize("strand", ["+", "-"])
def test_apply_variants_reconciles_gapped_and_partially_overlapping_mnvs(strand):
    """Gapped MNV + constituent SNVs and partially overlapping consistent MNVs reconcile."""
    layout = GenomicLayout.from_interval(
        "a", 1, 12, strand=strand, sequence_provider=provider)

    # Gapped MNV (pos 3..5 CCG>TCA) + constituent SNVs (3 C>T, 5 G>A)
    gapped = point("a", 3, "CCG", "TCA")
    left = point("a", 3, "C", "T")
    right = point("a", 5, "G", "A")
    assert layout.apply_variants([left, gapped, right]).materialize() == (
        layout.apply_point_variant(gapped).materialize()
    )

    # Partially overlapping consistent MNVs: 3..4 CC>TT and 4..5 CG>TA -> 3..5 CCG>TTA
    mnv_a = point("a", 3, "CC", "TT")
    mnv_b = point("a", 4, "CG", "TA")
    expected = layout.apply_point_variant(point("a", 3, "CCG", "TTA"))
    assert layout.apply_variants([mnv_a, mnv_b]).materialize() == expected.materialize()
    assert layout.apply_variants([mnv_b, mnv_a]).materialize() == expected.materialize()


def test_apply_variants_reconciles_redundant_mnv_at_tier_zero_and_with_adjacent_insertion():
    """Reconciliation works without sequence_provider (tier 0) and alongside non-overlapping indels."""
    tier0 = GenomicLayout.from_interval("a", 1, 12)
    v1 = point("a", 3, "C", "T")
    vm = point("a", 3, "CC", "TT")
    v2 = point("a", 4, "C", "T")
    realized = tier0.apply_variants([v1, vm, v2])
    assert realized.length == 12
    assert realized.origins()[2] == ("a", 3, "alternate")
    assert realized.origins()[3] == ("a", 4, "alternate")

    # Non-overlapping insertion immediately after pos 4 still composes cleanly.
    layout = GenomicLayout.from_interval("a", 1, 12, sequence_provider=provider)
    ins_after = point("a", 4, "", "AA")
    combined = layout.apply_variants([v1, vm, v2, ins_after])
    assert combined.materialize() == "AATTAAGGTTAACC"


def test_apply_variants_still_fails_closed_on_conflicting_or_indel_overlapping_edits():
    """Conflicting overlapping alleles and indel-overlapping clusters must still raise (#836)."""
    from varcode.errors import ReferenceMismatchError

    layout = GenomicLayout.from_interval("a", 1, 12, sequence_provider=provider)

    # SNV disagrees with MNV ALT at pos 4
    with pytest.raises(ValueError, match="does not match realized layout"):
        layout.apply_variants([point("a", 3, "CC", "TT"), point("a", 4, "C", "A")])

    # SNV disagrees with unchanged internal base of gapped MNV at pos 4
    with pytest.raises(ValueError, match="does not match realized layout"):
        layout.apply_variants([point("a", 3, "CCG", "TCA"), point("a", 4, "C", "A")])

    # Conflicting SNVs at same position
    with pytest.raises(ValueError, match="does not match realized layout"):
        layout.apply_variants([point("a", 3, "C", "T"), point("a", 3, "C", "A")])

    # Deletion overlapping MNV+SNV cluster (deletes pos 4 before pos 3..4 is applied -> KeyError)
    with pytest.raises((ValueError, KeyError)):
        layout.apply_variants([
            point("a", 3, "C", "T"),
            point("a", 3, "CC", "TT"),
            point("a", 4, "C", ""),
        ])

    # Insertion strictly inside MNV span (between pos 3 and pos 4)
    with pytest.raises(ValueError, match="does not match realized layout"):
        layout.apply_variants([
            point("a", 3, "C", "T"),
            point("a", 3, "CC", "TT"),
            point("a", 3, "", "AA"),
        ])

    # Wrong reference across redundant cluster still raises ReferenceMismatchError
    with pytest.raises(ReferenceMismatchError):
        layout.apply_variants([
            point("a", 3, "A", "T"),
            point("a", 3, "AA", "TT"),
            point("a", 4, "A", "T"),
        ])


@pytest.mark.parametrize("strand", ["+", "-"])
def test_layout_indexed_slice_origin_base_and_reference_window(strand):
    """O(1)/bisect layout indexing matches exhaustive materialization on multi-segment layouts."""
    base_layout = GenomicLayout.from_interval("a", 1, 12, strand=strand, sequence_provider=provider)
    # Multi-segment layout: SNV at 3, insertion after 6, deletion at 9..10
    layout = base_layout.apply_variants([
        point("a", 3, "C", "T"),
        point("a", 6, "", "GG"),
        point("a", 9, "AA", ""),
    ])
    full_seq = layout.materialize()
    full_origins = layout.origins()
    assert layout.length == len(full_seq) == len(full_origins)

    for offset in range(layout.length):
        assert layout.origin(offset) == full_origins[offset]
        b, c, p, kind = layout.base(offset)
        assert b == full_seq[offset]
        assert (c, p, kind) == full_origins[offset]

    with pytest.raises(IndexError):
        layout.origin(-1)
    with pytest.raises(IndexError):
        layout.origin(layout.length)
    with pytest.raises(IndexError):
        layout.base(layout.length)

    for s in range(layout.length + 1):
        for e in range(s, layout.length + 1):
            sliced = layout.slice(s, e)
            assert sliced.length == e - s
            assert sliced.materialize() == full_seq[s:e]
            assert sliced.origins() == full_origins[s:e]

    # Single-segment reference window passes for aligned reference spans and fails on mismatches.
    pos_at_4 = base_layout.origin(4)[1]
    assert base_layout.is_contiguous_reference_window(2, 8, "a", strand, 4, pos_at_4)
    assert not base_layout.is_contiguous_reference_window(2, 8, "a", strand, 4, pos_at_4 + 1)
    assert not base_layout.is_contiguous_reference_window(2, 8, "b", strand, 4, pos_at_4)
    assert not base_layout.is_contiguous_reference_window(-1, 8, "a", strand, 4, pos_at_4)
    assert not base_layout.is_contiguous_reference_window(2, 12, "a", strand, 4, pos_at_4)

    # Multi-segment layout rejects windows spanning an alternate or inserted edit.
    alt_offset = next(i for i, (_, _, k) in enumerate(full_origins) if k == "alternate")
    ins_offset = next(i for i, (_, _, k) in enumerate(full_origins) if k == "inserted")
    assert not layout.is_contiguous_reference_window(
        max(0, alt_offset - 1), min(layout.length - 1, alt_offset + 1),
        "a", strand, alt_offset, full_origins[alt_offset][1],
    )
    assert not layout.is_contiguous_reference_window(
        max(0, ins_offset - 1), min(layout.length - 1, ins_offset + 1),
        "a", strand, ins_offset - 1, full_origins[ins_offset - 1][1],
    )

    # Inverted segments are never treated as contiguous intact reference windows.
    inverted = base_layout.apply_structural_variant(structural("INV", 2, 5))
    inv_origins = inverted.origins()
    inv_offset = next(i for i, (_, _, k) in enumerate(inv_origins) if k == "inverted")
    assert not inverted.is_contiguous_reference_window(
        inv_offset, inv_offset + 2, "a", strand, inv_offset, inv_origins[inv_offset][1]
    )
