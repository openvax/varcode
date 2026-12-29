# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Tests for :class:`varcode.Genome` + :mod:`varcode.genome_sequence` (#372).

Covers:

* ``varcode.Genome`` construction — int / string / pyensembl.Genome /
  varcode.Genome (rewrap) accepted; FASTA path / pyfaidx-shaped object
  / None / garbage handled; verify-on-construct catches mismatched
  FASTAs.
* ``__getattr__`` delegation makes the wrapper a drop-in for
  pyensembl.Genome.
* ``Genome.sequence`` / ``Genome.reference_base`` / ``Genome.reference_range``
  honor the tiered fallback (Tier 1 FASTA -> Tier 2 transcript cDNA ->
  Tier 3 empty), strand handling included.
* Module-level :func:`reference_base` / :func:`reference_range` work
  against either ``varcode.Genome`` or bare ``pyensembl.Genome``.
* ``load_vcf(genome_fasta=...)`` wraps the resolved genome.
* ``cryptic_exons`` migration: silently-bailing flanking scan
  replaced by a per-genome warn-once.
"""

import copy
import gc
import pickle
import warnings

import pytest
from pyensembl import cached_release

from varcode import Genome
from varcode.genome_sequence import reference_base, reference_range


# --------------------------------------------------------------------
# Minimal pyfaidx-shaped mock so tests don't need a real chromosome FASTA
# --------------------------------------------------------------------


class _DictBackedFasta:
    """``{contig: sequence_string}`` adapter shaped like pyfaidx.Fasta.

    ``offset`` is the 1-based genome position of the first character of
    each contig's sequence (most fixtures embed a small window around
    a known locus rather than a full chromosome).
    """
    def __init__(self, contig_to_seq, *, offset=1):
        self._d = dict(contig_to_seq)
        self._offset = offset

    def __getitem__(self, contig):
        return _Slicer(self._d.get(contig, ""), self._offset)


class _Slicer:
    def __init__(self, seq, offset):
        self.seq = seq
        self._offset = offset

    def __getitem__(self, s):
        if isinstance(s, slice):
            lo = max(0, (s.start or 0) - self._offset + 1)
            hi = max(0, (s.stop or 0) - self._offset + 1)
            return _Span(self.seq[lo:hi])
        return _Span(self.seq[s - self._offset + 1])


class _Span:
    def __init__(self, seq):
        self.seq = seq


# --------------------------------------------------------------------
# Fixtures
# --------------------------------------------------------------------


# CFTR (chr7, + strand) — well-known protein coding transcript.
_CFTR_TRANSCRIPT_ID = "ENST00000003084"


@pytest.fixture
def ensembl():
    """Bare pyensembl genome — for tests that exercise the Tier 2-only
    code path (consumers passing a non-wrapped genome)."""
    return cached_release(81)


@pytest.fixture
def cftr_position(ensembl):
    """``(contig, position, expected_plus_strand_base)`` inside CFTR's
    first exon — known to be covered by Tier 2."""
    t = ensembl.transcript_by_id(_CFTR_TRANSCRIPT_ID)
    pos = t.exons[0].start + 5
    expected = t.sequence[5].upper()
    return (t.contig, pos, expected)


def _build_fasta_around(contig, position, base, window=200):
    """``_DictBackedFasta`` with ``base`` at ``position`` and ``'N'``
    elsewhere within +/-``window``."""
    start_offset = position - window
    seq = ['N'] * (2 * window + 1)
    seq[position - start_offset] = base
    return _DictBackedFasta({contig: ''.join(seq)}, offset=start_offset)


# --------------------------------------------------------------------
# varcode.Genome construction
# --------------------------------------------------------------------


def test_genome_from_int_release_no_fasta(ensembl):
    g = Genome(81)
    assert g.fasta is None
    # __getattr__ delegation passes pyensembl attribute access through.
    assert g.reference_name == ensembl.reference_name


def test_genome_from_pyensembl_object_passes_through(ensembl):
    g = Genome(ensembl)
    assert g._ensembl is ensembl
    assert g.fasta is None


def test_genome_rewrap_inherits_fasta(ensembl, cftr_position):
    """Rewrapping a Genome without an explicit ``fasta=`` inherits the
    inner Genome's FASTA. ``fasta=None`` is treated as "no override"
    rather than "detach" — to drop the FASTA, construct a fresh
    ``Genome(ensembl_release)`` directly."""
    contig, pos, base = cftr_position
    fasta = _build_fasta_around(contig, pos, base)
    g1 = Genome(ensembl, fasta=fasta, verify=False)
    g2 = Genome(g1)
    assert g2.fasta is fasta


@pytest.mark.parametrize("owner", ["temporary", "collected", "closed", "lazy"])
def test_genome_rewrap_keeps_owned_reader_alive(ensembl, tmp_path, owner):
    path = tmp_path / "input.fa"
    path.write_text(">1\nACGT\n")
    if owner == "temporary":
        wrapped = Genome(Genome(ensembl, fasta=path, verify=False))
        reader = wrapped.fasta
    else:
        if owner == "lazy":
            original = Genome.from_dict(dict(ensembl_release=ensembl, fasta=path, verify=False))
        else:
            original = Genome(ensembl, fasta=path, verify=False)
        reader = original.fasta
        wrapped = Genome(original)
        if owner == "closed":
            original.close()
        del original
    gc.collect()
    assert wrapped.fasta is reader
    assert wrapped.sequence("1", 1, 4) == "ACGT"
    assert not reader.faidx.file.closed
    if owner == "collected":
        del wrapped
        gc.collect()
    else:
        wrapped.close()
        wrapped.close()
    assert reader.faidx.file.closed


def test_genome_rewrap_keeps_lazy_path_and_reader_self_assignment(ensembl, tmp_path):
    path = tmp_path / "input.fa"
    original = Genome.from_dict(dict(ensembl_release=ensembl, fasta=path, verify=False))
    wrapped = Genome(original)
    original.fasta = None
    assert original.fasta is None
    path.write_text(">1\nACGT\n")
    reader = wrapped.fasta
    wrapped.fasta = reader
    assert wrapped.sequence("1", 1, 4) == "ACGT"
    wrapped.close()
    assert reader.faidx.file.closed


def test_genome_from_dict_explicit_lazy_path_replaces_inherited_reader(ensembl, tmp_path):
    path = tmp_path / "replacement.fa"
    original = Genome(ensembl, fasta={"1": "ACGT"}, verify=False)
    restored = Genome.from_dict(dict(ensembl_release=original, fasta=path, verify=False))
    path.write_text(">1\nGGGG\n")
    try:
        assert restored.sequence("1", 1, 4) == "GGGG"
        assert original.sequence("1", 1, 4) == "ACGT"
    finally:
        restored.close()


@pytest.mark.parametrize("source", ["path", "borrowed", "assigned"])
def test_genome_relative_fasta_survives_chdir(ensembl, tmp_path, monkeypatch, source):
    from pyfaidx import Fasta

    monkeypatch.chdir(tmp_path)
    path = tmp_path / "input.fa"
    path.write_text(">1\nACGT\n")
    external = None if source == "path" else Fasta(path.name)
    if source == "assigned":
        original = Genome(ensembl)
        original.fasta = external
    else:
        original = Genome(ensembl, fasta=path.name if external is None else external, verify=False)
    subdir = tmp_path / "other"
    subdir.mkdir()
    (subdir / path.name).write_text(">1\nGGGG\n")
    monkeypatch.chdir(subdir)
    wrapped = Genome(original)
    original.close()
    restored = copy.copy(wrapped)
    try:
        assert wrapped.to_dict()["fasta"] == str(path.resolve())
        assert wrapped.sequence("1", 1, 4) == restored.sequence("1", 1, 4) == "ACGT"
    finally:
        restored.close()
        wrapped.close()
        if external is not None:
            assert not external.faidx.file.closed
            external.close()


def test_genome_rewrap_overrides_fasta(ensembl, cftr_position):
    contig, pos, base = cftr_position
    fasta1 = _build_fasta_around(contig, pos, base)
    fasta2 = _build_fasta_around(contig, pos, base)
    g1 = Genome(ensembl, fasta=fasta1, verify=False)
    g2 = Genome(g1, fasta=fasta2, verify=False)
    assert g2.fasta is fasta2


@pytest.mark.parametrize("with_override", [False, True])
def test_restore_legacy_pickled_genome(ensembl, with_override):
    import copyreg

    # The public Genome's pickle state through 10.10.x stored .fasta
    # directly. Emit the old reconstruction/state protocol, independently
    # of today's Serializable.__reduce__ and its portable-FASTA contract.
    state = dict(
        _ensembl=ensembl,
        fasta=_DictBackedFasta({"1": "acgt"}) if with_override else None,
        _missing_reference_warned=False)

    class LegacyPayload:
        def __reduce__(self):
            return copyreg._reconstructor, (Genome, object, None), state

    restored = pickle.loads(pickle.dumps(LegacyPayload()))
    assert restored.reference_name == ensembl.reference_name
    assert restored.sequence("1", 1, 4) == ("ACGT" if with_override else "")
    assert "FASTA" in repr(restored)
    assert Genome(restored).sequence("1", 1, 4) == restored.sequence("1", 1, 4)
    restored.close()
    # Legacy explicit readers are borrowed, like caller-provided readers.
    assert restored.sequence("1", 1, 4) == ("ACGT" if with_override else "")


def test_genome_with_integer_fasta_raises_typeerror(ensembl):
    with pytest.raises(TypeError, match="pyfaidx-style protocol"):
        Genome(ensembl, fasta=42, verify=False)


def test_genome_with_list_fasta_raises_typeerror(ensembl):
    with pytest.raises(TypeError, match="pyfaidx-style protocol"):
        Genome(ensembl, fasta=[1, 2, 3], verify=False)


def test_genome_with_nonexistent_path_raises_filenotfound(ensembl, monkeypatch):
    """A bad path is wrapped in a varcode-framed ``FileNotFoundError``
    naming the path, instead of surfacing the bare pyfaidx traceback.

    Injects a fake ``pyfaidx`` module whose ``Fasta`` constructor
    raises ``FileNotFoundError``, so the test runs whether or not
    pyfaidx is installed in the environment.
    """
    import sys
    import types

    fake_pyfaidx = types.ModuleType("pyfaidx")

    class _RaisingFasta:
        def __init__(self, path):
            raise FileNotFoundError(
                "[Errno 2] No such file or directory: %r" % path)

    fake_pyfaidx.Fasta = _RaisingFasta
    monkeypatch.setitem(sys.modules, "pyfaidx", fake_pyfaidx)

    with pytest.raises(
            FileNotFoundError, match="varcode.Genome.*could not open"):
        Genome(ensembl, fasta="/definitely/not/a/real/path.fa", verify=False)


def test_genome_dir_includes_delegated_attributes(ensembl):
    """``dir(genome)`` should surface the wrapped pyensembl Genome's
    attributes so IDE auto-completion can find them through the
    wrapper."""
    g = Genome(ensembl)
    names = dir(g)
    # Wrapper's own.
    assert "fasta" in names
    assert "sequence" in names
    assert "reference_base" in names
    # Delegated from pyensembl.
    assert "transcripts_at_locus" in names
    assert "transcript_by_id" in names
    assert "reference_name" in names


def test_genome_with_path_string_raises_importerror_when_pyfaidx_missing(
        ensembl, monkeypatch):
    """When the user passes a FASTA path string and pyfaidx isn't
    installed, the error should point at the install command rather
    than a confusing ``ModuleNotFoundError``."""
    import builtins
    real_import = builtins.__import__

    def _no_pyfaidx(name, *args, **kwargs):
        if name == "pyfaidx" or name.startswith("pyfaidx."):
            raise ImportError("simulated missing pyfaidx")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", _no_pyfaidx)

    with pytest.raises(ImportError, match="pip install pyfaidx"):
        Genome(ensembl, fasta="/nonexistent/path/to/GRCh38.fa", verify=False)


def test_genome_without_release_raises(ensembl):
    """``Genome()`` with no release argument is an error — we don't
    silently construct a placeholder that fails later."""
    with pytest.raises(ValueError, match="requires an ensembl_release"):
        Genome()


def test_genome_deepcopy_does_not_infinite_loop(ensembl):
    """``__getattr__`` delegation must not recurse on Python's
    copy/pickle dunders. The underscore guard in ``__getattr__`` is
    what prevents this; regression here would hang the test."""
    g = Genome(ensembl)
    clone = copy.deepcopy(g)
    assert clone is not g
    assert clone._ensembl is g._ensembl  # shallow share of wrapped genome
    assert clone.fasta is g.fasta


def test_genome_repr_indicates_fasta_presence(ensembl, cftr_position):
    contig, pos, base = cftr_position
    g_no = Genome(ensembl)
    g_with = Genome(ensembl, fasta=_build_fasta_around(contig, pos, base),
                    verify=False)
    assert "no FASTA" in repr(g_no)
    assert "FASTA attached" in repr(g_with)


def test_verify_emits_warning_on_mismatched_fasta(ensembl):
    class _AlwaysWrongFasta:
        def __getitem__(self, contig):
            return _AlwaysWrongSlicer()

    class _AlwaysWrongSlicer:
        def __getitem__(self, s):
            length = (s.stop - s.start) if isinstance(s, slice) else 1
            return _Span('X' * length)

    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always")
        Genome(ensembl, fasta=_AlwaysWrongFasta(), verify=True)

    disagreement = [w for w in captured
                    if "disagree" in str(w.message).lower()]
    assert disagreement, [str(w.message) for w in captured]


def test_verify_false_suppresses_check(ensembl):
    class _AlwaysWrongFasta:
        def __getitem__(self, contig):
            return _AlwaysWrongSlicer()

    class _AlwaysWrongSlicer:
        def __getitem__(self, s):
            length = (s.stop - s.start) if isinstance(s, slice) else 1
            return _Span('X' * length)

    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always")
        Genome(ensembl, fasta=_AlwaysWrongFasta(), verify=False)

    assert not any("disagree" in str(w.message).lower() for w in captured)


# --------------------------------------------------------------------
# __getattr__ delegation
# --------------------------------------------------------------------


def test_genome_delegates_transcript_by_id(ensembl):
    g = Genome(ensembl)
    # Should pass through to pyensembl's transcript_by_id.
    assert g.transcript_by_id(_CFTR_TRANSCRIPT_ID).id == _CFTR_TRANSCRIPT_ID


def test_genome_delegates_transcripts_at_locus(ensembl, cftr_position):
    g = Genome(ensembl)
    contig, pos, _ = cftr_position
    assert len(g.transcripts_at_locus(contig, pos, pos)) > 0


# --------------------------------------------------------------------
# Lookup via transcript cDNA only (no FASTA attached)
# --------------------------------------------------------------------


def test_transcript_cdna_lookup_plus_strand(ensembl, cftr_position):
    contig, pos, expected = cftr_position
    assert reference_base(ensembl, contig, pos) == expected
    # Same answer via the wrapper.
    assert Genome(ensembl).reference_base(contig, pos) == expected


def test_transcript_cdna_lookup_minus_strand(ensembl):
    minus_t = next(
        t for t in ensembl.transcripts()
        if t.strand == '-' and t.exons and t.is_protein_coding)
    pos = minus_t.exons[0].start + 5
    offset = minus_t.spliced_offset(pos)
    cdna_base = minus_t.sequence[offset].upper()
    expected = cdna_base.translate(str.maketrans("ACGT", "TGCA"))
    assert reference_base(ensembl, minus_t.contig, pos) == expected


def test_transcript_cdna_returns_empty_for_intronic_position(ensembl):
    t = ensembl.transcript_by_id(_CFTR_TRANSCRIPT_ID)
    intron_pos = t.exons[0].end + 100
    assert reference_base(ensembl, t.contig, intron_pos) == ""


# --------------------------------------------------------------------
# Lookup via attached chromosome FASTA
# --------------------------------------------------------------------


def test_chromosome_fasta_lookup_when_attached(ensembl, cftr_position):
    contig, pos, transcript_base = cftr_position
    fasta = _build_fasta_around(contig, pos, transcript_base, window=10)
    g = Genome(ensembl, fasta=fasta, verify=False)
    assert g.reference_base(contig, pos) == transcript_base


def test_chromosome_fasta_falls_through_to_cdna_when_contig_missing(
        ensembl, cftr_position):
    """A FASTA that doesn't carry the requested contig falls through
    to transcript cDNA — does not crash."""
    contig, pos, transcript_base = cftr_position
    empty_fasta = _DictBackedFasta({}, offset=1)
    g = Genome(ensembl, fasta=empty_fasta, verify=False)
    assert g.reference_base(contig, pos) == transcript_base


def test_genome_sequence_method_is_fasta_only(ensembl, cftr_position):
    """``Genome.sequence(contig, start, end)`` mirrors the proposed
    pyensembl API (openvax/pyensembl#337). Returns the + strand range
    from the attached FASTA only — does NOT fall back to transcript
    cDNA. Callers wanting the tiered lookup use ``reference_base`` /
    ``reference_range`` instead."""
    contig, pos, transcript_base = cftr_position
    fasta = _build_fasta_around(contig, pos, transcript_base, window=10)
    g = Genome(ensembl, fasta=fasta, verify=False)
    seq = g.sequence(contig, pos, pos)
    assert seq == transcript_base
    # No FASTA -> empty.
    g_no = Genome(ensembl)
    assert g_no.sequence(contig, pos, pos) == ""


# --------------------------------------------------------------------
# reference_range
# --------------------------------------------------------------------


def test_cdna_range_uses_single_transcript_fast_path(ensembl):
    t = ensembl.transcript_by_id(_CFTR_TRANSCRIPT_ID)
    start = t.exons[0].start + 5
    end = start + 10
    span = reference_range(ensembl, t.contig, start, end)
    assert len(span) == end - start + 1
    assert span[0] == reference_base(ensembl, t.contig, start)
    assert span[-1] == reference_base(ensembl, t.contig, end)


def test_cdna_range_spanning_exon_boundary_returns_empty(ensembl):
    t = ensembl.transcript_by_id(_CFTR_TRANSCRIPT_ID)
    boundary = t.exons[0].end
    span = reference_range(ensembl, t.contig, boundary - 2, boundary + 5)
    assert span == ""


def test_fasta_range_spanning_exon_boundary_returns_full_sequence(ensembl):
    t = ensembl.transcript_by_id(_CFTR_TRANSCRIPT_ID)
    boundary = t.exons[0].end
    start, end = boundary - 2, boundary + 5
    window_seq = 'ACGTACGTACGTACGTACGT'
    fasta = _DictBackedFasta({t.contig: window_seq}, offset=start)
    g = Genome(ensembl, fasta=fasta, verify=False)
    span = g.reference_range(t.contig, start, end)
    assert len(span) == end - start + 1
    assert span == window_seq[:end - start + 1].upper()


def test_reference_range_rejects_inverted_range(ensembl):
    with pytest.raises(ValueError, match="end=.*< start="):
        reference_range(ensembl, "1", 100, 50)


# --------------------------------------------------------------------
# load_vcf wiring
# --------------------------------------------------------------------


def test_load_vcf_wraps_in_varcode_genome(ensembl):
    """``load_vcf(..., genome_fasta=...)`` wraps the resolved genome
    in :class:`varcode.Genome`. The resulting collection's variants
    carry the wrapper as ``genome``."""
    import os
    import tempfile

    from varcode import load_vcf

    body = (
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t1000\t.\tA\tT\t100\tPASS\t.\n"
    )
    fd, path = tempfile.mkstemp(suffix=".vcf")
    with os.fdopen(fd, "w") as f:
        f.write(body)
    try:
        empty_fasta = _DictBackedFasta({}, offset=1)
        vc = load_vcf(path, genome="GRCh38", genome_fasta=empty_fasta)
    finally:
        os.unlink(path)

    assert isinstance(vc[0].genome, Genome)
    assert vc[0].genome.fasta is empty_fasta


# --------------------------------------------------------------------
# cryptic_exons migration: silent-bail -> loud warning
# --------------------------------------------------------------------


def test_cryptic_exons_warns_once_per_genome():
    """Cryptic-exon scoring on breakpoints outside any annotated
    transcript and without a FASTA warns exactly once per genome.
    Subsequent uncovered breakpoints on the same genome are silent."""
    from varcode import StructuralVariant
    from varcode.cryptic_exons import enumerate_from_structural_variant

    g = Genome(cached_release(81))
    # Reset the per-instance flag so the warning is armed.
    g._missing_reference_warned = False

    # No release-81 transcript lies within the 500 bp scan window of
    # either breakend (the first genes start at 1:11869 and 2:38814).
    sv = StructuralVariant(
        contig="1", start=1_000, sv_type="BND",
        alt="N]2:1000]", mate_contig="2",
        mate_start=1_000, mate_orientation="]]",
        genome=g,
    )

    with warnings.catch_warnings(record=True) as first:
        warnings.simplefilter("always")
        enumerate_from_structural_variant(sv, genome=g)
    first_no_ref = [w for w in first
                    if "no reference sequence" in str(w.message)]
    # A second uncovered call on the same genome is silent.
    with warnings.catch_warnings(record=True) as second:
        warnings.simplefilter("always")
        enumerate_from_structural_variant(sv, genome=g)
    second_no_ref = [w for w in second
                     if "no reference sequence" in str(w.message)]
    assert len(first_no_ref) == 1, [str(w.message) for w in first]
    assert not second_no_ref, [str(w.message) for w in second]
    assert g._missing_reference_warned is True


# --------------------------------------------------------------------
# Lazy deserialization & shared FASTA reader pooling (#884)
# --------------------------------------------------------------------


def test_genome_from_dict_300_variants_does_not_exhaust_fds_and_shares_reader(
        ensembl, tmp_path):
    """Regression for #884: deserializing >250 Genomes for the same FASTA opens
    zero handles until sequence access and shares one pyfaidx.Fasta reader thereafter."""
    fa = tmp_path / "ref.fa"
    fa.write_text(">1\nACGTACGT\n")

    objs = [
        Genome.from_dict({"ensembl_release": ensembl, "fasta": str(fa), "verify": False})
        for _ in range(300)
    ]
    # Lazy: zero pyfaidx readers opened during deserialization, yet repr/to_dict reflect FASTA.
    assert all(o._fasta_override is None for o in objs)
    assert "FASTA attached" in repr(objs[0])
    assert objs[0].to_dict()["fasta"] == str(fa.resolve())
    assert objs[0]._fasta_override is None

    # Accessing sequence on all 300 shares a single underlying pyfaidx.Fasta handle.
    assert all(o.sequence("1", 1, 8) == "ACGTACGT" for o in objs)
    readers = {id(o.fasta) for o in objs}
    assert len(readers) == 1
    shared_reader = objs[0].fasta
    assert not shared_reader.faidx.file.closed

    # Closing one owner leaves the shared handle open for the remaining owners.
    objs[0].close()
    assert not shared_reader.faidx.file.closed
    assert objs[-1].sequence("1", 1, 4) == "ACGT"

    # Closing every owner closes the single shared handle.
    for o in objs[1:]:
        o.close()
    assert shared_reader.faidx.file.closed


def test_genome_direct_construction_shares_reader_and_deepcopy_stays_lazy(
        ensembl, tmp_path):
    """Direct Genome(fasta=path) calls also share one handle; deepcopy stays lazy."""
    fa = tmp_path / "direct.fa"
    fa.write_text(">1\nTTAACCGG\n")

    objs = [Genome(ensembl, fasta=str(fa), verify=False) for _ in range(300)]
    shared_reader = objs[0].fasta
    assert all(o.fasta is shared_reader for o in objs)
    assert objs[-1].sequence("1", 1, 8) == "TTAACCGG"

    cloned = copy.deepcopy(objs[0])
    assert cloned._fasta_override is None
    assert cloned.sequence("1", 1, 8) == "TTAACCGG"
    assert cloned.fasta is shared_reader

    for o in objs:
        o.close()
    assert not shared_reader.faidx.file.closed
    cloned.close()
    assert shared_reader.faidx.file.closed


def test_genome_from_dict_lazy_override_precedes_native_dna(tmp_path):
    """A lazy explicit FASTA override from from_dict() must precede native PyEnsembl DNA."""
    import inspect
    from pyensembl import Genome as AnnotationGenome

    if "genome_fasta_path_or_url" not in inspect.signature(AnnotationGenome).parameters:
        pytest.skip("Native reference DNA requires PyEnsembl >= 2.11")

    native_fa = tmp_path / "native.fa"
    native_fa.write_text(">1\nCCCCCCCC\n")
    override_fa = tmp_path / "override.fa"
    override_fa.write_text(">1\nAAAAAAAA\n")

    native = AnnotationGenome(
        reference_name="GRCh38",
        annotation_name="lazy_override_test",
        genome_fasta_path_or_url=str(native_fa),
        cache_directory_path=str(tmp_path / "cache"),
    )
    try:
        restored = Genome.from_dict(
            {"ensembl_release": native, "fasta": str(override_fa), "verify": False}
        )
        assert restored._fasta_override is None
        assert restored.sequence("1", 1, 4) == "AAAA"
        restored.close()
    finally:
        native.close()


# --------------------------------------------------------------------
# Annotation-based Genome/Variant/Effect equality & serialization (#1013)
# --------------------------------------------------------------------


def _spawn_echo_variant_pairs(items):
    """Top-level helper for spawn ProcessPoolExecutor round-trip tests."""
    return [(variant, label) for variant, label in items]


def test_genome_equality_and_hash_across_serialization_and_fastas(
        ensembl, tmp_path, monkeypatch):
    """Genome wrappers follow pyensembl's rule: annotation identity, not FASTA handle or object id."""
    import copy
    import pickle
    from pyfaidx import Fasta

    fa = tmp_path / "ref.fa"
    fa.write_text(">1\nACGTACGTACGT\n")
    fa_other = tmp_path / "other.fa"
    fa_other.write_text(">1\nTTTTTTTTTTTT\n")
    link = tmp_path / "ref_link.fa"
    link.symlink_to(fa)
    subdir = tmp_path / "sub"
    subdir.mkdir()

    g_direct = Genome(ensembl, fasta=str(fa), verify=False)
    g_second = Genome(ensembl, fasta=str(fa), verify=False)
    g_other_fa = Genome(ensembl, fasta=str(fa_other), verify=False)
    g_none = Genome(ensembl)
    g_symlink = Genome(ensembl, fasta=str(link), verify=False)
    g_rewrap = Genome(g_direct)
    g_pickled = pickle.loads(pickle.dumps(g_direct))
    g_repickled = pickle.loads(pickle.dumps(g_pickled))
    g_deepcopied = copy.deepcopy(g_direct)
    g_from_dict = Genome.from_dict(g_direct.to_dict())
    g_from_json = Genome.from_json(g_direct.to_json())
    g_mem = Genome(ensembl, fasta={"1": "CCCC"}, verify=False)

    monkeypatch.chdir(subdir)
    g_relative = Genome(ensembl, fasta="../ref.fa", verify=False)

    with Fasta(str(fa)) as borrowed_reader:
        g_borrowed = Genome(ensembl, fasta=borrowed_reader, verify=False)
        equivalents = [
            g_direct, g_second, g_other_fa, g_none, g_symlink, g_relative,
            g_rewrap, g_pickled, g_repickled, g_deepcopied, g_from_dict,
            g_from_json, g_mem, g_borrowed,
        ]
        try:
            # Equality and hashing must NOT eagerly open lazy FASTA handles (#884).
            lazy_instances = [g_pickled, g_repickled, g_deepcopied, g_from_dict, g_from_json]
            for g in equivalents:
                assert g == g_direct
                assert g_direct == g
                assert hash(g) == hash(g_direct)
            assert len(set(equivalents)) == 1
            assert all(g._fasta_override is None for g in lazy_instances)

            # Equal wrappers still keep their own distinct attached DNA readers.
            assert g_direct.sequence("1", 1, 4) == "ACGT"
            assert g_other_fa.sequence("1", 1, 4) == "TTTT"
            assert g_mem.sequence("1", 1, 4) == "CCCC"

            # Opening, closing, or reassigning .fasta never mutates hash or breaks dict keys.
            h_before = hash(g_pickled)
            assert g_pickled.sequence("1", 1, 4) == "ACGT"
            assert g_pickled._fasta_override is not None
            assert hash(g_pickled) == h_before
            assert g_pickled in {g_direct: "ok"}
            g_pickled.fasta = None
            assert hash(g_pickled) == h_before
            assert g_pickled in {g_direct: "ok"}
        finally:
            for g in equivalents:
                g.close()


def test_genome_equality_distinguishes_releases_and_rejects_unarchivable_fastas(ensembl, tmp_path):
    """Different releases and bare pyensembl objects remain unequal; non-file FASTAs refuse archiving."""
    from pyensembl import cached_release

    fa = tmp_path / "a.fa"
    fa.write_text(">1\nAAAAAAAA\n")

    g_81 = Genome(ensembl, fasta=str(fa), verify=False)
    g_75 = Genome(cached_release(75), fasta=str(fa), verify=False)
    g_mem = Genome(ensembl, fasta={"1": "ACGT"}, verify=False)

    try:
        assert g_81 != g_75
        assert g_81 != ensembl
        assert ensembl != g_81
        assert Genome(ensembl) != ensembl
        assert ensembl != Genome(ensembl)

        with pytest.raises(TypeError, match="Cannot archive a Genome"):
            g_mem.to_dict()

        # Empty .filename must not silently archive cwd.
        class _EmptyFilenameFasta:
            filename = ""

            def __getitem__(self, contig):
                return "ACGT"

        g_empty_name = Genome(ensembl, fasta=_EmptyFilenameFasta(), verify=False)
        with pytest.raises(TypeError, match="Cannot archive a Genome"):
            g_empty_name.to_dict()
    finally:
        g_81.close()
        g_75.close()


def test_genome_hash_handles_unhashable_duck_typed_ensembl():
    """Duck-typed annotation genomes with __eq__ and __hash__=None still hash consistently."""

    class _UnhashableGenome:
        reference_name = "GRCh38"

        def __eq__(self, other):
            return isinstance(other, _UnhashableGenome) and self.reference_name == other.reference_name

        __hash__ = None  # type: ignore[assignment]

        def transcripts_at_locus(self, *args, **kwargs):
            return []

        fasta = None

    g1 = Genome(_UnhashableGenome())
    g2 = Genome(_UnhashableGenome())
    assert g1 == g2
    assert hash(g1) == hash(g2)
    assert g2 in {g1: "present"}


def test_variant_and_structural_variant_equality_across_genome_wrappers(ensembl, tmp_path):
    """Variant, StructuralVariant, VariantCollection, and MutationEffect match across Genome wrappers."""
    import copy
    import pickle
    from pyensembl import cached_release
    from varcode import StructuralVariant, Variant, VariantCollection, load_vcf

    fa_a = tmp_path / "a.fa"
    fa_a.write_text(">7\n" + "A" * 100 + "\n")
    fa_b = tmp_path / "b.fa"
    fa_b.write_text(">7\n" + "C" * 100 + "\n")

    vcf = tmp_path / "sample.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "7\t117559590\t.\tA\tG\t.\tPASS\t.\n"
    )

    g_a = Genome(ensembl, fasta=str(fa_a), verify=False)
    g_b = Genome(ensembl, fasta=str(fa_b), verify=False)
    g_mem = Genome(ensembl, fasta={"7": "A" * 100}, verify=False)

    try:
        v_a = Variant("7", 117559590, "A", "G", genome=g_a)
        v_b = Variant("7", 117559590, "A", "G", genome=g_b)
        v_mem = Variant("7", 117559590, "A", "G", genome=g_mem)
        v_bare = Variant("7", 117559590, "A", "G", genome=ensembl)
        v_pickled = pickle.loads(pickle.dumps(v_a))
        v_copied = copy.deepcopy(v_a)
        v_json = Variant.from_json(v_a.to_json())
        vc_vcf_1 = load_vcf(str(vcf), genome=ensembl, genome_fasta=str(fa_a))
        vc_vcf_2 = load_vcf(str(vcf), genome=ensembl, genome_fasta=str(fa_a))
        vc_vcf_bare = load_vcf(str(vcf), genome=ensembl)
        v_other_release = Variant("7", 117559590, "A", "G", genome=cached_release(75))

        all_same = [
            v_a, v_b, v_mem, v_bare, v_pickled, v_copied, v_json,
            vc_vcf_1[0], vc_vcf_2[0], vc_vcf_bare[0],
        ]
        for x in all_same:
            assert x == v_a
            assert v_a == x
            assert x == v_bare
            assert v_bare == x
            assert hash(x) == hash(v_a)
            assert x in {v_pickled: "hit"}
            assert v_pickled in {x: "hit"}
        assert len(set(all_same)) == 1
        assert v_a != v_other_release
        assert v_a.genome is g_a

        # VariantCollection union deduplicates wrapped and unwrapped loads cleanly.
        merged = VariantCollection.union(vc_vcf_1, vc_vcf_2, vc_vcf_bare)
        assert len(merged) == 1
        assert merged[0].genome == vc_vcf_1[0].genome

        # MutationEffect equality survives pickle, different FASTAs, and wrapped-vs-bare comparisons.
        eff_wrapped = v_a.effects()
        eff_other_fa = v_b.effects()
        eff_bare = v_bare.effects()
        eff_pickled = pickle.loads(pickle.dumps(eff_wrapped))
        assert eff_wrapped == eff_other_fa
        assert eff_wrapped == eff_bare
        assert eff_wrapped == eff_pickled
        assert eff_wrapped != Variant("7", 117559590, "A", "T", genome=ensembl).effects()

        # StructuralVariant inherits annotation-genome equality too.
        sv_a = StructuralVariant("7", 117559590, "DEL", end=117559650, genome=g_a)
        sv_bare = StructuralVariant("7", 117559590, "DEL", end=117559650, genome=ensembl)
        sv_pickled = pickle.loads(pickle.dumps(sv_a))
        sv_json = StructuralVariant.from_json(sv_a.to_json())
        assert sv_a == sv_bare == sv_pickled == sv_json
        assert sv_a in {sv_pickled: "sv"}
        assert sv_a != StructuralVariant("7", 117559590, "DEL", end=117559650, genome=cached_release(75))
    finally:
        g_a.close()
        g_b.close()


def test_variant_genome_fasta_survives_spawn_multiprocessing_dict_lookup(ensembl, tmp_path):
    """Variants with --genome-fasta match parent keys after crossing spawn ProcessPoolExecutor."""
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing
    from varcode import Variant

    fa = tmp_path / "ref.fa"
    fa.write_text(">20\n" + "T" * 100 + "\n")
    g = Genome(ensembl, fasta=str(fa), verify=False)
    try:
        v = Variant("20", 53576098, "T", "C", genome=g)
        ctx = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(max_workers=1, mp_context=ctx) as pool:
            returned = dict(pool.submit(_spawn_echo_variant_pairs, [(v, "germline_ev")]).result())
        assert v in returned
        assert returned[v] == "germline_ev"
        returned_v = next(iter(returned))
        assert returned_v == v
        assert returned_v.genome == v.genome
    finally:
        g.close()


def test_genome_equality_after_legacy_setstate(ensembl):
    """Legacy pickles with a 'fasta' key restored via __setstate__ compare equal by annotation."""
    import copyreg
    import pickle

    legacy_reader = _DictBackedFasta({"1": "ACGT"}, offset=1)

    class _LegacyPayload:
        def __reduce__(self):
            return copyreg._reconstructor, (Genome, object, None), {
                "_ensembl": ensembl,
                "fasta": legacy_reader,
                "_owns_fasta": False,
                "_missing_reference_warned": False,
            }

    restored = pickle.loads(pickle.dumps(_LegacyPayload()))
    assert restored == Genome(restored) == Genome(ensembl)
    assert hash(restored) == hash(Genome(restored)) == hash(Genome(ensembl))
