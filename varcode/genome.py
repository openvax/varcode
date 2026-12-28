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

"""Declarative wrapper for a pyensembl ``Genome`` + optional chromosome FASTA.

Varcode inherits optional native reference DNA from the wrapped
pyensembl ``Genome``. An explicit ``fasta=`` overrides that source.
Without chromosome DNA, tiered lookups fall back to transcript cDNA.
Construction never opens or downloads native reference DNA.

Acts as a drop-in for ``pyensembl.Genome`` — every pyensembl attribute
is accessible via :py:meth:`__getattr__` delegation, so existing code
that calls ``genome.transcripts_at_locus(...)``,
``genome.reference_name``, etc. works unchanged.

Tracked in openvax/varcode#372 and #488.
"""

import logging
import os
import threading
import warnings
import weakref
from typing import Any, Optional

from serializable import Serializable

from .contigs import ContigResolver, is_t2t_chm13

# Module-level imports of the lookup helpers. Functions in this file
# call into them on hot paths; per-call imports would add measurable
# overhead in tight loops (e.g. left-alignment shifts in #369).
from .genome_sequence import (
    fasta_range,
    read_transcript_base,
    reference_base as _reference_base_lookup,
    reference_range as _reference_range_lookup,
)
from .pinned_references import (
    find_pinned_name, is_pinned_assembly, names_rcrs, pinned_name, pinned_spellings)
from .reference import infer_genome

logger = logging.getLogger(__name__)

# Refcounted cache of pyfaidx.Fasta readers shared across Genome instances that
# point at the same on-disk FASTA file (#884). Keyed by
# (Fasta_cls, realpath, st_dev, st_ino, st_mtime_ns, st_size) so monkeypatched
# test classes and overwritten files never collide.
_SHARED_FASTA_LOCK = threading.Lock()
_SHARED_FASTA_READERS: dict[tuple[Any, ...], list[Any]] = {}


def _open_pyfaidx_fasta(path_str: str) -> Any:
    """Open a filesystem FASTA via pyfaidx with varcode-framed errors."""
    try:
        import pyfaidx
    except ImportError as e:
        raise ImportError(
            "varcode.Genome(fasta=<path>) needs pyfaidx. Install "
            "with `pip install pyfaidx`, or pass a pre-opened FASTA "
            "object that supports fa[contig][start:end]."
        ) from e
    try:
        return pyfaidx.Fasta(path_str)
    except (FileNotFoundError, OSError) as e:
        # Frame the path error as a varcode problem so users see
        # "the FASTA you passed to Genome" rather than a bare
        # pyfaidx traceback that they have to translate back.
        raise FileNotFoundError(
            "varcode.Genome(fasta=%r): could not open FASTA at this "
            "path (%s: %s). Check the path and that the file is "
            "readable; pyfaidx needs the FASTA and a matching .fai "
            "index alongside it (the index is created automatically "
            "on first open if writable)."
            % (path_str, type(e).__name__, e)) from e


def _is_reader_closed(reader: Any) -> bool:
    faidx = getattr(reader, "faidx", None)
    file_obj = getattr(faidx, "file", None)
    return bool(getattr(file_obj, "closed", False))


def _acquire_shared_fasta(path_str: str) -> tuple[Optional[tuple[Any, ...]], Any]:
    """Return ``(cache_key, reader)`` sharing one pyfaidx.Fasta per on-disk file.

    Raises the same ``ImportError`` / ``FileNotFoundError`` as eager opening
    when ``pyfaidx`` is unavailable or ``path_str`` cannot be opened.
    """
    try:
        import pyfaidx
    except ImportError:
        return None, _open_pyfaidx_fasta(path_str)

    try:
        real_path = os.path.realpath(path_str)
        st = os.stat(real_path)
    except OSError:
        return None, _open_pyfaidx_fasta(path_str)

    key = (pyfaidx.Fasta, real_path, st.st_dev, st.st_ino, st.st_mtime_ns, st.st_size)
    with _SHARED_FASTA_LOCK:
        entry = _SHARED_FASTA_READERS.get(key)
        if entry is not None:
            reader = entry[0]
            if not _is_reader_closed(reader):
                entry[1] += 1
                return key, reader
            _SHARED_FASTA_READERS.pop(key, None)

    reader = _open_pyfaidx_fasta(path_str)
    with _SHARED_FASTA_LOCK:
        entry = _SHARED_FASTA_READERS.get(key)
        if entry is not None and not _is_reader_closed(entry[0]):
            entry[1] += 1
            shared = entry[0]
            close_duplicate = True
        else:
            _SHARED_FASTA_READERS[key] = [reader, 1]
            shared = reader
            close_duplicate = False
    if close_duplicate:
        reader.close()
    return key, shared


def _release_shared_fasta(key: Optional[tuple[Any, ...]], reader: Any) -> None:
    """Decrement a shared FASTA reader's owner count and close it on the last owner."""
    if key is None:
        if reader is not None:
            reader.close()
        return
    should_close = False
    with _SHARED_FASTA_LOCK:
        entry = _SHARED_FASTA_READERS.get(key)
        if entry is not None and entry[0] is reader:
            entry[1] -= 1
            if entry[1] <= 0:
                _SHARED_FASTA_READERS.pop(key, None)
                should_close = True
    if should_close and reader is not None:
        reader.close()


class Genome(Serializable):
    """Pyensembl ``Genome`` + optional chromosome FASTA.

    Two source layers under one object:

    * ``self.fasta`` — optional chromosome FASTA. When attached,
      :meth:`sequence` reads from it directly; :meth:`reference_base`
      and :meth:`reference_range` prefer it before falling back to
      transcript cDNA.
    * Wrapped pyensembl ``Genome`` — transcript annotations + cDNA.
      Always present; provides the fallback for exonic positions
      when no FASTA is attached.

    The two methods have intentionally different fall-through semantics:

    * :meth:`sequence` — chromosome FASTA *only*. Delegates to native
      PyEnsembl DNA when configured, including its missing-DNA and
      invalid-interval errors. Returns ``""`` for genomes without DNA
      configured. Explicit FASTA overrides retain the legacy permissive
      lookup behavior.
    * :meth:`reference_base` / :meth:`reference_range` — tiered.
      FASTA first when attached; otherwise transcript cDNA. Use these
      when you want "whatever varcode can tell you" about a position.

    Parameters
    ----------
    ensembl_release :
        Release identifier — passes through :func:`varcode.reference.infer_genome`,
        so the same shapes accepted by ``load_vcf(genome=...)`` work here
        (int, reference-name string, ``pyensembl.Genome``).
        Passing another :class:`Genome` rewraps idempotently (inheriting
        ``fasta`` unless overridden).
    fasta :
        Optional chromosome FASTA:

        * Path string — opened with pyfaidx (only required on this path).
        * ``pyfaidx.Fasta`` — used as-is.
        * Any object supporting ``fa[contig][start:end]`` and returning
          a string or an object with ``.seq``.
        * ``None`` — inherit native PyEnsembl DNA (or a rewrapped
          Genome's override). Without DNA, features fall back to cDNA.

        Its contig names may be spelled differently from the
        annotation's: a FASTA with UCSC names (``chr22``, ``chrM``)
        serves an Ensembl annotation (``22``, ``MT``). A name the FASTA
        lists is read as is; otherwise its one spelling of that contig,
        matched as :class:`~varcode.ContigResolver` matches them. A
        differently spelled mitochondrion is read only when it is the
        annotation's: under GRCh37, a ``chrM`` of the rCRS length
        (16,569 bp; hg19's own chrM is not the rCRS). For a genome
        ORFdata pins, such as T2T-CHM13v2.0, ORFdata's contig table also
        pairs GenBank and RefSeq names (``CP068277.2`` is ``1``). A T2T
        FASTA holds one of two mitochondria of the same length, so its
        ``chrM`` is read only when the reader's file name says which:
        the ``_rCRS`` analysis set's serves ``NC_012920.1``, and
        ``hs1``'s and the other sets' serve ``MT``. Readers that can't
        list their names are read by the annotation's name.

        Native and pre-opened readers are borrowed; their owner controls
        their lifetime. :meth:`close` closes only a reader this wrapper
        opened from an explicit path. Rewrapping borrows that reader, so
        keep its owning wrapper open while using it.
    verify :
        When True (default) and ``fasta`` is provided, spot-check a few
        exonic positions against pyensembl's transcript cDNA to catch
        mislabeled FASTAs (e.g. GRCh37 attached to a GRCh38 release).
        Also warns when a FASTA that lists its names names none of the
        annotation's contigs, even respelled.
        Iterates ``self.transcripts()`` which on a fresh process may
        trigger lazy DB construction; pass ``verify=False`` to defer
        that cost. Inherited native DNA is not opened or spot-checked.

    Examples
    --------

    >>> import varcode
    >>> g = varcode.Genome(81, fasta="/path/to/GRCh38.fa")  # doctest: +SKIP
    >>> vc = varcode.load_vcf("tumor.vcf", genome=g)        # doctest: +SKIP
    >>> g.sequence("7", 117_480_000, 117_480_050)           # doctest: +SKIP
    'AC...'

    Notes
    -----

    Returned sequence is always uppercase. Soft-masked (lowercase)
    repeat annotations from the FASTA are dropped — varcode treats all
    bases uniformly. Callers that need the soft-masking signal should
    read the FASTA directly.

    Matching ``pyensembl.Genome`` and ``pyensembl.EnsemblRelease``,
    attached reference DNA is a resource rather than annotation identity:
    two ``Genome`` wrappers compare equal and hash identically whenever
    they wrap equal annotation genomes (across pickling, copies, and
    different FASTA paths) without opening lazy FASTA handles.
    """

    def __init__(
            self,
            ensembl_release: Any = None,
            *,
            fasta: Optional[Any] = None,
            verify: bool = True):
        fasta_was_provided = fasta is not None
        self._fasta_override = None
        self._fasta_path: Optional[str] = None
        self._owns_fasta = False
        self._fasta_finalizer: Optional[weakref.finalize] = None
        if isinstance(ensembl_release, Genome):
            self._ensembl = ensembl_release._ensembl
            # Copy only the override (or lazy path), without opening a lazy native reader.
            self._fasta_override = ensembl_release._fasta_override
            if self._fasta_override is None:
                self._fasta_path = ensembl_release._fasta_path
        else:
            if ensembl_release is None:
                raise ValueError(
                    "varcode.Genome requires an ensembl_release argument "
                    "(int release number, reference-name string, or a "
                    "pyensembl.Genome / varcode.Genome instance).")
            self._ensembl, _ = infer_genome(ensembl_release)

        if fasta_was_provided:
            self._fasta_path = None
            if isinstance(fasta, (str, bytes, os.PathLike)):
                path_str = os.fspath(fasta)
                key, reader = _acquire_shared_fasta(os.fsdecode(path_str))
                self._fasta_override = reader
                self._owns_fasta = True
                self._fasta_finalizer = weakref.finalize(
                    self, _release_shared_fasta, key, reader)
            else:
                self._fasta_override = _resolve_fasta(fasta, self._ensembl)
                self._owns_fasta = False

        # Verify only when the caller freshly provided a FASTA.
        # Inheriting a verified FASTA on rewrap doesn't need a re-check.
        if (verify and fasta_was_provided
                and self.fasta is not None
                and self._ensembl is not None):
            _check_fasta_names_annotated_contigs(self)
            _verify_fasta_against_transcripts(self)

        # Per-instance warn-once for missing-reference signals from
        # consumers (cryptic_exons, etc.). Bound to this Genome's
        # lifetime — no module-level cache to invalidate.
        self._missing_reference_warned = False

    # Reference DNA is an attached resource, not annotation identity — matching
    # pyensembl.Genome and pyensembl.EnsemblRelease, wrappers over equal
    # annotation genomes compare equal across pickling, copies, and FASTAs.
    def __eq__(self, other: object) -> bool:
        if self is other:
            return True
        if type(self) is not type(other):
            return NotImplemented
        assert isinstance(other, Genome)
        return self._ensembl == other._ensembl

    def __hash__(self) -> int:
        try:
            return hash((type(self), self._ensembl))
        except TypeError:
            return hash((type(self), getattr(self._ensembl, "reference_name", None)))

    def to_dict(self):
        """Archive the exact annotation and an explicit FASTA path, never an open reader.

        Borrowed in-memory readers have no portable installation to reopen and
        raise instead of silently losing chromosome DNA. ORF/proteome snapshots
        retain their sequence and reference metadata independently of this API.
        """
        fasta = self._fasta_override
        if fasta is None and self._fasta_path is not None:
            return dict(ensembl_release=self._ensembl,
                        fasta=self._fasta_path,
                        verify=False)
        path = None if fasta is None else getattr(fasta, "filename", None)
        path_str = (
            os.fsdecode(os.fspath(path))
            if isinstance(path, (str, bytes, os.PathLike))
            else ""
        )
        if fasta is not None and not path_str:
            raise TypeError("Cannot archive a Genome with an in-memory FASTA reader; "
                            "use a filesystem FASTA or a native PyEnsembl DNA source")
        return dict(ensembl_release=self._ensembl,
                    fasta=None if not path_str else os.path.abspath(path_str),
                    verify=False)

    @classmethod
    def from_dict(cls, state_dict):
        """Deserialize a ``Genome`` without eagerly opening a FASTA file handle (#884).

        When ``fasta`` is a filesystem path and ``verify`` is False (the default
        emitted by :meth:`to_dict`), the path is stored lazily and opened through
        the shared reader pool on first :attr:`fasta` / :meth:`sequence` access.
        Deserializing hundreds or thousands of variants sharing one FASTA therefore
        consumes zero file descriptors until sequence lookup, and at most one
        shared descriptor across all live variants thereafter.
        """
        kwargs = cls._update_kwargs(dict(state_dict))
        fasta = kwargs.get("fasta")
        verify = kwargs.get("verify", True)
        if not verify and isinstance(fasta, (str, bytes, os.PathLike)):
            raw_path = os.fsdecode(os.fspath(fasta))
            if raw_path:
                kwargs["fasta"] = None
                genome = cls(**kwargs)
                genome._fasta_path = os.path.abspath(raw_path)
                return genome
        return cls(**kwargs)

    __str__ = object.__str__

    @property
    def fasta(self):
        """Explicit FASTA override, otherwise the lazy native DNA reader.

        Native access may index a local FASTA, but never downloads DNA.
        Returns None when native DNA is unconfigured or uninstalled.
        Assigning None removes the override and resumes native access.
        """
        if self._fasta_override is not None:
            return self._fasta_override
        if self._fasta_path is not None:
            key, reader = _acquire_shared_fasta(self._fasta_path)
            self._fasta_override = reader
            self._owns_fasta = True
            self._fasta_finalizer = weakref.finalize(
                self, _release_shared_fasta, key, reader)
            return reader
        return getattr(self._ensembl, "fasta", None)

    @fasta.setter
    def fasta(self, reader):
        if reader is self._fasta_override and self._fasta_path is None:
            return
        self.close()
        self._fasta_override = reader

    def close(self):
        """Close only a FASTA opened by this wrapper from an explicit path.

        Native genomes and borrowed readers remain open. Repeated calls
        are harmless. After closing an owned reader, assign a new reader
        (or None to resume native access) before making further lookups.
        """
        self._fasta_path = None
        if self._owns_fasta:
            finalizer = self.__dict__.get("_fasta_finalizer")
            if finalizer is not None:
                finalizer()
                self._fasta_finalizer = None
            elif self._fasta_override is not None:
                self._fasta_override.close()
            self._owns_fasta = False

    def __setstate__(self, state):
        """Restore wrappers saved before native DNA inheritance as borrowers."""
        self.__dict__.update(state)
        self.__dict__.setdefault("_fasta_path", None)
        self.__dict__.setdefault("_fasta_finalizer", None)
        if "fasta" in state:
            self._fasta_override = self.__dict__.pop("fasta")
            self._owns_fasta = False

    def __getattr__(self, name):
        """Delegate everything else to the wrapped pyensembl Genome.

        Called only when normal attribute lookup fails, so explicit
        attributes (``_ensembl``, ``fasta``, ``_missing_reference_warned``)
        still win. Underscore-prefixed names are not delegated — this
        prevents infinite recursion when Python's copy / pickle
        machinery probes for ``__deepcopy__`` / ``__reduce__`` /
        ``__getstate__`` etc., and keeps the wrapper's private state
        from accidentally pulling private state from the wrapped
        object.
        """
        if name.startswith("_"):
            raise AttributeError(name)
        ensembl = self.__dict__.get("_ensembl")
        if ensembl is None:
            raise AttributeError(
                "varcode.Genome has no wrapped pyensembl Genome; "
                "cannot resolve attribute %r" % name)
        return getattr(ensembl, name)

    def __repr__(self) -> str:
        ref = getattr(self._ensembl, "reference_name", "?")
        if self._fasta_override is not None or self._fasta_path is not None:
            fasta_repr = "FASTA attached"
        elif getattr(self._ensembl, "requires_genome_fasta", False):
            fasta_repr = "native FASTA configured"
        else:
            fasta_repr = "no FASTA"
        return "varcode.Genome(reference_name=%r, %s)" % (ref, fasta_repr)

    def __dir__(self):
        """Include attributes of the wrapped pyensembl Genome so
        ``dir(genome)`` and IDE auto-completion surface the full
        delegated API, not just the wrapper's own attributes."""
        own = set(super().__dir__())
        ensembl = self.__dict__.get("_ensembl")
        if ensembl is not None:
            own.update(dir(ensembl))
        return sorted(own)

    # -- chromosome FASTA API ------------------------------------------

    def sequence(self, contig: str, start: int, end: int) -> str:
        """Chromosome FASTA sequence on the ``+`` strand.

        Uses 1-based inclusive coordinates and returns uppercase DNA.
        Configured native DNA delegates to PyEnsembl: missing DNA raises
        ``MissingGenomeFastaError``; invalid coordinates or absent contigs
        raise ``ValueError``. Install native DNA explicitly with
        ``download_genome_fasta()`` before querying remote sources.

        Without configured DNA, returns ``""``. Explicit overrides use
        the legacy permissive reader (unreadable intervals return ``""``).
        Does not fall back to cDNA; use :meth:`reference_base` or
        :meth:`reference_range` for tiered lookup.
        """
        if (self._fasta_override is None
                and self._fasta_path is None
                and getattr(self._ensembl, "requires_genome_fasta", False)):
            return self._ensembl.sequence(contig, start, end)
        fasta = self.fasta
        if fasta is None:
            return ""
        return fasta_range(fasta, self._fasta_contig(contig), start, end)

    def _fasta_contig(self, contig):
        """The attached FASTA's own name for annotation ``contig`` (#721).

        Each name is resolved once per reader; see the ``fasta``
        parameter for the rules. Absent or ambiguous names are read as
        given, which finds nothing.
        """
        fasta = self.fasta
        spellings = self.__dict__.get("_fasta_spellings")
        if spellings is None or spellings[0] is not fasta:
            names = _fasta_names(fasta)
            reference_name = _contig_reference_name(self._ensembl)
            resolver, pinned = None, {}
            if names is not None:
                resolver = ContigResolver(
                    names, reference_name=reference_name,
                    contig_lengths=_fasta_mitochondrion_lengths(fasta, names))
                pinned = _pinned_spellings(fasta, reference_name, names)
            spellings = self._fasta_spellings = (fasta, resolver, pinned, {})
        _, resolver, pinned, found = spellings
        name = found.get(contig)
        if name is None:
            name = found[contig] = _fasta_spelling(resolver, pinned, fasta, contig)
        return name

    # -- tiered lookup convenience -------------------------------------

    def reference_base(self, contig: str, position: int) -> str:
        """Tiered ``+`` strand base lookup (FASTA → transcript cDNA → ``""``).

        Convenience method delegating to
        :func:`varcode.genome_sequence.reference_base`.
        """
        return _reference_base_lookup(self, contig, position)

    def reference_range(self, contig: str, start: int, end: int) -> str:
        """Tiered ``+`` strand range lookup. All-or-nothing — returns
        ``""`` if any position in the range is uncovered by the chosen
        source."""
        return _reference_range_lookup(self, contig, start, end)


# --------------------------------------------------------------------
# Internal helpers
# --------------------------------------------------------------------


def _resolve_fasta(arg: Any, ensembl_genome: Any) -> Any:
    """Validate and normalize a FASTA argument.

    Path strings open via pyfaidx; objects are probed against a known
    contig from the genome (``hasattr(arg, '__getitem__')`` alone is
    too permissive — strings, lists, etc. all have it but don't honor
    the slice protocol).
    """
    if isinstance(arg, (str, bytes, os.PathLike)):
        return _open_pyfaidx_fasta(os.fsdecode(os.fspath(arg)))

    # Probe a name the reader lists, if it lists any: its spelling of the
    # annotation's names (chr1 for 1) need not match.
    names = _fasta_names(arg)
    probe_contig = names[0] if names else _probe_contig_for_validation(ensembl_genome)
    if probe_contig is None:
        # Can't validate (genome reports no contigs). Accept on faith;
        # the first real lookup will fail loudly if the object is malformed.
        return arg
    try:
        slicer = arg[probe_contig]
        _ = slicer[0:1]
    except Exception as e:
        raise TypeError(
            "varcode.Genome: object of type %s does not honor the "
            "pyfaidx-style protocol fa[contig][start:end] (probe "
            "against contig %r failed: %s). Pass a path, a pyfaidx.Fasta, "
            "or an object with the same indexing shape."
            % (type(arg).__name__, probe_contig, e))
    return arg


def _probe_contig_for_validation(genome: Any) -> Optional[str]:
    """Pick a contig name from the genome for probing a candidate FASTA.
    Returns ``None`` if the genome can't enumerate."""
    if genome is None:
        return None
    for accessor in ("contigs", "all_contigs"):
        getter = getattr(genome, accessor, None)
        if callable(getter):
            try:
                contigs = list(getter())
            except Exception:
                contigs = []
            if contigs:
                return contigs[0]
    return None


def _fasta_names(fasta: Any) -> Optional[list]:
    """The contig names a FASTA reader lists (``pyfaidx.Fasta`` and
    mappings do), or None for readers that can't list them."""
    keys = getattr(fasta, "keys", None)
    if not callable(keys):
        return None
    try:
        return [name for name in keys() if isinstance(name, str)]
    except Exception:
        return None


def _contig_reference_name(genome: Any) -> Optional[str]:
    """The assembly whose contig spelling rules apply, as ``load_vcf`` reads it."""
    name = getattr(genome, "assembly", None) or getattr(genome, "reference_name", None)
    return name if isinstance(name, str) and name.strip() else None


def _fasta_spelling(
        resolver: Optional[ContigResolver], pinned: dict, fasta: Any, contig: Any) -> Any:
    """``contig`` as the FASTA spells it, or ``contig`` itself when the
    FASTA lists it, can't list its names, or has no single match.

    ``pinned`` holds the spellings ORFdata's contig table gives a pinned
    genome's contigs (:func:`_pinned_spellings`). They are tried before
    the resolver's aliases.
    """
    if resolver is None:
        return contig
    try:
        resolution = resolver.resolve(contig)
    except (TypeError, ValueError):
        return contig
    if resolution.status == "exact":
        return contig
    if contig in pinned:
        return pinned[contig]
    if resolution.status != "alias":
        return contig
    # T2T-CHM13 FASTAs hold either CHM13's own mitochondrion or the rCRS,
    # both 16,569 bp, with positions 576 to 577 bp apart (#722), so a
    # respelling never chooses between them; only a file name can
    # (:func:`_pinned_spellings`).
    if resolution.normalized_name == "MT" and is_t2t_chm13(resolver.reference_name):
        return contig
    return resolution.resolved_name


def _pinned_spellings(fasta: Any, reference_name: Optional[str], names: list) -> dict:
    """Each contig's one spelling in ``fasta`` by ORFdata's contig table,
    for a genome ORFdata pins, such as T2T-CHM13v2.0 (#723).

    The table names each contig's UCSC, GenBank and RefSeq spellings, so
    NCBI's FASTAs are read too (``CP068277.2`` is ``1``). Which
    mitochondrion a T2T FASTA's ``chrM`` is depends on the file: the
    ``_rCRS`` analysis set's is the rCRS, which the annotation names
    ``NC_012920.1``, and the others' is CHM13's own, ``MT``. So the
    mitochondrion is paired only when the reader's file name says which
    file it is (#722). Empty for any other genome.
    """
    if not is_pinned_assembly(reference_name):
        return {}
    filename = getattr(fasta, "filename", None)
    name = None
    if isinstance(filename, (str, bytes, os.PathLike)):
        name = find_pinned_name(os.fsdecode(filename))
    row = None if name is None else pinned_name(name)
    if row is None or row["genome"] is None:
        table = pinned_spellings(reference_name, mitochondrion=False)
    else:
        table = pinned_spellings(reference_name, names_rcrs(name))
    listed = set(names)
    spellings = {}
    for contig, aliases in table.items():
        options = aliases & listed
        if len(options) == 1:
            spellings[contig] = options.pop()
    return spellings


def _fasta_mitochondrion_lengths(fasta: Any, names: list) -> dict:
    """Lengths of the FASTA's mitochondrial contigs, which
    :class:`ContigResolver` reads under GRCh37 to tell hg19's chrM from the
    rCRS (#707, #710). Other contigs' lengths are never read."""
    lengths = {}
    for name in names:
        if name.upper() in ("M", "CHRM"):
            try:
                lengths[name] = len(fasta[name])
            except Exception as exc:
                # pyfaidx's FetchError/FastaIndexingError inherit from
                # Exception (not OSError), and custom FASTA wrappers may raise
                # arbitrary errors when probing mitochondrial lengths.
                logger.debug(
                    "Could not read length of mitochondrial contig %r from FASTA: %s",
                    name,
                    exc,
                )
    return lengths


def _check_fasta_names_annotated_contigs(genome: "Genome") -> None:
    """Warn when an attached FASTA that lists its names names none of
    the annotation's contigs, even respelled: every lookup on an annotated
    contig would find nothing, silently (#721). Warns, as the cDNA
    spot-check does: a FASTA of only unannotated contigs (a transgene,
    a virus) still serves variants on them."""
    names = _fasta_names(genome.fasta)
    try:
        contigs = list(genome._ensembl.contigs())
    except Exception:
        return
    if not names or not contigs:
        return
    listed = set(names)
    if any(genome._fasta_contig(contig) in listed for contig in contigs):
        return
    warnings.warn(
        "varcode.Genome: the FASTA names none of the %d contigs in the %s "
        "annotation, even allowing for spellings such as chr22 for 22, so "
        "it gives annotated contigs no DNA. It has %s; the annotation has "
        "%s. Attach DNA of this assembly whose contig names are the "
        "annotation's or their UCSC spellings, or pass verify=False to "
        "suppress this check."
        % (len(contigs), _contig_reference_name(genome._ensembl) or "attached",
           _some(names), _some(contigs)),
        stacklevel=3)


def _some(names: list, shown: int = 5) -> str:
    listed = ", ".join(repr(name) for name in names[:shown])
    return listed + (", …" if len(names) > shown else "")


def _verify_fasta_against_transcripts(genome: "Genome") -> None:
    """Spot-check that the attached FASTA matches pyensembl's transcript
    cDNA at a few exonic positions. Warns (does not raise) on mismatch
    so users with intentionally-divergent setups can override with
    ``verify=False``.
    """
    try:
        transcripts = list(genome._ensembl.transcripts())[:50]
    except Exception:
        return

    checked = 0
    mismatches = []
    for t in transcripts:
        if checked >= 3:
            break
        if not t.exons:
            continue
        try:
            exon = t.exons[0]
            position = exon.start + 1
            transcript_base = read_transcript_base(t, position)
            fasta_base = fasta_range(
                genome.fasta, genome._fasta_contig(t.contig), position, position)
        except Exception:
            continue
        if not fasta_base or not transcript_base:
            continue
        checked += 1
        if fasta_base != transcript_base:
            mismatches.append((t.contig, position, fasta_base, transcript_base))

    if mismatches:
        details = "; ".join(
            "%s:%d FASTA=%r vs transcript=%r" % m for m in mismatches)
        warnings.warn(
            "varcode.Genome: FASTA contents disagree with pyensembl "
            "transcript sequence at %d/%d probed positions (%s). "
            "The attached FASTA may be for a different build than "
            "the pyensembl release (e.g. GRCh37 vs GRCh38). Pass "
            "verify=False to suppress this check."
            % (len(mismatches), checked, details),
            stacklevel=3)
