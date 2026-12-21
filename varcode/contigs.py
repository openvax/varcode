"""Reference-aware contig spelling conversion and vocabulary resolution.

These functions do not establish sequence/coordinate equivalence, perform
liftover, or open reference data. Callers supply the reference vocabulary.
"""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from functools import lru_cache
import re
from typing import Literal

from pyensembl.locus import normalize_chromosome


ContigResolutionStatus = Literal[
    "exact", "alias", "ambiguous", "missing", "reference_unavailable"]


def _check_reference_name(reference_name: str | None) -> None:
    if reference_name is not None:
        if not isinstance(reference_name, str):
            raise TypeError("reference_name must be a string or None")
        if not reference_name.strip():
            raise ValueError("reference_name cannot be empty")


_GRCH37_NAMES = frozenset({"grch37", "hg19", "b37", "ncbi37"})


def is_grch37(reference_name: str | None) -> bool:
    """Return whether ``reference_name`` names GRCh37/hg19 (including b37/NCBI37).

    Parameters
    ----------
    reference_name : str or None
        Assembly spelling context.

    Returns
    -------
    bool
    """
    return reference_name is not None and reference_name.strip().lower() in _GRCH37_NAMES


def is_t2t_chm13(reference_name: str | None) -> bool:
    """Return whether ``reference_name`` names T2T-CHM13v2.0 or an alias such as ``hs1``.

    Parameters
    ----------
    reference_name : str or None
        Assembly spelling context.

    Returns
    -------
    bool

    Notes
    -----
    T2T-CHM13 FASTAs hold either CHM13's own mitochondrion (CP068254.1) or the
    rCRS, both 16,569 bp, whose positions are 576 to 577 bp apart (#722, #730).
    """
    from .pinned_references import pinned_assembly

    assembly = pinned_assembly(reference_name)
    return assembly is not None and assembly.upper().startswith("T2T-CHM13")


def is_hg19_mitochondrion(
        contig: str | int, reference_name: str | None, chrm_is_rcrs: bool = False) -> bool:
    """Return whether ``contig`` denotes hg19's non-rCRS ``chrM`` / ``M``.

    Parameters
    ----------
    contig : str or int
        Contig name.
    reference_name : str or None
        Assembly spelling context.
    chrm_is_rcrs : bool, default False
        True when the input declares ``chrM`` to be the 16,569-bp rCRS (#710).

    Returns
    -------
    bool

    Notes
    -----
    hg19's chrM is NC_001807, not the rCRS (NC_012920) that Ensembl's GRCh37
    names MT, and its positions are offset from it: hg19 chrM:12995 is rCRS
    MT:12994. A variant there must not be renamed onto MT (#707). hg38's chrM
    is the rCRS, and ``chrMT`` is a chr-prefixed rCRS ``MT``.
    """
    return (not chrm_is_rcrs and is_grch37(reference_name)
            and str(contig).upper() in ("CHRM", "M"))


# The rCRS (NC_012920) is 16,569 bp; hg19's chrM (NC_001807) is 16,571 bp.
RCRS_LENGTH = 16569


def _grch37_mitochondrion_key(key: str, name: str, length: int | None) -> str:
    """Split GRCh37's two mitochondria within a resolution key (#733).

    Under GRCh37, ``chrM``/``M`` is hg19's mitochondrion and ``MT``/``chrMT``
    the rCRS: different sequences, offset from each other (#707). Spelling
    alone cannot pair them, so ``key`` (``"MT"`` for every mitochondrial
    spelling) becomes ``"MT"`` for the rCRS and ``"chrM"`` for hg19's. A
    name says which it is, except that a BAM or FASTA's own ``chrM`` is the
    rCRS when it is 16,569 bp long, as in GENCODE's GRCh37 (#710).
    """
    if key != "MT":
        return key
    rcrs = name.upper() in ("MT", "CHRMT") or length == RCRS_LENGTH
    return "MT" if rcrs else "chrM"


# Appended to errors about a GRCh37 chrM, which Ensembl's annotation lacks.
HG19_MITOCHONDRION_NOTE = (
    "hg19's chrM (NC_001807) is not the rCRS that Ensembl names MT, and its "
    "positions are offset from it; give rCRS positions on contig MT (if this "
    "chrM is already the rCRS, as in GENCODE's GRCh37, pass chrm_is_rcrs=True; "
    "load_vcf does when the VCF header gives chrM the rCRS length, 16569)")


def annotation_contig_name(
        contig: str | int, reference_name: str | None, convert_ucsc: bool = True,
        chrm_is_rcrs: bool = False) -> str:
    """Return the Ensembl annotation name of ``contig`` on ``reference_name``.

    Parameters
    ----------
    contig : str or int
        Input chromosome/contig name.
    reference_name : str or None
        Assembly spelling context.
    convert_ucsc : bool, default True
        Whether to convert UCSC and pinned GenBank/RefSeq contig spellings.
    chrm_is_rcrs : bool, default False
        Whether a GRCh37/T2T ``chrM`` input is declared to be the rCRS.

    Returns
    -------
    str
        Annotation contig spelling, leaving hg19's non-rCRS ``chrM`` unrenamed
        (#707, #710, #722, #723).
    """
    if convert_ucsc:
        # A genome ORFdata pins, such as T2T-CHM13v2.0, names each contig's
        # UCSC, GenBank and RefSeq spellings (#723).
        from .pinned_references import pinned_contig_name
        pinned = pinned_contig_name(contig, reference_name, chrm_is_rcrs)
        if pinned is not None:
            return pinned
    if convert_ucsc and is_hg19_mitochondrion(contig, reference_name, chrm_is_rcrs):
        return "chrM"
    return normalize_contig_name(contig, reference_name=reference_name, convert_ucsc=convert_ucsc)


@lru_cache(maxsize=4096)
def allele_contig(
        contig: str | int, reference_name: str | None = None, chrm_is_rcrs: bool = False,
) -> str:
    """Resolve a record's contig for indexed comparisons, retaining unplaced '0'."""
    if contig == "0" or (type(contig) is int and contig == 0):
        return "0"
    return annotation_contig_name(contig, reference_name, chrm_is_rcrs=chrm_is_rcrs)


def convert_ucsc_contig_name(contig: str, reference_name: str | None) -> str:
    """Convert UCSC chromosome and accession-bearing scaffold spellings only.

    Parameters
    ----------
    contig : str
        Contig spelling after optional case/integer normalization.
    reference_name : str or None
        Assembly spelling context (enables hg19 unversioned GL aliases).

    Returns
    -------
    str
        Converted contig spelling.
    """
    match = re.fullmatch(
        r"chr(?:Un|[0-9XYM]+)_([A-Za-z]+[0-9]+)v([0-9]+)(?:_(?:random|alt|fix))?",
        contig)
    if match:
        return "%s.%s" % (match[1].upper(), match[2])
    # UCSC hg19.chromAlias.txt assigns these unversioned names to version 1.
    # Never infer that version from a target vocabulary or a newer assembly.
    if is_grch37(reference_name):
        match = re.fullmatch(r"chr(?:Un|[0-9XYM]+)_(gl000[0-9]{3})(?:_random)?", contig)
        if match and 191 <= int(match[1][-3:]) <= 249:
            return match[1].upper() + ".1"
    if contig.startswith("chr") and "_" not in contig:
        contig = contig[3:]
    return "MT" if contig == "M" else contig


def normalize_contig_name(
        name: str | int, *, reference_name: str | None = None,
        convert_ucsc: bool = True) -> str:
    """Return a normalized spelling without querying a reference dataset.

    Parameters
    ----------
    name : str or int
        Chromosome/contig name. Uses PyEnsembl's integer and case rules.
    reference_name : str, optional
        Assembly spelling context. GRCh37/hg19 (also b37/NCBI37) enables
        unversioned UCSC GL aliases. Other names do not imply that rule.
        For an annotation genome, prefer its ``assembly`` attribute when
        available; dated annotations may use an accession as reference_name.
    convert_ucsc : bool
        Convert chr prefixes, M/MT and accession-bearing UCSC names (default
        True). False performs only PyEnsembl's case/integer normalization.

    Returns
    -------
    str
        Normalized name, with explicit accession versions retained. This is
        not a claim that the name exists in any reference. Use a resolver to
        select the actual spelling in an annotation, BAM or FASTA vocabulary.
    """
    _check_reference_name(reference_name)
    if convert_ucsc and isinstance(name, str):
        canonical_chr_match = re.fullmatch(r"chr([0-9]+|[xym]|mt)", name, flags=re.IGNORECASE)
        if canonical_chr_match:
            name = "chr" + canonical_chr_match[1].upper()
    contig = normalize_chromosome(name)
    return convert_ucsc_contig_name(contig, reference_name) if convert_ucsc else contig


def _resolution_key(name: str | int, reference_name: str | None) -> str:
    """Build a spelling key without applying annotation's zero-contig sentinel.

    ``0`` is a valid external reference name (including SAM SN). Resolving
    that name does not make it a valid Variant/annotation chromosome.
    """
    if (isinstance(name, str) and name == "0") or (type(name) is int and name == 0):
        return "0"
    return normalize_contig_name(name, reference_name=reference_name)


@dataclass(frozen=True)
class ContigResolution:
    """A name lookup with original spelling and explicit resolution state.

    ``resolved_name`` is an actual target-vocabulary name for ``exact`` or
    ``alias`` results, otherwise None. ``candidates`` contains the selected
    name or all ambiguous matches in sorted order. ``normalized_name`` is
    only a comparison key and need not occur in the target vocabulary.
    """

    original_name: str | int
    normalized_name: str
    resolved_name: str | None
    reference_name: str | None
    status: ContigResolutionStatus
    candidates: tuple[str, ...] = ()

    @property
    def resolved(self) -> bool:
        return self.resolved_name is not None

    @property
    def diagnostic(self) -> str | None:
        """Failure detail for caller-side aggregation; no warning is emitted."""
        if self.resolved:
            return None
        context = " for reference %r" % self.reference_name if self.reference_name is not None else ""
        if self.status == "reference_unavailable":
            return "Cannot resolve contig %r%s: reference names unavailable" % (self.original_name, context)
        if self.status == "ambiguous":
            return "Ambiguous contig %r%s: %s" % (
                self.original_name, context, ", ".join(repr(name) for name in self.candidates))
        return "Contig %r (normalized %r) is absent from the supplied names%s" % (
            self.original_name, self.normalized_name, context)


class ContigResolver:
    """Index one reference vocabulary for repeated exact-first name lookups.

    Parameters
    ----------
    available_contigs : iterable of str or None
        Actual names, e.g. ``bam.references``, ``genome.contigs()`` or FASTA
        keys. The iterable is consumed once and copied; duplicates are ignored.
        None means unavailable reference names. An empty iterable is an empty
        reference vocabulary, so lookups are missing rather than unavailable.
    reference_name : str, optional
        Assembly spelling context, as in :func:`normalize_contig_name`.
    contig_lengths : mapping of str to int, optional
        Lengths of some or all of ``available_contigs`` (``dict(zip(
        bam.references, bam.lengths))``). Only the GRCh37 mitochondrion uses
        them; see Notes.

    Notes
    -----
    Under GRCh37/hg19 the mitochondrion has two sequences: hg19's ``chrM``/``M``
    (NC_001807) and the rCRS (NC_012920) that Ensembl names ``MT``, with
    positions offset from each other (#707). The resolver never pairs one
    with the other: ``MT`` and ``chrMT`` match only the rCRS, and ``M`` and
    ``chrM`` only hg19's mitochondrion. A listed ``chrM`` or ``M`` with
    ``contig_lengths`` of 16,569 (the rCRS length, as in GENCODE's GRCh37,
    #710) is the rCRS, so it matches ``MT`` and not ``chrM``. Without a
    length, a listed name is read by its spelling. Other assemblies pair every
    mitochondrial spelling.

    An exact supplied spelling wins even when other aliases are present.
    Otherwise exactly one normalized match is required. Ambiguity is returned
    explicitly, never resolved by iteration order. There is no global vocabulary cache,
    warning emission, reference download, or automatic assembly inference.
    Canonical chr/mitochondrial spellings accept case variants. Other names
    retain the public normalization rules; no viral/decoy synonym catalogue
    is inferred. The valid external name ``0`` is accepted even though
    annotation/Variant chromosome normalization rejects it.
    """

    def __init__(
            self, available_contigs: Iterable[str] | None, *, reference_name: str | None = None,
            contig_lengths: Mapping[str, int] | None = None):
        _check_reference_name(reference_name)
        if isinstance(available_contigs, (str, bytes)):
            raise TypeError("available_contigs must be an iterable of names, not a string")
        self._reference_name = reference_name
        self._grch37 = is_grch37(reference_name)
        self._contig_lengths: dict[str, int] = dict(contig_lengths or {})
        self._available_contigs: frozenset[str] | None = None
        self._aliases: dict[str, tuple[str, ...]] = {}
        if available_contigs is not None:
            aliases: dict[str, set[str]] = {}
            names: set[str] = set()
            for name in available_contigs:
                if not isinstance(name, str):
                    raise TypeError("available_contigs must contain only string names")
                key = self._key(name, self._contig_lengths.get(name))
                names.add(name)
                aliases.setdefault(key, set()).add(name)
            self._available_contigs = frozenset(names)
            self._aliases = {key: tuple(sorted(values)) for key, values in aliases.items()}

    @property
    def reference_name(self) -> str | None:
        return self._reference_name

    def _key(self, name: str | int, length: int | None = None) -> str:
        key = _resolution_key(name, self.reference_name)
        if self._grch37:
            key = _grch37_mitochondrion_key(key, str(name), length)
        return key

    @property
    def available_contigs(self) -> frozenset[str] | None:
        return self._available_contigs

    def resolve(self, name: str | int) -> ContigResolution:
        """Resolve a name, preserving both the supplied and target spellings."""
        key = self._key(name)
        candidates: tuple[str, ...] = ()
        status: ContigResolutionStatus
        if self.available_contigs is None:
            status = "reference_unavailable"
        elif str(name) in self.available_contigs and self._key(
                name, self._contig_lengths.get(str(name))) == key:
            status, candidates = "exact", (str(name),)
        else:
            candidates = self._aliases.get(key, ())
            status = "alias" if len(candidates) == 1 else "ambiguous" if candidates else "missing"
        resolved = candidates[0] if status in ("exact", "alias") else None
        return ContigResolution(name, key, resolved, self.reference_name, status, candidates)


def resolve_contig_name(
        name: str | int, available_contigs: Iterable[str] | None, *,
        reference_name: str | None = None,
        contig_lengths: Mapping[str, int] | None = None) -> ContigResolution:
    """Resolve one name; reuse :class:`ContigResolver` for repeated lookups."""
    return ContigResolver(
        available_contigs, reference_name=reference_name,
        contig_lengths=contig_lengths).resolve(name)
