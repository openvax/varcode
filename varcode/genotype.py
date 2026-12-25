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

"""
Per-sample genotype representation — see openvax/varcode#267.

A ``Genotype`` captures one sample's call at one variant locus: the
alleles observed, whether the call was phased, and any supporting
FORMAT fields (AD, DP, GQ, PS) that were present in the VCF. Zygosity
is computed relative to a specific alt allele index, which matters for
multi-allelic sites where a sample may carry a different alt from the
one being queried.

This module is intentionally free of circular imports so it can be
used anywhere in varcode without pulling in the rest of the package.
"""

from dataclasses import dataclass
from enum import Enum
import re
from typing import Optional, Tuple

from serializable import DataclassSerializable

from .errors import GenotypeConflictError

_GT_TOKEN_RE = re.compile(r"(?:^|(?P<sep>[/|]))(?P<allele>\.|-?[0-9]+)")


class Zygosity(Enum):
    """Zygosity of a sample's genotype relative to a specific alt allele.

    ``ABSENT`` is distinct from ``MISSING``: ABSENT means the call
    exists but doesn't include the alt in question (e.g. the sample
    is ref-ref, or carries a *different* alt at a multi-allelic
    site). MISSING means the call itself is ``./.`` or the sample
    wasn't called.
    """
    ABSENT = "absent"
    HETEROZYGOUS = "het"
    HOMOZYGOUS = "hom"
    MISSING = "missing"


def parse_gt(
    gt_str: Optional[str],
    *,
    n_alts: int | None = None,
) -> tuple[tuple[Optional[int], ...], tuple[bool, ...]]:
    """Parse a VCF ``GT`` string into ``(alleles, allele_phased)`` per VCF 4.5 §1.6.2.

    Supports:
    * Standard diploid and polyploid calls: ``"0/1"``, ``"0|1"``, ``"0/1/2"``
    * Explicit VCF 4.5 leading phase indicators: ``"/0/1"``, ``"|0|1"``, ``"|1"``
    * Partially phased calls: ``"|0/1/2"``, ``"0|0/1"``, ``"/0|1"``
    * Haploid calls: ``"1"``, ``"0"``
    * Missing and partial missing calls: ``"./."``, ``"."``, ``"./1"``, ``""``, ``None``

    Per VCF 4.5 §1.6.2 (p. 13), each copy carries its own phasing indicator
    (``"/"`` = unphased, ``"|"`` = phased). When the leading indicator for the
    first allele is omitted:
    * For haploid calls, the copy is unphased (``False``).
    * For diploid/polyploid calls, the first allele is phased iff every
      subsequent phasing indicator is ``"|"``, and unphased otherwise.

    Parameters
    ----------
    gt_str : str or None
        Raw VCF ``GT`` string.
    n_alts : int, optional
        Complete source ALT count (including ``*`` placeholders). Allele
        indices outside ``0..n_alts`` raise ``ValueError``.

    Returns
    -------
    tuple[tuple[int | None, ...], tuple[bool, ...]]
        ``(alleles, allele_phased)`` with equal lengths.

    Raises
    ------
    ValueError
        If ``gt_str`` violates VCF ``GT`` syntax or references an out-of-range
        ALT allele index.
    """
    if not gt_str:
        return ((None,), (False,))
    if gt_str == ".":
        return ((None,), (False,))

    leading_sep: Optional[str] = None
    body = gt_str
    if body[0] in ("/", "|"):
        leading_sep = body[0]
        body = body[1:]
        if not body:
            raise ValueError(f"Malformed GT {gt_str!r}: missing allele after {leading_sep!r}")

    alleles_list: list[Optional[int]] = []
    separators: list[Optional[str]] = []
    pos = 0
    while pos < len(body):
        m = _GT_TOKEN_RE.match(body, pos)
        if m is None:
            raise ValueError(f"Malformed GT {gt_str!r}")
        sep = m.group("sep")
        if pos == 0:
            if sep is not None:
                raise ValueError(f"Malformed GT {gt_str!r}")
            separators.append(leading_sep)
        else:
            if sep is None:
                raise ValueError(f"Malformed GT {gt_str!r}")
            separators.append(sep)
        raw_allele = m.group("allele")
        if raw_allele == ".":
            alleles_list.append(None)
        else:
            val = int(raw_allele)
            if val < 0:
                if n_alts is not None:
                    raise ValueError(
                        f"GT {gt_str!r} refers to an unavailable ALT allele (expected 0..{n_alts})"
                    )
                raise ValueError(f"GT {gt_str!r} refers to an unavailable negative ALT allele")
            alleles_list.append(val)
        pos = m.end()

    if not alleles_list:
        raise ValueError(f"Malformed GT {gt_str!r}")

    alleles = tuple(alleles_list)
    if n_alts is not None and any(a is not None and not 0 <= a <= n_alts for a in alleles):
        raise ValueError(
            f"GT {gt_str!r} refers to an unavailable ALT allele (expected 0..{n_alts})"
        )

    subsequent_seps = separators[1:]
    if leading_sep is not None:
        first_phased = leading_sep == "|"
    elif subsequent_seps:
        first_phased = all(s == "|" for s in subsequent_seps)
    else:
        first_phased = False

    allele_phased = (first_phased,) + tuple(s == "|" for s in subsequent_seps)
    return alleles, allele_phased


def parse_gt_string(gt_str, *, n_alts: int | None = None):
    """Parse a VCF ``GT`` string into ``(alleles, phased)``.

    Handles standard diploid, phased, haploid, polyploid, missing, partial-missing,
    explicit VCF 4.5 leading phase prefixes (``"/0/1"``, ``"|0|1"``), and partially
    phased calls (``"|0/1/2"``, ``"0|0/1"``).

    When supplied, ``n_alts`` counts the complete source ALT list, including
    spanning deletion placeholders. Invalid syntax or allele indices raise
    ``ValueError``.

    Returns ``(alleles, phased)`` where ``alleles`` is a tuple of
    ``Optional[int]`` (``None`` for missing) and ``phased`` is ``True`` only
    when **every** copy is phased (never promoting a partially phased genotype
    to fully phased; use :func:`parse_gt` for per-copy phasing flags).
    """
    alleles, allele_phased = parse_gt(gt_str, n_alts=n_alts)
    return alleles, bool(allele_phased) and all(allele_phased)


@dataclass(frozen=True)
class Genotype(DataclassSerializable):
    """One sample's genotype at one variant locus.

    The ``alleles`` tuple encodes the observed alleles using VCF GT
    semantics: ``0`` is the reference allele, ``1`` is the first ALT
    listed on the VCF row, ``2`` is the second, and so on. ``None``
    indicates a no-call on that haplotype.

    ``phased`` is ``True`` only when every allele copy is phased. Per-copy
    VCF 4.5 phasing indicators are preserved losslessly in ``allele_phased``
    (accessed via :attr:`copy_phased`, :attr:`is_partially_phased`, and
    :attr:`is_fully_phased`).

    For varcode's variant-level API, note that ``Variant.alt`` is a
    *specific* alt (a multi-allelic VCF row is split into one Variant
    per alt). When querying zygosity relative to a Variant, use the
    variant's ``alt_allele_index`` from the collection's metadata and
    add 1 to get the GT-encoded index, then call
    :meth:`zygosity_for_alt` or :meth:`carries_alt`.
    """

    raw_gt: str
    alleles: Tuple[Optional[int], ...]
    phased: bool = False
    phase_set: Optional[int] = None
    allele_depths: Optional[Tuple[int, ...]] = None
    total_depth: Optional[int] = None
    genotype_quality: Optional[int] = None
    allele_phased: Optional[Tuple[bool, ...]] = None

    # ---- construction ------------------------------------------------

    @classmethod
    def from_sample_info(cls, sample_info):
        """Build a Genotype from parsed VCF sample metadata.

        Handles the keys varcode normally sees: ``GT``, ``AD``, ``DP``,
        ``GQ``, ``PS``. Missing keys default to ``None``.
        """
        if sample_info is None:
            return cls(
                raw_gt="./.",
                alleles=(None, None),
                phased=False,
                allele_phased=(False, False),
            )
        gt_str = sample_info.get("GT")
        if gt_str is None:
            gt_str = "./."
        alleles, allele_phased = parse_gt(gt_str)
        phased = bool(allele_phased) and all(allele_phased)
        ad = sample_info.get("AD")
        return cls(
            raw_gt=gt_str,
            alleles=alleles,
            phased=phased,
            phase_set=sample_info.get("PS"),
            allele_depths=tuple(ad) if ad is not None else None,
            total_depth=sample_info.get("DP"),
            genotype_quality=sample_info.get("GQ"),
            allele_phased=allele_phased,
        )

    # ---- general predicates (alt-agnostic) --------------------------

    @property
    def copy_phased(self) -> Tuple[bool, ...]:
        """Per-copy VCF 4.5 phasing indicators aligned with :attr:`alleles`."""
        if self.allele_phased is not None:
            return self.allele_phased
        return tuple(self.phased for _ in self.alleles)

    @property
    def is_fully_phased(self) -> bool:
        """True iff every allele copy in this call is phased."""
        flags = self.copy_phased
        return bool(flags) and all(flags)

    @property
    def is_partially_phased(self) -> bool:
        """True iff some, but not all, allele copies are phased (e.g. ``|0/1/2``, ``0|0/1``)."""
        flags = self.copy_phased
        return any(flags) and not all(flags)

    @property
    def is_called(self) -> bool:
        """True if at least one allele is non-None."""
        return any(a is not None for a in self.alleles)

    @property
    def is_missing(self) -> bool:
        return not self.is_called

    @property
    def ploidy(self) -> int:
        """Number of alleles in the call (including missing)."""
        return len(self.alleles)

    @property
    def is_haploid(self) -> bool:
        return self.ploidy == 1

    # ---- alt-relative predicates ------------------------------------

    def carries_alt(self, alt_index: int) -> bool:
        """True if this sample's genotype contains the given alt.

        ``alt_index`` uses VCF GT encoding: ``1`` is the first alt on
        the row, ``2`` is the second, etc. (i.e. one more than
        ``alt_allele_index`` from the VariantCollection metadata).
        """
        return any(
            a == alt_index
            for a in self.alleles
            if a is not None
        )

    def copies_of_alt(self, alt_index: int) -> int:
        """Number of haplotypes carrying the given alt."""
        return sum(
            1 for a in self.alleles
            if a is not None and a == alt_index
        )

    def zygosity_for_alt(self, alt_index: int) -> Zygosity:
        """Classify the sample's zygosity relative to one alt allele.

        Multi-allelic aware: ``GT=1/2`` queried for alt ``1`` returns
        ``HETEROZYGOUS`` (one copy of this alt, one of a different
        alt); queried for alt ``3`` it returns ``ABSENT``.

        Partially called genotypes (such as ``./1``) leave zygosity
        undetermined (``MISSING``) when the missing allele could change
        whether the sample is homozygous or heterozygous, while
        :meth:`carries_alt` still reports ``True`` (#843).
        """
        called = [a for a in self.alleles if a is not None]
        if len(called) == 0:
            return Zygosity.MISSING
        has_missing = len(called) < len(self.alleles)
        n_copies = sum(1 for a in called if a == alt_index)
        if n_copies == 0:
            return Zygosity.MISSING if has_missing else Zygosity.ABSENT
        if n_copies == len(self.alleles):
            return Zygosity.HOMOZYGOUS
        if n_copies < len(called):
            # At least one copy is this alt and at least one called copy is not.
            return Zygosity.HETEROZYGOUS
        # All called copies are this alt, but at least one copy is uncalled (e.g. ./1):
        # carrier status is known (carries_alt=True), but zygosity is undetermined.
        return Zygosity.MISSING

    # ---- depth helpers ----------------------------------------------

    def depth_for_alt(self, alt_index: int) -> Optional[int]:
        """Per-allele read depth for a given alt, from the ``AD`` field.

        ``AD`` is indexed with ref at position 0 and alt #1 at
        position 1, etc., so ``alt_index`` should use GT encoding
        (``1`` = first alt).
        """
        if self.allele_depths is None:
            return None
        if alt_index >= len(self.allele_depths):
            return None
        return self.allele_depths[alt_index]


def consensus_call(calls: dict[str, tuple[Genotype, int]], variant, sample: str) -> tuple[Genotype, int] | None:
    """Summarize compatible sample calls without choosing a preferred VCF.

    A joint genotype requires a common ALT index, ploidy and allele multiset,
    including missing copies. Different phase labels or copy order are local
    to each VCF. Keep phase in the summary only when all sources agree.
    """
    if not calls:
        return None
    first, index = next(iter(calls.values()))
    if len(calls) == 1:
        return first, index
    alleles = tuple(sorted(first.alleles, key=lambda a: -1 if a is None else a))
    for gt, idx in calls.values():
        if idx != index or tuple(sorted(gt.alleles, key=lambda a: -1 if a is None else a)) != alleles:
            raise GenotypeConflictError(
                f"Conflicting genotypes for sample {sample!r} at {variant} across sources "
                + ", ".join(f"{source}: GT={g.raw_gt} ALT index={i}" for source, (g, i) in calls.items()))
    same_phase = all(
        (gt.alleles, gt.copy_phased, gt.phase_set)
        == (first.alleles, first.copy_phased, first.phase_set)
        for gt, _ in calls.values()
    )
    return Genotype(
        raw_gt=first.raw_gt if same_phase else "/".join("." if a is None else str(a) for a in alleles),
        alleles=first.alleles if same_phase else alleles,
        phased=same_phase and first.is_fully_phased,
        phase_set=first.phase_set if same_phase else None,
        allele_depths=first.allele_depths if all(
            gt.allele_depths == first.allele_depths for gt, _ in calls.values()) else None,
        total_depth=first.total_depth if all(
            gt.total_depth == first.total_depth for gt, _ in calls.values()) else None,
        genotype_quality=first.genotype_quality if all(
            gt.genotype_quality == first.genotype_quality for gt, _ in calls.values()) else None,
        allele_phased=first.copy_phased if same_phase else tuple(False for _ in alleles),
    ), index


def genotypes_compatible_for_alt(
    a_gt: Genotype,
    a_alt_index: int,
    b_gt: Genotype,
    b_alt_index: int,
) -> bool:
    """Return True when two calls agree on dosage, ploidy, missing copies, and phase.

    For unphased calls, compares ``(copies_of_alt, ploidy, missing_copies)``
    using each call's own ALT index (so ``0/1`` matches ``1/0``, ``/0/1``, and
    multiallelic ``0/2`` at ALT 2). When either call carries any phased copy,
    also requires identical per-copy carrier slots, per-copy phasing flags,
    and phase set so phased distinctions are never erased (#985).
    """
    a_counts = (a_gt.copies_of_alt(a_alt_index), a_gt.ploidy, a_gt.alleles.count(None))
    b_counts = (b_gt.copies_of_alt(b_alt_index), b_gt.ploidy, b_gt.alleles.count(None))
    if a_counts != b_counts:
        return False
    if any(a_gt.copy_phased) or any(b_gt.copy_phased):
        a_slots = tuple(None if a is None else int(a == a_alt_index) for a in a_gt.alleles)
        b_slots = tuple(None if b is None else int(b == b_alt_index) for b in b_gt.alleles)
        return (a_slots, a_gt.copy_phased, a_gt.phase_set) == (
            b_slots, b_gt.copy_phased, b_gt.phase_set
        )
    return True
