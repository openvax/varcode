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

"""Germline-aware annotation.

Effect prediction against the reference genome is the wrong baseline
for somatic-variant analysis in a real patient. The correct baseline
is the patient's germline. This module defines the input contract —
the :class:`GermlineContext` object — and the effect prediction that
consumes it (:func:`predict_germline_aware_effect`).

A :class:`GermlineContext` is the patient's germline plus enough
metadata for the effect classifier to handle it correctly:

* the variants themselves (as a :class:`~varcode.VariantCollection`);
* a :class:`Completeness` flag declaring whether the call set is a real
  germline (every position is implicitly ref/ref unless listed) or a
  sparser shape (somatic caller's "normal" column, hotspots-only,
  panel of normals) where absence does not imply ref/ref;
* the reference build, so a mismatch with the somatic VCF surfaces as
  a hard error before any nonsense annotation gets emitted.

The four canonical input shapes from #268 each have a constructor:

============================== ===========================
:meth:`GermlineContext.from_germline_vcf`         Route 1
:meth:`GermlineContext.from_multi_sample_vcf`     Route 2
:meth:`GermlineContext.from_variants`             Direct (tests, custom pipelines)
:meth:`GermlineContext.empty`                     Route 3 explicit fallback
============================== ===========================

Route 5 (``INFO=GERMLINE`` flags on a single VCF) is deferred — it's a
small adapter that lives in the loader once it has a clear consumer.
"""
from __future__ import annotations

import bisect
import enum
import itertools
import logging
import numbers
import re
import warnings
from dataclasses import dataclass, field
from typing import (
    TYPE_CHECKING,
    Any,
    Iterable,
    List,
    Mapping,
    Optional,
    Tuple,
)

if TYPE_CHECKING:
    from .variant_collection import VariantCollection

logger = logging.getLogger(__name__)

#: Default cap on phase hypotheses per somatic variant: up to three
#: independently unphased germline variants (2**3 = 8).
DEFAULT_MAX_PHASE_HYPOTHESES = 8


_ACCESSION_CONTIG_RE = re.compile(r"^[A-Za-z]{2}_?[0-9]+")


def _contig_key(
        contig: str | int,
        reference_name: Optional[str] = None,
        chrm_is_rcrs: bool = False) -> str:
    """Canonical contig lookup key for germline indexing and overlap checks.

    Delegates to :func:`varcode.contigs.annotation_contig_name` so UCSC
    ``chr``-prefixed spellings (``chr15`` ↔ ``15``, ``chrX`` ↔ ``X``,
    ``chrM`` ↔ ``MT`` on GRCh38, UCSC scaffolds, and pinned assembly aliases)
    align without silently merging GRCh37's non-rCRS ``chrM`` with ``MT``.
    """
    if (isinstance(contig, str) and contig == "0") or (
            type(contig) is int and contig == 0):
        return "0"
    from .contigs import annotation_contig_name
    return annotation_contig_name(
        contig,
        reference_name=reference_name,
        convert_ucsc=True,
        chrm_is_rcrs=chrm_is_rcrs,
    )


def _contig_naming_style(contig: str) -> str:
    if contig.lower().startswith("chr"):
        return "chr_prefix"
    if _ACCESSION_CONTIG_RE.match(contig):
        return "accession"
    return "ensembl"


class Completeness(enum.Enum):
    """How exhaustive the germline call set is — the load-bearing
    flag that pins what *absence* of a call at a position means.

    The same data structure ("a list of germline variants") can come
    from very different pipelines, and downstream effect prediction
    cannot make the right call without knowing which:

    * If a position is **absent** from a real germline VCF emitted
      by a germline caller that examined the entire normal BAM, the
      patient is ref/ref there. Effect prediction proceeds
      reference-relative at that codon.
    * If a position is **absent** from the ``NORMAL`` column of a
      somatic-caller VCF, it likely means the somatic caller didn't
      emit a row — not that the position is ref/ref. The patient's
      germline state at that codon is unknown.
    * If a position is **absent** from a panel-of-normals filter
      list, it definitely doesn't imply ref/ref — the file only
      lists curated hotspots.

    Mis-treating "absent" as "ref/ref" silently produces wrong
    germline-aware effects on somatic variants in long stretches of
    the genome the somatic caller never touched. The flag exists so
    that uncertainty is surfaced instead of silently corrupting
    clinical annotation.

    Values
    ------

    +-------------------+-----------------------------------+--------------------------+
    | Value             | Typical pipeline of origin        | Absence at a position    |
    +===================+===================================+==========================+
    | :attr:`COMPLETE`  | Germline caller (DeepVariant,     | ⇒ ref/ref                |
    |                   | HaplotypeCaller, Strelka2         |                          |
    |                   | germline) on the normal BAM       |                          |
    +-------------------+-----------------------------------+--------------------------+
    | :attr:`SPARSE`    | ``NORMAL`` column of a somatic    | ⇒ unknown (probably      |
    |                   | tumor-vs-normal VCF (Mutect2,     |   ref/ref but not        |
    |                   | Strelka2 somatic, VarScan2        |   queried)               |
    |                   | somatic)                          |                          |
    +-------------------+-----------------------------------+--------------------------+
    | :attr:`HOTSPOTS_  | Panel-of-normals filter list,     | ⇒ definitely unknown.    |
    | ONLY`             | ClinVar pathogenic list, single-  |   Strictly weaker        |
    |                   | hotspot allowlists                |   evidence than SPARSE.  |
    +-------------------+-----------------------------------+--------------------------+
    | :attr:`EMPTY`     | "I have no germline data" —       | n/a (no germline-aware   |
    |                   | explicit fallback, used so users  | logic runs; equivalent to|
    |                   | opt into reference-relative       | not passing germline= at |
    |                   | annotation rather than getting it | all)                     |
    |                   | by accident from a missing kwarg  |                          |
    +-------------------+-----------------------------------+--------------------------+

    How effect prediction uses this
    -------------------------------

    When a somatic variant lands in a transcript window that has no
    germline calls, :func:`predict_germline_aware_effect` reads this
    flag:

    * ``COMPLETE`` → patient is ref/ref in this window; emit the
      reference-relative effect.
    * ``SPARSE`` / ``HOTSPOTS_ONLY`` → patient's germline is
      unknown in this window; emit the reference-relative effect
      with ``effect.germline_unknown = True``.
    * ``EMPTY`` → no germline-aware logic; reference-relative.

    Constructors and defaults
    -------------------------

    :meth:`GermlineContext.from_germline_vcf` defaults to
    ``COMPLETE`` because that's almost always what
    a real germline VCF is.

    :meth:`GermlineContext.from_multi_sample_vcf` requires the
    caller to declare completeness explicitly (no default) — a
    multi-sample VCF could be either, and silently defaulting
    either direction is a correctness bug waiting to happen.

    :meth:`GermlineContext.empty` always sets ``EMPTY``.
    """
    COMPLETE = "complete"
    SPARSE = "sparse"
    HOTSPOTS_ONLY = "hotspots_only"
    EMPTY = "empty"


class GenomeBuildMismatchError(ValueError):
    """Raised when a germline VCF and a somatic VCF were called against
    different reference genome builds (e.g. GRCh37 vs GRCh38). Effect
    coordinates from the two VCFs cannot be meaningfully composed.

    Subclasses :class:`ValueError` so callers that already catch
    ``ValueError`` for ``ReferenceMismatchError`` continue to work.
    Set ``validate_reference=False`` on the call site if the user
    has explicitly lifted over one VCF into the other build and
    knows what they're doing.
    """

    def __init__(self, somatic_reference, germline_reference):
        self.somatic_reference = somatic_reference
        self.germline_reference = germline_reference
        super().__init__(
            "Genome build mismatch: somatic VCF uses %r, germline "
            "context uses %r. Effect coordinates from the two cannot "
            "be composed without lift-over. If you've already lifted "
            "over one VCF into the other build, pass "
            "validate_reference=False to skip this check." % (
                somatic_reference, germline_reference))


@dataclass(frozen=True)
class GermlineContext:
    """The patient's germline, packaged with completeness metadata
    and reference-build info for cross-VCF validation.

    Construct via the ``from_*`` classmethods rather than instantiating
    directly; the constructors apply the input-shape-specific
    validation each route needs.

    Attributes
    ----------
    variants
        The germline variants as a :class:`~varcode.VariantCollection`.
        Empty for :meth:`empty` contexts.
    completeness
        How to interpret absence-of-a-call (see :class:`Completeness`).
    reference_name
        The genome reference these variants were called against —
        ``"GRCh37"``, ``"GRCh38"``, ``"hg19"``, etc. ``None`` when the
        context is empty or the reference is unknown. Used by
        :meth:`validate_against` to fail fast on cross-VCF build
        mismatches.
    metadata
        Open-ended dict for caller-supplied annotations (source
        caller name, sample identifier, normalization tool, etc.).
        Not interpreted by varcode; rides along for downstream
        consumers and serialization.
    max_phase_hypotheses
        Most cis/trans phase hypotheses to enumerate for one somatic
        variant (default 8, i.e. up to three unphased germline variants
        nearby). Beyond it, effects are :class:`~varcode.Unresolved` with
        ``mechanism="hypothesis_limit"``. Change it with
        ``dataclasses.replace(ctx, max_phase_hypotheses=16)``.

    Examples
    --------
    Route 1 — full germline call set::

        ctx = GermlineContext.from_germline_vcf("normal.vcf")

    Route 2 — multi-sample VCF, extract a column. The user must
    declare completeness explicitly because absence-from-a-multi-
    sample column rarely means ref/ref::

        ctx = GermlineContext.from_multi_sample_vcf(
            "merged.vcf", sample="NORMAL", completeness=Completeness.SPARSE)

    Direct construction (tests, custom pipelines)::

        ctx = GermlineContext.from_variants(
            germline_variants, completeness=Completeness.COMPLETE,
            reference_name="GRCh38")

    Explicit empty context — opt-in to reference-relative fallback::

        ctx = GermlineContext.empty()
    """

    variants: "VariantCollection"
    completeness: Completeness = Completeness.COMPLETE
    reference_name: Optional[str] = None
    metadata: Mapping[str, Any] = field(default_factory=dict)
    max_phase_hypotheses: int = DEFAULT_MAX_PHASE_HYPOTHESES

    def __post_init__(self):
        object.__setattr__(self, "max_phase_hypotheses", check_max_hypotheses(
            self.max_phase_hypotheses, "max_phase_hypotheses"))

    # --- Constructors -------------------------------------------------------

    @classmethod
    def from_germline_vcf(
            cls,
            path: str,
            *,
            completeness: Completeness = Completeness.COMPLETE,
            metadata: Optional[Mapping[str, Any]] = None,
            **load_vcf_kwargs) -> "GermlineContext":
        """Load a full germline VCF into a context.

        ``load_vcf_kwargs`` are passed through to
        :func:`varcode.load_vcf` — for example ``genome=`` or
        ``only_passing=False``. The returned context defaults to
        ``Completeness.COMPLETE``; pass ``completeness=`` only if the
        VCF is something other than a real germline call set.
        """
        # Lazy import to avoid pulling vcf.py into the import graph
        # for callers who don't need it.
        from .vcf import load_vcf
        vc = load_vcf(path, **load_vcf_kwargs)
        if len(vc) == 0:
            warnings.warn(
                "Loaded germline VCF %r contains zero variants. This "
                "is almost always a wrong-file error; effect "
                "prediction will silently fall through to "
                "reference-relative on every somatic variant." % path)
        return cls(
            variants=vc,
            completeness=completeness,
            reference_name=cls._reference_name_of(vc),
            metadata=dict(metadata or {}),
        )

    @classmethod
    def from_multi_sample_vcf(
            cls,
            path: str,
            sample: str,
            *,
            completeness: Completeness,
            metadata: Optional[Mapping[str, Any]] = None,
            **load_vcf_kwargs) -> "GermlineContext":
        """Load a multi-sample VCF and extract one sample's calls as
        the germline.

        ``completeness`` is required (no default) — multi-sample VCFs
        from somatic callers (Mutect2's ``NORMAL`` column, e.g.) are
        almost always sparse, but pure-germline multi-sample VCFs
        (1000G, gnomAD batch genotyping) are complete. Forcing the
        caller to declare prevents subtle correctness bugs from
        treating a sparse column as if absence implied ref/ref.

        The sample is filtered post-load. If you need per-sample
        zygosity information, pass ``include_info=True`` (the default)
        and consult ``vc.metadata[variant]["sample_info"][sample]``
        downstream.
        """
        from .vcf import load_vcf
        vc = load_vcf(path, **load_vcf_kwargs)
        if sample not in cls._samples_of(vc):
            from .errors import SampleNotFoundError
            raise SampleNotFoundError(
                "Sample %r not present in %s. Available samples: %s" % (
                    sample, path, sorted(cls._samples_of(vc))))
        # Filter to variants where the named sample has a non-ref call.
        # The base VariantCollection isn't intrinsically sample-aware;
        # this is a conservative subset that the caller can refine.
        filtered = cls._variants_called_in_sample(vc, sample)
        meta = dict(metadata or {})
        meta.setdefault("source_path", path)
        meta.setdefault("sample", sample)
        return cls(
            variants=filtered,
            completeness=completeness,
            reference_name=cls._reference_name_of(vc),
            metadata=meta,
        )

    @classmethod
    def from_variants(
            cls,
            variants,
            *,
            completeness: Completeness = Completeness.COMPLETE,
            reference_name: Optional[str] = None,
            metadata: Optional[Mapping[str, Any]] = None) -> "GermlineContext":
        """Construct from an already-built :class:`VariantCollection`
        or any iterable of :class:`Variant` objects.

        Useful for tests, hand-built pipelines, and downstream tools
        that already have variants in memory and don't need to re-parse
        a VCF. ``reference_name`` should be passed explicitly when not
        carried by the variants themselves; otherwise cross-VCF
        validation will be a no-op.
        """
        from .variant_collection import VariantCollection
        if isinstance(variants, VariantCollection):
            vc = variants
        else:
            vc = VariantCollection(list(variants))
        if reference_name is None:
            reference_name = cls._reference_name_of(vc)
        return cls(
            variants=vc,
            completeness=completeness,
            reference_name=reference_name,
            metadata=dict(metadata or {}),
        )

    @classmethod
    def empty(cls) -> "GermlineContext":
        """Explicit no-germline context. Use this in pipelines where
        ``germline=`` is structurally required but the caller has no
        germline data — it documents intent better than passing
        ``None``, and downstream code can rely on the kwarg always
        being a :class:`GermlineContext`.

        Effect prediction with an empty context falls through to
        reference-relative annotation (no patient transcript
        construction), with no warnings — the caller has explicitly
        opted in to the fallback.
        """
        from .variant_collection import VariantCollection
        return cls(
            variants=VariantCollection([]),
            completeness=Completeness.EMPTY,
            reference_name=None,
            metadata={},
        )

    # --- Public API ---------------------------------------------------------

    def homozygous(self, variants) -> Tuple:
        """The ``variants`` this context's sample carries on both haplotypes.

        Needs genotypes for one sample: ``metadata["sample"]`` or the only
        sample in :attr:`variants`. Without them nothing is reported.
        """
        from .genotype import Zygosity
        sample = self.metadata.get("sample")
        if sample is None:
            samples = self.variants.samples if self.variants is not None else ()
            if len(samples) != 1:
                return ()
            sample = samples[0]
        return tuple(
            v for v in variants
            if self.variants.zygosity(v, sample) is Zygosity.HOMOZYGOUS)

    def __bool__(self) -> bool:
        """Truthy when there's something to apply. ``EMPTY`` contexts
        are falsy so ``if germline_context:`` reads idiomatically."""
        return self.completeness is not Completeness.EMPTY and len(self.variants) > 0

    def __len__(self) -> int:
        return len(self.variants)

    def __iter__(self):
        return iter(self.variants)

    def validate_against(
            self,
            somatic,
            *,
            validate_reference: bool = True) -> None:
        """Cross-validate this context with a somatic
        :class:`VariantCollection`. Hard error on reference-build
        mismatch unless ``validate_reference=False``; warn on
        suspicious shapes (empty germline, sparse coverage with no
        overlap with somatic, etc.).

        Called automatically by :meth:`Variant.effects` /
        :meth:`VariantCollection.effects` when a context is supplied;
        callers running validation manually can do so up front to fail
        fast before annotation.
        """
        if not isinstance(self, GermlineContext):
            raise TypeError(
                "validate_against expects self to be a GermlineContext")
        somatic_ref = self._reference_name_of(somatic)
        if validate_reference and self.reference_name and somatic_ref:
            if self.reference_name != somatic_ref:
                raise GenomeBuildMismatchError(
                    somatic_reference=somatic_ref,
                    germline_reference=self.reference_name)
        if (self.completeness is not Completeness.EMPTY
                and len(self.variants) == 0):
            warnings.warn(
                "GermlineContext is non-empty by completeness flag (%s) "
                "but holds zero variants — likely a wrong-file or "
                "filter-too-aggressive error." % self.completeness.value)
        elif len(self.variants) > 0:
            somatic_contigs = set()
            ref_for_somatic = somatic_ref or self.reference_name
            try:
                for v in somatic:
                    c = getattr(v, "contig", None)
                    if c is not None:
                        somatic_contigs.add(_contig_key(
                            c,
                            reference_name=ref_for_somatic,
                            chrm_is_rcrs=bool(getattr(v, "chrm_is_rcrs", False)),
                        ))
            except TypeError:
                pass
            if somatic_contigs:
                germline_contigs = set(self._index().keys())
                if somatic_contigs.isdisjoint(germline_contigs):
                    mito_mismatch = (
                        ("chrM" in somatic_contigs and "MT" in germline_contigs)
                        or ("MT" in somatic_contigs and "chrM" in germline_contigs)
                    )
                    style_mismatch = {
                        _contig_naming_style(c) for c in somatic_contigs
                    }.isdisjoint({
                        _contig_naming_style(c) for c in germline_contigs
                    })
                    if mito_mismatch or style_mismatch:
                        warnings.warn(
                            "GermlineContext contigs %s and somatic contigs %s "
                            "share no normalized names — germline lookup will "
                            "not match across disjoint contig naming conventions."
                            % (
                                sorted(germline_contigs)[:5],
                                sorted(somatic_contigs)[:5],
                            )
                        )

    def variants_in_window(
            self,
            contig: str,
            start: int,
            end: int) -> Tuple:
        """Germline variants overlapping ``[start, end]`` on
        ``contig`` (inclusive on both ends).

        Contig spellings are normalized with reference-aware rules
        (``"chr15"`` and ``"15"`` match; GRCh37 non-rCRS ``"chrM"`` stays
        distinct from ``"MT"`` unless ``chrm_is_rcrs=True``).

        Used by :func:`predict_germline_aware_effect` and
        :class:`~varcode.TranscriptModelEffectAnnotator`.
        Lazy interval index is built on first call and cached on the
        instance — subsequent calls are O(log N) per contig.

        Returns a tuple (immutable) so callers can safely cache the
        result without worrying about the underlying index mutating.
        """
        index = self._index()
        entry = index.get(contig)
        if entry is None:
            entry = index.get(
                _contig_key(contig, reference_name=self.reference_name))
        if entry is None:
            return ()
        starts, ends, prefix_max_ends, variants = entry
        if not starts:
            return ()
        # Variants are sorted by start. Binary-search both bounds:
        # - ``lo`` skips every prefix whose running max end is < start
        #   (so none of those variants can reach ``start``, even when
        #   large deletions appear upstream of the query window).
        # - ``cutoff`` skips every variant with start > end.
        lo = bisect.bisect_left(prefix_max_ends, start)
        cutoff = bisect.bisect_right(starts, end)
        return tuple(
            variants[i]
            for i in range(lo, cutoff)
            if ends[i] >= start
        )

    # --- Internals ----------------------------------------------------------

    def _index(
            self,
    ) -> Mapping[str, Tuple[List[int], List[int], List[int], List]]:
        """Build (or return cached) a per-contig sorted interval index
        of germline variants by start position, keyed by normalized contig
        name.

        Stores ``(starts, ends, prefix_max_ends, variants)`` per contig
        so :meth:`variants_in_window` can binary-search both the lower
        bound (``prefix_max_ends >= start``) and upper bound
        (``starts <= end``) in O(log N) per query.

        Cached on the instance via ``object.__setattr__`` because the
        dataclass is frozen.
        """
        cached = getattr(self, "_index_cache", None)
        if cached is not None:
            return cached
        by_contig: dict[str, list] = {}
        key_cache: dict[tuple[Any, bool], str] = {}
        ref_name = self.reference_name
        for v in self.variants:
            raw_contig = v.contig
            chrm_is_rcrs = bool(getattr(v, "chrm_is_rcrs", False))
            cache_key = (raw_contig, chrm_is_rcrs)
            contig_key = key_cache.get(cache_key)
            if contig_key is None:
                contig_key = _contig_key(
                    raw_contig,
                    reference_name=ref_name,
                    chrm_is_rcrs=chrm_is_rcrs,
                )
                key_cache[cache_key] = contig_key
            by_contig.setdefault(contig_key, []).append(v)
        sorted_index: dict[str, Tuple[List[int], List[int], List[int], List]] = {}
        for contig, vs in by_contig.items():
            ordered = sorted(vs, key=lambda x: x.start)
            starts = [v.start for v in ordered]
            ends = [getattr(v, "end", None) or v.start for v in ordered]
            prefix_max_ends = list(itertools.accumulate(ends, max))
            sorted_index[contig] = (starts, ends, prefix_max_ends, ordered)
        object.__setattr__(self, "_index_cache", sorted_index)
        return sorted_index

    @staticmethod
    def _reference_name_of(vc) -> Optional[str]:
        """Best-effort: pull the reference name off a
        VariantCollection. Different load paths populate this
        differently; we try a few attribute names and bail to None
        if nothing matches."""
        for attr in ("reference_name", "genome_reference_name"):
            value = getattr(vc, attr, None)
            if value:
                return value
        # VariantCollection.reference_names() returns a set; if all
        # variants agree on one reference, use that.
        try:
            names = vc.reference_names()
        except Exception:
            return None
        if len(names) == 1:
            return next(iter(names))
        return None

    @staticmethod
    def _samples_of(vc) -> Iterable[str]:
        """Sample names declared on a VariantCollection — used by the
        multi-sample-VCF constructor to validate the requested
        sample exists before extracting it."""
        # VariantCollection.metadata is a {variant: {...}} dict;
        # sample names come from sample_info subdicts. Using a set
        # keeps the lookup O(unique samples) rather than O(variants).
        names: set = set()
        meta = getattr(vc, "metadata", None)
        if not meta:
            return names
        for per_variant in meta.values():
            sample_info = per_variant.get("sample_info") if isinstance(
                per_variant, Mapping) else None
            if sample_info:
                names.update(sample_info.keys())
        return names

    @staticmethod
    def _variants_called_in_sample(vc, sample):
        """Subset ``vc`` to variants where ``sample`` has a non-ref
        genotype.

        Conservative: a variant is "called in the sample" if the GT
        field is present and not all-ref (``./.`` / ``0/0`` / ``0|0``
        are ref-or-missing). ``.|0`` mixed phase and
        somatic-vs-germline GT semantics are not handled.
        """
        from .variant_collection import VariantCollection
        keep = []
        meta = getattr(vc, "metadata", {})
        # The collection's source_to_metadata_dict shape varies; pull
        # per-variant metadata by lookup so we don't depend on a
        # particular VariantCollection internal layout.
        for v in vc:
            per_variant = meta.get(v) if isinstance(meta, Mapping) else None
            sample_info = (
                per_variant.get("sample_info") if isinstance(
                    per_variant, Mapping) else None)
            if not sample_info:
                continue
            cell = sample_info.get(sample)
            if not cell:
                continue
            gt = cell.get("GT") if isinstance(cell, Mapping) else None
            if gt and gt not in ("./.", ".|.", "0/0", "0|0", "."):
                keep.append(v)
        return VariantCollection(keep)


# =====================================================================
# Germline-aware effect prediction
#
# This is where the input contract from above flows through to actual
# effect classification. Germline isn't a wrapper around an effect,
# it's a transcript modifier applied before classification.
# ``predict_germline_aware_effect`` is
# the single entry point — ``predict_variant_effects`` calls it
# whenever a non-empty ``GermlineContext`` is supplied; otherwise it
# stays out of the way.
#
# Algorithm sketch (per-(somatic, transcript) call):
#
#   1. Look up germline variants whose coordinates overlap the somatic's
#      "window" on the transcript (default: the same codon for coding
#      variants — pluggable via ``window_fn``).
#   2. If the window is empty, the patient transcript is identical to
#      the reference at this locus. Annotate normally. (When the
#      context is SPARSE / HOTSPOTS_ONLY, flag the resulting effect with
#      ``germline_unknown=True`` so consumers see the uncertainty.)
#   3. Detect an identical germline allele and report overlap without
#      inventing a new somatic sequence change or a zygosity claim.
#   4. Resolve phase between somatic and each germline-in-window via
#      ``phase_resolver``. Hemizygous variants (chrX/Y/M) → automatic
#      cis. PS-tagged variants → use the resolver's answer. Unknown
#      phase → enumerate up to 2^n hypotheses (cap configurable).
#   5. For each hypothesis, build the patient haplotype the somatic
#      landed on (just the cis germline variants on that haplotype),
#      then build the post-somatic haplotype (cis germline + somatic).
#      Classify the diff between them using the protein-diff
#      classifier — same machinery the protein_diff annotator uses.
#   6. Single hypothesis → return the single classified effect.
#      Multiple hypotheses → wrap in ``PhaseCandidateSet`` (a
#      ``MultiOutcomeEffect`` subclass; not a wrapper around a
#      reference-relative effect).
#
# Not handled (refinements that don't change this API):
#   * Splice-signal recomputation when germline already disrupts a
#     splice site varcode would otherwise classify against (#363).
#     Unsupported cis comparisons remain unresolved; a reference-only
#     diagnostic does not establish the patient's splice consequence.
#   * Coverage-track-aware "unknown" regions (for SPARSE contexts
#     with explicit BedGraph coverage).
# Mitochondrial codon table (NCBI table 2) is selected automatically
# from the transcript's contig — see
# ``varcode.effects.codon_tables.codon_table_for_transcript``.
# =====================================================================


def apply_germline_to_transcript(transcript, germline_ctx, somatic_variant=None):
    """Apply germline variants from ``germline_ctx`` to ``transcript``,
    returning the patient's baseline :class:`MutantTranscript`.

    Lower-level entry point for callers that want the patient
    transcript directly without going through full effect prediction.
    Used internally by :func:`predict_germline_aware_effect`; exposed
    publicly for downstream tools (Isovar, Exacto) that want to
    compute a custom analysis on the patient haplotype.

    Behaviour:

    * If ``germline_ctx`` is empty, returns ``None``.
    * If ``somatic_variant`` is provided, restricts germline to the
      somatic's window (per :func:`default_germline_window`); else
      applies all germline variants overlapping any exon of the
      transcript.
    * If germline edits conflict or cannot be mapped to the spliced
      transcript, returns ``None``. That is not a reference-like baseline;
      callers must retain the unavailable patient comparison explicitly.

    The returned object is the same shape that
    :func:`varcode.mutant_transcript.apply_variants_to_transcript`
    produces: a :class:`MutantTranscript` carrying the germline
    edits with ``mutant_protein_sequence`` populated when the edits
    land after the CDS start.
    """
    if not germline_ctx:
        return None
    from .mutant_transcript import apply_variants_to_transcript
    if somatic_variant is not None:
        contig, start, end = default_germline_window(
            somatic_variant, transcript)
        germline_in_window = germline_ctx.variants_in_window(
            contig, start, end)
    else:
        # Whole-transcript window: cover every exon. Useful for
        # callers building a single patient transcript independent of
        # any specific somatic — e.g., to translate the patient
        # protein for cohort-level analysis.
        germline_in_window = []
        try:
            for exon in transcript.exons:
                germline_in_window.extend(
                    germline_ctx.variants_in_window(
                        exon.contig, exon.start, exon.end))
        except Exception:
            return None
    if not germline_in_window:
        return None
    return apply_variants_to_transcript(
        list(germline_in_window), transcript)


def default_germline_window(somatic_variant, transcript) -> Tuple[str, int, int]:
    """Default window for looking up germline variants relevant to a
    somatic variant on a transcript.

    Returns ``(contig, start, end)`` covering the codon containing the
    somatic variant — three reference bases on each side of
    ``somatic_variant.start``. This is the window from #268's table
    for in-exon coding variants.

    Larger windows (splice signal region for splice-adjacent variants,
    same exon for frameshift candidates) are useful refinements but
    don't change the API. Callers that need them pass a custom
    ``window_fn`` to :func:`predict_germline_aware_effect`.

    Splice-adjacent: when the somatic is within 6bp of an exon-intron
    boundary, expand to a 12bp window centered on the boundary so
    germline edits to the donor / acceptor signal show up in the
    lookup. This catches the "germline broke the splice site" case
    without forcing the caller to wire up a separate window function.
    """
    contig = somatic_variant.contig
    pos = somatic_variant.start
    # Default: the codon containing the somatic. Three bases on either
    # side — slightly wider than strictly necessary so overlapping
    # frame-aware codon membership is conservative.
    start = pos - 3
    end = (getattr(somatic_variant, "end", None) or pos) + 3
    # Splice-adjacent expansion: if any of this transcript's exon
    # boundaries is within 6bp of the somatic, widen to capture the
    # canonical splice signal region (MAG | GURAGU and YAG | R, ~12bp).
    try:
        for exon in transcript.exons:
            for boundary in (exon.start, exon.end):
                if abs(boundary - pos) <= 6:
                    start = min(start, boundary - 6)
                    end = max(end, boundary + 6)
    except (AttributeError, TypeError, ValueError, NotImplementedError):
        # Hand-built transcripts in tests, adapter stubs, or missing genome
        # data files (MissingGenomeDataFile subclasses ValueError) may not
        # provide exons; the default codon window is a fine fallback.
        pass
    return contig, max(1, start), end


def detect_germline_overlap(somatic_variant, germline_in_window) -> bool:
    """Whether the same allele occurs in the supplied germline variants.

    Match reference assembly, contig, normalized position, REF, and ALT. This
    says nothing about genotype, allele balance, copy number, or LOH.
    """
    som_ref = getattr(somatic_variant, "reference_name", None)
    som_contig = somatic_variant.contig
    som_chrm_is_rcrs = bool(getattr(somatic_variant, "chrm_is_rcrs", False))
    som_contig_key = None
    for g in germline_in_window:
        if getattr(g, "is_structural", False) or getattr(somatic_variant, "is_structural", False):
            if g == somatic_variant:
                return True
            continue
        g_ref = getattr(g, "reference_name", None)
        if g_ref != som_ref:
            continue
        if g.contig != som_contig:
            if som_contig_key is None:
                som_contig_key = _contig_key(
                    som_contig, reference_name=som_ref, chrm_is_rcrs=som_chrm_is_rcrs)
            g_contig_key = _contig_key(
                g.contig, reference_name=g_ref,
                chrm_is_rcrs=bool(getattr(g, "chrm_is_rcrs", False)))
            if g_contig_key != som_contig_key:
                continue
        if (g.trimmed_base1_start == somatic_variant.trimmed_base1_start
                and g.trimmed_ref == somatic_variant.trimmed_ref
                and g.trimmed_alt == somatic_variant.trimmed_alt):
            return True
    return False



def check_max_hypotheses(value, name="max_hypotheses"):
    """Validate and coerce ``value`` as a positive integer hypothesis limit.

    Parameters
    ----------
    value : int-like
        Candidate hypothesis bound (NumPy integers included, booleans excluded).
    name : str, default "max_hypotheses"
        Parameter name used in error messages.

    Returns
    -------
    int
        Validated positive integer limit.

    Raises
    ------
    ValueError
        If ``value`` is a boolean, not an integer, or ``< 1``.
    """
    if (isinstance(value, numbers.Integral) and not isinstance(value, bool)
            and value >= 1):
        return int(value)
    raise ValueError("%s must be a positive integer, got %r" % (name, value))




# Resolve the historical import paths on demand: germline_phasing imports
# its input types and default window from this module.
if TYPE_CHECKING:
    from .germline_phasing import (
        PhaseHypothesis, PhasePartition, classify_against_patient_baseline,
        enumerate_phase_hypotheses, partition_germline_by_phase, predict_germline_aware_effect,
    )


def __getattr__(name: str):
    if name in __all__:
        from . import germline_phasing
        return getattr(germline_phasing, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(set(globals()) | set(__all__))


__all__ = [
    "DEFAULT_MAX_PHASE_HYPOTHESES",
    "Completeness",
    "GenomeBuildMismatchError",
    "GermlineContext",
    "PhaseHypothesis",
    "PhasePartition",
    "apply_germline_to_transcript",
    "check_max_hypotheses",
    "classify_against_patient_baseline",
    "default_germline_window",
    "detect_germline_overlap",
    "enumerate_phase_hypotheses",
    "partition_germline_by_phase",
    "predict_germline_aware_effect",
]
