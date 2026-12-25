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

"""Immutable, metadata-preserving collection of genomic variants (`VariantCollection`)."""

from __future__ import annotations

from collections import OrderedDict
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass
import os
from typing import TYPE_CHECKING, Any, Literal, Self
import warnings

import pandas as pd
from serializable import DataclassSerializable

from .collection import Collection
from .defaults import DEFAULT_RAISE_ON_ERROR

from .effects import EffectCollection, Failure
from .csv_helpers import (
    CONTIG_COLUMN_ALIASES,
    STRUCTURAL_VARIANT_COLUMNS,
    read_csv_with_metadata,
    reject_structural_csv,
    resolve_contig_column,
    warn_on_version_drift,
    write_csv_with_metadata,
)
from .errors import GenotypeConflictError, InvalidContigError, SampleNotFoundError
from .reference_metadata import (
    REFERENCE_COLUMNS, reference_metadata, common_reference_metadata, csv_genomes,
)
from .genotype import Genotype, Zygosity, consensus_call
from .variant import Variant, variant_ascending_position_sort_key
from .version import __version__ as _varcode_version

if TYPE_CHECKING:
    from orfdata.liftover import ChainFile
    from .genome import Genome
    from .liftover import LiftoverBatch
    from .annotators import EffectAnnotator
    from .protocols import GeneLike


@dataclass(frozen=True)
class SpanningDeletionRecord(DataclassSerializable):
    """Row-level provenance for a VCF ``*`` spanning-deletion placeholder (#264).

    A VCF ``*`` ALT entry records that the site is spanned by an upstream
    deletion rather than representing an independent sequence change. Varcode
    never creates an annotatable :class:`~varcode.Variant` for ``*`` and never
    counts it toward ``max_variants``. Instead, this record preserves the
    original VCF coordinates, ALT allele index, record/sample metadata, and —
    only when source evidence uniquely resolves the association — a link to
    the consuming upstream deletion.

    Parameters
    ----------
    contig : str
        Normalized contig name matching loaded variants in the collection.
    original_contig : str
        Original contig spelling from the VCF ``CHROM`` column.
    start : int
        1-based genomic position from the VCF ``POS`` column.
    ref : str
        VCF ``REF`` allele string at this row.
    alt_allele_index : int
        0-based index of ``*`` within the row's comma-separated ``ALT`` list.
        The corresponding 1-based VCF ``GT`` allele index is
        ``alt_allele_index + 1`` (see :attr:`gt_allele_index`).
    vcf_alt_alleles : tuple[str, ...]
        Complete tuple of comma-separated ``ALT`` alleles on the source row.
    id : str or None
        VCF ``ID`` field, or ``None`` when ``"."``.
    qual : float or None
        VCF ``QUAL`` value, or ``None`` when ``"."``.
    filter : tuple[str, ...] or None
        Normalized ``FILTER`` labels (``()`` for ``PASS``, ``None`` for ``"."``,
        or a tuple of filter tokens).
    info : dict or None
        Parsed ``INFO`` dictionary when ``include_info=True``, else ``None``.
    sample_info : dict or None
        Parsed per-sample ``FORMAT`` dictionaries when present, else ``None``.
    source : str or None
        Source path (e.g. VCF filename) from which this row was read.
    upstream_deletion : Variant or None
        The loaded upstream deletion variant covering ``start`` when uniquely
        resolved by source evidence; ``None`` when unresolved or ambiguous.
    upstream_deletion_status : {"resolved", "unresolved", "ambiguous"}
        Whether source evidence uniquely linked this placeholder to one loaded
        upstream deletion (``"resolved"``), found no matching loaded deletion
        (``"unresolved"``, e.g. filtered out or outside the file), or matched
        multiple candidate deletions (``"ambiguous"``).
    """

    contig: str
    original_contig: str
    start: int
    ref: str
    alt_allele_index: int
    vcf_alt_alleles: tuple[str, ...]
    id: str | None = None
    qual: float | None = None
    filter: tuple[str, ...] | None = None
    info: dict[str, Any] | None = None
    sample_info: dict[str, Any] | None = None
    source: str | None = None
    upstream_deletion: Variant | None = None
    upstream_deletion_status: Literal["resolved", "unresolved", "ambiguous"] = "unresolved"

    @property
    def gt_allele_index(self) -> int:
        """1-based VCF ``GT`` allele index corresponding to this ``*`` ALT."""
        return self.alt_allele_index + 1

    def sample_gt_carriers(self) -> tuple[str, ...]:
        """Sorted sample names whose ``GT`` calls this ``*`` allele."""
        if not self.sample_info:
            return ()
        gt_idx = self.gt_allele_index
        carriers = []
        for sample_name, fields in self.sample_info.items():
            if not fields:
                continue
            gt = Genotype.from_sample_info(fields)
            if gt_idx in gt.alleles:
                carriers.append(sample_name)
        return tuple(sorted(carriers))


def _combine_spanning_deletion_records(
        combine_fn,
        collections: Sequence[VariantCollection],
) -> tuple[SpanningDeletionRecord, ...]:
    """Combine placeholder provenance records across set operations."""
    if combine_fn is set.union:
        out: list[SpanningDeletionRecord] = []
        for vc in collections:
            for rec in vc.spanning_deletion_records:
                if rec not in out:
                    out.append(rec)
        return tuple(out)
    if combine_fn is set.intersection:
        first = collections[0].spanning_deletion_records
        others = [vc.spanning_deletion_records for vc in collections[1:]]
        return tuple(
            rec for rec in first
            if all(rec in other for other in others)
        )
    if combine_fn is set.difference:
        first = collections[0].spanning_deletion_records
        others = [vc.spanning_deletion_records for vc in collections[1:]]
        return tuple(
            rec for rec in first
            if not any(rec in other for other in others)
        )
    return collections[0].spanning_deletion_records


class RecordMetadataDict(dict):
    """Per-source variant metadata dict preserving duplicate VCF and MAF records.

    When ``distinct=False`` retains repeated alleles from a VCF or MAF, each retained
    :class:`Variant` instance keeps its own record metadata via object identity
    lookup (``id(variant)``). Value-based lookup with a freshly constructed
    ``Variant`` succeeds when unambiguous and raises ``ValueError`` when
    multiple distinct records share that normalized allele with conflicting
    metadata instead of silently returning another record's genotype.
    """

    def __init__(self, records: Sequence[tuple[Any, dict[str, Any]]] = ()):
        super().__init__()
        self._by_id: dict[int, tuple[Any, dict[str, Any]]] = {}
        self._by_value: dict[Any, list[dict[str, Any]]] = {}
        for variant, meta in records:
            self.add_record(variant, meta)

    @classmethod
    def from_records(cls, records: Sequence[tuple[Any, dict]], *, distinct: bool) -> dict:
        """Match Collection's first-occurrence rule or retain metadata per instance."""
        first = {}
        conflicts = 0
        for variant, metadata in records:
            previous = first.setdefault(variant, metadata)
            if previous is metadata:
                continue
            if not distinct:
                return cls(records)
            if previous != metadata:
                conflicts += 1
        if conflicts:
            warnings.warn(
                f"Kept the first record for repeated variants with conflicting metadata "
                f"({conflicts} later records discarded). Use distinct=False to retain all records.",
                stacklevel=3,
            )
        return first

    def indexed_records(self, positions: Mapping[int, int]) -> list[tuple[Any, dict]]:
        """Encode identity by collection position, retaining filtered-out keys by value."""
        return [
            (positions.get(id(variant), variant), meta)
            for variant, meta in self._by_id.values()
        ]

    @classmethod
    def from_indexed_records(cls, records, variants) -> Self:
        """Bind serialized positions to the actual variants before sorting."""
        result = cls()
        for key, meta in records:
            if isinstance(key, int):
                if not 0 <= key < len(variants):
                    raise ValueError(f"Invalid metadata record position {key}")
                key = variants[key]
            result.add_record(key, meta)
        return result

    def add_record(self, variant: Any, meta: dict[str, Any]) -> None:
        self._by_id[id(variant)] = (variant, meta)
        self._by_value.setdefault(variant, []).append(meta)
        super().__setitem__(variant, meta)

    def __getitem__(self, key: Any) -> dict[str, Any]:
        by_id = self._by_id.get(id(key))
        if by_id is not None and by_id[0] is key:
            return by_id[1]
        entries = self._by_value.get(key)
        if entries is not None:
            if len(entries) == 1 or all(e == entries[0] for e in entries[1:]):
                return entries[0]
            raise ValueError(
                "Ambiguous metadata lookup for repeated variant %s (%d distinct "
                "records); look up using the specific Variant instance retained "
                "in the collection." % (key, len(entries))
            )
        return super().__getitem__(key)

    def get(self, key: Any, default: Any = None) -> Any:
        if key in self:
            return self[key]
        return default

    def validate_carrier_counts(self, sample: str) -> None:
        """Reject inconsistent dosage before filtering repeated records.

        Count this ALT in its own row. Depth and the order of unphased
        copies do not determine carriage. Phase remains on individual calls.
        """
        validate_carrier_counts_across_records(self._by_value, sample)

    def record_items(self) -> Iterable[tuple[Any, dict[str, Any]]]:
        """Yield each original instance and its fields, including equal alleles."""
        return self._by_id.values()

    def all_metadata(self) -> list[dict[str, Any]]:
        return [meta for _, meta in self._by_id.values()]

    def __eq__(self, other: object) -> bool:
        if isinstance(other, RecordMetadataDict):
            return self._by_value == other._by_value
        return super().__eq__(other)


def validate_carrier_counts_across_records(
    records_by_variant: Mapping[Any, Sequence[dict[str, Any]]],
    sample: str,
) -> None:
    """Reject contradictory carrier counts for *sample* across repeated or multi-VCF records (#983).

    Counts copies of each ALT using its own record's ``alt_allele_index``,
    ploidy, and missing-copy count. Compatible unphased calls (e.g. ``0/1`` vs
    ``1/0``) and depth differences pass; contradictory carrier vs non-carrier
    or dosage/missing disagreements raise :class:`GenotypeConflictError`.
    """
    for variant, records in records_by_variant.items():
        if len(records) < 2:
            continue
        counts = set()
        for record in records:
            sample_info = record.get("sample_info")
            if not sample_info or sample not in sample_info:
                continue
            gt = Genotype.from_sample_info(sample_info[sample])
            alt_index = 1 + (record.get("alt_allele_index") or 0)
            counts.add((gt.copies_of_alt(alt_index), gt.ploidy, gt.alleles.count(None)))
        if len(counts) > 1 and any(copies for copies, _, _ in counts):
            raise GenotypeConflictError(
                f"Incompatible repeated calls for {variant} in {sample}"
            )


def validate_collections_carrier_counts(
    collections: Sequence[Any],
    sample_groups: Sequence[Sequence[str]],
    sample: str,
) -> None:
    """Validate carrier-count concordance for *sample* across genotyped collections (#983)."""
    combined: dict[Any, list[dict[str, Any]]] = {}
    for vc, group in zip(collections, sample_groups):
        if not group:
            continue
        records = vc.metadata
        items = records.record_items() if isinstance(records, RecordMetadataDict) else records.items()
        for variant, record in items:
            combined.setdefault(variant, []).append(record)
    validate_carrier_counts_across_records(combined, sample)


class VariantCollection(Collection[Variant]):
    """Ordered collection of `Variant` objects with source metadata.

    Supports set-like operations, gene and transcript grouping, expression and
    zygosity filtering, CSV/JSON serialization, and batch effect prediction via
    `effects()`. Per-source VCF/MAF metadata (including sample genotypes
    and `*` spanning-deletion provenance) is carried across filtering and
    combination operations.
    """

    def __init__(
            self,
            variants,
            distinct=True,
            sort_key=variant_ascending_position_sort_key,
            sources=None,
            source_to_metadata_dict=None,
            spanning_deletion_records: Sequence[SpanningDeletionRecord] = (),
            *,
            declared_samples: Sequence[str] = ()):
        """
        Construct a VariantCollection from a list of Variant records.

        Parameters
        ----------
        variants : iterable
            Variant objects contained in this VariantCollection

        distinct : bool
            Don't keep repeated variants

        sort_key : callable

        sources : set
            Optional set of source names, may be larger than those for
            which we have metadata dictionaries.

        source_to_metadata_dict : dict
            Dictionary mapping each source name (e.g. VCF path) to a dictionary
            from variants to their metadata dictionaries.

        declared_samples : sequence of str, optional
            Sample columns in the input headers, including for empty windows.

        spanning_deletion_records : sequence of SpanningDeletionRecord, optional
            Optional provenance records for VCF ``*`` spanning-deletion
            placeholders observed during loading. These are never treated as
            annotatable variants.
        """
        if source_to_metadata_dict is None:
            source_to_metadata_dict = {}
        # Ordinary and legacy sources are mappings. Only duplicate-preserving
        # sources use a list of records, since a dict collapses equal keys.
        if any(isinstance(m, list) for m in source_to_metadata_dict.values()):
            variants = list(variants)
            source_to_metadata_dict = {
                source: RecordMetadataDict.from_indexed_records(m, variants)
                if isinstance(m, list) else m
                for source, m in source_to_metadata_dict.items()
            }
        self.declared_samples = tuple(declared_samples)
        self.source_to_metadata_dict = source_to_metadata_dict
        self.spanning_deletion_records: tuple[SpanningDeletionRecord, ...] = tuple(
            spanning_deletion_records or ())
        if sources is None:
            sources = set(source_to_metadata_dict.keys())
        if any(source not in sources for source in source_to_metadata_dict.keys()):
            raise ValueError(
                "Mismatch between sources=%s and keys of source_to_metadata_dict=%s" % (
                    sources,
                    set(source_to_metadata_dict.keys())))
        Collection.__init__(
            self,
            elements=variants,
            distinct=distinct,
            sort_key=sort_key,
            sources=sources)
        # Keep self.variants in sync with the Collection's post-sort,
        # post-dedup elements so that iterating `vc` and reading
        # `vc.variants` produce the same order.  See openvax/varcode#220.
        self.variants = self.elements

    @property
    def metadata(self):
        """
        The most common usage of a VariantCollection is loading a single VCF,
        in which case it's annoying to have to always specify that path
        when accessing metadata fields. This property is meant to both maintain
        backward compatibility with old versions of Varcode and make the common
        case easier.
        """
        return self.source_to_metadata_dict[self.source]

    def to_dict(self):
        """
        Since Collection.to_dict() returns a state dictionary with an
        'elements' field we have to rename it to 'variants'.
        """
        metadata = self.source_to_metadata_dict
        if any(isinstance(m, RecordMetadataDict) for m in metadata.values()):
            positions = {id(v): i for i, v in enumerate(self.variants)}
            metadata = {
                source: m.indexed_records(positions) if isinstance(m, RecordMetadataDict) else m
                for source, m in metadata.items()
            }
        result = dict(
            variants=self.variants,
            distinct=self.distinct,
            sort_key=self.sort_key,
            sources=self.sources,
            source_to_metadata_dict=metadata)
        if self.declared_samples:
            result["declared_samples"] = self.declared_samples
        if self.spanning_deletion_records:
            result["spanning_deletion_records"] = self.spanning_deletion_records
        return result

    def clone_with_new_elements(self, new_elements: Iterable[Variant]) -> Self:
        """
        Create another VariantCollection of the same class and with
        same state (including metadata) but possibly different entries.

        Warning: metadata is a dictionary keyed by variants. This method
        leaves that dictionary as-is, which may result in extraneous entries
        or missing entries.
        """
        # Reuse the live mapping. Serialized positions refer to the old order.
        return type(self)(
            variants=new_elements,
            distinct=self.distinct,
            sort_key=self.sort_key,
            sources=self.sources,
            source_to_metadata_dict=self.source_to_metadata_dict,
            declared_samples=self.declared_samples,
            spanning_deletion_records=self.spanning_deletion_records)

    def liftover(self, target_genome: Genome, *, chain: ChainFile | None = None) -> LiftoverBatch:
        """Map each input record and validate the target genomic sequence.

        Inspect ``results`` for failures and ``mapped`` for the successful subset.
        Input order, duplicate records and source metadata are preserved.
        See :meth:`Variant.liftover` for allele and coordinate conventions.

        Parameters
        ----------
        target_genome : Genome
            Target annotation with genomic DNA for reference validation.
        chain : orfdata.liftover.ChainFile, optional
            Directed assembly mapping. Omit only for the same assembly.

        Returns
        -------
        LiftoverBatch
            Placement status and provenance, including unmappable records.

        Raises
        ------
        ValueError
            If the chain does not match the source and target assemblies.
        """
        from .liftover import lift_collection

        return lift_collection(self, target_genome, chain)

    def partition_structural_variants(self) -> tuple[Self, Self]:
        """Partition this collection into ``(small_variants, structural_variants)``.

        Preserves original ordering, ``distinct``, ``sort_key``, ``sources``,
        and per-record metadata on both returned collections.

        Returns
        -------
        tuple[Self, Self]
            ``(small_variants, structural_variants)`` where
            ``structural_variants`` holds every :class:`~varcode.StructuralVariant`
            and ``small_variants`` holds all remaining :class:`~varcode.Variant`
            entries.
        """
        from .structural_variant import StructuralVariant

        small = [v for v in self.elements if not isinstance(v, StructuralVariant)]
        structural = [v for v in self.elements if isinstance(v, StructuralVariant)]
        return (
            self.clone_with_new_elements(small),
            self.clone_with_new_elements(structural),
        )

    def effects(
            self, raise_on_error: bool | None = DEFAULT_RAISE_ON_ERROR,
            annotator: str | EffectAnnotator | None = None,
            phase_resolver=None, rna_resolver=None,
            germline=None, validate_reference: bool = True, extra_orfs=None,
            transcript_filter=None, *, collapse_cis: bool = False,
    ) -> EffectCollection:
        """Predict effects for every variant in the collection.

        The default ``"dna"`` annotator returns standard ``MutationEffect``
        objects with flat :class:`~varcode.EffectCandidate` alternatives in
        ``.candidates``.

        Parameters
        ----------
        raise_on_error : bool or None, optional
            By default, retain missing-contig records as Failure effects and
            warn once, but raise other annotation errors. True also raises for
            missing contigs; False retains all annotation failures. A breakend
            whose mate is on a missing contig is annotated, as
            :class:`~varcode.effects.TranslocationToUnannotatedContig`.

        annotator : str, EffectAnnotator, or None
            Per-call annotator override applied to every variant in
            the collection. See :meth:`Variant.effects` and
            openvax/varcode#271.

        phase_resolver : resolver object or None
            Optional phase-evidence source (e.g. a
            :class:`~varcode.phasing.MolecularPhaseResolver` wrapping an
            upstream RNA-phasing tool, or
            :class:`~varcode.phasing.VCFPhaseResolver`). When provided,
            any effect whose ``(variant, transcript)`` is covered by an
            observed mutant transcript has its ``mutant_transcript``
            populated with that observed transcript. See
            openvax/varcode#269.

        rna_resolver : RNAEvidenceResolver or None
            Optional RNA-observed-outcome source. When provided, effects with
            candidates are reconciled with observed outcomes from the resolver.
            See openvax/varcode#259.

        germline : GermlineContext or None
            Optional patient-germline context. When non-empty, every
            per-transcript effect is computed against the patient's
            germline-applied transcript instead of the reference.
            See :meth:`Variant.effects` and openvax/varcode#268.

        validate_reference : bool, default True
            Cross-check that the germline context's reference build
            matches this collection's reference build before running
            annotation. Hard error on mismatch. Set to False if
            you've already lifted over and know the builds agree.
            Ignored when ``germline`` is ``None``.

        extra_orfs : str, ORFdata rule, ORFCatalog or iterable of ReferenceORF, optional
            Additional coding frames, as in :meth:`Variant.effects`. ``"all"``,
            an evidence name, a list of names or a rule places ORFdata's ORFs
            once per genome. A catalogue or an iterable of bound ORFs is
            consumed once for the collection. Known-cis variants also
            receive joint ORF consequences when a phase resolver is supplied.

        transcript_filter : callable or None
            Select reference transcripts before ordinary and additional ORF
            annotation, as in :meth:`Variant.effects`. Joint haplotype effects
            use only the selected placements. A non-callable value raises
            even for an empty collection.

        collapse_cis : bool, default False
            When True, omit individual per-variant effects on any transcript
            where those variants are already combined into a joint cis-haplotype
            effect (equivalent to calling
            :meth:`EffectCollection.collapse_cis_haplotypes`). Leave False
            (default) to retain both individual and joint effects for backwards
            compatibility.

        Returns
        -------
        EffectCollection
            Individual consequences plus any joint haplotype or additional ORF
            effects (or collapsed cis-haplotype consequences when
            ``collapse_cis=True``). Empty input returns an empty collection.
            Failure and unresolved outcomes remain explicit according to the
            error policy.
        """
        from datetime import datetime, timezone

        from .annotators.registry import resolve_annotator
        from .effects.effect_prediction import validate_transcript_filter
        from .phasing import (
            build_haplotype_effects,
        )
        from .splice_graph import variant_info_scope

        validate_transcript_filter(transcript_filter)

        # Pre-flight: cross-VCF build mismatch surfaces here as one
        # readable error rather than per-variant ReferenceMismatchError
        # noise. The empty/None context is a no-op.
        if germline:
            germline.validate_against(
                self, validate_reference=validate_reference)

        from .extra_orfs import (
            ORFHaplotypeAnnotator, ORFPhaseResolver, prepare_extra_orfs,
        )
        # A bad extra_orfs value raises before any variant is annotated.
        prepared = prepare_extra_orfs(extra_orfs)
        annotator_instance = resolve_annotator(annotator)
        missing = self._missing_contigs(raise_on_error)
        strict = raise_on_error is not False

        ml_info_map: dict[Any, Any] | None = None
        if self.source_to_metadata_dict:
            for variant_map in self.source_to_metadata_dict.values():
                for v_key, meta in variant_map.items():
                    if not meta:
                        continue
                    info = meta.get("info")
                    if isinstance(info, Mapping) and (
                        "SpliceAI" in info or "SPLICEAI" in info
                    ):
                        if ml_info_map is None:
                            ml_info_map = {}
                        ml_info_map.setdefault(v_key, meta)

        per_variant = []
        with variant_info_scope(ml_info_map):
            for variant in self:
                if variant in missing:
                    per_variant.append(Failure(variant, error=missing[variant]))
                else:
                    per_variant.extend(variant.effects(
                        raise_on_error=strict, annotator=annotator_instance,
                        germline=germline, phase_resolver=phase_resolver,
                        transcript_filter=transcript_filter))
            if phase_resolver is not None:
                # Joint cis-variant effects sit alongside the per-variant
                # ones (#269). Consumers pick whichever granularity they
                # need; top-priority sort still reflects the highest
                # individual effect severity.
                per_variant.extend(build_haplotype_effects(
                    self, per_variant, phase_resolver, annotator=annotator_instance,
                    germline=germline, raise_on_error=strict))
            if rna_resolver is not None:
                from .rna_evidence import apply_rna_evidence_to_effects
                apply_rna_evidence_to_effects(per_variant, rna_resolver)
            if prepared is not None:
                additional = [effect for variant in self if variant not in missing for effect in prepared.effects(
                    variant, raise_on_error=strict, germline=germline,
                    phase_resolver=phase_resolver, rna_resolver=rna_resolver,
                    transcript_filter=transcript_filter)]
                if phase_resolver is not None:
                    additional.extend(build_haplotype_effects(
                        self, additional, ORFPhaseResolver(phase_resolver),
                        annotator=ORFHaplotypeAnnotator(), germline=germline,
                        raise_on_error=strict))
                per_variant.extend(additional)
        collection = EffectCollection(
            per_variant,
            annotator=getattr(annotator_instance, "name", None),
            annotator_version=getattr(annotator_instance, "version", None),
            annotated_at=datetime.now(timezone.utc).isoformat(
                timespec="seconds"),
        )
        if collapse_cis:
            return collection.collapse_cis_haplotypes()
        return collection

    def reference_names(self) -> set[str]:
        """
        All distinct reference names used by Variants in this
        collection.

        Returns
        -------
        set of str
        """
        return {variant.reference_name for variant in self}

    def original_reference_names(self) -> set[str]:
        """
        Similar to `reference_names` but preserves UCSC references,
        so that a variant collection derived from an hg19 VCF would
        return {"hg19"} instead of {"GRCh37"}.

        Returns
        -------
        set of str
        """
        return {variant.original_reference_name for variant in self}

    def _overlapping(self, attribute):
        """Each variant's ``attribute`` (genes, gene IDs, ...) for grouping.

        A variant on a contig absent from the annotation, such as hg19's chrM
        (#707), overlaps nothing and is named in one summary warning, as in
        ``effects()``, rather than the whole collection failing.
        """
        missing = self._missing_contigs(raise_on_error=None, outcome="left out", stacklevel=4)
        return lambda variant: () if variant in missing else getattr(variant, attribute)

    def groupby_gene(self) -> dict[GeneLike, Self]:
        """
        Group variants by the genes they overlap, which may put each variant
        in multiple groups.
        A variant on a contig absent from the annotation (e.g. hg19's chrM)
        overlaps nothing; one warning names such variants.
        """
        return self.multi_groupby(self._overlapping("genes"))

    def groupby_gene_name(self) -> dict[str, Self]:
        """
        Group variants by the gene names they overlap, which may put each
        variant in multiple groups.
        A variant on a contig absent from the annotation (e.g. hg19's chrM)
        overlaps nothing; one warning names such variants.
        """
        return self.multi_groupby(self._overlapping("gene_names"))

    def groupby_gene_id(self) -> dict[str, Self]:
        """
        Group variants by the gene IDs they overlap, which may put each
        variant in multiple groups.
        A variant on a contig absent from the annotation (e.g. hg19's chrM)
        overlaps nothing; one warning names such variants.
        """
        return self.multi_groupby(self._overlapping("gene_ids"))

    def gene_counts(self) -> dict[str, int]:
        """
        Returns number of elements overlapping each gene name. Expects the
        derived class (VariantCollection or EffectCollection) to have
        an implementation of groupby_gene_name.
        A variant on a contig absent from the annotation (e.g. hg19's chrM)
        overlaps nothing; one warning names such variants.
        """
        return {
            gene_name: len(group)
            for (gene_name, group)
            in self.groupby_gene_name().items()
        }

    def detailed_string(self) -> str:
        """Format a multi-line summary of all variants grouped by overlapping gene.

        Returns
        -------
        str
            Human-readable summary header followed by per-gene variant listings.
        """
        lines = []
        gene_groups = self.groupby_gene_id()
        for gene_id, variant_group in sorted(gene_groups.items()):
            # in case we are combining variants with different Ensembl releases
            # use them all to gather gene names
            gene_names = {
                variant.genome.gene_name_of_gene_id(gene_id)
                for variant in variant_group
            }
            gene_name_str = ", ".join(sorted(gene_names))
            lines.append("  -- %s (%s):" % (gene_name_str, gene_id))
            for variant in variant_group:
                lines.append("  ---- %s" % variant)
        header = self.short_string()
        joined_lines = "\n".join(lines)
        return "%s\n%s" % (header, joined_lines)

    def filter_by_transcript_expression(
            self,
            transcript_expression_dict: Mapping[str, float],
            min_expression_value: float = 0.0) -> Self:
        """
        Filters variants down to those which have overlap a transcript whose
        expression value in the transcript_expression_dict argument is greater
        than min_expression_value.

        A variant on a contig absent from the annotation (e.g. hg19's chrM)
        overlaps no transcript, so it is filtered out; one warning names it.

        Parameters
        ----------
        transcript_expression_dict : dict
            Dictionary mapping Ensembl transcript IDs to expression estimates
            (either FPKM or TPM)

        min_expression_value : float
            Threshold above which we'll keep an effect in the result collection
        """
        return self.filter_any_above_threshold(
            multi_key_fn=self._overlapping("transcript_ids"),
            value_dict=transcript_expression_dict,
            threshold=min_expression_value)

    def filter_by_gene_expression(
            self,
            gene_expression_dict: Mapping[str, float],
            min_expression_value: float = 0.0) -> Self:
        """
        Filters variants down to those which have overlap a gene whose
        expression value in the transcript_expression_dict argument is greater
        than min_expression_value.

        A variant on a contig absent from the annotation (e.g. hg19's chrM)
        overlaps no gene, so it is filtered out; one warning names it.

        Parameters
        ----------
        gene_expression_dict : dict
            Dictionary mapping Ensembl gene IDs to expression estimates
            (either FPKM or TPM)

        min_expression_value : float
            Threshold above which we'll keep an effect in the result collection
        """
        return self.filter_any_above_threshold(
            multi_key_fn=self._overlapping("gene_ids"),
            value_dict=gene_expression_dict,
            threshold=min_expression_value)

    def exactly_equal(self, other: object) -> bool:
        '''
        Compare ordered variants, sources, record metadata and structural INFO.

        Returns
        ----------
        bool
            True when collection types, variants and their source metadata
            match. Unlike ordinary equality, include caller INFO and other
            per-record fields. Returns False for unrelated input.
        '''
        return (
            isinstance(other, VariantCollection) and
            self == other and
            self.sources == other.sources and
            self.samples == other.samples and
            self.source_to_metadata_dict == other.source_to_metadata_dict and
            self.spanning_deletion_records == other.spanning_deletion_records and
            all(getattr(x, "info", None) == getattr(y, "info", None)
                for x, y in zip(self, other)))

    @classmethod
    def _merge_metadata_dictionaries(cls, dictionaries):
        """
        Helper function for combining variant collections: given multiple
        dictionaries mapping:
             source name -> (variant -> (attribute -> value))

        Returns dictionary with union of all variants and sources.
        """
        # three levels of nested dictionaries!
        #   {source name: {variant: {attribute: value}}}
        combined_dictionary: dict[str, dict[Variant, dict[str, Any]]] = {}
        for source_to_metadata_dict in dictionaries:
            for source_name, variant_to_metadata_dict in source_to_metadata_dict.items():
                if isinstance(variant_to_metadata_dict, RecordMetadataDict):
                    existing = combined_dictionary.get(source_name)
                    if isinstance(existing, RecordMetadataDict):
                        for variant, meta in variant_to_metadata_dict.record_items():
                            existing.add_record(variant, dict(meta))
                    else:
                        records = [
                            (variant, dict(meta))
                            for variant, meta in variant_to_metadata_dict.record_items()
                        ]
                        if existing:
                            for variant, meta in existing.items():
                                records.insert(0, (variant, dict(meta)))
                        combined_dictionary[source_name] = RecordMetadataDict(records)
                    continue
                combined_dictionary.setdefault(source_name, {})
                combined_source_dict = combined_dictionary[source_name]
                for variant, metadata_dict in variant_to_metadata_dict.items():
                    if isinstance(combined_source_dict, RecordMetadataDict):
                        combined_source_dict.add_record(variant, dict(metadata_dict))
                    else:
                        combined_source_dict.setdefault(variant, {})
                        combined_source_dict[variant].update(metadata_dict)
        return combined_dictionary

    @classmethod
    def _combine_variant_collections(cls, combine_fn, variant_collections, kwargs):
        """
        Create a single VariantCollection from multiple different collections.

        Parameters
        ----------

        cls : class
            Should be VariantCollection

        combine_fn : function
            Function which takes any number of sets of variants and returns
            some combination of them (typically union or intersection).

        variant_collections : tuple of VariantCollection

        kwargs : dict
            Optional dictionary of keyword arguments to pass to the initializer
            for VariantCollection.
        """
        kwargs["variants"] = combine_fn(*[set(vc) for vc in variant_collections])
        kwargs["source_to_metadata_dict"] = cls._merge_metadata_dictionaries(
            [vc.source_to_metadata_dict for vc in variant_collections])
        kwargs["sources"] = set.union(*([vc.sources for vc in variant_collections]))
        kwargs.setdefault("declared_samples", sorted({
            sample for vc in variant_collections for sample in vc.declared_samples}))
        if "spanning_deletion_records" not in kwargs:
            kwargs["spanning_deletion_records"] = _combine_spanning_deletion_records(
                combine_fn, variant_collections)
        for key, value in variant_collections[0].to_dict().items():
            # If some optional parameter isn't explicitly specified as an
            # argument to union() or intersection() then use the same value
            # as the first VariantCollection.
            #
            # I'm doing this so that the meaning of VariantCollection.union
            # and VariantCollection.intersection with a single argument is
            # the identity function (rather than setting optional parameters
            # to their default values.
            if key not in kwargs:
                kwargs[key] = value
        return cls(**kwargs)

    def union(self, *others: VariantCollection, **kwargs) -> Self:
        """
        Returns the union of variants in a several VariantCollection objects.
        """
        return self._combine_variant_collections(
            combine_fn=set.union,
            variant_collections=(self,) + others,
            kwargs=kwargs)

    def intersection(self, *others: VariantCollection, **kwargs) -> Self:
        """
        Returns the intersection of variants in several VariantCollection objects.
        """
        return self._combine_variant_collections(
            combine_fn=set.intersection,
            variant_collections=(self,) + others,
            kwargs=kwargs)

    def difference(self, *others: VariantCollection, **kwargs) -> Self:
        """
        Returns variants present in this collection but not in any of the others.
        """
        return self._combine_variant_collections(
            combine_fn=set.difference,
            variant_collections=(self,) + others,
            kwargs=kwargs)

    _DATAFRAME_COLUMNS = (
        "chr", "start", "ref", "alt", "gene_name", "gene_id",
    ) + REFERENCE_COLUMNS

    def _missing_contigs(self, raise_on_error, outcome="retained as failures", stacklevel=3):
        """Check this dataset, retaining unavailable annotations explicitly.

        ``outcome`` says, in the one summary warning, what happens to the
        variants on contigs absent from the annotation.
        """
        missing = {}
        for variant in self:
            try:
                variant._check_that_genome_has_contig()
            except InvalidContigError as error:
                if raise_on_error is True:
                    raise
                missing[variant] = str(error)
            except Exception:
                # Reference installation/database errors still follow the
                # ordinary annotation error policy, not missing-contig policy.
                if raise_on_error is not False:
                    raise
        if missing:
            names = sorted({"%s:%s" % (v.reference_name, v.contig) for v in missing})
            # Say once why a mitochondrion is unannotated (hg19, T2T-CHM13).
            notes = sorted({note for v in missing for note in [v._missing_contig_note()] if note})
            warnings.warn("%d variants on contigs absent from the annotation: %s; %s%s" % (
                len(missing), ", ".join(names), outcome, "".join(". " + n for n in notes)),
                UserWarning, stacklevel=stacklevel)
        return missing

    def excluding_records(
            self, variants: Iterable[Variant], *,
            key: Callable[[Variant], object] | None = None) -> Self:
        """Remove alleles and their genotype records from every source.

        Parameters
        ----------
        variants : iterable of Variant
            Alleles to remove, including all duplicate occurrences.
        key : callable, optional
            Compare records by this key. Defaults to record equality.
            Use allele_key for DNA identity across record formats.

        Returns
        -------
        VariantCollection
            Subset with the original ALT indices and sample metadata for
            retained alleles. Genotype queries for removed alleles return None.
        """
        identity = key if key is not None else lambda v: v
        excluded = {identity(v) for v in variants}

        def retain(v):
            return identity(v) not in excluded

        kept = self.filter(retain)
        kept.source_to_metadata_dict = {
            path: RecordMetadataDict([
                (v, meta) for v, meta in records.record_items() if retain(v)
            ]) if isinstance(records, RecordMetadataDict) else {
                v: meta for v, meta in records.items() if retain(v)
            }
            for path, records in self.source_to_metadata_dict.items()
        }
        return kept

    def filter_by_interval_list(
            self, path: str | os.PathLike[str], *,
            mode: Literal["overlap", "contained"] = "overlap",
    ) -> Self:
        """Restrict this collection to targets in a Picard interval list.

        Parameters
        ----------
        path : path-like
            One-based inclusive intervals with a SAM sequence dictionary.
        mode : {"overlap", "contained"}
            Test any or all affected bases, insertion flanks or breakend anchors.

        Returns
        -------
        VariantCollection
            Selected calls in input order with their source metadata.
            An empty collection remains empty.

        Raises
        ------
        ValueError
            Invalid intervals, assembly, contigs or mode.
        """
        from .capture import CaptureIntervals

        if mode not in ("overlap", "contained"):
            raise ValueError("Expected overlap or contained")
        if not self:
            return self.clone_with_new_elements(())
        targets = CaptureIntervals.from_interval_list(os.fspath(path), self[0].reference_name)
        for genome in {id(v.genome): v.genome for v in self}.values():
            targets.validate_fasta(getattr(genome, "fasta", None))
        return self.filter(lambda variant: targets.matches(variant, mode))

    def on_annotated_contigs(self) -> Self:
        """Restrict primary loci to contigs present in each annotation database.

        Returns
        -------
        VariantCollection
            A metadata-preserving subset, possibly empty. Warn once about
            excluded contigs. A missing breakend mate alone does not exclude
            the record. Errors accessing the reference database propagate.
        """
        missing = self._missing_contigs(None, outcome="skipped")
        return self.excluding_records(missing) if missing else self

    def to_dataframe(self, raise_on_error: bool | None = DEFAULT_RAISE_ON_ERROR) -> pd.DataFrame:
        """Build a DataFrame from this variant collection.

        By default, missing contigs are retained with diagnostic columns while
        other errors raise. True raises all errors; False retains all failures.
        """
        missing = self._missing_contigs(raise_on_error)
        diagnostics = bool(missing) or raise_on_error is False
        structural_columns = STRUCTURAL_VARIANT_COLUMNS if any(
            getattr(v, "is_structural", False) for v in self) else ()
        def row_from_variant(variant):
            error = None
            gene_names: str | None
            gene_ids: str | None
            try:
                if variant in missing:
                    raise InvalidContigError(missing[variant])
                gene_names = ";".join(variant.gene_names)
                gene_ids = ";".join(variant.gene_ids)
            except Exception as exc:
                if raise_on_error is not False and not isinstance(exc, InvalidContigError):
                    raise
                gene_names = gene_ids = None
                error = str(exc)
            row = OrderedDict([
                ("chr", variant.contig),
                ("start", variant.original_start),
                ("ref", variant.original_ref),
                ("alt", variant.original_alt),
                ("gene_name", gene_names),
                ("gene_id", gene_ids)
            ])
            row.update(reference_metadata(variant.genome))
            row.update((name, getattr(variant, name, None)) for name in structural_columns)
            if diagnostics:
                row.update(annotation_status="Failure" if error is not None else "ok",
                           annotation_error=error)
            return row
        rows = [row_from_variant(v) for v in self]
        # Always return a DataFrame with the expected columns, even
        # when empty, so downstream code (CSV round-trip, joins) doesn't
        # have to special-case len == 0.
        diagnostic_columns = ("annotation_status", "annotation_error") if diagnostics else ()
        return pd.DataFrame.from_records(
            rows, columns=self._DATAFRAME_COLUMNS + structural_columns + diagnostic_columns)

    def to_csv(self, path, include_header=True):
        """Write this collection to CSV.

        Parameters
        ----------
        path : str
            Output path.

        include_header : bool
            If True (default), prepend ``# key=value`` metadata lines
            with varcode version and reference genome so the file can
            be read back via ``from_csv`` without supplying a genome
            explicitly. Pass ``include_header=False`` for fast
            consumers that don't tolerate comment lines.
        """
        df = self.to_dataframe()
        if not include_header:
            write_csv_with_metadata(path, df, include_header=False)
            return

        metadata = OrderedDict()
        metadata["varcode_version"] = _varcode_version
        metadata.update(common_reference_metadata(v.genome for v in self))
        if self.spanning_deletion_records:
            metadata["spanning_deletion_records"] = str(len(self.spanning_deletion_records))
        write_csv_with_metadata(path, df, metadata=metadata, include_header=True)

    _SPANNING_DELETION_COLUMNS = (
        "contig",
        "original_contig",
        "start",
        "ref",
        "alt_allele_index",
        "gt_allele_index",
        "vcf_alt_alleles",
        "id",
        "qual",
        "filter",
        "source",
        "upstream_deletion_status",
        "upstream_deletion",
        "samples_carrying_star",
    )

    def spanning_deletions_dataframe(self) -> pd.DataFrame:
        """Return a DataFrame summarizing retained VCF ``*`` placeholder records.

        Always returns the expected columns even when no spanning-deletion
        placeholders were observed.
        """
        rows = []
        for rec in self.spanning_deletion_records:
            rows.append(OrderedDict([
                ("contig", rec.contig),
                ("original_contig", rec.original_contig),
                ("start", rec.start),
                ("ref", rec.ref),
                ("alt_allele_index", rec.alt_allele_index),
                ("gt_allele_index", rec.gt_allele_index),
                ("vcf_alt_alleles", ",".join(rec.vcf_alt_alleles)),
                ("id", rec.id),
                ("qual", rec.qual),
                ("filter", None if rec.filter is None else (
                    "PASS" if len(rec.filter) == 0 else ";".join(rec.filter))),
                ("source", rec.source),
                ("upstream_deletion_status", rec.upstream_deletion_status),
                ("upstream_deletion", None if rec.upstream_deletion is None else rec.upstream_deletion.short_description),
                ("samples_carrying_star", ";".join(rec.sample_gt_carriers())),
            ]))
        return pd.DataFrame.from_records(rows, columns=self._SPANNING_DELETION_COLUMNS)

    def _serialized_reference_name(self):
        """Pick a reference-name string to record in the CSV header.

        Uses the first variant's reference_name. Returns None if the
        collection is empty or has no consistent reference.
        """
        names = {v.reference_name for v in self if v.reference_name}
        if len(names) == 1:
            return next(iter(names))
        return None

    @classmethod
    def from_csv(
            cls,
            path: str | os.PathLike[str],
            genome=None,
            distinct: bool = True,
            sort_key=variant_ascending_position_sort_key) -> Self:
        """Rebuild a VariantCollection from a CSV previously written by
        ``VariantCollection.to_csv()``.

        The CSV round-trip is human-readable and easy to inspect. For
        byte-for-byte round-trip or for faster loading of large
        collections (≳10k variants), prefer ``from_json`` — CSV parsing
        plus per-row Variant construction is significantly slower.

        Parameters
        ----------
        path : str
            Path to the CSV file. Lines starting with '#' are treated as
            comments and parsed as ``key=value`` metadata.

        genome : pyensembl.Genome, str, int, or None
            Reference genome to associate with the loaded variants. If
            ``None``, the reference is read from the CSV's metadata
            header (``# reference_name=...``). If neither is available,
            raises ``ValueError``.

        distinct : bool
            Drop duplicate variants (same as the constructor).

        sort_key : callable
            Sort key for the resulting collection.

        Returns
        -------
        VariantCollection
        """
        header, df = read_csv_with_metadata(
            path,
            dtype={"chr": str, "contig": str, **dict.fromkeys(REFERENCE_COLUMNS, str)},
        )
        warn_on_version_drift(header, _varcode_version, path)
        # Accept either "chr" or "contig" as the contig column so
        # CSVs are interchangeable between VariantCollection and
        # EffectCollection (openvax/varcode#274). Declaring both in
        # dtype is a no-op for whichever column is absent.
        reject_structural_csv(df)
        contig_col = resolve_contig_column(df.columns)
        if contig_col is None:
            raise ValueError(
                "CSV at %s is missing a contig column: expected one of %s."
                % (path, list(CONTIG_COLUMN_ALIASES)))
        required = {"start", "ref", "alt"}
        missing = required - set(df.columns)
        if missing:
            raise ValueError(
                "CSV at %s is missing required columns: %s" % (
                    path, sorted(missing)))

        # Extract the columns we need by name and coerce types up front,
        # then iterate with zip. This is robust against column reordering
        # and extra columns (unlike itertuples, which depends on
        # attribute access to valid-identifier column names in fixed
        # positions) and avoids the per-row overhead of iterrows.
        contigs = df[contig_col].astype(str)
        starts = df["start"].astype(int)
        refs = df["ref"].fillna("")
        alts = df["alt"].fillna("")

        genomes = csv_genomes(df, header, genome)
        variants = [
            Variant(
                contig=contig,
                start=start,
                ref=ref,
                alt=alt,
                genome=genome,
            )
            for contig, start, ref, alt, genome in zip(contigs, starts, refs, alts, genomes)
        ]
        return cls(
            variants=variants,
            distinct=distinct,
            sort_key=sort_key,
        )

    # ------------------------------------------------------------------
    # Genotype / zygosity access (openvax/varcode#267).
    #
    # The VCF loader already captures per-sample FORMAT fields in
    # self.source_to_metadata_dict[path][variant]['sample_info']. These
    # methods surface that data as structured Genotype objects and
    # provide sample-aware filtering helpers.
    # ------------------------------------------------------------------

    def _metadata_for(self, variant):
        """Find the metadata dict for a variant across all sources.

        Returns None if the variant isn't tracked in any of this
        collection's source-keyed metadata maps.
        """
        for variant_map in self.source_to_metadata_dict.values():
            if variant in variant_map:
                return variant_map[variant]
        return None

    def genotype_calls(self, variant: Variant, sample: str) -> dict[str, tuple[Genotype, int]]:
        """Return each VCF's sample call and the allele index it uses for this ALT.

        Parameters
        ----------
        variant : Variant
            Allele to inspect. Use the retained instance for repeated rows in one file.
        sample : str
            Sample name in the source VCFs.

        Returns
        -------
        dict
            Source to (unmodified genotype, one-based ALT index). Includes
            discordant calls. Empty when no source has sample metadata.

        Raises
        ------
        SampleNotFoundError
            If sample data exists but the requested sample is absent.
        """
        calls = {}
        available: set[str] = set()
        saw_samples = False
        for source, records in self.source_to_metadata_dict.items():
            meta = records.get(variant)
            if not meta or meta.get("sample_info") is None:
                continue
            saw_samples = True
            info = meta["sample_info"]
            if sample in info:
                calls[source] = (Genotype.from_sample_info(info[sample]),
                                 1 + (meta.get("alt_allele_index") or 0))
            elif not calls:
                available.update(info)
        if saw_samples and not calls:
            raise SampleNotFoundError(
                "Sample %r not found in %s. Available samples: %s" % (
                    sample, variant, sorted(available)))
        return calls

    @property
    def samples(self) -> list[str]:
        """Sorted sample names from VCF headers and per-record metadata."""
        sample_set = set(self.declared_samples)
        for variant_map in self.source_to_metadata_dict.values():
            metas = (
                variant_map.all_metadata()
                if isinstance(variant_map, RecordMetadataDict)
                else variant_map.values()
            )
            for meta in metas:
                sample_info = meta.get("sample_info") if meta else None
                if sample_info:
                    sample_set.update(sample_info.keys())
        return sorted(sample_set)

    def has_sample_data(self) -> bool:
        """True if the collection has any per-sample genotype info."""
        return len(self.samples) > 0

    def genotype(self, variant: Variant, sample: str) -> Genotype | None:
        """Return the sample genotype shared by the sources covering the allele.

        Parameters
        ----------
        variant : Variant
            Allele to inspect.
        sample : str
            Sample name in the source VCFs.

        Returns
        -------
        Genotype or None
            None for absent sample metadata. Measurements that differ across
            files are None. Different copy orders or phase sets yield an
            unphased summary. Use genotype_calls for each source's evidence.

        Raises
        ------
        SampleNotFoundError
            The requested sample is absent from the available sample data.
        GenotypeConflictError
            The called alleles, ploidy or ALT index disagree across sources.
        """
        call = consensus_call(self.genotype_calls(variant, sample), variant, sample)
        return None if call is None else call[0]

    def _alt_index_for(self, variant, sample: str | None = None) -> int:
        """VCF GT-encoded index (1-based) of the variant's alt on the
        original VCF row, or ``1`` if unknown.

        When ``sample`` is provided, reads ``alt_allele_index`` from the exact
        source record carrying ``sample`` so multi-VCF unions interpret the
        sample's GT against its own VCF row (#846).
        """
        if sample is not None:
            call = consensus_call(self.genotype_calls(variant, sample), variant, sample)
            return 1 if call is None else call[1]
        meta = self._metadata_for(variant)
        if meta is None:
            return 1
        idx = meta.get("alt_allele_index")
        if idx is None:
            return 1
        return idx + 1

    def zygosity(self, variant: Variant, sample: str) -> Zygosity:
        """Zygosity of the given sample at the given variant.

        Multi-allelic aware: at a site split into multiple Variants,
        each asks "does this sample carry *this* alt?".
        """
        call = consensus_call(self.genotype_calls(variant, sample), variant, sample)
        return Zygosity.MISSING if call is None else call[0].zygosity_for_alt(call[1])

    def for_sample(self, sample: str) -> Self:
        """Return a VariantCollection restricted to variants where
        ``sample`` carries the alt (heterozygous, homozygous, or partially
        called carrier such as ``./1``). Useful for multi-sample VCFs where
        not every row is called in every sample.
        """
        if self.has_sample_data() and sample not in self.samples:
            raise SampleNotFoundError(
                "Sample %r not found. Available samples: %s" % (
                    sample, self.samples))

        def _carries(variant: Variant) -> bool:
            call = consensus_call(self.genotype_calls(variant, sample), variant, sample)
            return call is not None and call[0].carries_alt(call[1])

        return self.filter(_carries)

    def heterozygous_in(self, sample: str) -> Self:
        """Variants where ``sample`` is heterozygous for this variant's alt."""
        return self._filter_by_zygosity(
            sample,
            keep=lambda z: z is Zygosity.HETEROZYGOUS,
        )

    def homozygous_alt_in(self, sample: str) -> Self:
        """Variants where ``sample`` is homozygous for this variant's alt."""
        return self._filter_by_zygosity(
            sample,
            keep=lambda z: z is Zygosity.HOMOZYGOUS,
        )

    def _filter_by_zygosity(self, sample: str, keep: Callable[[Zygosity], bool]) -> Self:
        # Pre-validate the sample once so a typo fails loudly rather
        # than silently returning an empty collection.
        if self.has_sample_data() and sample not in self.samples:
            raise SampleNotFoundError(
                "Sample %r not found. Available samples: %s" % (
                    sample, self.samples))
        return self.filter(
            lambda v: keep(self.zygosity(v, sample))
        )

    # ------------------------------------------------------------------
    # (end genotype methods)
    # ------------------------------------------------------------------

    def clone_without_ucsc_data(self) -> Self:
        """Return a copy of this collection with UCSC reference metadata stripped.

        Returns
        -------
        VariantCollection
            New collection whose variants drop UCSC-specific origin tracking
            while preserving normalized Ensembl coordinates and alleles.
        """
        clones = [v.clone_without_ucsc_data() for v in self]
        # Bind rows before construction sorts the clones. Equal alleles
        # can have different sample calls when distinct=False.
        positions = {id(v): i for i, v in enumerate(self)}
        metadata = {
            path: records.indexed_records(positions)
            if isinstance(records, RecordMetadataDict) else {
                clones[positions[id(v)]] if id(v) in positions else v: fields
                for v, fields in records.items()
            }
            for path, records in self.source_to_metadata_dict.items()
        }
        return type(self)(
            clones, distinct=self.distinct, sort_key=self.sort_key, sources=self.sources,
            source_to_metadata_dict=metadata, declared_samples=self.declared_samples,
            spanning_deletion_records=self.spanning_deletion_records)
