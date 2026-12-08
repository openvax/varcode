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

"""Ordered collection of mutation effects with filtering, grouping, and serialization."""

from __future__ import annotations

from collections import OrderedDict
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
import os
from typing import TYPE_CHECKING, Literal, Self, TypeVar, overload

import pandas as pd
from sercol import Collection

from ..csv_helpers import (
    CONTIG_COLUMN_ALIASES,
    STRUCTURAL_VARIANT_COLUMNS,
    read_metadata_header,
    reject_structural_csv,
    resolve_contig_column,
    warn_on_version_drift,
    write_metadata_header,
)
from ..reference_metadata import (
    REFERENCE_COLUMNS, reference_metadata, common_reference_metadata, csv_genomes,
)
from ..version import __version__ as _varcode_version
from .common import validate_deletion_notation

from .effect_ordering import (
    effect_priority,
    multi_gene_effect_sort_key,
    top_priority_effect,
    transcript_effect_priority_dict
)

if TYPE_CHECKING:
    from ..orf import ORFAnnotation
    from ..protocols import GeneLike, TranscriptLike
    from ..structural_variant import StructuralVariant
    from ..variant import Variant
    from .effect_classes import MutationEffect

_Key = TypeVar("_Key")


def _variant_key(variant: object) -> tuple[object, ...]:
    """Normalized coordinate/allele identity key for matching equivalent variants."""
    contig = getattr(variant, "contig", None)
    start = getattr(variant, "start", None)
    if contig is None or start is None:
        return (variant,)
    end = getattr(variant, "end", None)
    return (
        str(contig),
        int(start),
        int(end) if end is not None else None,
        getattr(variant, "ref", None),
        getattr(variant, "alt", None),
        getattr(variant, "sv_type", None),
        getattr(variant, "mate_contig", None),
        getattr(variant, "mate_start", None),
    )


def _effect_genome(effect):
    """RNA-derived effects can have a host reference without a focal DNA allele."""
    return getattr(effect.variant, "genome", None) or getattr(effect.reference_transcript, "genome", None)


def default_effect_sort_key(effect: MutationEffect) -> int:
    """Default sort key for :class:`EffectCollection`: highest-priority effects first.

    Negating the priority integer turns Python's ascending sort into
    descending-by-priority (openvax/varcode#227).
    """
    return -effect_priority(effect)


class EffectCollection(Collection):
    """
    Collection of MutationEffect objects and helpers for grouping or filtering
    them.
    """
    def __init__(
            self,
            effects,
            distinct=False,
            sort_key=None,
            sources=None,
            annotator=None,
            annotator_version=None,
            annotated_at=None):
        """
        Parameters
        ----------
        effects : list
            Collection of any class which  is compatible with the sort key


        distinct : bool
            Only keep distinct entries or allow duplicates.

        sort_key : fn
            Function which maps each element to a sorting criterion.
            If None (the default), effects are sorted by priority with
            the most severe effects first. Pass an explicit sort_key to
            override this behaviour, or `False` to disable sorting.

        sources : set
            Set of files from which this collection was generated.

        annotator : str or None
            Name of the :class:`EffectAnnotator` that produced these
            effects. Populated automatically by
            :func:`predict_variant_effects`; ``None`` for collections
            built by hand. See openvax/varcode#271.

        annotator_version : str or None
            Version string of the annotator (typically the varcode
            version for built-in annotators). ``None`` when
            ``annotator`` is None.

        annotated_at : str or None
            ISO-8601 UTC timestamp recording when the annotation ran.
            Populated by :func:`predict_variant_effects`.
        """
        if sort_key is None:
            sort_key = default_effect_sort_key
        elif sort_key is False:
            sort_key = None
        if sources is None:
            sources = set()
        Collection.__init__(
            self,
            elements=effects,
            distinct=distinct,
            sort_key=sort_key,
            sources=sources)
        # Keep self.effects in sync with the Collection's post-sort
        # elements so that iterating and reading `.effects` produce
        # the same order.  See openvax/varcode#220.
        self.effects = self.elements
        self.annotator = annotator
        self.annotator_version = annotator_version
        self.annotated_at = annotated_at

    def to_dict(self):
        return dict(
            effects=self.effects,
            sort_key=self.sort_key,
            distinct=self.distinct,
            sources=self.sources,
            annotator=self.annotator,
            annotator_version=self.annotator_version,
            annotated_at=self.annotated_at)

    def __iter__(self) -> Iterator[MutationEffect]:
        return super().__iter__()

    @overload
    def __getitem__(self, idx: int) -> MutationEffect: ...

    @overload
    def __getitem__(self, idx: slice) -> Sequence[MutationEffect]: ...

    def __getitem__(self, idx: int | slice) -> MutationEffect | Sequence[MutationEffect]:
        """Index an effect or slice the underlying sequence (not a collection)."""
        return super().__getitem__(idx)

    def filter(self, filter_fn: Callable[[MutationEffect], bool]) -> Self:
        """Select effects while retaining collection type and provenance."""
        return super().filter(filter_fn)

    def groupby(self, key_fn: Callable[[MutationEffect], _Key]) -> dict[_Key, Self]:
        """Group effects into collections retaining their native metadata."""
        return super().groupby(key_fn)

    @classmethod
    def from_json(cls, json_string: str | bytes) -> Self:
        """Decode an archived :class:`EffectCollection` using the finite reviewed class allowlist."""
        from .structural_serialization import effect_collection_from_json

        result = effect_collection_from_json(json_string)
        if not isinstance(result, cls):
            raise ValueError(
                f"Expected archive root to decode to {cls.__name__}, "
                f"got {type(result).__name__}")
        return result

    def clone_with_new_elements(self, new_elements: Iterable[MutationEffect]) -> Self:  # ty: ignore[incompatible-method-override]
        # Forward annotator provenance explicitly — sercol's base
        # clone_with_new_elements only carries distinct/sort_key/sources,
        # so without this the cloned collection would silently lose
        # its #271 provenance metadata.
        return Collection.clone_with_new_elements(
            self,
            new_elements,
            rename_dict={"elements": "effects"},
            extra_kwargs={
                "annotator": self.annotator,
                "annotator_version": self.annotator_version,
                "annotated_at": self.annotated_at,
            })

    def effects_for_variant(
            self,
            variant: Variant | StructuralVariant,
            *,
            include_haplotype_members: bool = True,
    ) -> Self:
        """Select every effect covering ``variant``.

        Matches by normalized coordinates and alleles so distinct equivalent
        :class:`~varcode.Variant` instances match reliably.

        Parameters
        ----------
        variant : Variant or StructuralVariant
            Target variant to look up.
        include_haplotype_members : bool, default True
            When ``True`` (default), match both ``effect.variant`` and any
            constituent member in ``effect.variants`` (for example, non-first
            members of a joint cis-haplotype effect after
            ``collapse_cis=True``). When ``False``, match only
            ``effect.variant``.

        Returns
        -------
        EffectCollection
            New collection preserving annotator provenance, sort order, and
            subclass type. Empty when no effect matches ``variant``.
        """
        target_key = _variant_key(variant)
        matched = []
        for effect in self:
            if _variant_key(effect.variant) == target_key:
                matched.append(effect)
                continue
            if include_haplotype_members:
                members = getattr(effect, "variants", ()) or ()
                if any(_variant_key(member) == target_key for member in members):
                    matched.append(effect)
        return self.clone_with_new_elements(matched)

    def groupby_variant(
            self,
            *,
            include_haplotype_members: bool = False,
    ) -> dict[Variant, Self]:
        """Group effects by variant.

        Parameters
        ----------
        include_haplotype_members : bool, default False
            When ``False`` (default), each effect is grouped strictly under
            ``effect.variant``. When ``True``, joint cis-haplotype effects
            carrying multiple entries in ``effect.variants`` are indexed under
            every unique constituent member variant (deduplicated per effect
            by normalized coordinates/alleles), preserving collection order
            and annotator provenance on every bucket.

        Returns
        -------
        dict of Variant to EffectCollection
            Mapping from each variant key to a cloned collection of matching
            effects. Empty collection returns ``{}``.
        """
        if not include_haplotype_members:
            return self.groupby(key_fn=lambda effect: effect.variant)

        canonical_variants: dict[tuple[object, ...], Variant] = {}
        grouped: dict[tuple[object, ...], list[MutationEffect]] = {}
        for effect in self:
            raw_members = getattr(effect, "variants", ()) or ()
            if raw_members:
                members = (
                    (*raw_members, effect.variant)
                    if effect.variant is not None
                    else raw_members
                )
            else:
                members = (effect.variant,)
            seen_for_effect: set[tuple[object, ...]] = set()
            for member in members:
                key = _variant_key(member)
                if key in seen_for_effect:
                    continue
                seen_for_effect.add(key)
                if key not in canonical_variants:
                    canonical_variants[key] = member
                    grouped[key] = []
                grouped[key].append(effect)
        return {
            canonical_variants[key]: self.clone_with_new_elements(effects)
            for key, effects in grouped.items()
        }

    @property
    def orf_annotations(self) -> tuple[ORFAnnotation, ...]:
        """Detailed native annotations for the extra ORF effects in this collection."""
        return tuple(e.orf_annotation for e in self if e.orf_annotation is not None)

    def to_proteome(self, *, sample_id=None, run_id=None):
        """Export ordinary and ncORF outcomes to ORFdata's shared Proteome.

        All supplied alternatives and omitted outcomes are retained. See
        :func:`varcode.to_proteome` for the source identity, reference and
        offline provenance contracts.
        """
        from ..proteome import to_proteome
        return to_proteome(self, sample_id=sample_id, run_id=run_id)

    def groupby_transcript(self) -> dict[TranscriptLike | None, Self]:
        return self.groupby(key_fn=lambda effect: effect.reference_transcript)

    def groupby_transcript_name(self) -> dict[str | None, Self]:
        return self.groupby(key_fn=lambda effect: effect.transcript_name)

    def groupby_transcript_id(self) -> dict[str | None, Self]:
        return self.groupby(key_fn=lambda effect: effect.transcript_id)

    def groupby_gene(self) -> dict[GeneLike | None, Self]:
        return self.groupby(key_fn=lambda effect: effect.gene)

    def groupby_gene_name(self) -> dict[str | None, Self]:
        return self.groupby(key_fn=lambda effect: effect.gene_name)

    def groupby_gene_id(self) -> dict[str | None, Self]:
        return self.groupby(key_fn=lambda effect: effect.gene_id)

    def gene_counts(self) -> dict[str | None, int]:
        """
        Returns number of elements overlapping each gene name. Expects the
        derived class (VariantCollection or EffectCollection) to have
        an implementation of groupby_gene_name.
        """
        return {
            gene_name: len(group)
            for (gene_name, group)
            in self.groupby_gene_name().items()
        }

    def filter_by_transcript_expression(
            self,
            transcript_expression_dict: Mapping[str, float],
            min_expression_value: float = 0.0) -> Self:
        """
        Filters effects to those which have an associated transcript whose
        expression value in the transcript_expression_dict argument is greater
        than min_expression_value.

        Parameters
        ----------
        transcript_expression_dict : dict
            Dictionary mapping Ensembl transcript IDs to expression estimates
            (either FPKM or TPM)

        min_expression_value : float
            Threshold above which we'll keep an effect in the result collection
        """
        return self.filter_above_threshold(
            key_fn=lambda effect: effect.transcript_id,
            value_dict=transcript_expression_dict,
            threshold=min_expression_value)

    def filter_by_gene_expression(
            self,
            gene_expression_dict: Mapping[str, float],
            min_expression_value: float = 0.0) -> Self:
        """
        Filters effects to those which have an associated gene whose
        expression value in the gene_expression_dict argument is greater
        than min_expression_value.

        Parameters
        ----------
        gene_expression_dict : dict
            Dictionary mapping Ensembl gene IDs to expression estimates
            (either FPKM or TPM)

        min_expression_value : float
            Threshold above which we'll keep an effect in the result collection
        """
        return self.filter_above_threshold(
            key_fn=lambda effect: effect.gene_id,
            value_dict=gene_expression_dict,
            threshold=min_expression_value)

    def filter_by_effect_priority(self, min_priority_class: type[MutationEffect]) -> Self:
        """
        Create a new EffectCollection containing only effects at least as
        severe as ``min_priority_class`` in Varcode's effect priority order.
        """
        min_priority = transcript_effect_priority_dict[min_priority_class]
        return self.filter(
            lambda effect: effect_priority(effect) >= min_priority)

    def drop_silent_and_noncoding(self, keep_unresolved: bool = True) -> Self:
        """
        Keep effects with a protein-changing candidate or unresolved SV outcome.

        Parameters
        ----------
        keep_unresolved : bool
            Keep effects whose protein-change status is None (default True).
            False requires a positive prediction of protein change. Candidate
            sets are retained intact if any alternative qualifies; their order
            and provenance are unchanged.

        Returns
        -------
        EffectCollection
            Filtered collection retaining complete qualifying outcome sets.
        """
        from .sequence_change import modification_status

        def retain(effect):
            status = modification_status(effect, "modifies_protein_sequence")
            return status is True or (keep_unresolved and status is None)

        return self.filter(retain)

    def collapse_cis_haplotypes(self) -> Self:
        """Drop per-variant effects already absorbed into a cis-haplotype effect on the same transcript.

        When :meth:`VariantCollection.effects` runs with a ``phase_resolver``,
        known-cis somatic variants emit both individual effects and a joint
        haplotype effect (carrying ``len(effect.variants) > 1``) for backwards
        compatibility. Call this method—or pass ``collapse_cis=True`` to
        :meth:`VariantCollection.effects`—to omit nonexistent single-variant
        ghost effects on transcripts where those variants are phased in cis.

        Single-variant effects on transcripts without a joint cis group,
        unphased or trans variants, effects without a transcript (such as
        :class:`Intergenic` or :class:`Failure`), and all joint haplotype
        effects are preserved intact. Extra-ORF effects are matched per
        ``(transcript_id, orf_id)`` placement so canonical-transcript and
        extra-ORF consequences do not collide.

        Returns
        -------
        EffectCollection
            New collection preserving annotator provenance and sort order.
            Idempotent across repeated calls.
        """
        def _placement_key(effect: MutationEffect) -> tuple[str | None, str | None]:
            orf_ann = getattr(effect, "orf_annotation", None)
            orf_id = getattr(orf_ann, "orf_id", None) if orf_ann is not None else None
            return (effect.transcript_id, orf_id)

        absorbed: dict[tuple[str | None, str | None], set[tuple[object, ...]]] = {}
        for effect in self:
            members = getattr(effect, "variants", ()) or ()
            if len(members) > 1 and effect.transcript_id is not None:
                bucket = absorbed.setdefault(_placement_key(effect), set())
                for member in members:
                    bucket.add(_variant_key(member))

        if not absorbed:
            return self.clone_with_new_elements(self.elements)

        kept = []
        for effect in self:
            members = getattr(effect, "variants", ()) or ()
            if len(members) > 1 or effect.transcript_id is None:
                kept.append(effect)
                continue
            placement_absorbed = absorbed.get(_placement_key(effect))
            if placement_absorbed is not None and _variant_key(effect.variant) in placement_absorbed:
                continue
            kept.append(effect)
        return self.clone_with_new_elements(kept)

    def detailed_string(self) -> str:
        """
        Create a long string with all transcript effects for each mutation,
        grouped by gene (if a mutation affects multiple genes).
        """
        lines = []
        for variant, variant_effects in self.groupby_variant().items():
            lines.append("\n%s" % variant)

            gene_effects_groups = variant_effects.groupby_gene_id()
            for (gene_id, gene_effects) in gene_effects_groups.items():
                if gene_id:
                    gene_name = variant.genome.gene_name_of_gene_id(gene_id)
                    lines.append("  Gene: %s (%s)" % (gene_name, gene_id))
                # place transcript effects with more significant impact
                # on top (e.g. FrameShift should go before NoncodingTranscript)
                for effect in sorted(
                        gene_effects,
                        key=effect_priority,
                        reverse=True):
                    lines.append("  -- %s" % effect)

            # if we only printed one effect for this gene then
            # it's redundant to print it again as the highest priority effect
            if len(variant_effects) > 1:
                best = variant_effects.top_priority_effect()
                lines.append("  Highest Priority Effect: %s" % best)
        return "\n".join(lines)

    def top_priority_effect(self) -> MutationEffect:
        """Select one effect using Varcode's severity and transcript heuristics.

        Returns
        -------
        MutationEffect
            Selected effect, retaining complete splice outcome sets. This is
            a ranking summary, not evidence that the selected transcript or
            outcome is expressed. See :func:`varcode.top_priority_effect`.

        Raises
        ------
        ValueError
            The collection is empty. This method does not synthesize an
            Intergenic effect for an empty or filtered collection.
        """
        return top_priority_effect(self.elements)

    def top_priority_effect_per_variant(
            self,
            *,
            include_haplotype_members: bool = False,
    ) -> OrderedDict[Variant, MutationEffect]:
        """Highest priority effect for each unique variant.

        Parameters
        ----------
        include_haplotype_members : bool, default False
            Forwarded to :meth:`groupby_variant`. When ``True``, every
            constituent member in ``effect.variants`` on a joint cis-haplotype
            effect receives an entry in the returned mapping.
        """
        return OrderedDict(
            (variant, top_priority_effect(variant_effects))
            for (variant, variant_effects)
            in self.groupby_variant(
                include_haplotype_members=include_haplotype_members
            ).items())

    def top_priority_effect_per_transcript_id(self) -> OrderedDict[str | None, MutationEffect]:
        """Highest priority effect for each unique transcript ID"""
        return OrderedDict(
            (transcript_id, top_priority_effect(variant_effects))
            for (transcript_id, variant_effects)
            in self.groupby_transcript_id().items())

    def top_priority_effect_per_gene_id(self) -> OrderedDict[str | None, MutationEffect]:
        """Highest priority effect for each unique gene ID"""
        return OrderedDict(
            (gene_id, top_priority_effect(variant_effects))
            for (gene_id, variant_effects)
            in self.groupby_gene_id().items())

    def effect_expression(
            self, expression_levels: Mapping[str, float],
    ) -> OrderedDict[MutationEffect, float]:
        """
        Parameters
        ----------
        expression_levels : dict
            Dictionary mapping transcript IDs to length-normalized expression
            levels (either FPKM or TPM)

        Returns
        -------
        OrderedDict
            Mapping from each transcript effect to an expression quantity.
            Effects that don't have an associated transcript (e.g. Intergenic)
            are excluded.
        """
        return OrderedDict(
            (effect, expression_levels.get(effect.transcript.id, 0.0))
            for effect in self
            if effect.transcript is not None)

    def top_expression_effect(
            self, expression_levels: Mapping[str, float],
    ) -> MutationEffect | None:
        """
        Return effect whose transcript has the highest expression level.
        If none of the effects are expressed or have associated transcripts,
        then return None. In case of ties, add lexicographical sorting by
        effect priority and transcript length.
        """
        effect_expression_dict = self.effect_expression(expression_levels)

        if len(effect_expression_dict) == 0:
            return None

        def key_fn(effect_fpkm_pair):
            """
            Sort effects primarily by their expression level
            and secondarily by the priority logic used in
            `top_priority_effect`.
            """
            (effect, fpkm) = effect_fpkm_pair
            return (fpkm, multi_gene_effect_sort_key(effect))

        return max(effect_expression_dict.items(), key=key_fn)[0]

    _DATAFRAME_COLUMNS = (
        "variant",
        "contig", "start", "ref", "alt",
        "is_snv", "is_transversion", "is_transition",
        "gene_id", "gene_name",
        "transcript_id", "transcript_name",
        "effect_type", "effect",
    ) + REFERENCE_COLUMNS

    def to_dataframe(
            self,
            include_archive: bool = False,
            *,
            deletion_notation: Literal["sequence", "range"] = "sequence",
            include_summary: bool = False,
    ) -> pd.DataFrame:
        """Build a summary; optionally retain full graphs in ``effect_json``.

        ``deletion_notation="range"`` renders protein deletion labels using
        endpoint positions instead of the default full deleted sequence.
        ``include_summary=True`` appends compact uncertainty-aware columns
        (``effect_compact``, ``uncertainty``, ``feature_context``,
        ``n_alternatives``, ``evidence_tier``, ``so_consequence``) without
        altering the default column schema.
        See :meth:`MutationEffect.format_short_description`.
        """
        from ..effect_summary import summarize_effect
        from .effect_classes import StartLoss

        validate_deletion_notation(deletion_notation)
        structural_columns = STRUCTURAL_VARIANT_COLUMNS if any(
            getattr(e.variant, "is_structural", False) for e in self) else ()
        orf_columns = ("orf_id", "orf_source", "orf_unresolved_reason") if any(
            e.orf_annotation is not None for e in self) else ()
        discovery_columns = ("discovered_orf_id", "discovered_orf_termination") if any(
            e.discovered_orf is not None for e in self) else ()
        start_loss_columns = (
            "ref_codon", "alt_codon", "ref_codon_offset", "alt_codon_offset",
            "codon_change_status", "alt_codon_amino_acid",
        ) if any(isinstance(e, StartLoss) for e in self) else ()
        summary_columns = (
            "effect_compact",
            "uncertainty",
            "feature_context",
            "n_alternatives",
            "evidence_tier",
            "so_consequence",
        ) if include_summary else ()
        # list of properties to extract from Variant objects if they're
        # not None
        variant_properties = [
            "contig",
            "start",
            "ref",
            "alt",
            "is_snv",
            "is_transversion",
            "is_transition"
        ] + list(structural_columns)

        def row_from_effect(effect):
            row: OrderedDict[str, object] = OrderedDict()

            row['variant'] = getattr(effect.variant, "short_description", None)
            for field_name in variant_properties:
                # if effect.variant is None then this column value will be None
                row[field_name] = getattr(effect.variant, field_name, None)
            row['gene_id'] = effect.gene_id
            row['gene_name'] = effect.gene_name
            row['transcript_id'] = effect.transcript_id
            row['transcript_name'] = effect.transcript_name

            row.update(reference_metadata(_effect_genome(effect)))
            row['effect_type'] = effect.__class__.__name__
            row['effect'] = effect.format_short_description(deletion_notation=deletion_notation)
            if isinstance(effect, StartLoss):
                for field_name in start_loss_columns:
                    row[field_name] = getattr(effect, field_name)
            annotation = effect.orf_annotation
            if effect.discovered_orf is not None:
                row['discovered_orf_id'] = effect.discovered_orf.orf_id
                row['discovered_orf_termination'] = effect.discovered_orf.termination
            if annotation is not None:
                row['orf_id'] = annotation.orf_id
                row['orf_source'] = annotation.record.source
                row['orf_unresolved_reason'] = annotation.unresolved_reason
            if include_summary:
                summary = summarize_effect(effect)
                row['effect_compact'] = summary.format("compact")
                row['uncertainty'] = ",".join(summary.uncertainty_axes)
                row['feature_context'] = summary.feature_context.short_label
                row['n_alternatives'] = max(0, summary.total_outcomes - 1)
                row['evidence_tier'] = summary.evidence.tier
                row['so_consequence'] = summary.feature_context.so_consequence
            return row
        # Always emit the same column set even for empty collections so
        # CSV round-trip doesn't have to special-case len == 0.
        frame = pd.DataFrame.from_records(
            [row_from_effect(effect) for effect in self],
            columns=(self._DATAFRAME_COLUMNS + structural_columns + orf_columns
                     + start_loss_columns + discovery_columns
                     + summary_columns),
        )
        if include_archive and (self.orf_annotations or start_loss_columns or discovery_columns):
            frame["effect_json"] = [effect.to_json() for effect in self]
        return frame

    def with_uncertainty(self, axis: str | None = None) -> Self:
        """Select effects carrying uncertainty (or a specific uncertainty axis).

        Parameters
        ----------
        axis : str or None, optional
            When ``None`` (default), keep effects with any non-empty
            :attr:`MutationEffect.uncertainty_axes`. When supplied (e.g.
            ``"splicing"``, ``"phasing"``, ``"structural"``, ``"capped"``),
            keep only effects whose ``uncertainty_axes`` include ``axis``.
        """
        if axis is None:
            return self.filter(lambda e: bool(e.uncertainty_axes))
        return self.filter(lambda e: axis in e.uncertainty_axes)

    def summary(self, *, max_rows: int = 50) -> str:
        """Render a compact multi-row summary table highlighting uncertainty and evidence."""
        from ..effect_summary import summarize_effect_collection

        return summarize_effect_collection(self, max_rows=max_rows)

    def _repr_html_(self) -> str:
        """Jupyter notebook HTML table summarizing effects and uncertainty flags."""
        from ..effect_summary import render_effect_collection_html

        return render_effect_collection_html(self)

    def to_csv(  # ty: ignore[incompatible-method-override]
            self,
            path: str | os.PathLike[str],
            include_header: bool = True,
            *,
            deletion_notation: Literal["sequence", "range"] = "sequence",
    ) -> None:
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

        deletion_notation : {"sequence", "range"}
            Display pure protein deletions as ``p.RSP3del`` (default) or
            ``p.R3_P5del``. This does not change the archived effect; loading
            the CSV restores effects with their default display notation.
        """
        df = self.to_dataframe(include_archive=True, deletion_notation=deletion_notation)
        if not include_header:
            df.to_csv(path, index=False)
            return

        metadata = OrderedDict()
        metadata["varcode_version"] = _varcode_version
        metadata.update(common_reference_metadata(_effect_genome(e) for e in self))
        # Annotator provenance. Each field is skipped
        # when None by write_metadata_header.
        metadata["annotator"] = self.annotator
        metadata["annotator_version"] = self.annotator_version
        metadata["annotated_at"] = self.annotated_at
        with open(path, "w") as f:
            write_metadata_header(f, metadata)
            df.to_csv(f, index=False)

    def _serialized_reference_name(self):
        """Pick a reference-name string to record in the CSV header.

        Uses the first effect's variant's reference_name. Returns None
        if the collection is empty or has no consistent reference.
        """
        names = set()
        for effect in self:
            variant = getattr(effect, "variant", None)
            if variant is not None and variant.reference_name:
                names.add(variant.reference_name)
        if len(names) == 1:
            return next(iter(names))
        return None

    @classmethod
    def from_csv(cls, path: str | os.PathLike[str], genome=None) -> Self:
        """Rebuild an EffectCollection from a CSV previously written by
        ``EffectCollection.to_csv()``.

        ORF and start-loss exports include an ``effect_json`` column. Those rows
        restore the saved graphs without reannotation; edited identity columns
        that disagree with their archives raise.

        Ordinary summary CSV records (contig, start, ref, alt,
        transcript_id) but not enough per-effect state to reconstruct
        effects byte-for-byte. This method takes the pragmatic semantic
        round-trip path: rebuild each Variant, re-annotate against the
        recorded transcript, and emit the resulting effect. The
        resulting collection should match the original whenever
        annotation is deterministic for a given (variant, transcript)
        pair.

        **Prefer ``from_json`` for byte-for-byte round-trip** or for
        larger collections (≳10k effects); per-row re-annotation makes
        CSV loading significantly slower than JSON. Emits a warning
        when the CSV header reports a different *major* varcode version
        than the one currently installed — annotation logic can change
        across major versions and the reconstructed effects may differ
        from the ones that were written.

        Parameters
        ----------
        path : str
            Path to the CSV file. Lines starting with '#' are treated as
            comments and parsed as ``key=value`` metadata.

        genome : pyensembl.Genome, str, int, or None
            Reference genome to associate with the loaded variants and
            to look up transcripts by ID. If ``None``, the reference is
            read from the CSV's metadata header
            (``# reference_name=...``). If neither is available, raises
            ``ValueError``.

        Returns
        -------
        EffectCollection
        """
        # Import here to avoid a circular import at module load time.
        import warnings
        from ..variant import Variant

        header = read_metadata_header(path)
        df = pd.read_csv(
            path, comment="#", dtype={"chr": str, "contig": str, **dict.fromkeys(REFERENCE_COLUMNS, str)})
        if "effect_json" in df:
            from .structural_serialization import effect_from_json
            if df["effect_json"].isna().any():
                raise ValueError("Incomplete effect_json archive column; every row must retain its effect")
            effects = []
            for payload in df["effect_json"]:
                effects.append(effect_from_json(payload))
            result = cls(effects, sort_key=False,
                         annotator=header.get("annotator"), annotator_version=header.get("annotator_version"),
                         annotated_at=header.get("annotated_at"))
            for index, effect in enumerate(result):
                csv_genomes(df.iloc[[index]], header, _effect_genome(effect))
            if genome is not None:
                csv_genomes(df, header, genome)
            summary = result.to_dataframe()
            # Refuse a stale payload after spreadsheet edits to identifying
            # columns. Empty alleles and missing transcript IDs normalize alike.
            for column in ("contig", "start", "ref", "alt", "transcript_id", "effect_type", "orf_id", "orf_source",
                           "ref_codon", "alt_codon", "codon_change_status", "alt_codon_amino_acid",
                           "discovered_orf_id", "discovered_orf_termination"):
                if column in df and column in summary:
                    original = df[column].astype(object).fillna("").astype(str).tolist()
                    restored = summary[column].fillna("").astype(str).tolist()
                    if original != restored:
                        raise ValueError("CSV %s disagrees with its archived effect_json" % column)
            return result
        warn_on_version_drift(header, _varcode_version, path)
        # Accept either "contig" or "chr" as the contig column so
        # CSVs are interchangeable between VariantCollection and
        # EffectCollection (openvax/varcode#274). Declaring both in
        # dtype is a no-op for whichever column is absent.
        reject_structural_csv(df)
        if "discovered_orf_id" in df and df["discovered_orf_id"].notna().any():
            raise ValueError("Discovered ORF CSV rows require effect_json; canonical reannotation loses discovery")
        if "orf_id" in df and df["orf_id"].notna().any():
            raise ValueError("Extra ORF CSV rows require their reference coding models; "
                             "canonical transcript re-annotation would lose the ORF. "
                             "Use EffectCollection.to_csv() or to_json() for full exports.")
        contig_col = resolve_contig_column(df.columns)
        if contig_col is None:
            raise ValueError(
                "CSV at %s is missing a contig column: expected one of %s."
                % (path, list(CONTIG_COLUMN_ALIASES)))
        required = {"start", "ref", "alt", "transcript_id", "effect_type"}
        missing = required - set(df.columns)
        if missing:
            raise ValueError(
                "CSV at %s is missing required columns: %s" % (
                    path, sorted(missing)))

        # Extract columns by name and coerce types up front; zip is
        # robust against column reordering and extra columns, unlike
        # itertuples which depends on attribute access to
        # valid-identifier column names in fixed positions.
        contigs = df[contig_col].astype(str)
        starts = df["start"].astype(int)
        refs = df["ref"].fillna("")
        alts = df["alt"].fillna("")
        transcript_ids = df["transcript_id"]
        effect_types = df["effect_type"]

        effects = []
        genomes = csv_genomes(df, header, genome)
        for contig, start, ref, alt, transcript_id, effect_type, genome in zip(
                contigs, starts, refs, alts, transcript_ids, effect_types, genomes):
            variant = Variant(
                contig=contig,
                start=start,
                ref=ref,
                alt=alt,
                genome=genome,
            )
            resolved_genome = variant.genome
            if pd.isna(transcript_id) or transcript_id == "":
                # Row is for an intergenic / intragenic effect — no
                # transcript context. Rebuild by running the full effect
                # set on the variant and taking the non-transcript match.
                effects_for_variant = variant.effects()
                matched = False
                for e in effects_for_variant:
                    if e.transcript is None and e.__class__.__name__ == effect_type:
                        effects.append(e)
                        matched = True
                        break
                if not matched:
                    warnings.warn(
                        "Could not recover effect of type %r for variant %s "
                        "with no transcript_id in %s; row dropped from "
                        "reconstructed collection." % (
                            effect_type, variant, path)
                    )
                continue
            transcript = resolved_genome.transcript_by_id(str(transcript_id))
            effects.append(variant.effect_on_transcript(transcript))
        return cls(
            effects=effects,
            annotator=header.get("annotator"),
            annotator_version=header.get("annotator_version"),
            annotated_at=header.get("annotated_at"),
        )
