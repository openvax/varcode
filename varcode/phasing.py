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

"""Phase-resolver interfaces for cis/trans-aware effect prediction
(openvax/varcode#269).

A *phase resolver* answers "are these two variants on the same
haplotype?" from some evidence source — DNA ``PS`` tags, RNA
read co-occurrence, an assembled contig from a long-read pipeline,
or anything else that can express variant co-occurrence.

Varcode defines two narrow Protocols here and plugs the resolvers into
:meth:`Variant.effects` / :meth:`VariantCollection.effects` via the
``phase_resolver`` kwarg. Varcode does **not** import or name any
specific upstream tool — implementations live in whatever package
produces the evidence (Isovar, long-read callers, custom assemblers,
test stubs).
"""

import logging
from itertools import combinations
from typing import Any, Optional, Protocol, Sequence, runtime_checkable

from .errors import GenotypeConflictError, SampleNotFoundError
from .genotype import Genotype, consensus_call

logger = logging.getLogger(__name__)


def query_in_cis(phase_resolver, v1, v2, transcript=None) -> Optional[bool]:
    """Ask ``phase_resolver`` whether ``v1`` and ``v2`` are in cis.

    Returns ``True`` (cis), ``False`` (trans) or ``None`` (unknown). NumPy
    booleans count as booleans. No resolver, a non-boolean answer, or a
    resolver error gives ``None``; errors are logged as warnings so a
    broken resolver is visible without failing annotation. Conflicting VCF
    calls raise GenotypeConflictError. ``transcript``
    is passed only when given, so two-argument resolvers keep working.
    """
    in_cis = getattr(phase_resolver, "in_cis", None)
    if in_cis is None:
        return None
    try:
        answer = (in_cis(v1, v2) if transcript is None
                  else in_cis(v1, v2, transcript=transcript))
    except (GenotypeConflictError, NotImplementedError):
        raise
    except Exception as error:
        logger.warning(
            "Phase resolver %s failed for %s and %s: %s",
            type(phase_resolver).__name__, v1, v2, error)
        return None
    return bool(answer) if answer in (True, False) else None


def query_cis_groups(
    phase_resolver,
    variants: Sequence[Any],
    transcript: Any = None,
    *,
    min_group_size: int = 2,
) -> Optional[tuple[tuple[Any, ...], ...]]:
    """Ask ``phase_resolver`` for per-copy cis haplotype groups over ``variants``.

    Returns a tuple of variant tuples (each with length ``>= min_group_size``)
    when ``phase_resolver`` exposes ``cis_groups(...)``, or ``None`` when the
    resolver only supports pairwise ``in_cis`` queries or raises an error
    (logged as a warning). Conflicting VCF calls raise GenotypeConflictError.
    """
    cis_groups_fn = getattr(phase_resolver, "cis_groups", None)
    if cis_groups_fn is None:
        return None
    try:
        if min_group_size != 2:
            try:
                groups = cis_groups_fn(
                    variants, transcript=transcript, min_group_size=min_group_size)
            except TypeError:
                groups = cis_groups_fn(variants, transcript=transcript)
        else:
            groups = cis_groups_fn(variants, transcript=transcript)
    except (GenotypeConflictError, NotImplementedError):
        raise
    except Exception as error:
        logger.warning(
            "Phase resolver %s cis_groups failed: %s",
            type(phase_resolver).__name__, error)
        return None
    if groups is None:
        return None
    return tuple(tuple(g) for g in groups if len(g) >= min_group_size)


def resolve_somatic_germline_copies(
    somatic_variant: Any,
    germline: Sequence[Any],
    rest: Sequence[Any],
    fixed_cis: Sequence[Any],
    cis_variants: Sequence[Any],
    phase_resolver: Any,
) -> Optional[tuple[tuple[tuple[Any, ...], ...], tuple[Any, ...], tuple[Any, ...], list[Any]]]:
    """Resolve distinct somatic-bearing chromosome copies for germline phasing (#853).

    Returns ``(unique_copies, shared_cis, known_trans, remaining_rest)`` when
    ``phase_resolver`` exposes ``cis_groups`` and ``somatic_variant`` (plus
    non-overlapping ``cis_variants``) sit on two or more distinct chromosome
    copies carrying different germline subsets. Returns ``None`` otherwise so
    callers use the standard single-copy path.
    """
    if getattr(phase_resolver, "cis_groups", None) is None:
        return None
    from .germline import detect_germline_overlap

    forced_list = [g for g in rest if detect_germline_overlap(g, cis_variants)]
    somatic_anchors = [somatic_variant] + [
        v for v in cis_variants
        if not detect_germline_overlap(v, [somatic_variant] + list(germline))
    ]
    fixed_list = list(fixed_cis)
    cis_any_copy = [
        g for g in rest
        if g not in forced_list
        and all(query_in_cis(phase_resolver, s, g) is True for s in somatic_anchors)
    ]
    if not cis_any_copy:
        return None
    # Partition cis_any_copy into mutually phased clusters (pairs whose
    # relative phase is known, i.e. in_cis is True or False rather than None).
    # Under a homozygous somatic call, a second phase block (PS=200) or an
    # unphased 0/1 germline variant has in_cis=None with PS=100 and must stay
    # in remaining_rest to enumerate across every copy of the primary block.
    n_cand = len(cis_any_copy)
    visited = [False] * n_cand
    clusters: list[list[Any]] = []
    for start in range(n_cand):
        if visited[start]:
            continue
        stack = [start]
        cluster: list[int] = []
        while stack:
            cur = stack.pop()
            if visited[cur]:
                continue
            visited[cur] = True
            cluster.append(cur)
            for nxt in range(n_cand):
                if not visited[nxt] and query_in_cis(
                        phase_resolver, cis_any_copy[cur], cis_any_copy[nxt]) is not None:
                    stack.append(nxt)
        clusters.append([cis_any_copy[i] for i in sorted(cluster)])

    chosen_cluster: Optional[list[Any]] = None
    chosen_copies: Optional[list[tuple[Any, ...]]] = None
    for cluster in clusters:
        raw_groups = query_cis_groups(
            phase_resolver, list(somatic_anchors) + cluster, min_group_size=1)
        if raw_groups is None:
            continue
        seen: list[tuple[Any, ...]] = []
        for group in raw_groups:
            if not all(s in group for s in somatic_anchors):
                continue
            copy_germline = tuple(
                g for g in germline
                if g in fixed_list or g in forced_list or g in group
            )
            if copy_germline not in seen:
                seen.append(copy_germline)
        if len(seen) > 1:
            chosen_cluster = cluster
            chosen_copies = seen
            break

    if chosen_cluster is None or chosen_copies is None:
        return None
    known_trans = []
    remaining_rest = []
    for g in rest:
        if g in forced_list or g in chosen_cluster:
            continue
        if any(query_in_cis(phase_resolver, s, g) is False for s in somatic_anchors):
            known_trans.append(g)
        else:
            remaining_rest.append(g)
    shared_cis = tuple(
        g for g in germline if all(g in copy for copy in chosen_copies)
    )
    return tuple(chosen_copies), shared_cis, tuple(known_trans), remaining_rest


@runtime_checkable
class ReadPhasingSource(Protocol):
    """Reports per-variant read-level evidence and co-occurring partners.

    The minimum interface needed to establish cis from read-level data —
    co-observation on the same supporting reads, same long-read fragment,
    same assembled contig, etc. Implementations decide how strong the
    evidence is; consumers only see a boolean membership question.

    Partners alone never establish trans: a variant missing from another's
    partners may simply be uncovered or outside the source's input. A
    source that observes one variant's alt allele together with the
    other's reference allele reports trans by also implementing
    ``in_cis(v1, v2, transcript=None)``, which returns ``True``, ``False``
    or ``None``.
    """

    def has_evidence(self, variant) -> bool:
        """True if this source has any alt-supporting evidence for
        ``variant``."""
        ...

    def partners_in_cis(self, variant) -> Sequence:
        """Variants observed in cis with ``variant`` — i.e. on the
        same supporting reads / fragment / contig. May include
        germline SNPs, nearby somatic variants, or ``variant`` itself
        (implementations pick their convention). Empty sequence when
        no evidence covers ``variant``."""
        ...


@runtime_checkable
class MutantTranscriptSource(Protocol):
    """Reports an observed mutant transcript for ``(variant, transcript)``.

    Independent of phasing. A source can implement just
    :class:`ReadPhasingSource`, just :class:`MutantTranscriptSource`,
    or both. Consumers iterating effects use this channel to substitute
    the observed mutant protein (from RNA assembly, long-read calling,
    etc.) for the reference-inferred one.
    """

    def mutant_transcript(self, variant, transcript):
        """The :class:`~varcode.MutantTranscript` for
        ``(variant, transcript)``, or ``None`` when this source has
        no observed transcript for that pair."""
        ...


class MolecularPhaseResolver:
    """Phase resolver backed by a :class:`ReadPhasingSource` (#269, #259).

    Two variants are cis if the source reports them as co-observed.
    That's direct molecular evidence — not a probabilistic call. Not
    being co-observed is not evidence of trans, so without the source's
    own ``in_cis`` the answer is then ``None``.

    Usage::

        # Any object satisfying ReadPhasingSource works. Common
        # implementation: an Isovar adapter shipped by openvax/isovar.
        resolver = MolecularPhaseResolver(source)
        effects = variants.effects(phase_resolver=resolver)

    If ``source`` also satisfies :class:`MutantTranscriptSource`, the
    resolver routes :meth:`mutant_transcript` calls to it — so any
    effect whose ``(variant, transcript)`` is covered by the source
    gets its :attr:`~MutationEffect.mutant_transcript` populated with
    the observed mutant transcript.

    Sources may also expose their own ``in_cis(v1, v2, transcript=None)``
    method. When present, the resolver delegates to that method instead
    of reducing through :meth:`ReadPhasingSource.partners_in_cis`. This
    is how direct-read sources report trans from co-covering fragments
    and ``None`` for pairs without enough of them.
    """

    #: Provenance tag flowing into :attr:`HaplotypeEffect.phase_source`
    #: when this resolver produced the cis grouping. Distinct from
    #: :attr:`EffectCandidate.source` (an unrelated producer tag on RNA-evidence
    #: outcomes).
    phase_source = "molecular_phasing"

    def __init__(self, phasing_source: ReadPhasingSource):
        self.phasing_source = phasing_source
        self.phase_source = getattr(
            phasing_source, "source", self.phase_source)

    def has_evidence(self, variant) -> bool:
        """Convenience passthrough to the wrapped source."""
        return self.phasing_source.has_evidence(variant)

    def mutant_transcript(self, variant, transcript):
        """Return the observed :class:`MutantTranscript` for
        ``(variant, transcript)``, or ``None`` when the wrapped source
        doesn't implement :class:`MutantTranscriptSource` or has no
        transcript for that pair."""
        get = getattr(self.phasing_source, "mutant_transcript", None)
        if get is None:
            return None
        return get(variant, transcript)

    def in_cis(self, v1, v2, transcript=None) -> Optional[bool]:
        """Return the source's own ``in_cis`` answer when it has one.

        Otherwise ``True`` when the source reports ``v1`` and ``v2`` as
        co-observed and ``None`` when it doesn't: a variant missing from
        the other's partners may be uncovered, so partners alone never
        establish trans.

        ``transcript`` is accepted for interface symmetry with
        :class:`VCFPhaseResolver.in_cis` and passed to the source's own
        ``in_cis``; the partners fallback is isoform-agnostic.
        """
        source = self.phasing_source
        source_in_cis = getattr(source, "in_cis", None)
        if source_in_cis is not None:
            return source_in_cis(v1, v2, transcript=transcript)
        if ((source.has_evidence(v1) and v2 in source.partners_in_cis(v1))
                or (source.has_evidence(v2) and v1 in source.partners_in_cis(v2))):
            return True
        return None

    def phased_partners(self, variant, transcript=None) -> Sequence:
        """Variants co-observed with ``variant`` — i.e. the cis set.
        Empty when the source has no evidence for ``variant``."""
        if not self.phasing_source.has_evidence(variant):
            return ()
        return tuple(self.phasing_source.partners_in_cis(variant))


class ReadPhaseResolver(MolecularPhaseResolver):
    """Compatibility name for :class:`MolecularPhaseResolver`.

    The old name is kept because it shipped in varcode 5.0.0. New code
    should prefer :class:`MolecularPhaseResolver`, which better describes
    sources backed by reads, paired fragments, assembled contigs, or other
    direct molecular evidence.
    """

    phase_source = "read_phasing"


CopySlots = tuple[tuple[int, ...], tuple[int, ...]]


def copy_slots(gt: Genotype, alt_index: int) -> CopySlots:
    """Return the ALT and uncalled chromosome slots of one VCF observation."""
    return (tuple(i for i, allele in enumerate(gt.alleles) if allele == alt_index),
            tuple(i for i, allele in enumerate(gt.alleles) if allele is None))


def shared_copy(left: CopySlots, right: CopySlots) -> bool | None:
    """Compare observed and possible ALT slots within one phased block.

    A shared called ALT proves cis. Trans requires disjoint possible
    carriers even if every uncalled slot carried the corresponding ALT.
    """
    a, missing_a = left
    b, missing_b = right
    if not set(a).isdisjoint(b):
        return True
    if set(a + missing_a).isdisjoint(b + missing_b):
        return False
    return None


class VCFPhaseResolver:
    """Phase resolver backed by VCF ``GT`` + ``PS`` FORMAT fields.

    Reads the phase data that varcode's VCF loader already parses
    into :class:`~varcode.Genotype` (via #267): whether the
    ``GT`` delimiter was ``|`` (phased) or ``/`` (unphased), the
    ``PS`` phase-set identifier, and the per-haplotype allele indices
    in :attr:`Genotype.alleles`.

    Within a phase set, two variants are **cis** if both ALTs are
    observed on a shared copy and **trans** if no copy could carry
    both. The resolver returns ``None`` when the relationship is
    unresolved, including when a copy is uncalled at both loci and
    no other copy establishes cis.

    Compatible with any tool that writes standard-shaped VCF:
    WhatsHap, HapCUT2, DeepVariant, GATK HaplotypeCaller, long-read
    callers (PEPPER-DeepVariant, Clair3), population phasers
    (SHAPEIT5, Eagle2). varcode doesn't care which one wrote the
    file — it only reads ``GT`` and ``PS``.

    Multi-allelic sites are handled: varcode splits those rows into
    one :class:`~varcode.Variant` per ALT, each with an
    ``alt_allele_index`` preserved on the
    :class:`~varcode.VariantCollection` metadata. The resolver maps
    each variant to its GT-encoded index and asks "which haplotype
    slot carries this specific alt?".

    Single-sample by construction. Phase is per-sample; multi-sample
    VCFs need one resolver per sample.

    Currently supplies the cis/trans query but does **not** attach a
    :class:`~varcode.MutantTranscript` — DNA phasing alone doesn't
    produce an assembled contig. The natural next step is a
    ``HaplotypeEffect`` / multi-variant ``apply_variants_to_transcript``
    helper that, when two or more cis variants overlap the same
    transcript, builds a single joint :class:`MutantTranscript`
    applying all edits at once. That's a separate PR — this
    resolver already has the inputs it needs (``in_cis``) to drive
    the grouping.
    """

    #: Provenance tag, matching :attr:`MolecularPhaseResolver.phase_source`.
    phase_source = "vcf_ps"

    def __init__(self, variant_collection, sample):
        self._collection = variant_collection
        self._sample = sample

    @property
    def sample(self) -> str:
        """Sample selected for genotype and phase queries."""
        return self._sample

    @property
    def sources(self) -> frozenset[str]:
        """Source paths of the backing calls, even when no variants were retained."""
        return frozenset(self._collection.sources)

    def sample_calls(self, variant):
        """Return this sample's source calls after checking allele concordance."""
        try:
            calls = self._collection.genotype_calls(variant, self._sample)
        except SampleNotFoundError:
            return {}
        if len(calls) > 1:
            consensus_call(calls, variant, self._sample)
        return calls

    def in_cis(self, v1, v2, transcript=None) -> Optional[bool]:
        """Compare haplotype slots only within a shared source and phase block.

        Fully called homozygous ALT shares a copy with every carrier on
        the same contig. Otherwise require a joint phased observation.
        Return None when the evidence is insufficient, including when
        only uncalled slots could establish cis. Raise GenotypeConflictError
        if sources disagree on allele calls or give opposite definitive
        phase assignments.
        """
        if v1.contig != v2.contig:
            return None
        left, right = self.sample_calls(v1), self.sample_calls(v2)
        if not left or not right:
            return None
        a, alt_a = next(iter(left.values()))
        b, alt_b = next(iter(right.values()))
        if not a.carries_alt(alt_a) or not b.carries_alt(alt_b):
            return None
        if a.copies_of_alt(alt_a) == a.ploidy or b.copies_of_alt(alt_b) == b.ploidy:
            return True
        answers = set()
        for source in left.keys() & right.keys():
            a, alt_a = left[source]
            b, alt_b = right[source]
            if a.is_partially_phased or b.is_partially_phased:
                raise NotImplementedError(
                    f"VCFPhaseResolver does not support partially phased VCF 4.5 genotypes "
                    f"for sample {self._sample!r} ({a.raw_gt!r}, {b.raw_gt!r})"
                )
            if (a.phased and b.phased and a.phase_set == b.phase_set and a.ploidy == b.ploidy):
                answer = shared_copy(copy_slots(a, alt_a), copy_slots(b, alt_b))
                if answer is not None:
                    answers.add(answer)
        if len(answers) > 1:
            raise GenotypeConflictError(
                f"Conflicting relative phase for sample {self._sample!r} at {v1} and {v2}")
        return next(iter(answers), None)

    def cis_groups(
        self,
        variants: Sequence[Any],
        transcript: Any = None,
        *,
        min_group_size: int = 2,
    ) -> tuple[tuple[Any, ...], ...]:
        """Partition ``variants`` into per-copy cis haplotype groups (#851).

        Pairwise :meth:`in_cis` is an existential projection over chromosome
        copies: in polyploid samples (e.g. triploid ``1|1|0``, ``0|1|1``,
        ``1|0|1`` in the same phase set), every pair shares a copy while no
        single copy carries all three variants. Grouping directly by phased
        copy slots within each ``(source, contig, phase_set, ploidy)`` block preserves
        the actual per-copy combinations without inventing absent chimeras.

        Parameters
        ----------
        variants : Sequence[Variant]
            Candidate variants to partition (e.g. variants overlapping one
            transcript). Variants missing from this collection or without a
            called ALT allele in ``sample`` are omitted.
        transcript : Transcript, optional
            Accepted for interface symmetry with :meth:`in_cis`; DNA phase
            grouping is isoform-agnostic.
        min_group_size : int, default 2
            Minimum number of variants required in each returned copy group.
            Pass ``1`` to retain singleton chromosome copies (used when
            resolving somatic-bearing copies against germline backgrounds).

        Raises
        ------
        GenotypeConflictError
            Source calls or jointly observed relative phases disagree.

        Returns
        -------
        tuple[tuple[Variant, ...], ...]
            Distinct cis groups (each of length ``>= min_group_size``) in
            deterministic input-index order. Returns an empty tuple when no
            chromosome copy carries at least ``min_group_size`` input variants.
        """
        by_contig: dict[Any, dict[str, Any]] = {}
        # Index only overlapping blocks. Checking distinct slot patterns keeps
        # this linear in sites for fixed ploidy and number of source files.
        overlaps = {}
        for idx, variant in enumerate(variants):
            calls = self.sample_calls(variant)
            if not calls:
                continue
            gt, alt_idx = next(iter(calls.values()))
            if not gt.carries_alt(alt_idx):
                continue
            bucket = by_contig.setdefault(
                variant.contig, {"hom": [], "blocks": {}, "unphased": []})
            if gt.copies_of_alt(alt_idx) == gt.ploidy:
                bucket["hom"].append(idx)
                continue

            phased = []
            for source, (gt, alt_idx) in calls.items():
                if gt.is_partially_phased:
                    raise NotImplementedError(
                        f"VCFPhaseResolver does not support partially phased VCF 4.5 genotype "
                        f"{gt.raw_gt!r} for sample {self._sample!r} at {variant}"
                    )
                if not gt.phased:
                    continue
                block = (source, gt.phase_set, gt.ploidy)
                slots = copy_slots(gt, alt_idx)
                bucket["blocks"].setdefault(block, []).append((idx, gt, slots[0]))
                phased.append((block, slots))
            if not phased:
                bucket["unphased"].append(idx)
            for (block_a, a), (block_b, b) in combinations(phased, 2):
                seen = overlaps.setdefault((variant.contig, block_a, block_b), {})
                if (a, b) in seen:
                    continue
                for (old_a, old_b), other in seen.items():
                    x, y = shared_copy(a, old_a), shared_copy(b, old_b)
                    if x is not None and y is not None and x != y:
                        raise GenotypeConflictError(
                            f"Conflicting relative phase for sample {self._sample!r} at {other} and {variant}")
                seen[a, b] = variant

        groups: set[frozenset[int]] = set()
        for bucket in by_contig.values():
            hom: list[int] = bucket["hom"]
            blocks: dict[tuple[Any, Any, int], list[tuple[int, Any, tuple[int, ...]]]] = bucket["blocks"]
            unphased: list[int] = bucket["unphased"]
            single_complete_block = (len(blocks) == 1 and not unphased)

            for (_, _, ploidy), entries in blocks.items():
                gt_by_idx = {idx: gt for idx, gt, _ in entries}
                block_copies: list[tuple[int, frozenset[int]]] = []
                for copy_idx in range(ploidy):
                    copy_phased = [idx for idx, _, slots in entries if copy_idx in slots]
                    if copy_phased:
                        members = frozenset(copy_phased + hom)
                        if len(members) >= min_group_size:
                            block_copies.append((copy_idx, members))
                    elif (
                        single_complete_block
                        and len(hom) >= min_group_size
                        and all(gt.alleles[copy_idx] is not None for _, gt, _ in entries)
                    ):
                        block_copies.append((copy_idx, frozenset(hom)))

                # Keep every distinct copy's member set unless it is strictly
                # contained in another copy's set with all extra variants
                # uncalled ('.') on this copy.
                for copy_idx, members in block_copies:
                    superseded = False
                    for _, other in block_copies:
                        if members < other:
                            diff = other - members
                            if all(
                                idx in gt_by_idx and gt_by_idx[idx].alleles[copy_idx] is None
                                for idx in diff
                            ):
                                superseded = True
                                break
                    if not superseded:
                        groups.add(members)

            for u in unphased:
                members = frozenset([u] + hom)
                if len(members) >= min_group_size:
                    groups.add(members)

            if not blocks and not unphased and len(hom) >= min_group_size:
                groups.add(frozenset(hom))

        ordered = sorted(groups, key=lambda s: tuple(sorted(s)))
        return tuple(tuple(variants[i] for i in sorted(s)) for s in ordered)

    def phased_partners(self, variant, transcript=None):
        """Variants in the collection that are cis with ``variant``
        under this resolver — i.e. sit in the same phase set on the
        same haplotype slot. Empty when ``variant`` isn't phased or
        has no called alt in the sample.
        """
        partners = []
        for other in self._collection:
            if other == variant:
                continue
            if self.in_cis(variant, other) is True:
                partners.append(other)
        return tuple(partners)


def apply_phase_resolver_to_effects(effects, phase_resolver):
    """Post-process an :class:`EffectCollection` (or any iterable of
    :class:`MutationEffect`) to attach observed
    :class:`MutantTranscript` objects when the resolver has evidence.

    Transcript-model effects use the shared RNA refinement path and replace
    the collection entry, preserving the DNA products and unresolved partial
    observations. Other effects retain the established in-place assignment
    to ``effect.mutant_transcript``. Effects whose transcript isn't
    resolvable or whose ``(variant, transcript)`` has no observed
    transcript are left untouched — so this is safe to call on a mixed
    collection where only some variants have RNA evidence.
    """
    if phase_resolver is None:
        return effects
    if not hasattr(phase_resolver, "mutant_transcript"):
        return effects
    replacements = []
    changed = False
    for e in effects:
        transcript = getattr(e, "transcript", None)
        variant = getattr(e, "variant", None)
        if variant is None or transcript is None:
            replacements.append(e)
            continue
        from .rna_evidence import (
            effect_uses_paired_model,
            make_rna_outcome,
            reconcile_rna_observations,
        )

        if effect_uses_paired_model(e):
            from .effects.effect_classes import Unresolved

            observations = []
            for member in getattr(e, "variants", (variant,)):
                model = phase_resolver.mutant_transcript(member, transcript)
                if model is not None:
                    observed = Unresolved(member, transcript, "rna_transcript_comparison")
                    observed.mutant_transcript = model
                    observations.append(make_rna_outcome(
                        observed, source=model.annotator_name, extra_evidence=model.evidence))
            if observations:
                refined = reconcile_rna_observations(e, tuple(observations))
                changed = changed or refined is not e
                e = refined
        else:
            model = phase_resolver.mutant_transcript(variant, transcript)
            if model is not None:
                e.mutant_transcript = model
        replacements.append(e)
    if changed:
        from .rna_evidence import replace_effects
        return replace_effects(effects, replacements)
    return effects


def _cis_connected_components(nodes, cis_adj):
    """Return sorted connected components of ``nodes`` under ``cis_adj``."""
    node_set = set(nodes)
    visited = set()
    components = []
    for start in sorted(node_set):
        if start in visited:
            continue
        stack = [start]
        comp = []
        while stack:
            cur = stack.pop()
            if cur in visited:
                continue
            visited.add(cur)
            comp.append(cur)
            for nxt in cis_adj[cur]:
                if nxt in node_set and nxt not in visited:
                    stack.append(nxt)
        components.append(tuple(sorted(comp)))
    return components


def _maximal_trans_free_sets(nodes, trans_adj, max_sets=64):
    """Enumerate maximal subsets of ``nodes`` containing no explicit trans edge."""
    node_set = set(nodes)
    compat = {
        u: (node_set - trans_adj[u] - {u})
        for u in node_set
    }
    cliques: list[frozenset[int]] = []

    def _bron_kerbosch(r: frozenset[int], p: set[int], x: set[int]) -> None:
        if len(cliques) >= max_sets:
            return
        if not p and not x:
            cliques.append(r)
            return
        pivot = max(p | x, key=lambda u: len(p & compat[u]))
        for v in list(p - compat[pivot]):
            _bron_kerbosch(r | {v}, p & compat[v], x & compat[v])
            p.remove(v)
            x.add(v)
            if len(cliques) >= max_sets:
                return

    _bron_kerbosch(frozenset(), set(node_set), set())
    return cliques


def _partition_cis_groups(unique, phase_resolver, transcript):
    """Partition ``unique`` variants into physically valid cis haplotype groups.

    When ``phase_resolver`` exposes ``cis_groups(variants, transcript=...)``
    (for example :class:`VCFPhaseResolver`, which retains per-copy haplotype
    slots in polyploid samples, #851), delegates directly to it.

    Otherwise falls back to pairwise :func:`query_in_cis`: never merges two
    variants with an explicit ``in_cis(...) is False`` (trans) relationship
    (#841), and preserves read-phasing transitivity across connected cis
    components when no trans edges are present.
    """
    groups = query_cis_groups(phase_resolver, unique, transcript=transcript)
    if groups is not None:
        return list(groups)

    n = len(unique)
    cis_adj: list[set[int]] = [set() for _ in range(n)]
    trans_adj: list[set[int]] = [set() for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            ans = query_in_cis(phase_resolver, unique[i], unique[j], transcript)
            if ans is True:
                cis_adj[i].add(j)
                cis_adj[j].add(i)
            elif ans is False:
                trans_adj[i].add(j)
                trans_adj[j].add(i)

    raw_groups: list[tuple[int, ...]] = []
    for comp in _cis_connected_components(range(n), cis_adj):
        if len(comp) < 2:
            continue
        comp_set = set(comp)
        if not any(trans_adj[u] & comp_set for u in comp):
            raw_groups.append(comp)
            continue
        for clique in _maximal_trans_free_sets(comp, trans_adj):
            for cis_sub in _cis_connected_components(clique, cis_adj):
                if len(cis_sub) >= 2:
                    raw_groups.append(cis_sub)

    # Deduplicate and drop any candidate strictly contained in a larger valid group.
    unique_sets = sorted(
        {frozenset(g) for g in raw_groups if len(g) >= 2},
        key=lambda s: (-len(s), sorted(s)),
    )
    maximal: list[frozenset[int]] = []
    for candidate in unique_sets:
        if any(candidate < existing for existing in maximal):
            continue
        maximal.append(candidate)
    maximal.sort(key=lambda s: tuple(sorted(s)))
    return [tuple(unique[i] for i in sorted(s)) for s in maximal]


def build_haplotype_effects(
        variant_collection, effects, phase_resolver, annotator=None,
        germline=None, raise_on_error=True):
    """Ask the selected annotator to predict each known-cis group.

    Return additive joint effects; individual effects stay in the collection.
    The optional ``annotate_haplotype`` hook accepts the group's variants,
    transcript, germline context and phase resolver. A missing hook or
    ``NotImplemented`` produces an explicit :class:`Unresolved` group,
    never a fallback prediction or a silently omitted group.
    """
    if phase_resolver is None or not hasattr(phase_resolver, "in_cis"):
        return []
    from .annotators.registry import resolve_annotator
    from .effects.effect_classes import Failure, MutationEffect, Unresolved

    annotator = resolve_annotator(annotator)
    annotate = getattr(annotator, "annotate_haplotype", None)

    # Group variants by transcript via existing per-variant effects —
    # each effect already knows its transcript, which avoids
    # re-running variant.transcripts for every variant.
    by_transcript: dict[Any, tuple[Any, list[Any]]] = {}
    fusions_by_five_prime: dict[Any, list[Any]] = {}
    for e in effects:
        t = getattr(e, "transcript", None)
        v = getattr(e, "variant", None)
        if t is None or v is None:
            continue
        by_transcript.setdefault(t.id, (t, []))[1].append(v)
        five_t = getattr(e, "five_prime_transcript", None)
        three_t = getattr(e, "three_prime_transcript", None)
        if (
            five_t is not None
            and three_t is not None
            and five_t.id == t.id
            and three_t.id != t.id
        ):
            fusions_by_five_prime.setdefault(t.id, []).append((e, three_t))

    # Propagate cis-linked partner variants (both cis point variants on a 3'
    # fusion partner and chained cis breakends leaving that partner) onto the
    # 5' anchor transcript so multi-gene and phased fusions realize jointly.
    for anchor_tid, fusion_entries in fusions_by_five_prime.items():
        anchor_tx, anchor_variants = by_transcript[anchor_tid]
        visited_tids = {anchor_tid}
        queue = list(fusion_entries)
        while queue:
            fusion_eff, partner_tx = queue.pop(0)
            if partner_tx.id in visited_tids:
                continue
            visited_tids.add(partner_tx.id)
            partner_entry = by_transcript.get(partner_tx.id)
            if partner_entry is None:
                continue
            _, partner_variants = partner_entry
            for pv in partner_variants:
                if pv == fusion_eff.variant:
                    continue
                if query_in_cis(phase_resolver, fusion_eff.variant, pv, None):
                    anchor_variants.append(pv)
            for next_fusion, next_partner in fusions_by_five_prime.get(partner_tx.id, ()):
                if query_in_cis(
                    phase_resolver, fusion_eff.variant, next_fusion.variant, None
                ):
                    queue.append((next_fusion, next_partner))
    # Dedup per transcript (a variant can appear in multiple effect
    # rows if it has multiple outcomes, e.g. SpliceOutcomeSet).
    haplotype_effects = []
    for transcript_id, (transcript, variants) in by_transcript.items():
        unique = []
        seen = set()
        for v in variants:
            key = (v.contig, v.start, v.end, v.ref, v.alt)
            if key not in seen:
                seen.add(key)
                unique.append(v)
        if len(unique) < 2:
            continue
        for members in _partition_cis_groups(unique, phase_resolver, transcript):
            try:
                result = NotImplemented if annotate is None else annotate(
                    members, transcript, germline_ctx=germline,
                    phase_resolver=phase_resolver)
            except (AssertionError, ValueError) as error:
                if raise_on_error:
                    raise
                logger.warning(
                    "Encountered error annotating cis group %s for %s: %s",
                    members, transcript, error)
                result = Failure(members[0], transcript)
            if result is NotImplemented:
                result = Unresolved(
                    members[0], transcript, mechanism="unsupported_haplotype",
                    reason="Annotator %r does not implement this cis group%s" % (
                        getattr(annotator, "name", type(annotator).__name__),
                        " with germline context" if germline else ""))
            if not isinstance(result, MutationEffect):
                raise TypeError(
                    "Annotators must return a MutationEffect or NotImplemented, got %r"
                    % (result,))
            attached: Any = result
            attached.variants = members
            attached.phase_source = getattr(phase_resolver, "phase_source", None)
            attached.annotator = getattr(annotator, "name", None)
            attached.annotator_version = getattr(annotator, "version", None)
            haplotype_effects.append(result)
    return haplotype_effects
