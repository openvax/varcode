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

"""Feature context, splice geometry, SO terms, protein previews, and uncertainty axes."""

from __future__ import annotations

from collections.abc import Mapping
from typing import TYPE_CHECKING, Any

from .models import EvidenceSummary, FeatureContext, ProteinPreview, SequenceSource

if TYPE_CHECKING:
    from ..effects.base import MutationEffect

# Explicit mapping from Unresolved.mechanism to uncertainty axis (#805).
_UNRESOLVED_MECHANISM_AXES: Mapping[str, str] = {
    "hypothesis_limit": "capped",
    "intron_retention": "splicing",
    "cryptic": "splicing",
    "cryptic_donor": "splicing",
    "cryptic_acceptor": "splicing",
    "splice_disruption": "splicing",
    "germline_composition": "phasing",
    "phase_uncertainty": "phasing",
    "structural_haplotype": "structural",
    "nonlocal_structural_variant": "structural",
    "unresolved_structural_transcript": "structural",
}


def safe_short_label(effect: "MutationEffect") -> str:
    """Human-readable effect description using range notation for long deletions."""
    try:
        return effect.format_short_description(deletion_notation="range")
    except Exception:
        return effect.short_description


def genome_label(effect: "MutationEffect") -> str | None:
    """Build a truthful genome/annotation label without hardcoding Ensembl (#804)."""
    genome = getattr(effect.variant, "genome", None) or getattr(
        effect.reference_transcript, "genome", None
    )
    if genome is None:
        return None
    ref_name = getattr(genome, "reference_name", None)
    ann_name = getattr(genome, "annotation_name", None)
    ann_version = getattr(genome, "annotation_version", None)
    release = getattr(genome, "release", None)

    label_source: str | None = None
    label_version: Any = None
    if ann_name:
        ann_str = str(ann_name)
        label_source = "Ensembl" if ann_str.lower() == "ensembl" else ann_str
        label_version = ann_version if ann_version is not None else release
    elif release is not None:
        cls_name = type(genome).__name__.lower()
        label_source = "Ensembl" if "ensembl" in cls_name else "release"
        label_version = release
    elif ann_version is not None:
        label_version = ann_version

    parts: list[str] = []
    if ref_name:
        parts.append(str(ref_name))
    if label_source and label_version is not None:
        parts.append("%s %s" % (label_source, label_version))
    elif label_source:
        parts.append(label_source)
    elif label_version is not None:
        parts.append(str(label_version))
    if parts:
        return " · ".join(parts)
    species = getattr(genome, "species", None)
    if species is not None:
        return str(getattr(species, "latin_name", species))
    return None


def variant_label(effect: "MutationEffect") -> str:
    variant = getattr(effect, "variant", None)
    if variant is None:
        return "unknown-variant"
    if getattr(variant, "is_structural", False):
        return getattr(variant, "short_description", str(variant))
    contig = getattr(variant, "contig", None)
    start = getattr(variant, "start", None)
    ref = getattr(variant, "ref", None)
    alt = getattr(variant, "alt", None)
    if contig is not None and start is not None and ref is not None and alt is not None:
        ref_s = ref if ref else "-"
        alt_s = alt if alt else "-"
        if len(ref_s) > 12:
            ref_s = ref_s[:5] + "..." + ("(%dbp)" % len(ref))
        if len(alt_s) > 12:
            alt_s = alt_s[:5] + "..." + ("(%dbp)" % len(alt))
        return "%s:%s %s>%s" % (contig, start, ref_s, alt_s)
    return getattr(variant, "short_description", str(variant))


def short_variant(variant: Any) -> str:
    contig = getattr(variant, "contig", None)
    start = getattr(variant, "start", None)
    ref = getattr(variant, "ref", None)
    alt = getattr(variant, "alt", None)
    if contig is not None and start is not None and ref is not None and alt is not None:
        return "%s:%s %s>%s" % (contig, start, ref or "-", alt or "-")
    return getattr(variant, "short_description", str(variant))


def exon_ordinal_and_ref(
    transcript: Any,
    exon: Any = None,
    exon_number: int | None = None,
) -> tuple[int | None, Any]:
    exons = tuple(getattr(transcript, "exons", ()) or ())
    if exon is not None:
        exon_id = getattr(exon, "exon_id", None)
        for idx, ex in enumerate(exons, start=1):
            if ex is exon or (exon_id is not None and getattr(ex, "exon_id", None) == exon_id):
                return idx, ex
            if (
                getattr(ex, "start", None) == getattr(exon, "start", None)
                and getattr(ex, "end", None) == getattr(exon, "end", None)
            ):
                return idx, ex
        return exon_number, exon
    if exon_number is not None and 1 <= exon_number <= len(exons):
        return exon_number, exons[exon_number - 1]
    return exon_number, None


def format_exon_interval(exon: Any) -> str | None:
    """Format exon interval preserving the exact ``exon.contig`` spelling (#804)."""
    if exon is None:
        return None
    contig = getattr(exon, "contig", None)
    start = getattr(exon, "start", None)
    end = getattr(exon, "end", None)
    strand = getattr(exon, "strand", None)
    if contig is None or start is None or end is None:
        return None
    strand_s = " (%s)" % strand if strand else ""
    return "%s:%d–%d%s, 1-based inclusive" % (str(contig), int(start), int(end), strand_s)


def detect_splice_geometry(effect: "MutationEffect") -> dict[str, Any]:
    """Identify disrupted splice donor/acceptor and annotated exon geometry if applicable."""
    from ..effects.splice_effects import (
        ExonicSpliceSite,
        IntronicSpliceSite,
        SpliceAcceptor,
        SpliceDonor,
        SpliceSite,
    )

    transcript = effect.reference_transcript
    variant = getattr(effect, "variant", None)
    splice_signal = getattr(effect, "splice_signal", None)
    if splice_signal is None and isinstance(effect, SpliceSite):
        splice_signal = effect

    plan_side: str | None = None
    plan_exon_num: int | None = None
    skipped_exons: list[int] = []
    retained_exons: list[int] = []

    for cand in effect.candidates:
        if splice_signal is None:
            cand_sig = getattr(cand.effect, "splice_signal", None)
            if cand_sig is not None:
                splice_signal = cand_sig
        for outcome in getattr(cand, "outcomes", ()) or ():
            splan = getattr(outcome.hypothesis, "splice_plan", None)
            if splan is None:
                continue
            for site_key, opt in getattr(splan, "choices", ()) or ():
                if plan_side is None:
                    plan_side = getattr(site_key, "side", None)
                    plan_exon_num = getattr(site_key, "exon_number", None)
                if getattr(opt, "mechanism", None) == "exon_skip":
                    for run in getattr(opt, "skipped_runs", ()) or ():
                        ex_num = run[0] if isinstance(run, tuple) and run else getattr(run, "exon_number", None)
                        if isinstance(ex_num, int) and ex_num not in skipped_exons:
                            skipped_exons.append(ex_num)
                elif getattr(opt, "mechanism", None) == "intron_retention":
                    ex_num = getattr(site_key, "exon_number", None)
                    if isinstance(ex_num, int) and ex_num not in retained_exons:
                        retained_exons.append(ex_num)

    nearest_exon = getattr(splice_signal, "nearest_exon", None) or getattr(effect, "nearest_exon", None)
    distance = getattr(splice_signal, "distance_to_exon", None)
    if distance is None:
        distance = getattr(effect, "distance_to_exon", None)

    exon_ordinal, exon_obj = exon_ordinal_and_ref(
        transcript, exon=nearest_exon, exon_number=plan_exon_num
    )

    side = plan_side
    offset_bp: int | None = None
    region: str | None = None
    if exon_obj is not None and variant is not None and not getattr(variant, "is_structural", False):
        strand = "-" if getattr(transcript, "on_backward_strand", False) else "+"
        v_start = int(getattr(variant, "trimmed_base1_start", getattr(variant, "start", 0)))
        v_end = int(getattr(variant, "trimmed_base1_end", getattr(variant, "end", v_start)))
        donor_base = int(exon_obj.end) if strand == "+" else int(exon_obj.start)
        acceptor_base = int(exon_obj.start) if strand == "+" else int(exon_obj.end)
        direction = 1 if strand == "+" else -1

        d_donor = (v_start - donor_base) * direction
        d_acceptor = (v_start - acceptor_base) * direction
        if side is None:
            if isinstance(splice_signal, SpliceDonor):
                side = "donor"
            elif isinstance(splice_signal, SpliceAcceptor):
                side = "acceptor"
            else:
                side = "donor" if abs(d_donor) <= abs(d_acceptor) else "acceptor"

        if side == "donor":
            raw = (v_start - donor_base) * direction
            if raw > 0:
                offset_bp = raw
                region = "canonical_donor" if raw <= 2 else "intronic_splice_region"
            else:
                offset_bp = (v_end - donor_base) * direction - 1
                region = "exonic_splice_region"
        elif side == "acceptor":
            raw = (v_start - acceptor_base) * direction
            if raw < 0:
                offset_bp = raw
                region = "canonical_acceptor" if raw >= -2 else "intronic_splice_region"
            else:
                offset_bp = raw + 1
                region = "exonic_splice_region"

    if region is None and splice_signal is not None:
        if isinstance(splice_signal, SpliceDonor):
            region, side = "canonical_donor", side or "donor"
        elif isinstance(splice_signal, SpliceAcceptor):
            region, side = "canonical_acceptor", side or "acceptor"
        elif isinstance(splice_signal, ExonicSpliceSite):
            region = "exonic_splice_region"
        elif isinstance(splice_signal, IntronicSpliceSite):
            region = "intronic_splice_region"

    if exon_obj is None and side is None and not skipped_exons:
        return {}
    return {
        "side": side,
        "offset_bp": offset_bp,
        "region": region,
        "exon_id": getattr(exon_obj, "exon_id", None) if exon_obj is not None else None,
        "exon_ordinal": exon_ordinal,
        "exon_interval": format_exon_interval(exon_obj),
        "exon_contig": str(getattr(exon_obj, "contig", "")) if exon_obj is not None else None,
        "exon_start": int(exon_obj.start) if exon_obj is not None else None,
        "exon_end": int(exon_obj.end) if exon_obj is not None else None,
        "exon_strand": getattr(exon_obj, "strand", None) if exon_obj is not None else None,
        "coordinate_system": "1-based inclusive",
        "skipped_exons": tuple(skipped_exons),
        "retained_exons": tuple(retained_exons),
        "distance_to_exon": distance,
    }


def infer_uncertainty_axes(effect: "MutationEffect") -> tuple[str, ...]:
    """Compute sorted uncertainty axes for any :class:`~varcode.MutationEffect`."""
    from ..effects.base import Unresolved
    from ..effects.splice_effects import SpliceSite

    axes: set[str] = set()
    candidates = effect.candidates
    for cand in candidates:
        for ax in getattr(cand, "uncertainty", ()) or ():
            axes.add(str(ax))

    if len(candidates) > 1:
        mechs = {tuple(getattr(c, "mechanisms", ()) or ()) for c in candidates}
        phases = {
            tuple((str(v), s) for v, s in (getattr(c, "phase", ()) or ()))
            for c in candidates
        }
        if any(m != "normal" for mtuple in mechs for m in mtuple) or len(mechs) > 1:
            axes.add("splicing")
        if len(phases) > 1:
            axes.add("phasing")
        if getattr(effect.variant, "is_structural", False):
            axes.add("structural")
        if getattr(effect, "disrupted_signal_class", None) is not None:
            axes.add("splicing")
    elif isinstance(effect, SpliceSite):
        axes.add("splicing")

    if isinstance(effect, Unresolved):
        mech = getattr(effect, "mechanism", "") or ""
        mapped = _UNRESOLVED_MECHANISM_AXES.get(mech)
        if mapped is not None:
            axes.add(mapped)
        elif getattr(effect.variant, "is_structural", False):
            axes.add("structural")
        if mech == "hypothesis_limit":
            phase: Any = (getattr(effect, "details", None) or {}).get("phase")
            if phase is not None and bool(getattr(phase, "unphased", None)):
                axes.add("phasing")

    if getattr(effect, "open_phase_blocks", None):
        axes.add("phasing")

    return tuple(sorted(axes))


def _unavailable_reason(effect: "MutationEffect", mechanisms: tuple[str, ...]) -> str | None:
    from ..effects.base import (
        Failure, FivePrimeUTR, GermlineAlleleOverlap, IncompleteTranscript,
        Intergenic, Intragenic, Intronic, NoncodingTranscript, ThreePrimeUTR, Unresolved,
    )
    from ..effects.coding_effects import StartLoss

    if effect.mutant_protein_sequence is not None:
        return None
    if isinstance(effect, Unresolved):
        mech = getattr(effect, "mechanism", "") or ""
        reason = getattr(effect, "reason", None)
        if mech == "intron_retention" or "intron_retention" in mechanisms:
            return "needs intron sequence"
        if mech in ("cryptic", "cryptic_donor", "cryptic_acceptor") or "cryptic" in mechanisms:
            return "needs genomic sequence"
        if mech == "hypothesis_limit":
            return "hypothesis limit reached"
        if reason:
            short = str(reason).strip()
            return short if len(short) <= 48 else short[:45] + "..."
        return mech.replace("_", " ") or "unresolved"
    if isinstance(effect, StartLoss):
        return "start codon lost"
    if isinstance(effect, NoncodingTranscript):
        return "noncoding transcript"
    if isinstance(effect, IncompleteTranscript):
        return "incomplete transcript annotation"
    if type(effect) in (Intergenic, Intragenic):
        return "outside coding transcript"
    if isinstance(effect, (FivePrimeUTR, ThreePrimeUTR)):
        return "untranslated region"
    if isinstance(effect, Intronic):
        return "intronic (no protein change)"
    if isinstance(effect, GermlineAlleleOverlap):
        return "already present in germline"
    if isinstance(effect, Failure):
        return "annotation error"
    if getattr(effect.variant, "is_structural", False):
        return "needs alt assembly or RNA"
    if "intron_retention" in mechanisms:
        return "needs intron sequence"
    if "cryptic" in mechanisms:
        return "needs genomic sequence"
    return "protein sequence unavailable"


def _compute_junction_flank(
    ref_prot: str | None,
    mut_prot: str | None,
    effect: "MutationEffect",
    flank: int = 5,
) -> str | None:
    if not mut_prot or not ref_prot or mut_prot == ref_prot:
        return None
    start = getattr(effect, "aa_mutation_start_offset", None)
    if start is None:
        limit = min(len(ref_prot), len(mut_prot))
        start = 0
        while start < limit and ref_prot[start] == mut_prot[start]:
            start += 1
    if start < 0 or start > len(mut_prot):
        return None
    left = mut_prot[max(0, start - flank) : start]
    end = getattr(effect, "aa_mutation_end_offset", None)
    aa_ref = getattr(effect, "aa_ref", None) or ""
    aa_alt = getattr(effect, "aa_alt", None) or ""

    if len(aa_ref) == 1 and len(aa_alt) == 1:
        right = mut_prot[start + 1 : start + 1 + flank]
        return "...%s[%s→%s]%s..." % (left, aa_ref, aa_alt, right)
    if aa_ref and not aa_alt:
        right = mut_prot[start : start + flank]
        return "...%s|%s..." % (left, right)
    if aa_alt and not aa_ref:
        shown = aa_alt if len(aa_alt) <= 6 else aa_alt[:4] + "…"
        right_idx = start + len(aa_alt)
        right = mut_prot[right_idx : right_idx + flank]
        return "...%s[+%s]%s..." % (left, shown, right)
    if end is not None and end > start:
        right = mut_prot[start : min(len(mut_prot), start + flank + 2)]
        return "...%s|%s..." % (left, right)
    right = mut_prot[start : start + flank]
    return "...%s|%s..." % (left, right)


def build_protein_preview(
    effect: "MutationEffect",
    mechanisms: tuple[str, ...],
    evidence: EvidenceSummary,
) -> ProteinPreview:
    mut_seq = effect.mutant_protein_sequence
    ref_seq = effect.original_protein_sequence
    ref_len = len(ref_seq) if ref_seq is not None else None
    mut_len = len(mut_seq) if mut_seq is not None else None
    delta = (mut_len - ref_len) if (mut_len is not None and ref_len is not None) else None
    if mut_seq is None:
        seq_src: SequenceSource = "unavailable"
    elif evidence.tier in ("rna_junction_unphased", "rna_allele_linked"):
        seq_src = "rna_translated"
    else:
        seq_src = "dna_predicted"
    return ProteinPreview(
        length=mut_len,
        reference_length=ref_len,
        length_delta=delta,
        range_notation=safe_short_label(effect),
        junction_flank=_compute_junction_flank(ref_seq, mut_seq, effect),
        unavailable_reason=_unavailable_reason(effect, mechanisms),
        sequence_source=seq_src,
    )


def mechanism_label(
    cand: Any,
    splice_geom: Mapping[str, Any],
    transcript: Any,
) -> str:
    from ..effects.splice_effects import (
        CrypticAcceptor,
        CrypticDonor,
        ExonSkipping,
        IntronRetention,
        NormalSplicing,
    )

    effect = cand.effect
    mechs = tuple(getattr(cand, "mechanisms", ()) or ())
    phase = tuple(getattr(cand, "phase", ()) or ())
    parts: list[str] = []

    if isinstance(effect, ExonSkipping) or "exon_skip" in mechs:
        skipped_nums: list[int] = []
        for outcome in getattr(cand, "outcomes", ()) or ():
            splan = getattr(outcome.hypothesis, "splice_plan", None)
            if splan is None:
                continue
            for _, opt in getattr(splan, "choices", ()) or ():
                if getattr(opt, "mechanism", None) == "exon_skip":
                    for run in getattr(opt, "skipped_runs", ()) or ():
                        ex_num = run[0] if isinstance(run, tuple) and run else None
                        if isinstance(ex_num, int) and ex_num not in skipped_nums:
                            skipped_nums.append(ex_num)
        if not skipped_nums and isinstance(effect, ExonSkipping):
            ord_num, _ = exon_ordinal_and_ref(
                transcript, exon=getattr(effect, "affected_exon", None)
            )
            if ord_num is not None:
                skipped_nums.append(ord_num)
        if not skipped_nums and splice_geom.get("exon_ordinal") is not None:
            skipped_nums.append(int(splice_geom["exon_ordinal"]))

        if len(skipped_nums) == 1:
            num = skipped_nums[0]
            _, ex_obj = exon_ordinal_and_ref(transcript, exon_number=num)
            ex_id = getattr(ex_obj, "exon_id", None)
            parts.append("skip exon %d (%s)" % (num, ex_id) if ex_id else "skip exon %d" % num)
        elif len(skipped_nums) > 1:
            parts.append("skip exons %s" % ",".join(str(n) for n in skipped_nums))
        else:
            parts.append("exon skip")
    elif isinstance(effect, IntronRetention) or "intron_retention" in mechs:
        ex_ord = splice_geom.get("exon_ordinal")
        parts.append("intron %d retention" % ex_ord if ex_ord is not None else "intron retention")
    elif isinstance(effect, CrypticDonor) or (
        "cryptic" in mechs and splice_geom.get("side") == "donor"
    ):
        parts.append("cryptic donor")
    elif isinstance(effect, CrypticAcceptor) or (
        "cryptic" in mechs and splice_geom.get("side") == "acceptor"
    ):
        parts.append("cryptic acceptor")
    elif "cryptic" in mechs:
        parts.append("cryptic splice site")
    elif isinstance(effect, NormalSplicing) or (mechs == ("normal",) and splice_geom):
        parts.append("preserved splicing")

    if phase:
        cis = [v for v, st in phase if st == "cis"]
        trans = [v for v, st in phase if st == "trans"]
        if cis and not trans:
            labels = ", ".join(short_variant(v) for v in cis[:2])
            if len(cis) > 2:
                labels += " +%d" % (len(cis) - 2)
            parts.append("cis w/ %s" % labels)
        elif trans and not cis:
            labels = ", ".join(short_variant(v) for v in trans[:2])
            if len(trans) > 2:
                labels += " +%d" % (len(trans) - 2)
            parts.append("trans w/ %s" % labels)
        elif cis and trans:
            parts.append("cis(%d) / trans(%d)" % (len(cis), len(trans)))

    return "; ".join(parts) if parts else "canonical"


def _effect_class_so_term(anchor: "MutationEffect", region: str | None) -> str | None:
    from ..effects.base import (
        FivePrimeUTR, IncompleteTranscript, Intergenic, Intragenic,
        Intronic, NoncodingTranscript, ThreePrimeUTR,
    )
    from ..effects.coding_effects import (
        ComplexSubstitution, Deletion, FrameShift, FrameShiftTruncation,
        Insertion, PrematureStop, Silent, StartLoss, StopLoss, Substitution,
    )

    class_terms: tuple[tuple[type[Any], str], ...] = (
        (Silent, "synonymous_variant"),
        (Substitution, "missense_variant"),
        (PrematureStop, "stop_gained"),
        (StopLoss, "stop_lost"),
        (StartLoss, "start_lost"),
        (FrameShiftTruncation, "frameshift_variant"),
        (FrameShift, "frameshift_variant"),
        (Deletion, "inframe_deletion"),
        (Insertion, "inframe_insertion"),
        (ComplexSubstitution, "protein_altering_variant"),
        (FivePrimeUTR, "5_prime_UTR_variant"),
        (ThreePrimeUTR, "3_prime_UTR_variant"),
        (NoncodingTranscript, "non_coding_transcript_variant"),
        (IncompleteTranscript, "incomplete_terminal_codon_variant"),
        (Intergenic, "intergenic_variant"),
    )
    for cls, term in class_terms:
        if isinstance(anchor, cls):
            return term
    if isinstance(anchor, Intronic):
        return None if region in ("canonical_donor", "canonical_acceptor") else "intron_variant"
    if type(anchor) is Intragenic:
        return "transcript_ablation" if getattr(anchor.variant, "is_structural", False) else "intragenic_variant"
    return None


def _so_terms_for_effect(
    effect: "MutationEffect",
    uncertainty_axes: tuple[str, ...],
    splice_geom: Mapping[str, Any],
) -> tuple[str, ...]:
    terms: list[str] = []

    def _add(term: str | None) -> None:
        if term and term not in terms:
            terms.append(term)

    region = splice_geom.get("region")
    side = splice_geom.get("side")

    anchor = effect
    if "splicing" in uncertainty_axes:
        for cand in effect.candidates:
            if tuple(getattr(cand, "mechanisms", ()) or ()) == ("normal",):
                anchor = cand.effect
                break

    _add(_effect_class_so_term(anchor, region))

    if region == "canonical_donor":
        _add("splice_donor_variant")
    elif region == "canonical_acceptor":
        _add("splice_acceptor_variant")
    elif region in ("intronic_splice_region", "exonic_splice_region"):
        _add("splice_region_variant")
    elif "splicing" in uncertainty_axes:
        if side == "donor":
            _add("splice_donor_region_variant")
        elif side == "acceptor":
            _add("splice_acceptor_region_variant")
        else:
            _add("splice_region_variant")

    if "structural" in uncertainty_axes and not terms:
        _add("structural_variant")

    return tuple(terms)


def build_feature_context(
    effect: "MutationEffect",
    uncertainty_axes: tuple[str, ...],
    splice_geom: Mapping[str, Any],
) -> FeatureContext:
    from ..effects.base import Intergenic, Intragenic, NoncodingTranscript, Unresolved

    so_terms = _so_terms_for_effect(effect, uncertainty_axes, splice_geom)

    if "splicing" in uncertainty_axes and splice_geom:
        side = splice_geom.get("side") or "splice"
        offset = splice_geom.get("offset_bp")
        ex_ord = splice_geom.get("exon_ordinal")
        ex_id = splice_geom.get("exon_id")
        interval = splice_geom.get("exon_interval")
        region = splice_geom.get("region")

        offset_str = ("+%d" % offset if offset > 0 else str(offset)) if offset is not None else ""
        if region == "exonic_splice_region":
            prefix = "Exonic %s %s" % (side, offset_str) if offset_str else "Exonic %s region" % side
            short_prefix = "exonic %s%s" % (side, offset_str)
        elif region in ("canonical_donor", "canonical_acceptor"):
            prefix = "%s %s" % (side.capitalize(), offset_str) if offset_str else "Canonical %s" % side
            short_prefix = "%s%s" % (side, offset_str)
        else:
            prefix = "Intronic %s %s" % (side, offset_str) if offset_str else "Intronic %s region" % side
            short_prefix = "%s%s" % (side, offset_str)

        exon_parts = [p for p in (
            str(ex_id) if ex_id else None,
            ("exon %d" % ex_ord) if ex_ord is not None else None,
            str(interval) if interval else None,
        ) if p]
        exon_desc = " · ".join(exon_parts)
        prep = "of" if region == "exonic_splice_region" else ("after" if side == "donor" else "before")
        label = "%s %s %s" % (prefix, prep, exon_desc) if exon_desc else prefix
        short_label = "%s (ex%d)" % (short_prefix, ex_ord) if ex_ord is not None else short_prefix
        return FeatureContext(
            kind="splice_site", label=label, short_label=short_label,
            so_terms=so_terms, details=dict(splice_geom),
        )

    if "phasing" in uncertainty_axes:
        partners: list[str] = []
        for cand in effect.candidates:
            for pv, _ in getattr(cand, "phase", ()) or ():
                lbl = short_variant(pv)
                if lbl not in partners:
                    partners.append(lbl)
        open_blocks = getattr(effect, "open_phase_blocks", None)
        n_open = len(open_blocks) if open_blocks else 0
        if isinstance(effect, Unresolved) and getattr(effect, "mechanism", None) == "hypothesis_limit":
            phase_part: Any = (getattr(effect, "details", None) or {}).get("phase")
            n_unphased = len(getattr(phase_part, "unphased", ())) if phase_part is not None else 0
            return FeatureContext(
                kind="phase_overlap",
                label="Unresolved phase (%d unphased germline variants; cap reached)" % n_unphased,
                short_label="phase? (capped)",
                so_terms=so_terms,
                details={"n_unphased": n_unphased, "capped": True},
            )
        partner_txt = ", ".join(partners[:3])
        if len(partners) > 3:
            partner_txt += " +%d more" % (len(partners) - 3)
        label = "Unphased with %d germline partner%s (%s)" % (
            len(partners), "" if len(partners) == 1 else "s", partner_txt,
        )
        if n_open:
            label += "; %d distant open block%s" % (n_open, "" if n_open == 1 else "s")
        return FeatureContext(
            kind="phase_overlap", label=label, short_label="phase?", so_terms=so_terms,
            details={"phase_partners": tuple(partners), "open_phase_blocks": n_open},
        )

    if "structural" in uncertainty_axes or getattr(effect.variant, "is_structural", False):
        sv_type = getattr(effect.variant, "sv_type", None) or "SV"
        return FeatureContext(
            kind="structural", label="Structural variant (%s)" % sv_type,
            short_label="SV-%s" % sv_type, so_terms=so_terms, details={"sv_type": sv_type},
        )

    if isinstance(effect, Unresolved):
        mech = getattr(effect, "mechanism", "unresolved")
        reason = getattr(effect, "reason", None)
        return FeatureContext(
            kind="unresolved",
            label="Unresolved (%s)" % (reason or mech.replace("_", " ")),
            short_label="unresolved",
            so_terms=so_terms,
            details={"mechanism": mech, "reason": reason},
        )

    if type(effect) in (Intergenic, Intragenic) or isinstance(effect, NoncodingTranscript):
        return FeatureContext(
            kind="noncoding", label=effect.short_description,
            short_label=effect.short_description, so_terms=so_terms,
        )

    transcript = effect.reference_transcript
    variant = getattr(effect, "variant", None)
    coding_ex_ord: int | None = None
    if transcript is not None and variant is not None and not getattr(variant, "is_structural", False):
        v_start = getattr(variant, "trimmed_base1_start", getattr(variant, "start", None))
        if v_start is not None:
            for idx, ex in enumerate(getattr(transcript, "exons", ()) or (), start=1):
                if ex.start <= v_start <= ex.end:
                    coding_ex_ord = idx
                    break
    if coding_ex_ord is not None:
        return FeatureContext(
            kind="coding", label="Exon %d" % coding_ex_ord, short_label="ex%d" % coding_ex_ord,
            so_terms=so_terms, details={"exon_ordinal": coding_ex_ord},
        )
    return FeatureContext(
        kind="coding", label=type(effect).__name__,
        short_label=type(effect).__name__.lower(), so_terms=so_terms,
    )


__all__ = [
    "build_feature_context",
    "build_protein_preview",
    "detect_splice_geometry",
    "exon_ordinal_and_ref",
    "format_exon_interval",
    "genome_label",
    "infer_uncertainty_axes",
    "mechanism_label",
    "safe_short_label",
    "short_variant",
    "variant_label",
]
