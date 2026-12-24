"""Picard interval lists in one-based, closed reference coordinates."""

from bisect import bisect_right
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

from .contigs import ContigResolver
from .pinned_references import is_pinned_assembly, pinned_contig_lengths, pinned_contig_name
from .reference import infer_genome_for_reference_name
from .structural_variant import StructuralVariant
from .variant import Variant


@dataclass(frozen=True, slots=True)
class CaptureIntervals:
    """Disjoint covered runs and the original SAM reference dictionary."""

    reference_name: str
    resolver: ContigResolver
    lengths: dict[str, int]
    runs: dict[str, tuple[tuple[int, int], ...]]

    @classmethod
    def from_interval_list(cls, path: str | Path, reference_name: str) -> "CaptureIntervals":
        """Read a tab-delimited Picard interval list against the specified assembly.

        Parameters
        ----------
        path : path-like
            SAM header with @SQ records, followed by five-column intervals.
        reference_name : str
            Variant assembly. An explicit AS must agree. With no AS the
            supplied assembly is assumed. Coordinates are never lifted.

        Returns
        -------
        CaptureIntervals
            Union of covered bases, ignoring target name and strand.

        Raises
        ------
        ValueError
            Invalid dictionary, incompatible reference or invalid interval.
        """
        pinned = pinned_contig_lengths(reference_name) if is_pinned_assembly(reference_name) else {}
        lengths: dict[str, int] = {}
        intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
        with Path(path).open() as stream:
            for number, line in enumerate(stream, 1):
                fields = line.rstrip("\n").split("\t")
                where = f"{path}:{number}"
                if fields[0].startswith("@"):
                    if intervals or fields[0] not in ("@HD", "@SQ", "@RG", "@PG", "@CO"):
                        raise ValueError(f"{where}: invalid or misplaced SAM header")
                    if fields[0] != "@SQ":
                        continue
                    tags = {}
                    for field in fields[1:]:
                        key, sep, value = field.partition(":")
                        if len(key) != 2 or not sep or not value or key in tags:
                            raise ValueError(f"{where}: invalid @SQ field {field!r}")
                        tags[key] = value
                    name = tags.get("SN", "")
                    size = tags.get("LN", "")
                    if (not name or name in lengths or not size.isdecimal()
                            or not 1 <= int(size) <= 2**31 - 1):
                        raise ValueError(f"{where}: invalid or duplicate @SQ sequence")
                    assembly = tags.get("AS", reference_name)
                    if (assembly != reference_name and
                            infer_genome_for_reference_name(assembly)[0].reference_name != reference_name):
                        raise ValueError(f"{where}: assembly {assembly} disagrees with {reference_name}")
                    if pinned:
                        expected = pinned.get(pinned_contig_name(name, reference_name))
                        if expected is not None and int(size) != expected:
                            raise ValueError(f"{where}: @SQ length for {name} disagrees with {reference_name}")
                    lengths[name] = int(size)
                    continue
                if len(fields) != 5 or fields[3] not in ("+", "-") or not fields[4]:
                    raise ValueError(f"{where}: expected contig, start, end, strand and name")
                chrom, start, end = fields[:3]
                if (chrom not in lengths or not start.isdecimal() or not end.isdecimal()
                        or not 1 <= int(start) <= int(end) <= lengths[chrom]):
                    raise ValueError(f"{where}: interval outside the @SQ dictionary")
                intervals[chrom].append((int(start), int(end)))
        if not lengths:
            raise ValueError(f"{path}: missing @SQ sequence dictionary")
        resolver = ContigResolver(lengths, reference_name=reference_name, contig_lengths=lengths)
        runs = {}
        for chrom, spans in intervals.items():
            merged: list[tuple[int, int]] = []
            for lo, hi in sorted(spans):
                if merged and lo <= merged[-1][1] + 1:
                    merged[-1] = merged[-1][0], max(hi, merged[-1][1])
                else:
                    merged.append((lo, hi))
            runs[chrom] = tuple(merged)
        return cls(reference_name, resolver, lengths, runs)

    def validate_fasta(self, fasta) -> None:
        """Check dictionary lengths where an indexed FASTA supplies the same contig."""
        if not callable(getattr(fasta, "keys", None)):
            return
        resolver = ContigResolver(fasta.keys(), reference_name=self.reference_name)
        for name, size in self.lengths.items():
            match = resolver.resolve(name)
            if match.resolved_name is not None and len(fasta[match.resolved_name]) != size:
                raise ValueError(f"@SQ length for {name} disagrees with the reference FASTA")

    def matches(self, variant: Variant, mode: Literal["overlap", "contained"] = "overlap") -> bool:
        """Test affected bases, both insertion flanks or both known breakend anchors.

        Parameters
        ----------
        variant : Variant
            Variant on the same assembly as the dictionary.
        mode : {"overlap", "contained"}
            Require any or all affected bases. An open breakend cannot
            establish full containment.

        Returns
        -------
        bool
            Whether the variant satisfies the requested coverage.

        Raises
        ------
        ValueError
            Unknown mode, incompatible assembly or out-of-dictionary locus.
        """
        if mode not in ("overlap", "contained") or variant.reference_name != self.reference_name:
            raise ValueError("Invalid capture mode or mismatched reference")
        contig, start = variant.contig, variant.start
        if isinstance(variant, StructuralVariant):
            if variant.sv_type == "BND":
                hits = [self.covers(contig, start, start, mode)]
                if variant.mate_contig is not None and variant.mate_start is not None:
                    hits.append(self.covers(variant.mate_contig, variant.mate_start, variant.mate_start, mode))
                return any(hits) if mode == "overlap" else len(hits) == 2 and all(hits)
            if variant.sv_type != "INS":
                return self.covers(contig, variant.affected_start, variant.affected_end, mode)
        elif variant.ref:
            return self.covers(contig, start, variant.end, mode)
        return self.covers(contig, start, start + 1, mode, insertion=True)

    def covers(self, contig: str, start: int, end: int, mode: Literal["overlap", "contained"], *,
               insertion: bool = False) -> bool:
        """Query one closed span in logarithmic time."""
        name = self.resolver.resolve(contig).resolved_name
        if name is None:
            raise ValueError(f"Unresolved contig {contig} in @SQ dictionary")
        size = self.lengths[name]
        if insertion and 0 <= start <= size and (start == 0 or start == size):
            if mode == "contained":
                return False
            start, end = max(1, start), min(size, end)
        if not 1 <= start <= end <= size:
            raise ValueError(f"Variant outside @SQ bounds for {name}")
        spans = self.runs.get(name, ())
        i = bisect_right(spans, (end, size)) - 1
        if i < 0:
            return False
        a, b = spans[i]
        return b >= start if mode == "overlap" else a <= start and b >= end
