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

"""VCF file and URL loader returning `VariantCollection`."""

import os
from pathlib import Path
from operator import index
import tempfile
import urllib.parse
import logging
from collections import OrderedDict
from typing import Iterable, Literal
from warnings import warn

import pandas

from .contigs import (
    RCRS_LENGTH, annotation_contig_name, is_grch37, is_hg19_mitochondrion)
from .defaults import DEFAULT_GERMLINE_WINDOW_BP, DEFAULT_ONLY_PASSING
from .genotype import Genotype
from .pinned_references import (
    find_pinned_name, is_pinned_assembly, names_rcrs, pinned_assembly, pinned_contig_lengths,
    pinned_contig_name)
from .reference import split_release, assembly_in_file_name, infer_genome
from .variant import Variant, variant_ascending_position_sort_key
from .variant_collection import (
    RecordMetadataDict,
    SpanningDeletionRecord,
    VariantCollection,
)
from .vcf_parsing import VCFHeader, iter_vcf_records, iter_windowed_records, split_struct_fields


logger = logging.getLogger(__name__)


def _is_symbolic_allele(alt):
    """Return True if `alt` is a VCF symbolic allele or breakend notation
    that varcode cannot currently represent as a simple ref/alt Variant.

    Examples of alleles that return True:
        <DEL>, <DUP>, <INS>, <INV>, <CN0>, <INS:ME:ALU>  (symbolic)
        G]17:198982], ]17:198982]G, [13:123456[T, T[13:123456[  (breakends)
        .A, A., .ACGT, ACGT.  (single breakends)
        *  (spanning deletion placeholder)
    """
    if not alt:
        return False
    if alt.startswith("<"):
        return True
    if "[" in alt or "]" in alt:
        return True
    if len(alt) > 1 and (alt[0] == "." or alt[-1] == "."):
        return True
    if alt == "*":
        return True
    return False


def declares_rcrs_chrm(header):
    """Return whether ``header`` declares ``chrM`` / ``M`` with the 16,569-bp rCRS length.

    Parameters
    ----------
    header : VCFHeader
        Parsed VCF header metadata.

    Returns
    -------
    bool
        True when ``##contig`` lines assign ``chrM`` (or ``M``) solely length
        16,569, as GENCODE's GRCh37 does; hg19's chrM is 16,571 bp (#710).
    """
    lengths = set()
    for line in header.metadata.get("contig", ()):
        line = line.strip()
        if line.startswith("<") and line.endswith(">"):
            fields = split_struct_fields(line[1:-1])
            if fields.get("ID", "").upper() in ("CHRM", "M"):
                lengths.add(fields.get("length", "").strip())
    return lengths == {str(RCRS_LENGTH)}


def _names_rcrs_file(genome, reference):
    """Whether the VCF's reference is a file whose chrM is the rCRS: the
    ``genome=`` name if it is a pinned file's, else the header's reference.

    Only ORFdata's names matter here, so this doesn't run inference, which
    would warn about other assemblies' names. The file name decides before
    its directories, as in inference.
    """
    for name in (genome, reference):
        if isinstance(name, str):
            try:
                name = split_release(name)[0]
            except ValueError:
                continue
            found = find_pinned_name(os.path.basename(name)) or find_pinned_name(name)
            if found is not None:
                return names_rcrs(found)
    return False


def _compare_contig_lengths(header, assembly, chrm_is_rcrs):
    """How many of the header's ``##contig`` lengths match the pinned
    ``assembly``'s, and a description of each that doesn't.

    Contigs the pinned table doesn't name, such as decoys, aren't compared.
    """
    lengths = pinned_contig_lengths(assembly, chrm_is_rcrs)
    matches, mismatches = 0, []
    for line in header.metadata.get("contig", ()):
        line = line.strip()
        if not (line.startswith("<") and line.endswith(">")):
            continue
        fields = split_struct_fields(line[1:-1])
        name = pinned_contig_name(fields.get("ID", ""), assembly, chrm_is_rcrs)
        length = fields.get("length", "").strip()
        if name not in lengths or not length.isdigit():
            continue
        if int(length) == lengths[name]:
            matches += 1
        else:
            mismatches.append("%s is %s bp here but %s bp in %s" % (
                fields["ID"], format(int(length), ","), format(lengths[name], ","), assembly))
    return matches, mismatches


def _check_pinned_contig_lengths(path, header, assembly, chrm_is_rcrs):
    """Raise when ``##contig`` lengths say the VCF isn't on ``assembly``.

    A GRCh38 VCF read as T2T-CHM13v2.0 would put GRCh38 positions on T2T
    transcripts; chr1 is 248,956,422 bp in GRCh38 and 248,387,328 in T2T.
    """
    _, mismatches = _compare_contig_lengths(header, assembly, chrm_is_rcrs)
    if mismatches:
        raise ValueError(
            "%s is not on %s: its ##contig lengths disagree (%s). Annotating it would put another "
            "assembly's positions on %s transcripts; pass the genome its reference matches."
            % (path, assembly, "; ".join(mismatches[:3]) + ("; ..." if len(mismatches) > 3 else ""),
               assembly))


def _check_header_reference(path, header, key, reference, assembly, chrm_is_rcrs):
    """Raise when the header's reference and ``genome=`` put the VCF on two
    assemblies, one of them a genome ORFdata pins, such as T2T-CHM13v2.0.

    A GRCh38 VCF passed with ``genome=`` a T2T genome, or a T2T VCF with
    GRCh38, would annotate one assembly's positions on the other's
    transcripts, and varcode doesn't convert them (#243). Only the file name
    counts, and only when it names one assembly (#669).

    ``##contig`` lengths outweigh it. bcftools +liftover writes the target's
    ``##contig`` lines but keeps the source's ``##reference``, so a VCF whose
    lengths are the pinned genome's is on it, and one whose lengths aren't
    isn't, whatever its ``##reference`` says.
    """
    if not isinstance(reference, str):
        return
    named = assembly_in_file_name(reference)
    assembly = pinned_assembly(assembly) or assembly
    if named is None or named == assembly:
        return
    pinned = next((name for name in (assembly, named) if is_pinned_assembly(name)), None)
    if pinned is None:
        return
    matches, mismatches = _compare_contig_lengths(header, pinned, chrm_is_rcrs)
    on_pinned = matches > 0 and not mismatches
    if (pinned == assembly and on_pinned) or (pinned == named and mismatches):
        return
    raise ValueError(
        "%s: its ##%s, %r, names %s, but genome= is %s. One assembly's positions aren't the "
        "other's, and varcode doesn't convert them. Pass the genome the VCF was called on; if "
        "the header is wrong, correct its ##%s line, or pass reference_vcf_key=None to load_vcf."
        % (path, key, reference, named, assembly, key))


def _remote_vcf_filename(parsed_path: urllib.parse.ParseResult) -> str:
    """Derive a local temp basename preserving VCF and compression suffixes."""
    basename = os.path.basename(parsed_path.path.rstrip("/"))
    if not basename or basename in (".", ".."):
        return "remote.vcf"
    return basename


def _load_remote_vcf(url: str, parsed_path: urllib.parse.ParseResult, **load_kwargs) -> VariantCollection:
    """Download a remote VCF URL to a temporary file and delegate to `load_vcf()`."""
    # Honor stack-wide offline mode (OPENVAX_OFFLINE / DATACACHE_OFFLINE) before
    # touching disk or network, and delegate the download to datacache.fetch_file()
    # so retries, streaming, and raw gzip byte preservation match the rest of OpenVax (#849).
    import datacache

    datacache.require_online(url)
    with tempfile.TemporaryDirectory(prefix="varcode-remote-vcf-") as tmpdir:
        destination = os.path.join(tmpdir, _remote_vcf_filename(parsed_path))
        filename = datacache.fetch_file(
            url,
            destination=destination,
            force=True,
            raw=True,
            http_representation="encoded",
        )
        return load_vcf(filename, **load_kwargs)


def _resolve_vcf_genome_and_header(
        path: str,
        header: VCFHeader,
        genome,
        reference_vcf_key: str | None,
        convert_ucsc_contig_names: bool | None,
        genome_fasta):
    """Resolve and validate genome, UCSC contig flag, and rCRS flag from a VCF header."""
    genome_given = genome is not None
    if genome is None:
        if reference_vcf_key is None or reference_vcf_key not in header.metadata:
            raise ValueError("Unable to infer reference genome for %s" % (path,))
        genome = header.get_metadata(reference_vcf_key)
        if genome is None:
            raise ValueError("Unable to infer reference genome for %s" % (path,))

    # Preserve the complete UCSC selector, including any explicit release,
    # so variants retain both their reference identity and contig convention.
    original_genome = genome
    genome, genome_was_ucsc = infer_genome(genome)
    assembly = getattr(genome, "assembly", genome.reference_name)
    chrm_is_rcrs = is_grch37(assembly) and declares_rcrs_chrm(header)
    if chrm_is_rcrs:
        logger.info("%s declares chrM at the rCRS length; naming it MT", path)
    try:
        reference = header.get_metadata(reference_vcf_key) if reference_vcf_key is not None else None
    except ValueError:  # several values, none of them the reference
        reference = None
    if is_pinned_assembly(assembly):
        # Only the file's name says which mitochondrion a T2T chrM is.
        chrm_is_rcrs = _names_rcrs_file(original_genome, reference)
        _check_pinned_contig_lengths(path, header, assembly, chrm_is_rcrs)
    if genome_given:
        _check_header_reference(path, header, reference_vcf_key, reference, assembly, chrm_is_rcrs)
    if genome_was_ucsc:
        genome = original_genome

    if convert_ucsc_contig_names is None:
        convert_ucsc_contig_names = genome_was_ucsc

    if genome_fasta is not None:
        # Wrap the resolved genome in varcode.Genome so the FASTA is part of
        # the genome object rather than a side-channel attachment.
        from .genome import Genome as VarcodeGenome
        genome = VarcodeGenome(genome, fasta=genome_fasta)

    return genome, convert_ucsc_contig_names, chrm_is_rcrs


def variant_windows(variants: Iterable[Variant], reference_name: str, window_bp: int):
    """Merge padded 1-based inclusive spans, including breakend mate loci."""
    from .germline import GenomeBuildMismatchError

    if isinstance(window_bp, bool) or not isinstance(window_bp, int) or window_bp < 0:
        raise ValueError("window_bp must be a nonnegative integer")
    windows: dict[str, list[tuple[int, int]]] = {}
    for v in variants:
        if v.reference_name != reference_name:
            raise GenomeBuildMismatchError(v.reference_name, reference_name)
        loci = [(v.contig, v.start, v.end)]
        mate_contig = getattr(v, "mate_contig", None)
        mate_start = getattr(v, "mate_start", None)
        if mate_contig and mate_start:
            loci.append((mate_contig, mate_start, mate_start))
        for bp_contig, bp_pos in getattr(v, "breakpoints", ()):
            loci.append((bp_contig, bp_pos, bp_pos))
        for contig, start, end in loci:
            name = annotation_contig_name(contig, reference_name, True, v.chrm_is_rcrs)
            windows.setdefault(name, []).append((max(1, start - window_bp), end + window_bp))
    for name, spans in windows.items():
        merged: list[tuple[int, int]] = []
        for start, end in sorted(spans):
            if merged and start <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
            else:
                merged.append((start, end))
        windows[name] = merged
    return windows


def vcf_frames(records, header, chunk_size, path, include_info):
    """Validate sample width before projection for both full and regional loads."""
    columns = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
    expected = 9 + len(header.samples) if header.samples else 8
    if include_info and header.samples:
        columns.extend(["FORMAT", *header.samples])
    rows = []
    warned = False
    for number, record in enumerate(records, 1):
        # Avoid allocating a string per sample when projecting a valid row,
        # while still rejecting empty sample columns before projection (#984).
        if (
            not include_info
            and record.count("\t") + 1 == expected
            and (not header.samples or (not record.endswith("\t") and "\t\t" not in record))
        ):
            fields = record.split("\t", 8)[:8]
        else:
            fields = record.split("\t")
            while len(fields) > expected and not fields[-1]:
                fields.pop()
            if len(fields) != expected:
                message = (f"{path} record {number} ({':'.join(fields[:2])}) expected "
                           f"{expected} VCF columns, found {len(fields)}")
                # Some SURVIVOR exports append an unnamed missing call. Never
                # discard a populated genotype or assign an invented sample ID.
                if not (header.samples and len(fields) == expected + 1
                        and "SURVIVOR" in header.metadata.get("source", ())
                        and fields[8].split(":", 1)[0] == "GT"
                        and fields[-1].split(":", 1)[0] in (".", "./.", ".|.")):
                    raise ValueError(message)
                if not warned:
                    warn(message + ". Ignoring undeclared trailing SURVIVOR columns "
                         "with missing GT.", stacklevel=2)
                    warned = True
            if header.samples:
                for sample_name, sample_str in zip(header.samples, fields[9:expected]):
                    if sample_str == "":
                        raise ValueError(
                            f"{path} record {number} ({':'.join(fields[:2])}) has an empty "
                            f"sample column for {sample_name!r}; use '.' or './.' for a missing call"
                        )
            del fields[len(columns):]
        rows.append(fields)
        if len(rows) == chunk_size:
            yield pandas.DataFrame(rows, columns=columns)
            rows = []
    if rows:
        yield pandas.DataFrame(rows, columns=columns)


def load_vcf(
        path: str | os.PathLike[str],
        genome=None,
        reference_vcf_key="reference",
        only_passing=DEFAULT_ONLY_PASSING,
        allow_extended_nucleotides=False,
        include_info=True,
        chunk_size=10 ** 5,
        max_variants=None,
        sort_key=variant_ascending_position_sort_key,
        distinct=True,
        normalize_contig_names=True,
        convert_ucsc_contig_names=True,
        parse_structural_variants=False,
        genome_fasta=None,
        warn_on_filtered=False, *,
        near_variants: Iterable[Variant] | None = None,
        window_bp: int = DEFAULT_GERMLINE_WINDOW_BP) -> VariantCollection:
    """
    Load reference name and Variant objects from the given VCF filename.

    Local files are parsed directly. Remote URLs (HTTP/HTTPS/FTP) are
    checked against ``OPENVAX_OFFLINE`` / ``DATACACHE_OFFLINE`` via
    ``datacache.require_online`` (raising ``datacache.OfflineError`` when
    offline mode is active), downloaded to a temporary file via
    ``datacache.fetch_file`` preserving raw compressed bytes and file
    suffixes, and parsed locally before the temporary file is removed.

    Reference-identical ALT alleles are skipped with a counted warning.
    They do not count toward ``max_variants``; retained alleles keep their
    original VCF ALT indices and metadata.

    Rows with a different number of columns from the header raise ValueError
    even with ``include_info=False``. SURVIVOR exports with one undeclared
    trailing missing genotype are accepted with a warning. For legacy
    Clair3 FORMAT/AF fields declared Number=1, a vector with one frequency
    per alternate allele is retained with a warning.

    Parameters
    ----------

    path : str or os.PathLike[str]
        Path to VCF (*.vcf) or compressed VCF (*.vcf.gz).

    genome : {pyensembl.Genome, reference name, Ensembl version int}, optional
        Optionally pass in a PyEnsembl Genome object, name of reference, or
        PyEnsembl release version to specify the reference associated with a
        VCF. Otherwise the reference is inferred from the header line named by
        reference_vcf_key, usually a FASTA path, from an assembly name or
        alias in its file name, or a common build's file name such as
        ``hs37d5``, ``human_g1k_v37`` or the Broad's
        ``Homo_sapiens_assembly38``. A ``genome`` that disagrees with the
        file name in the header's reference raises ``ValueError`` when one
        of the two is a genome ORFdata pins, such as T2T-CHM13v2.0: a GRCh38
        VCF read as T2T, or the reverse. ``##contig`` lengths, when the
        header has them, outweigh the reference: a VCF lifted to T2T by
        bcftools +liftover keeps its source's ``##reference``.

    reference_vcf_key : str, optional
        Name of metadata field which contains path to reference FASTA
        file (default = 'reference'). With ``genome`` given, None ignores
        the header's reference.

    only_passing : bool, optional
        If true, any entries whose FILTER field is not one of "." or "PASS" is
        dropped.

    warn_on_filtered : bool, default False
        Warn with the number of records skipped by FILTER (before splitting
        multiallelic records). The CLI enables this by default.

    allow_extended_nucleotides : bool, default False
        Allow characters other that A,C,T,G in the ref and alt strings.

    include_info : bool, default True
        Retain INFO and per-sample metadata. Structural allele decoding
        still uses the necessary INFO fields when False.

    parse_structural_variants : bool, default False
        Load symbolic alleles, breakends, REF=N insertions and legacy
        Sniffles or SURVIVOR sequence-resolved SVs as StructuralVariant
        objects. Otherwise skip these alleles with a warning.
        Concrete pbsv 2.0.1 insertions use the caller's shifted padding
        convention in structural mode and retain ordinary trimming otherwise.

    chunk_size: int, optional
        Number of records to load in memory at once.

    near_variants : iterable of Variant, optional
        Select records overlapping these variant spans and breakend mate
        loci, padded on both sides by ``window_bp``. An empty iterable selects
        no rows. A different reference build raises GenomeBuildMismatchError.
        Local tabix indexes (.tbi or .csi) are used when pysam is installed.
        Otherwise stream the file and filter before parsing genotypes.

    window_bp : int, default 10000
        Nonnegative flank size in bases. Both endpoints are inclusive.

    max_variants : int, optional
        Maximum number of successfully loaded alleles, before sorting or
        deduplication. Applies to small and structural variants. Must be a
        nonnegative integer; zero loads no alleles and None means no limit.

    sort_key : fn
        Function which maps each element to a sorting criterion.
        Set to None to not to sort the variants.

    distinct : bool, default True
        Keep the first occurrence and its metadata when variants compare equal.
        Conflicting metadata triggers a warning. Use False to retain every record.

    normalize_contig_names : bool, default True
        By default contig names will be normalized by converting integers
        to strings (e.g. 1 -> "1"), and converting any letters after "chr"
        to uppercase (e.g. "chrx" -> "chrX"). If you don't want
        this behavior then pass normalize_contig_names=False.

    convert_ucsc_contig_names : bool, default True
        Convert chromosome names from hg19 (e.g. "chr1") to equivalent names
        for GRCh37 (e.g. "1"). By default this is set to True. If None, it
        also evaluates to True if the genome of the VCF is a UCSC reference.
        hg19's "chrM" stays "chrM": it is not the rCRS that Ensembl names MT,
        so its variants can't be annotated (see :class:`Variant`). Under
        GRCh37, a header that declares chrM at the rCRS length (16,569 bp, as
        in GENCODE's GRCh37) marks it as the rCRS, so it becomes "MT"; each
        variant then has ``chrm_is_rcrs`` set. Under T2T-CHM13v2.0 the
        reference's file name decides: the ``chm13v2.0_maskedY_rCRS`` set's
        chrM is the rCRS, "NC_012920.1", and any other file's is CHM13's own
        "MT", which has no annotation. ``##contig`` lengths that disagree
        with T2T-CHM13v2.0's, as a GRCh38 VCF's do, raise ``ValueError``.

    genome_fasta : str, path-like, or FASTA object, optional
        Optionally attach a chromosome FASTA to the resolved genome
        before parsing. Equivalent to wrapping with
        ``varcode.Genome(genome, fasta=genome_fasta)`` and passing the
        wrapper; see :class:`varcode.Genome` for the accepted types
        and verification behavior. Without this, features that need
        raw genomic bases (cryptic-exon scoring, indel
        left-alignment, sequence-aware splice prediction) fall back
        to transcript-cDNA coverage only.
    """
    path = os.fspath(path)
    if not isinstance(path, str):
        raise TypeError("Path or URL to VCF must resolve to str, got %s" % type(path).__name__)
    parsed_path = parse_url_or_path(path)

    if parsed_path.scheme and parsed_path.scheme.lower() != "file":
        return _load_remote_vcf(
            path,
            parsed_path,
            genome=genome,
            reference_vcf_key=reference_vcf_key,
            only_passing=only_passing,
            allow_extended_nucleotides=allow_extended_nucleotides,
            include_info=include_info,
            genome_fasta=genome_fasta,
            chunk_size=chunk_size,
            max_variants=max_variants,
            sort_key=sort_key,
            distinct=distinct,
            normalize_contig_names=normalize_contig_names,
            convert_ucsc_contig_names=convert_ucsc_contig_names,
            parse_structural_variants=parse_structural_variants,
            near_variants=near_variants,
            window_bp=window_bp,
            warn_on_filtered=warn_on_filtered,
        )

    # Loading a local file: normalize away any file:// scheme first.
    if parsed_path.scheme and parsed_path.scheme.lower() == "file":
        path = parsed_path.path
    # Source IDs must still locate the input when a later export runs
    # from another directory. Keep the original symlink spelling.
    path = str(Path(path).absolute())
    header = VCFHeader.from_path(path)
    genome, convert_ucsc_contig_names, chrm_is_rcrs = _resolve_vcf_genome_and_header(
        path, header, genome, reference_vcf_key, convert_ucsc_contig_names, genome_fasta)

    samples = header.samples if include_info else None
    if near_variants is None:
        records = iter_vcf_records(path)
    else:
        resolved = infer_genome(genome)[0]
        reference_name = resolved.reference_name
        assembly = getattr(resolved, "assembly", reference_name)
        if reference_vcf_key and not is_pinned_assembly(assembly):
            reference = header.get_metadata(reference_vcf_key)
            declared = assembly_in_file_name(reference) if reference else None
            if declared and declared != assembly and not is_pinned_assembly(declared):
                from .germline import GenomeBuildMismatchError
                raise GenomeBuildMismatchError(assembly, declared)
        windows = variant_windows(near_variants, reference_name, window_bp)
        records = iter_windowed_records(path, windows, assembly, chrm_is_rcrs)
    df_iterator = vcf_frames(records, header, chunk_size, path, include_info)

    variant_kwargs = {
        'genome': genome,
        'allow_extended_nucleotides': allow_extended_nucleotides,
        'normalize_contig_names': normalize_contig_names,
        'convert_ucsc_contig_names': convert_ucsc_contig_names,
    }
    if chrm_is_rcrs:
        variant_kwargs['chrm_is_rcrs'] = True

    variant_collection_kwargs = {
        'declared_samples': samples or (),
        'sort_key': sort_key,
        'distinct': distinct
    }

    return dataframes_to_variant_collection(
        df_iterator,
        source_path=path,
        info_parser=header.parse_info,
        vcf_sources=tuple(header.metadata.get("source", ())),
        retain_info=include_info,
        only_passing=only_passing,
        max_variants=max_variants,
        sample_names=samples,
        sample_info_parser=header if include_info else None,
        variant_kwargs=variant_kwargs,
        variant_collection_kwargs=variant_collection_kwargs,
        parse_structural_variants=parse_structural_variants,
        warn_on_filtered=warn_on_filtered)


def _normalize_spanning_contig(chrom, variant_kwargs):
    """Normalize a spanning-deletion row's CHROM like :class:`Variant`."""
    raw = str(chrom)
    genome_arg = variant_kwargs.get("genome")
    if genome_arg is None:
        genome_arg = "GRCh38"
    resolved_genome, was_ucsc = infer_genome(genome_arg)
    assembly = getattr(resolved_genome, "assembly", resolved_genome.reference_name)
    normalize_names = variant_kwargs.get("normalize_contig_names", True)
    convert_ucsc = variant_kwargs.get("convert_ucsc_contig_names")
    if convert_ucsc is None:
        convert_ucsc = was_ucsc
    chrm_is_rcrs = bool(variant_kwargs.get("chrm_is_rcrs", False))
    if normalize_names:
        return annotation_contig_name(raw, assembly, convert_ucsc, chrm_is_rcrs)
    if not convert_ucsc:
        return raw
    pinned = pinned_contig_name(raw, assembly, chrm_is_rcrs)
    if pinned is not None:
        return pinned
    if is_hg19_mitochondrion(raw, assembly, chrm_is_rcrs):
        return "chrM"
    return annotation_contig_name(raw, assembly, True, chrm_is_rcrs)


def _deletion_covers_position(variant: Variant, contig: str, pos: int) -> bool:
    """Return True when ``variant`` is an upstream deletion spanning ``pos``."""
    if variant.contig != contig:
        return False
    if getattr(variant, "is_structural", False):
        if getattr(variant, "sv_type", None) != "DEL":
            return False
        affected_start = getattr(variant, "affected_start", None)
        affected_end = getattr(variant, "affected_end", None)
        if affected_start is not None and affected_end is not None:
            return affected_start <= pos <= affected_end and variant.start < pos
        end = getattr(variant, "end", None)
        return end is not None and variant.start < pos <= end
    if not variant.is_deletion:
        return False
    return variant.original_start < pos and variant.start <= pos <= variant.end


def _deletion_matches_star_evidence(
        deletion: Variant,
        deletion_meta: dict | None,
        star_sample_info: dict | None,
        star_gt_idx: int,
) -> bool:
    """Return True when source sample/phase evidence supports linking ``*`` to ``deletion``."""
    if star_sample_info is None:
        return True
    carriers: dict[str, Genotype] = {}
    for sample_name, fields in star_sample_info.items():
        if not fields:
            continue
        gt = Genotype.from_sample_info(fields)
        if star_gt_idx in gt.alleles:
            carriers[sample_name] = gt
    if not carriers:
        return False
    del_sample_info = (deletion_meta or {}).get("sample_info")
    if not del_sample_info:
        return False
    del_alt_index = (deletion_meta or {}).get("alt_allele_index")
    del_gt_idx = 1 if del_alt_index is None else del_alt_index + 1
    for sample_name, star_gt in carriers.items():
        del_fields = del_sample_info.get(sample_name)
        if not del_fields:
            return False
        del_gt = Genotype.from_sample_info(del_fields)
        if del_gt_idx not in del_gt.alleles:
            return False
        if (
            star_gt.phase_set is not None
            and del_gt.phase_set is not None
            and star_gt.phase_set == del_gt.phase_set
        ):
            for slot, (allele, is_phased) in enumerate(zip(star_gt.alleles, star_gt.copy_phased)):
                if allele == star_gt_idx and is_phased:
                    if (
                        slot >= len(del_gt.alleles)
                        or (del_gt.copy_phased[slot] and del_gt.alleles[slot] != del_gt_idx)
                    ):
                        return False
    return True


def _resolve_spanning_deletion_records(
        pending_records: list[dict],
        variants: list[Variant],
        metadata: dict[Variant, dict],
) -> tuple[SpanningDeletionRecord, ...]:
    """Attach uniquely resolved upstream deletions to ``*`` placeholder records."""
    if not pending_records:
        return ()
    deletions_by_contig: dict[str, list[Variant]] = {}
    seen_deletions: set[Variant] = set()
    for variant in variants:
        if variant in seen_deletions:
            continue
        is_del = (
            getattr(variant, "sv_type", None) == "DEL"
            if getattr(variant, "is_structural", False)
            else variant.is_deletion
        )
        if is_del:
            seen_deletions.add(variant)
            deletions_by_contig.setdefault(variant.contig, []).append(variant)

    resolved: list[SpanningDeletionRecord] = []
    for entry in pending_records:
        contig = entry["contig"]
        pos = entry["start"]
        star_gt_idx = entry["alt_allele_index"] + 1
        matches = [
            deletion
            for deletion in deletions_by_contig.get(contig, ())
            if _deletion_covers_position(deletion, contig, pos)
            and _deletion_matches_star_evidence(
                deletion, metadata.get(deletion), entry["sample_info"], star_gt_idx)
        ]
        if len(matches) == 1:
            upstream = matches[0]
            status: Literal["resolved", "unresolved", "ambiguous"] = "resolved"
        elif len(matches) > 1:
            upstream = None
            status = "ambiguous"
        else:
            upstream = None
            status = "unresolved"
        resolved.append(SpanningDeletionRecord(
            contig=contig,
            original_contig=entry["original_contig"],
            start=pos,
            ref=entry["ref"],
            alt_allele_index=entry["alt_allele_index"],
            vcf_alt_alleles=entry["vcf_alt_alleles"],
            id=entry["id"],
            qual=entry["qual"],
            filter=entry["filter"],
            info=entry["info"],
            sample_info=entry["sample_info"],
            source=entry["source"],
            upstream_deletion=upstream,
            upstream_deletion_status=status,
        ))
    return tuple(resolved)


def _validate_max_variants(max_variants) -> int | None:
    """Validate and coerce ``max_variants`` to a nonnegative int or ``None``."""
    if max_variants is None:
        return None
    try:
        limit = index(max_variants)
    except TypeError:
        raise ValueError("max_variants must be a nonnegative integer or None") from None
    if limit < 0:
        raise ValueError("max_variants must be a nonnegative integer or None")
    return limit


def _parse_vcf_filter(flter: str, only_passing: bool) -> tuple[list[str] | None, bool]:
    """Normalize a VCF ``FILTER`` string, returning ``(parsed_filter, skipped)``."""
    if flter == ".":
        return None, False
    if flter == "PASS":
        return [], False
    if only_passing:
        return None, True
    return flter.split(";"), False


def _emit_vcf_load_warnings(
        source_path: str,
        warn_on_filtered: bool,
        n_filtered_records: int,
        n_skipped_no_change: int,
        n_skipped_flag_off: int,
        n_skipped_unparseable: int,
) -> None:
    """Emit summary warnings for records and alleles skipped during VCF loading."""
    if warn_on_filtered and n_filtered_records:
        warn(
            "Skipped %d VCF record(s) with FILTER other than PASS or '.' in %s. "
            "Use --include-filtered on the CLI (only_passing=False in Python) "
            "to include them." % (n_filtered_records, source_path))
    if n_skipped_no_change:
        warn(
            "Skipped %d reference-identical ALT allele(s) in %s (REF == ALT); "
            "these records do not describe a sequence change." % (
                n_skipped_no_change, source_path))
    if n_skipped_flag_off > 0:
        warn(
            "Skipped %d symbolic/breakend allele(s) or resolved SV alleles in %s "
            "(e.g. <DEL>, <CN0>, <INS:ME:ALU>, breakends). "
            "Pass parse_structural_variants=True to load_vcf to "
            "load these as StructuralVariant objects." % (
                n_skipped_flag_off, source_path)
        )
    if n_skipped_unparseable > 0:
        warn(
            "Could not parse %d symbolic/breakend allele(s) in %s — "
            "ALT did not match a recognized symbolic or VCF 4.1 "
            "breakend shape. Tracked in openvax/varcode#264." % (
                n_skipped_unparseable, source_path)
        )


class _VCFVariantCollector:
    """Accumulates parsed variants, metadata, and skip counters across VCF chunks."""

    __slots__ = (
        "source_path",
        "vcf_sources",
        "legacy_pbsv",
        "info_parser",
        "retain_info",
        "sample_names",
        "sample_info_parser",
        "only_passing",
        "max_variants",
        "variant_kwargs",
        "structural_variant_genome",
        "parse_structural_variants",
        "variants",
        "record_metadata",
        "pending_spanning_deletions",
        "n_filtered_records",
        "n_skipped_no_change",
        "n_skipped_flag_off",
        "n_skipped_unparseable",
    )

    def __init__(
            self,
            *,
            source_path: str,
            vcf_sources: tuple[str, ...],
            info_parser,
            retain_info: bool,
            sample_names,
            sample_info_parser,
            only_passing: bool,
            max_variants: int | None,
            variant_kwargs: dict,
            parse_structural_variants: bool,
    ) -> None:
        from .sv_allele_parser import uses_shifted_pbsv_ref
        self.source_path = source_path
        self.vcf_sources = vcf_sources
        self.legacy_pbsv = uses_shifted_pbsv_ref(None, vcf_sources)
        self.info_parser = info_parser
        self.retain_info = retain_info
        self.sample_names = sample_names
        self.sample_info_parser = sample_info_parser
        self.only_passing = only_passing
        self.max_variants = max_variants
        self.variant_kwargs = variant_kwargs
        self.structural_variant_genome = variant_kwargs.get("genome")
        self.parse_structural_variants = parse_structural_variants
        self.variants: list[Variant] = []
        self.record_metadata: list[tuple[Variant, dict]] = []
        self.pending_spanning_deletions: list[dict] = []
        # Split skip counters so warnings name actionable causes (#264).
        self.n_filtered_records = 0
        self.n_skipped_no_change = 0
        self.n_skipped_flag_off = 0
        self.n_skipped_unparseable = 0

    def _parse_row_info(self, tpl):
        info = self.info_parser(tpl[8])
        sample_info = None
        if self.sample_names:
            parser = self.sample_info_parser
            try:
                if isinstance(parser, VCFHeader):
                    sample_info = parser.parse_samples(
                        list(tpl[10:]), tpl[9], n_alts=tpl[5].count(",") + 1)
                else:
                    sample_info = parser(list(tpl[10:]), tpl[9])
            except ValueError as exc:
                raise ValueError(f"{self.source_path} {tpl[1]}:{tpl[2]} {exc}") from exc
        return info, sample_info

    def _parse_symbolic_alt(
            self,
            chrom,
            pos: int,
            ref: str,
            alt: str,
            alt_num: int,
            n_alts: int,
            info,
    ) -> Variant | None:
        from .sv_allele_parser import parse_symbolic_alt, structural_info_for_alt
        return parse_symbolic_alt(
            contig=chrom,
            start=pos,
            ref=ref,
            alt=alt,
            info=structural_info_for_alt(info, alt_num, n_alts),
            vcf_sources=self.vcf_sources,
            genome=self.structural_variant_genome,
            normalize_contig_names=self.variant_kwargs.get("normalize_contig_names", True),
            convert_ucsc_contig_names=self.variant_kwargs.get("convert_ucsc_contig_names"),
            chrm_is_rcrs=self.variant_kwargs.get("chrm_is_rcrs", False),
        )

    def add_row(self, tpl, record_index: int | None = None) -> bool:
        """Process one DataFrame row from a VCF chunk; return True if `max_variants` was reached."""
        (_i, chrom, pos, id_, ref, alts, qual, raw_filter) = tpl[:8]
        flter, skipped_filter = _parse_vcf_filter(raw_filter, self.only_passing)
        if skipped_filter:
            self.n_filtered_records += 1
            return False
        if id_ == ".":
            id_ = None
        qual_val = float(qual) if qual != "." else None
        info = sample_info = None
        info_parsed = False

        alt_alleles = tuple(alts.split(","))
        n_alts = len(alt_alleles)
        pos_int = int(pos)
        for alt_num, alt in enumerate(alt_alleles):
            # Missing ALT and spanning-deletion placeholders are not independently
            # annotatable alleles and do not count toward max_variants.
            if alt == ".":
                continue
            if alt == "*":
                if self.retain_info and self.info_parser is not None and not info_parsed:
                    info, sample_info = self._parse_row_info(tpl)
                    info_parsed = True
                self.pending_spanning_deletions.append({
                    "contig": _normalize_spanning_contig(chrom, self.variant_kwargs),
                    "original_contig": str(chrom),
                    "start": pos_int,
                    "ref": str(ref),
                    "alt_allele_index": alt_num,
                    "vcf_alt_alleles": alt_alleles,
                    "id": id_,
                    "qual": qual_val,
                    "filter": None if flter is None else tuple(flter),
                    "info": info if self.retain_info else None,
                    "sample_info": sample_info,
                    "source": self.source_path,
                })
                continue

            structural = _is_symbolic_allele(alt)
            literal_sv = (
                ref in ("N", "n")
                or (len(ref) > 1 and alt in ("N", "n"))
                or (self.legacy_pbsv and len(ref) > 1 and len(alt) == 1)
                or (self.legacy_pbsv and self.parse_structural_variants
                    and len(ref) == 1 and len(alt) > 1))
            if not structural and literal_sv and self.info_parser is not None:
                from .sv_allele_parser import resolved_sv_type, structural_info_for_alt
                if not info_parsed:
                    info, sample_info = self._parse_row_info(tpl)
                    info_parsed = True
                allele_info = structural_info_for_alt(info, alt_num, n_alts)
                structural = resolved_sv_type(ref, alt, allele_info, self.vcf_sources, pos_int) is not None
            if structural and not self.parse_structural_variants:
                self.n_skipped_flag_off += 1
                continue

            if (self.retain_info or structural) and self.info_parser is not None and not info_parsed:
                info, sample_info = self._parse_row_info(tpl)
                info_parsed = True

            if structural:
                variant = self._parse_symbolic_alt(
                    chrom, pos_int, ref, alt, alt_num, n_alts, info)
                if variant is None:
                    self.n_skipped_unparseable += 1
                    continue
            else:
                variant = Variant(chrom, pos_int, ref, alt, **self.variant_kwargs)
                # VCF ALT contains non-reference alleles. Compare normalized strings so
                # case differences are not edits (VCF 4.4 section 1.6).
                if variant.original_ref == variant.original_alt:
                    self.n_skipped_no_change += 1
                    continue

            self.variants.append(variant)
            record_meta = {
                'id': id_,
                'qual': qual_val,
                'filter': flter,
                'info': info if self.retain_info else None,
                'sample_info': sample_info,
                'alt_allele_index': alt_num,
                'vcf_alt_alleles': alt_alleles,
            }
            if record_index is not None:
                record_meta["vcf_record_index"] = record_index
            self.record_metadata.append((variant, record_meta))
            if self.max_variants is not None and len(self.variants) >= self.max_variants:
                return True
        return False

    def emit_warnings(self, warn_on_filtered: bool) -> None:
        _emit_vcf_load_warnings(
            source_path=self.source_path,
            warn_on_filtered=warn_on_filtered,
            n_filtered_records=self.n_filtered_records,
            n_skipped_no_change=self.n_skipped_no_change,
            n_skipped_flag_off=self.n_skipped_flag_off,
            n_skipped_unparseable=self.n_skipped_unparseable,
        )


def dataframes_to_variant_collection(
        dataframes,
        source_path,
        info_parser=None,
        only_passing=DEFAULT_ONLY_PASSING,
        max_variants=None,
        sample_names=None,
        sample_info_parser=None,
        variant_kwargs=None,
        variant_collection_kwargs=None,
        parse_structural_variants=False,
        warn_on_filtered=False,
        retain_info=True,
        vcf_sources: tuple[str, ...] = ()):
    """
    Load a VariantCollection from an iterable of pandas dataframes.

    This takes an iterable of dataframes instead of a single dataframe to avoid
    having to load huge dataframes at once into memory. If you have a single
    dataframe, just pass it in a single-element list.

    Parameters
    ----------
    dataframes
        Iterable of dataframes (e.g. a generator). Expected columns are:
            ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER"]
        and 'INFO' if `info_parser` is not None. Columns must be in this
        order.

    source_path : str
        Path of VCF file from which DataFrame chunks were generated.

    info_parser : string -> object, optional
        Callable to parse INFO strings.

    retain_info : bool, default True
        Keep INFO metadata after structural allele decoding.

    only_passing : boolean, optional
        If true, any entries whose FILTER field is not one of "." or "PASS" is
        dropped.

    max_variants : int, optional
        Maximum number of successfully loaded alleles, before sorting or
        deduplication. Applies to small and structural variants. Must be a
        nonnegative integer; zero loads no alleles and None means no limit.

    sample_names : list of strings, optional
        Sample names. The final columns of the dataframe should match these.
        If specified, the per-sample info columns will be parsed. You must
        also specify sample_info_parser.

    sample_info_parser : string list * string -> dict, optional
        Callable to parse per-sample info columns.

    variant_kwargs : dict, optional
        Additional keyword parameters to pass to Variant.__init__.

    variant_collection_kwargs : dict, optional
        Additional keyword parameters to pass to VariantCollection.__init__.

    vcf_sources : tuple of str, optional
        Caller names from the VCF header's source declarations.
    """
    max_variants = _validate_max_variants(max_variants)
    variant_kwargs = dict(variant_kwargs or {})
    if variant_collection_kwargs is None:
        variant_collection_kwargs = {}

    expected_columns = (
        ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER"] +
        (["INFO"] if info_parser else []))

    if info_parser and sample_names:
        if sample_info_parser is None:
            raise TypeError(
                "Must specify sample_info_parser if specifying sample_names")
        expected_columns.append("FORMAT")
        expected_columns.extend(sample_names)

    collector = _VCFVariantCollector(
        source_path=source_path,
        vcf_sources=vcf_sources,
        info_parser=info_parser,
        retain_info=retain_info,
        sample_names=sample_names,
        sample_info_parser=sample_info_parser,
        only_passing=only_passing,
        max_variants=max_variants,
        variant_kwargs=variant_kwargs,
        parse_structural_variants=parse_structural_variants,
    )
    distinct = variant_collection_kwargs.get("distinct", True)
    # The source occurrence must survive sorting, filtering and JSON.
    # DataFrame indexes may restart for each chunk.
    record_index = 0
    limit_reached = max_variants == 0
    for chunk in (() if limit_reached else dataframes):
        if chunk.columns.tolist() != expected_columns:
            raise ValueError(
                "dataframe columns (%s) do not match expected columns (%s)" % (
                    chunk.columns, expected_columns))

        for tpl in chunk.itertuples():
            if collector.add_row(tpl, None if distinct else record_index):
                limit_reached = True
                break
            record_index += 1
        if limit_reached:
            break

    metadata = RecordMetadataDict.from_records(collector.record_metadata, distinct=distinct)
    spanning_deletion_records = _resolve_spanning_deletion_records(
        collector.pending_spanning_deletions, collector.variants, metadata)
    collector.emit_warnings(warn_on_filtered=warn_on_filtered)

    return VariantCollection(
        variants=collector.variants,
        source_to_metadata_dict={source_path: metadata},
        spanning_deletion_records=spanning_deletion_records,
        **variant_collection_kwargs)


def read_vcf_into_dataframe(
        path: str | os.PathLike[str],
        include_info=False,
        sample_names=None,
        chunk_size=None):
    """
    Load the data of a VCF into a pandas dataframe. All headers are ignored.

    Parameters
    ----------
    path : str or os.PathLike[str]
        Path to local file. HTTP and other protocols are not implemented.

    include_info : boolean, default False
        If true, the INFO field is not parsed, but is included as a string in
        the resulting data frame. If false, the INFO field is omitted.

    sample_names: string list, optional
        Sample names. The final columns of the dataframe should match these.
        If specified (and include_info is also specified), the FORMAT and
        per-sample info columns will be included in the result dataframe.

    chunk_size : int, optional
        If buffering is desired, the number of rows per chunk.

    Returns
    ---------
    If chunk_size is None (the default), a dataframe with the contents of the
    VCF file. Otherwise, an iterable of dataframes, each with chunk_size rows.

    """
    path = os.fspath(path)
    if not isinstance(path, str):
        raise TypeError("Path to VCF must resolve to str, got %s" % type(path).__name__)
    vcf_field_types: OrderedDict[str, type[str] | type[int]] = OrderedDict()
    vcf_field_types['CHROM'] = str
    vcf_field_types['POS'] = int
    vcf_field_types['ID'] = str
    vcf_field_types['REF'] = str
    vcf_field_types['ALT'] = str
    vcf_field_types['QUAL'] = str
    vcf_field_types['FILTER'] = str
    if include_info:
        vcf_field_types['INFO'] = str
        if sample_names:
            vcf_field_types['FORMAT'] = str
            for name in sample_names:
                vcf_field_types[name] = str

    parsed_path = parse_url_or_path(path)
    if not parsed_path.scheme or parsed_path.scheme.lower() == "file":
        path = parsed_path.path
    else:
        raise NotImplementedError("Only local files are supported.")

    if include_info and sample_names is not None:
        header = VCFHeader.from_path(path)
        header.samples = list(sample_names)
        frames = vcf_frames(iter_vcf_records(path), header, chunk_size, path, True)
        if chunk_size is not None:
            return frames
        return next(frames, pandas.DataFrame(columns=list(vcf_field_types)))

    compression: Literal["gzip", "bz2"] | None = None
    if path.endswith((".gz", ".bgz")):
        compression = "gzip"
    elif path.endswith(".bz2"):
        compression = "bz2"

    reader = pandas.read_csv(
        path,
        keep_default_na=False,
        sep="\t",
        compression=compression,
        comment="#",
        chunksize=chunk_size,
        dtype=vcf_field_types,
        names=list(vcf_field_types),
        usecols=range(len(vcf_field_types)))
    return reader


def parse_url_or_path(s: str) -> urllib.parse.ParseResult:
    """Parse a filesystem path or URL string with ``urllib.parse.urlparse``.

    Collapses leading double slashes (e.g. ``"//foo"``) to a single slash so
    POSIX paths are not misinterpreted as network-path URLs.

    Parameters
    ----------
    s : str
        Local filesystem path, ``file://`` URI, or HTTP/HTTPS URL.

    Returns
    -------
    urllib.parse.ParseResult
        Parsed URL/path components.
    """
    if s.startswith("//"):
        s = "/" + s.lstrip("/")
    return urllib.parse.urlparse(s)
