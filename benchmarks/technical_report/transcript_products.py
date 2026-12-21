"""Replay the IGI exon-context inventory. Exon omissions are hypothetical.

Run with Ensembl 115 installed, passing the audit TSV and a new output directory.
An optional third argument supplies the HCC1395BL normal exome VCF.
The join key is (source, id). No expression or somatic status is inferred.
"""

import csv
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import sys

from pyensembl import cached_release

from varcode import (
    __version__, Completeness, GermlineContext, compare_transcript_products,
    germline_transcript_products, transcript_product,
)


def omitted(row, transcript):
    """Skip the intersected exon block, or the next exon for an intronic span."""
    exons = row["overlapping_exons"] or row["downstream_exon"]
    skip = tuple(int(i) for i in exons.split(",") if i)
    return skip if skip and 1 < min(skip) and max(skip) < len(transcript.exons) else ()


def benchmark(inventory, output, vcf=None):
    genome = cached_release(115)
    germline = None if vcf is None else GermlineContext.from_germline_vcf(
        vcf, genome=genome, distinct=False, completeness=Completeness.SPARSE)
    output.mkdir(exist_ok=True)
    groups = defaultdict(list)
    calls = defaultdict(set)
    with inventory.open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            call = (row["source"], row["id"])
            if row["transcript"]:
                groups[row["gene_id"]].append(row)
                calls[call].add("annotated")
            else:
                calls[call].add(row["status"])
    counts = Counter()
    with ((output / "paths.tsv").open("w") as stream,
          (output / "peptides.tsv").open("w") as peptides,
          (output / "normal_copies.tsv").open("w") as normal_stream):
        paths = csv.writer(stream, delimiter="\t", lineterminator="\n")
        windows = csv.writer(peptides, delimiter="\t", lineterminator="\n")
        normal_rows = csv.writer(normal_stream, delimiter="\t", lineterminator="\n")
        normal_rows.writerow(("label", "gene_id", "transcript", "copy", "inherited_edits",
                              "phase_assignment", "phase_uncertain", "protein_completeness"))
        paths.writerow(("source", "id", "gene", "transcript", "normal_isoforms", "skipped_exons",
                        "status", "incomplete_normal_proteins", "novel_cuts", "ambiguous_cuts", "shifted_residues", "novel_residues",
                        "ambiguous_residues", "junction_9mers", "copy", "inherited_edits",
                        "phase_uncertain", "ambiguous_cuts", "phase_assignment"))
        windows.writerow(("source", "id", "gene", "transcript", "start", "peptide", "status",
                          "matching_isoforms", "copy", "cdna_interval", "possible_encodings",
                          "ambiguity_reasons", "novel_residues", "ambiguous_residues", "shifted_residues"))
        for gene, rows in sorted(groups.items()):
            transcripts = genome.gene_by_id(gene).transcripts
            print(gene, len(transcripts), flush=True)
            normals = {t.id: ((transcript_product(t),) if germline is None else
                              germline_transcript_products(t, germline)) for t in transcripts}
            panel, labels = [], []
            for name, copies in normals.items():
                for i, product in enumerate(copies):
                    label = name if germline is None else f"{name}_copy{i}"
                    panel.append(product)
                    labels.append(label)
                    evidence = product.evidence
                    normal_rows.writerow((label, gene, name, i,
                                          ",".join(v.short_description for v in evidence["variants"]),
                                          evidence.get("phase_assignment", ""),
                                          evidence.get("phase_uncertain", False),
                                          evidence["protein_completeness"]))
            candidates = []
            examples = []
            for row in rows:
                copies = normals[row["transcript"]]
                t = copies[0].transcript
                if germline is None:
                    assert copies[0].cdna_sequence == t.sequence
                call = (row["source"], row["id"])
                if row["coding"] == "1":
                    calls[call].add("coding")
                skip = omitted(row, t)
                if not skip:
                    status = "no_internal_exon"
                elif row["coding"] != "1" or not t.complete:
                    status = "no_complete_coding_model"
                else:
                    for i, normal in enumerate(copies):
                        candidate = transcript_product(t, skip_exons=skip, variants=normal.evidence["variants"])
                        if germline is None:
                            expected = "".join(t.sequence[start:end] for start, end in retained_slices(t, skip))
                            assert expected == candidate.cdna_sequence
                        candidates.append(candidate)
                        examples.append((call, t, skip, i, normal))
                    calls[call].add("modeled")
                    continue
                counts[status] += 1
                paths.writerow((*call, t.gene_name, t.id, len(normals), "", status, *([""] * 12)))
            controls = [p for r in rows for p in normals[r["transcript"]]]
            report = compare_transcript_products(controls + candidates, normals=panel)
            incomplete = ",".join(labels[i] for i in report.incomplete_normal_proteins)
            for path in report.paths[:len(controls)]:
                assert not (path.novel_bases or path.novel_junctions or path.novel_residues)
                assert not any(w.status == "novel" for w in path.peptides)
                counts["reference_controls"] += 1
            for (call, t, skip, i, normal), path in zip(examples, report.paths[len(controls):], strict=True):
                status = "translated" if path.product.protein_sequence else "start_unavailable"
                counts[status] += 1
                junctions = [w for w in path.peptides if w.junctions or w.ambiguous_junctions]
                if path.ambiguous_junctions:
                    counts["paths_with_uncertain_join"] += 1
                if path.novel_junctions:
                    counts["paths_with_novel_join"] += 1
                if path.shifted_residues:
                    counts["paths_with_shift"] += 1
                paths.writerow((*call, t.gene_name, t.id, len(normals), ",".join(map(str, skip)),
                                status, incomplete, path.novel_junctions, path.ambiguous_junctions,
                                path.shifted_residues, path.novel_residues,
                                path.ambiguous_residues, len(junctions), i,
                                ",".join(v.short_description for v in normal.evidence["variants"]),
                                normal.evidence.get("phase_uncertain", False), path.ambiguous_junctions,
                                normal.evidence.get("phase_assignment", "")))
                for w in junctions:
                    counts[w.status + "_junction_windows"] += 1
                    names = [labels[j] for j in w.normal_matches]
                    hits = [f"{labels[j]}@{offset}" for j, offset in w.possible_encodings]
                    windows.writerow((*call, t.gene_name, t.id, w.start, w.sequence, w.status,
                                      ",".join(names), i, w.cdna_interval, ",".join(hits),
                                      ",".join(w.ambiguity_reasons), w.novel_residues,
                                      w.ambiguous_residues, w.shifted_residues))
    with (output / "calls.tsv").open("w") as stream:
        summary = csv.writer(stream, delimiter="\t", lineterminator="\n")
        summary.writerow(("source", "id", "status"))
        for call, statuses in calls.items():
            status = next(s for s in ("modeled", "coding", "annotated", "no_overlap", "unannotated_contig")
                          if s in statuses)
            counts["calls_" + status] += 1
            summary.writerow((*call, status))
    result = dict(version=__version__, ensembl=115, inventory_sha256=sha256(inventory.read_bytes()).hexdigest(),
                  records=len(calls), counts=counts)
    if germline is not None:
        result.update(sample=germline.sample, completeness=germline.completeness.value,
                      vcf_sha256=sha256(vcf.read_bytes()).hexdigest())
    (output / "summary.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


def retained_slices(t, skip):
    offset = 0
    for n, exon in enumerate(t.exons, 1):
        end = offset + exon.end - exon.start + 1
        if n not in skip:
            yield offset, end
        offset = end


if __name__ == "__main__":
    benchmark(*map(Path, sys.argv[1:]))
