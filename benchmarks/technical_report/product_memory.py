"""Measure one transcript prediction per fresh process, including classification.

Set PYTHONPATH to the checkout to measure. Run with --hets 0 and --hets 6,
each with and without --insertion. Report whole-process peak resident memory
before and after prediction. Compute the output digest after timing.
"""

import argparse
import gc
import hashlib
import json
import resource
import sys
from time import perf_counter
from types import SimpleNamespace

import varcode
from varcode import Variant, predict_transcript_model_effect


class Transcript:
    """Twenty 3,000-base coding exons and nineteen 100-base introns."""

    id = name = "synthetic"
    gene = SimpleNamespace(id="gene", name="GENE")
    contig = "1"
    complete = is_protein_coding = True
    strand = "+"
    on_backward_strand = False
    start = 1001
    exon_intervals = tuple((1001 + 3100 * i, 4000 + 3100 * i) for i in range(20))
    end = exon_intervals[-1][1]
    exons = tuple(SimpleNamespace(start=a, end=b) for a, b in exon_intervals)
    start_codon_positions = (1001, 1002, 1003)
    start_codon_spliced_offsets = (0, 1, 2)
    stop_codon_spliced_offsets = (59997, 59998, 59999)
    protein_sequence = "M" + "A" * 19998

    def spliced_offset(self, position):
        exon, offset = divmod(position - self.start, 3100)
        if not 0 <= exon < len(self.exons) or offset >= 3000:
            raise ValueError(position)
        return exon * 3000 + offset


def peak_mib():
    size = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return size / (1024 ** 2 if sys.platform == "darwin" else 1024)


def benchmark(hets, insertion, intronic=False):
    transcript = Transcript()
    intron = "GT" + "C" * 96 + "AG"
    dna = intron.join(["GCT" * 1000] * 20)
    dna = "N" * 1000 + "ATG" + dna[3:-3] + "TAA" + "N" * 1000
    center = transcript.exons[10].start + 1500
    somatic = Variant("1", center, "G", "GT" if insertion else "T", genome=81)
    germline = [Variant("1", center + delta, "G", "A", genome=81)
                for delta in range(6, 6 * hets + 1, 6)]

    if intronic:
        germline = [Variant("1", transcript.exons[i].end + 50, "C", "A", genome=81)
                    for i in range(hets)]

    def sequence(contig, start, end):
        return dna[start - 1:end]

    gc.collect()
    before = peak_mib()
    start = perf_counter()
    effect = predict_transcript_model_effect(
        (somatic,), transcript, germline_variants=germline, sequence_provider=sequence)
    elapsed = perf_counter() - start
    peak = peak_mib()
    outcomes = [o for candidate in effect.candidates for o in candidate.outcomes]
    if len(outcomes) != 2 ** hets:
        raise AssertionError((type(effect), len(outcomes)))
    digest = hashlib.sha256()
    vectors = set()
    for outcome in outcomes:
        digest.update(repr((type(outcome.effect).__name__, outcome.hypothesis.phase,
                            outcome.change_cdna_offset, outcome.change_aa_offset)).encode())
        for product in (outcome.baseline, outcome.mutant):
            vectors.add(id(product.evidence["genomic_positions"]))
            digest.update(repr((product.cdna_sequence, product.protein_sequence,
                                product.junction_signature, product.start_codon_present,
                                product.evidence)).encode())
    return dict(version=varcode.__version__, hypotheses=len(outcomes),
                insertion=insertion, intronic=intronic, vectors=len(vectors), seconds=round(elapsed, 4),
                before_mib=round(before, 2), peak_mib=round(peak, 2), sha256=digest.hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hets", type=int, choices=range(7), default=6)
    parser.add_argument("--insertion", action="store_true")
    parser.add_argument("--intronic", action="store_true",
                        help="Use heterozygous intronic sites sharing the same mature sequence")
    args = parser.parse_args()
    print(json.dumps(benchmark(args.hets, args.insertion, args.intronic)))
