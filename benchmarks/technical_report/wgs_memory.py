"""Run in a fresh process per WGS cohort. Pass one or more complete VCFs."""
import argparse
import hashlib
import json
import resource
import sys
from time import perf_counter

from pyensembl import cached_release

from varcode import __version__, load_vcf, use_annotator


def peak_mib():
    scale = 1024**2 if sys.platform == "darwin" else 1024
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / scale, 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs="+")
    parser.add_argument("--annotator", default="dna")
    args = parser.parse_args()
    start = perf_counter()
    genome = cached_release(93)
    collections = [load_vcf(path, genome=genome, only_passing=False) for path in args.paths]
    count = sum(map(len, collections))
    print(json.dumps(dict(version=__version__, files=args.paths, variants=count,
                          load_seconds=round(perf_counter() - start, 3),
                          peak_mib=peak_mib())), flush=True)
    with use_annotator(args.annotator):
        for run in ("first", "repeat"):
            start = perf_counter()
            effects = 0
            digest = hashlib.sha256()
            for collection in collections:
                for variant in collection:
                    calls = variant.effects(raise_on_error=True)
                    effects += len(calls)
                    for call in calls:
                        key = (variant.contig, variant.start, variant.ref, variant.alt,
                               type(call).__name__, getattr(call, "transcript_id", None),
                               getattr(call, "mutant_protein_sequence", None))
                        digest.update(repr(key).encode())
            seconds = perf_counter() - start
            print(json.dumps(dict(run=run, annotator=args.annotator, effects=effects,
                                  seconds=round(seconds, 3), peak_mib=peak_mib(),
                                  variants_per_second=round(count / seconds, 1),
                                  digest=digest.hexdigest())), flush=True)


if __name__ == "__main__":
    main()
