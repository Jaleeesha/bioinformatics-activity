"""
Lab 06 - accuracy test of the detector.

Makes many random sequences with the generator from ex1_make_sequence.py, runs
the detector on each one and compares with the true positions.

Run:
  python test_accuracy.py            (1500 sequences)
  python test_accuracy.py 5000
"""

import random
import sys

from ex1_make_sequence import TSD, insert, make_transposon, random_dna
from ex2_detect_transposons import detect


def make(seed, nested):
    rng = random.Random(seed)
    count = rng.randint(3, 4)
    transposons = [make_transposon(rng) for _ in range(count)]
    needed = sum(len(t) + TSD for t, _ in transposons)
    seq = random_dna(rng.randint(max(200, needed + 40), 400) - needed, rng)
    elements = []
    for n, (transposon, ir) in enumerate(transposons):
        seq = insert(seq, elements, rng, transposon, ir, n >= count - nested and n > 0)
    return seq, [(e["start"] + 1, e["end"]) for e in elements]


def main():
    sequences = int(sys.argv[1]) if len(sys.argv) > 1 else 1500
    for nested in (0, 2):
        total = hits = false_hits = 0
        for seed in range(sequences):
            seq, truth = make(seed, nested)
            found = [(a + 1, b) for a, b, _, _ in detect(seq)]
            total += len(truth)
            hits += sum(t in found for t in truth)
            false_hits += sum(f not in truth for f in found)
        kind = "no intersecting" if nested == 0 else "2 nested inside others"
        print(f"{kind:<24}: {hits} of {total} transposons found with exact start and end "
              f"({hits / total * 100:.2f}%), {false_hits} false hits in {sequences} sequences")


if __name__ == "__main__":
    main()
