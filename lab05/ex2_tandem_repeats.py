"""
Lab 05, Exercise 2 - find short tandem repeats.

Task: in a DNA sequence of 1000-3000 nt, find repetitions that are 6 to 10
bases long, where the repeated unit is 3 to 5 bases long.

Example: ATG ATG        unit ATG,  2 copies, 6 bases
         GATC GATC      unit GATC, 2 copies, 8 bases
         ACGTT ACGTT    unit ACGTT, 2 copies, 10 bases

How it works:
  1. For each unit length k (3, 4, 5) compare every letter with the letter k
     places later. A run of x matches in a row means the sequence repeats
     itself with period k over x + k letters.
  2. The repeated block is that run: start = start of the run,
     length = x + k, copies = length / k. Keep it if the block is 6 to 10
     bases long and has at least 2 full copies.
  3. Skip blocks whose unit is itself a smaller repeat (AAA is just A, ATAT is
     just AT): they belong to a shorter unit.
  4. Counting runs (and not every 3-letter word) means a region like
     ATGATGATG is reported once, not several times.
  5. Control: shuffle the same letters in random order many times and count the
     repeats again, to see if the real sequence has more than chance.

Run:
  python ex2_tandem_repeats.py
  python ex2_tandem_repeats.py genomes/other.fasta --min 6 --max 10
"""

import argparse
import gzip
import random
from collections import Counter

DEFAULT_FILE = "genomes/GCF_000907355.1_ViralProj202889_genomic.fna.gz"


def read_fasta(path):
    opener = gzip.open if path.endswith(".gz") else open
    name, parts = "", []
    with opener(path, "rt") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                name = name or line[1:]
            else:
                parts.append(line.upper())
    return name, "".join(parts)


def is_simple(unit):
    """True if the unit is a smaller unit written several times (AAA, ATAT)."""
    n = len(unit)
    return any(n % d == 0 and unit == unit[:d] * (n // d) for d in range(1, n))


def find_repeats(seq, min_len, max_len, unit_sizes=(3, 4, 5)):
    """Returns (start, end, unit, copies, length) with start and end from 1."""
    found = []
    for k in unit_sizes:
        i = 0
        while i + k < len(seq):
            run = 0
            while i + run + k < len(seq) and seq[i + run] == seq[i + run + k]:
                run += 1
            length = run + k
            if run and min_len <= length <= max_len and length >= 2 * k:
                unit = seq[i:i + k]
                if not is_simple(unit):
                    found.append((i + 1, i + length, unit, length // k, length))
            i += run + 1
    return sorted(found)


def main():
    parser = argparse.ArgumentParser(description="Find tandem repeats with a 3-5 base unit.")
    parser.add_argument("fasta", nargs="?", default=DEFAULT_FILE)
    parser.add_argument("--min", type=int, default=6, help="shortest repeated block (default 6)")
    parser.add_argument("--max", type=int, default=10, help="longest repeated block (default 10)")
    parser.add_argument("--shuffles", type=int, default=100, help="random controls (default 100)")
    args = parser.parse_args()

    name, seq = read_fasta(args.fasta)
    repeats = find_repeats(seq, args.min, args.max)

    print("Sequence:", name)
    print("Length  :", f"{len(seq):,} nt")
    print(f"Looking for blocks of {args.min}-{args.max} bases made of a 3-5 base unit repeated 2 or more times")

    print(f"\n{'#':<4}{'Start':>6}{'End':>6}{'Len':>5}  {'Unit':<7}{'Copies':>6}  Repeat")
    print("-" * 52)
    for n, (start, end, unit, copies, length) in enumerate(repeats, 1):
        print(f"{n:<4}{start:>6}{end:>6}{length:>5}  {unit:<7}{copies:>6}  {seq[start - 1:end]}")

    by_size = Counter(len(r[2]) for r in repeats)
    covered = sum(r[4] for r in repeats)
    print(f"\nRepeats found      : {len(repeats)}")
    for k in (3, 4, 5):
        print(f"  with {k}-base unit : {by_size[k]}")
    print(f"Bases in repeats   : {covered} of {len(seq)} ({covered / len(seq) * 100:.1f}%)")
    print("Most common units  :", ", ".join(f"{u} x{c}" for u, c in Counter(r[2] for r in repeats).most_common(3)))

    rng = random.Random(1)
    letters = list(seq)
    counts = []
    for _ in range(args.shuffles):
        rng.shuffle(letters)
        counts.append(len(find_repeats("".join(letters), args.min, args.max)))
    print(f"\nControl: same letters shuffled {args.shuffles} times")
    print(f"  repeats in random DNA: average {sum(counts) / len(counts):.1f}, range {min(counts)} to {max(counts)}")
    print("  real sequence:", len(repeats),
          "(inside the random range: about what chance gives)" if min(counts) <= len(repeats) <= max(counts)
          else "(outside the random range)")


if __name__ == "__main__":
    main()
