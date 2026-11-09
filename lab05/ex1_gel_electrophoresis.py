"""
Lab 05, Exercise 1 - simulate gel electrophoresis.

Task: take a DNA sequence from NCBI (1000-3000 nt), take 10 random samples of
100-3000 bases, store them in an array and simulate how they migrate on the gel.

How it works:
  1. Read the sequence from a FASTA file (plain or .gz).
  2. 10 times: pick a random length between 100 and 3000 (never longer than the
     sequence itself) and a random start, copy that piece into a list.
  3. Migration: DNA is negatively charged and moves toward the + end of the
     gel. The gel is like a net: short pieces get through easily and travel
     far, long pieces get stuck and stay near the well. The distance follows
     the LOGARITHM of the length, not the length itself:

         distance = TOP + RANGE * (log10(3000) - log10(length))
                                / (log10(3000) - log10(100))

     so 3000 bp stays near the well and 100 bp runs near the bottom.
  4. Draw the gel: one lane per sample and one ladder lane with known sizes.

Run:
  python ex1_gel_electrophoresis.py
  python ex1_gel_electrophoresis.py --seed 7
  python ex1_gel_electrophoresis.py genomes/other.fasta
Saves the picture as gel.png (add --no-plot to skip it).
"""

import argparse
import gzip
import math
import random

DEFAULT_FILE = "genomes/GCF_000907355.1_ViralProj202889_genomic.fna.gz"
SHORTEST, LONGEST = 100, 3000
LADDER = [100, 200, 500, 1000, 2000, 3000]
TOP, RANGE = 8, 82  # a band can run from 8 to 90 (percent of the gel height)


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


def take_samples(sequence, count, rng):
    samples = []
    for _ in range(count):
        length = rng.randint(SHORTEST, min(LONGEST, len(sequence)))
        start = rng.randint(0, len(sequence) - length)
        samples.append(sequence[start:start + length])
    return samples


def distance(length):
    """How far a fragment of `length` bases travels (0 = well, 100 = bottom)."""
    span = math.log10(LONGEST) - math.log10(SHORTEST)
    return TOP + RANGE * (math.log10(LONGEST) - math.log10(length)) / span


def draw_gel(sizes, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    lanes = [("ladder", LADDER)] + [(f"S{i}", [n]) for i, n in enumerate(sizes, 1)]
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.set_facecolor("#1d1d2b")
    for x, (label, bands) in enumerate(lanes):
        ax.add_patch(plt.Rectangle((x - 0.33, 0), 0.66, 4, color="#05050a"))  # the well
        for size in bands:
            y = distance(size)
            ax.add_patch(plt.Rectangle((x - 0.33, y - 0.7), 0.66, 1.4,
                                       color="#7fd6ff" if label == "ladder" else "#ffe27a"))
            ax.text(x + 0.38, y, str(size), va="center", fontsize=7, color="white")
    ax.set_xlim(-0.6, len(lanes) - 0.1)
    ax.set_ylim(100, 0)
    ax.set_xticks(range(len(lanes)))
    ax.set_xticklabels([label for label, _ in lanes])
    ax.set_yticks([])
    ax.set_title("Simulated gel: short fragments run far, long fragments stay near the wells (top)")
    ax.xaxis.tick_top()
    plt.tight_layout()
    plt.savefig(path, dpi=120)
    plt.close()


def main():
    parser = argparse.ArgumentParser(description="Simulate a gel with random DNA fragments.")
    parser.add_argument("fasta", nargs="?", default=DEFAULT_FILE)
    parser.add_argument("--count", type=int, default=10, help="number of samples (default 10)")
    parser.add_argument("--seed", type=int, default=5)
    parser.add_argument("--no-plot", action="store_true")
    args = parser.parse_args()

    name, sequence = read_fasta(args.fasta)
    print("Sequence:", name)
    print("Length  :", f"{len(sequence):,} nt")

    samples = take_samples(sequence, args.count, random.Random(args.seed))
    sizes = [len(s) for s in samples]
    print("\nArray of samples (lengths):", sizes)

    print("\nMigration (the gel from top to bottom):")
    print(f"{'Rank':<6}{'Sample':<8}{'Length':>8}{'Distance':>10}   Position in the gel")
    print("-" * 62)
    order = sorted(range(len(samples)), key=lambda i: distance(sizes[i]))
    for rank, i in enumerate(order, 1):
        d = distance(sizes[i])
        print(f"{rank:<6}S{i + 1:<7}{sizes[i]:>8}{d:>9.1f}   " + " " * int(d / 2) + "=")

    if not args.no_plot:
        draw_gel(sizes, "gel.png")
        print("\nGel picture saved: gel.png")


if __name__ == "__main__":
    main()
