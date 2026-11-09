"""
Lab 06, Exercise 1 - make an artificial DNA sequence with transposable elements.

Task: build a DNA sequence of 200-400 bases with 3-4 transposons inside it.
Note from the task: let two or three transposons intersect, to see how the
detector behaves.

What a transposon looks like in DNA:

   host   ...TAGC [ATGCA] CAG...        target site (5 bases) in the host
   after  ...TAGC [ATGCA][GATTACA ..... TGTAATC][ATGCA] CAG...
                   direct   inverted           inverted  direct
                   repeat   repeat             repeat    repeat

  - inverted repeats (IR): the right end is the reverse complement of the left
    end (read backwards and swap A<->T, C<->G)
  - direct repeats (target site duplication): the 5 host bases at the insertion
    point are copied, so they appear on both sides of the transposon

How it works:
  1. Make 3 or 4 transposons: left IR (8-10 bases) + random middle (15-35
     bases) + reverse complement of the left IR.
  2. Choose the total length (200-400) and make random host DNA that leaves
     exactly enough room for the transposons and their direct repeats.
  3. Insert the transposons one by one at random points. An insertion copies
     the 5 host bases at that point on both sides of the transposon.
     Positions of the transposons that are already placed are updated.
  4. --nested N (default 2): N of the transposons are inserted INSIDE an
     earlier transposon, so they intersect; the rest go into plain host DNA.
     (A new one is never put into an inverted repeat or a direct repeat, so the
     others stay intact.) Use --nested 0 for separate transposons only.
  5. Save the sequence in a FASTA file and the true positions in a separate
     answer key, so the detector can be tested fairly.

Run:
  python ex1_make_sequence.py
  python ex1_make_sequence.py --seed 7 --count 3
  python ex1_make_sequence.py --nested 0            (no intersecting transposons)
"""

import argparse
import random

BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGT", "TGCA")
TSD = 5  # length of the direct repeat


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


def random_dna(n, rng):
    return "".join(rng.choices(BASES, k=n))


def make_transposon(rng):
    ir = random_dna(rng.randint(8, 10), rng)
    return ir + random_dna(rng.randint(15, 35), rng) + reverse_complement(ir), len(ir)


def protected_zones(elements):
    """Places where a new insertion would damage an existing transposon."""
    zones = []
    for e in elements:
        zones.append((e["start"] - TSD, e["start"] + e["ir"]))   # left direct repeat + left IR
        zones.append((e["end"] - e["ir"], e["end"] + TSD))       # right IR + right direct repeat
    return zones


def insert(seq, elements, rng, transposon, ir, nested):
    """Insert one transposon. Returns the new sequence. Positions are 0-based [start, end)."""
    for _ in range(5000):
        p = rng.randint(TSD, len(seq) - 2 * TSD)
        if any(p < b and a < p + TSD for a, b in protected_zones(elements)):
            continue
        inside = [e for e in elements if e["start"] <= p and p + TSD <= e["end"]]
        if nested == bool(inside):  # nested: must land inside one; otherwise: must stay out of all
            break
    else:
        raise RuntimeError("no free place for this transposon, try another --seed")
    site = seq[p:p + TSD]
    added = len(transposon) + TSD
    for e in elements:
        if e["start"] >= p + TSD:        # completely after the insertion point
            e["start"] += added
            e["end"] += added
        elif e["start"] <= p < e["end"]:  # the new one went inside this one
            e["end"] += added
    elements.append({"start": p + TSD, "end": p + TSD + len(transposon), "ir": ir,
                     "tsd": site, "seq": transposon})
    return seq[:p] + site + transposon + site + seq[p + TSD:]


def main():
    parser = argparse.ArgumentParser(description="Make a DNA sequence with transposons.")
    parser.add_argument("--seed", type=int, default=3)
    parser.add_argument("--count", type=int, choices=[3, 4], default=None, help="3 or 4 (default random)")
    parser.add_argument("--nested", type=int, default=2,
                        help="how many go inside another one (default 2, use 0 for separate transposons)")
    parser.add_argument("--fasta", default="artificial_dna.fasta")
    parser.add_argument("--key", default="answer_key.txt")
    args = parser.parse_args()

    rng = random.Random(args.seed)
    count = args.count or rng.randint(3, 4)
    transposons = [make_transposon(rng) for _ in range(count)]

    needed = sum(len(t) + TSD for t, _ in transposons)
    total = rng.randint(max(200, needed + 40), 400)  # at least 40 bases of plain host
    host_length = total - sum(len(t) + TSD for t, _ in transposons)
    seq = random_dna(host_length, rng)

    elements = []
    for n, (transposon, ir) in enumerate(transposons):
        make_nested = n >= count - args.nested and n > 0
        seq = insert(seq, elements, rng, transposon, ir, make_nested)

    assert len(seq) == total
    elements.sort(key=lambda e: e["start"])

    with open(args.fasta, "w") as f:
        f.write(f">artificial_dna_with_{count}_transposons length={len(seq)}\n")
        for i in range(0, len(seq), 70):
            f.write(seq[i:i + 70] + "\n")
    with open(args.key, "w") as f:
        f.write("number\tstart\tend\tlength\tinverted_repeat\tdirect_repeat\n")
        for n, e in enumerate(elements, 1):
            f.write(f"{n}\t{e['start'] + 1}\t{e['end']}\t{e['end'] - e['start']}\t"
                    f"{seq[e['start']:e['start'] + e['ir']]}\t{e['tsd']}\n")

    print(f"Sequence of {len(seq)} bases with {count} transposons saved to {args.fasta}")
    print(f"True positions saved to {args.key} (the detector does not read it while searching)\n")
    print(f"{'#':<3}{'Start':>6}{'End':>6}{'Len':>5}  {'Left IR':<11}{'Right IR':<11}{'Direct repeat'}")
    for n, e in enumerate(elements, 1):
        left = seq[e["start"]:e["start"] + e["ir"]]
        right = seq[e["end"] - e["ir"]:e["end"]]
        inside = [o for o in elements if o is not e and e["start"] < o["start"] and o["end"] < e["end"]]
        note = f"  (contains #{', #'.join(str(elements.index(o) + 1) for o in inside)})" if inside else ""
        print(f"{n:<3}{e['start'] + 1:>6}{e['end']:>6}{e['end'] - e['start']:>5}  {left:<11}{right:<11}{e['tsd']}{note}")


if __name__ == "__main__":
    main()
