"""
Lab 06, Exercise 2 - detect transposable elements in a DNA sequence.

Task: find the position (start, end) of every transposable element in the
sequence made by ex1_make_sequence.py.

What the program looks for (the two signs of a transposon):
  - inverted repeats (IR) at both ends: the right end is the reverse
    complement of the left end
  - direct repeats right outside both ends: the same 4-10 bases, one copy
    before the start and one copy after the end

How it works:
  1. Index: store every 7-letter word of the sequence in a dictionary with the
     positions where it occurs.
  2. IR pairs: for each word, take its reverse complement and look it up. If it
     occurs 24-250 bases further to the right, the stretch in between could be
     a transposon. This is a fast dictionary lookup, no comparing of every pair.
  3. Grow: extend the match outwards and inwards while the letters are still
     reverse complements, to get the complete IR.
  4. Check the direct repeats: the bases right before the start must equal the
     bases right after the end (at least 4). If not, the edges may be one or
     two bases too wide (a base outside matched by chance), so move both edges
     inwards and test again.
  5. Score = IR length + 2 x direct repeat length. A random sequence can have
     an IR pair by chance, but IR and direct repeat together almost never.
  6. Overlaps: two candidates that cross each other (neither one contains the
     other) are in conflict and only the higher score is kept. A candidate that
     lies completely inside another one is a nested transposon and both are
     kept.
  7. Print start and end (counting from 1). If an answer key is given, check
     the result against it at the very end.

Run:
  python ex2_detect_transposons.py
  python ex2_detect_transposons.py nested_dna.fasta --key nested_key.txt
  python ex2_detect_transposons.py my_sequence.fasta --min-ir 7 --min-tsd 4
"""

import argparse

COMPLEMENT = str.maketrans("ACGT", "TGCA")
WORD = 7
MIN_SPAN, MAX_SPAN = 24, 250


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


def read_fasta(path):
    with open(path) as f:
        lines = [line.strip() for line in f]
    return "".join(line.upper() for line in lines if line and not line.startswith(">"))


def build_index(seq, size):
    index = {}
    for i in range(len(seq) - size + 1):
        index.setdefault(seq[i:i + size], []).append(i)
    return index


def candidates(seq, index, min_ir, min_tsd, max_tsd=10):
    """All (start, end, ir_length, tsd_length) with start/end 0-based, end exclusive."""
    found = {}
    n = len(seq)
    for i in range(n - WORD + 1):
        for j in index.get(reverse_complement(seq[i:i + WORD]), ()):
            end = j + WORD                       # exclusive end of the right IR
            if not MIN_SPAN <= end - i <= MAX_SPAN:
                continue
            start, ir = i, WORD
            # grow outwards: base before the left IR pairs with base after the right IR
            while start > 0 and end < n and seq[start - 1] == seq[end].translate(COMPLEMENT):
                start, end, ir = start - 1, end + 1, ir + 1
            # grow inwards: the next base of the left IR pairs with the base before the right IR
            while start + ir < end - ir and seq[start + ir] == seq[end - ir - 1].translate(COMPLEMENT):
                ir += 1
            # direct repeats; if missing, the edges may be too wide: move them in
            for trim in range(3):
                a, b, length = start + trim, end - trim, ir - trim
                if length < min_ir:
                    break
                tsd = 0
                for d in range(max_tsd, min_tsd - 1, -1):
                    if a - d >= 0 and b + d <= n and seq[a - d:a] == seq[b:b + d]:
                        tsd = d
                        break
                if tsd:
                    found[(a, b)] = (length, tsd)
                    break
    return [(a, b, ir, tsd) for (a, b), (ir, tsd) in found.items()]


def choose(cands):
    """Highest score first; drop candidates that cross an already chosen one."""
    chosen = []
    for a, b, ir, tsd in sorted(cands, key=lambda c: (-(c[2] + 2 * c[3]), c[0])):
        crossing = any((a < y and x < b) and not (a <= x and y <= b) and not (x <= a and b <= y)
                       for x, y, _, _ in chosen)
        if not crossing:
            chosen.append((a, b, ir, tsd))
    return sorted(chosen)


def detect(seq, min_ir=7, min_tsd=4):
    return choose(candidates(seq, build_index(seq, WORD), min_ir, min_tsd))


def read_key(path):
    with open(path) as f:
        next(f)
        return [(int(p[1]), int(p[2])) for p in (line.split() for line in f if line.strip())]


def main():
    parser = argparse.ArgumentParser(description="Detect transposons by inverted + direct repeats.")
    parser.add_argument("fasta", nargs="?", default="artificial_dna.fasta")
    parser.add_argument("--min-ir", type=int, default=7, help="shortest inverted repeat (default 7)")
    parser.add_argument("--min-tsd", type=int, default=4, help="shortest direct repeat (default 4)")
    parser.add_argument("--key", default=None, help="answer key to check the result against")
    args = parser.parse_args()

    seq = read_fasta(args.fasta)
    found = detect(seq, args.min_ir, args.min_tsd)

    print(f"Sequence: {args.fasta}, {len(seq)} bases")
    print(f"Transposons found: {len(found)}\n")
    print(f"{'#':<3}{'Start':>6}{'End':>6}{'Len':>5}  {'Left IR':<12}{'Right IR':<12}{'Direct repeat':<14}Note")
    for n, (a, b, ir, tsd) in enumerate(found, 1):
        left, right = seq[a:a + ir], seq[b - ir:b]
        inside = [m + 1 for m, (x, y, _, _) in enumerate(found) if m != n - 1 and a < x and y < b]
        note = "contains #" + ", #".join(map(str, inside)) if inside else ""
        print(f"{n:<3}{a + 1:>6}{b:>6}{b - a:>5}  {left:<12}{right:<12}{seq[a - tsd:a]:<14}{note}")

    if args.key:
        truth = read_key(args.key)
        mine = [(a + 1, b) for a, b, _, _ in found]
        hits = [t for t in truth if t in mine]
        print(f"\nCheck against {args.key}: {len(hits)} of {len(truth)} exact (start and end)"
              f", {len([m for m in mine if m not in truth])} false hits")
        for t in truth:
            if t not in mine:
                print("  missed:", t)


if __name__ == "__main__":
    main()
