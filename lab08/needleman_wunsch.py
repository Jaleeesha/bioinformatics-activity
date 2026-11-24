"""
Lab 08, part 1 - global alignment of two DNA sequences (Needleman-Wunsch).

Align S1 and S2 letter by letter. Three things can happen at each step:
  match     both letters equal            score +match
  mismatch  two different letters         score +mismatch
  gap       a letter against "-" (an insertion or deletion)  score +gap

How it works:
  1. Matrix: rows = letters of S1, columns = letters of S2 (plus one empty row
     and column at the start). Cell (i, j) holds the best score for aligning
     the first i letters of S1 with the first j letters of S2.
  2. Start: aligning i letters against nothing costs i gaps, so the first
     column is 0, gap, 2*gap, ... and the first row the same.
  3. Fill: each cell is the best of three moves
         diagonal  M[i-1][j-1] + (match or mismatch)   S1[i] and S2[j] aligned
         up        M[i-1][j]   + gap                   S1[i] against a gap
         left      M[i][j-1]   + gap                   S2[j] against a gap
  4. The bottom-right cell is the score of the best alignment.
  5. Traceback: start there and walk back to the top-left corner, each time
     to the cell the value came from (diagonal first when there is a tie).
     The letters passed on the way, read backwards, are the alignment.
  6. Different scores (match / mismatch / gap) can give a different best
     alignment, so several settings are compared at the end.

Run:
  python needleman_wunsch.py
  python needleman_wunsch.py --s1 GATTACA --s2 GCATGCU --match 2 --mismatch -1 --gap -2
Saves the matrix with the path as alignment_matrix.png (add --no-plot to skip).
"""

import argparse

S1 = "ACCGTGAAGCCAATAC"
S2 = "AGCGTGCAGCCAATAC"

# pairs used to compare the settings: the lab pair needs no gaps, the other two do
COMPARE = [(S1, S2), ("GATTACA", "GCATGCU"), ("AGCTTGACCGTA", "AGCTGACCCGTAA")]
# match, mismatch, gap
SETTINGS = [(1, -1, -1), (2, -1, -2), (1, -2, -2), (1, 0, -1), (3, -1, -1), (1, -1, -3), (1, -1, 0)]


def pair_score(a, b, match, mismatch):
    return match if a == b else mismatch


def fill(s1, s2, match, mismatch, gap):
    """Score matrix, and how many different best paths reach each cell."""
    n, m = len(s1), len(s2)
    M = [[i * gap if j == 0 else j * gap if i == 0 else 0 for j in range(m + 1)] for i in range(n + 1)]
    paths = [[1] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            moves = {
                "diag": M[i - 1][j - 1] + pair_score(s1[i - 1], s2[j - 1], match, mismatch),
                "up": M[i - 1][j] + gap,
                "left": M[i][j - 1] + gap,
            }
            M[i][j] = max(moves.values())
            origin = {"diag": (i - 1, j - 1), "up": (i - 1, j), "left": (i, j - 1)}
            paths[i][j] = sum(paths[origin[k][0]][origin[k][1]] for k, v in moves.items() if v == M[i][j])
    return M, paths


def traceback(s1, s2, M, match, mismatch, gap):
    """Walk from the bottom-right to the top-left. Returns both aligned rows and the path."""
    i, j = len(s1), len(s2)
    row1, row2, path = [], [], [(i, j)]
    while i > 0 or j > 0:
        if i > 0 and j > 0 and M[i][j] == M[i - 1][j - 1] + pair_score(s1[i - 1], s2[j - 1], match, mismatch):
            row1.append(s1[i - 1])
            row2.append(s2[j - 1])
            i, j = i - 1, j - 1
        elif i > 0 and M[i][j] == M[i - 1][j] + gap:
            row1.append(s1[i - 1])
            row2.append("-")
            i -= 1
        else:
            row1.append("-")
            row2.append(s2[j - 1])
            j -= 1
        path.append((i, j))
    return "".join(reversed(row1)), "".join(reversed(row2)), path[::-1]


def middle_line(row1, row2):
    """| match, . mismatch, space gap."""
    return "".join("|" if a == b else " " if "-" in (a, b) else "." for a, b in zip(row1, row2))


def count_kinds(row1, row2):
    mid = middle_line(row1, row2)
    return mid.count("|"), mid.count("."), mid.count(" ")


def align(s1, s2, match, mismatch, gap):
    M, paths = fill(s1, s2, match, mismatch, gap)
    row1, row2, path = traceback(s1, s2, M, match, mismatch, gap)
    return M, paths, row1, row2, path


def print_matrix(s1, s2, M, path):
    on_path = set(path)
    print("        -" + "".join(f"{c:>6}" for c in s2))
    for i in range(len(s1) + 1):
        label = "-" if i == 0 else s1[i - 1]
        cells = "".join((f"[{M[i][j]}]" if (i, j) in on_path else str(M[i][j])).rjust(6) for j in range(len(s2) + 1))
        print(f"  {label} {cells}")


def draw_matrix(s1, s2, M, path, row1, row2, file):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n, m = len(s1), len(s2)
    fig, ax = plt.subplots(figsize=(0.5 * (m + 1) + 2, 0.5 * (n + 1) + 3))
    ax.imshow(M, cmap="Blues", aspect="equal")
    top = max(map(max, M))
    for i in range(n + 1):
        for j in range(m + 1):
            ax.text(j, i, M[i][j], ha="center", va="center", fontsize=7,
                    color="white" if M[i][j] > 0.6 * top else "#1b2a3a")
    rows, cols = zip(*path)
    ax.plot(cols, rows, color="#e67e22", linewidth=2.5, marker="o", markersize=4)
    ax.set_xticks(range(m + 1))
    ax.set_xticklabels(["-"] + list(s2))
    ax.set_yticks(range(n + 1))
    ax.set_yticklabels(["-"] + list(s1))
    ax.xaxis.tick_top()
    ax.set_title(f"Score matrix and traceback (orange)\n{row1}\n{middle_line(row1, row2)}\n{row2}",
                 fontsize=8, family="monospace", pad=18)
    plt.tight_layout()
    plt.savefig(file, dpi=140)
    plt.close()


def main():
    parser = argparse.ArgumentParser(description="Global alignment with Needleman-Wunsch.")
    parser.add_argument("--s1", default=S1)
    parser.add_argument("--s2", default=S2)
    parser.add_argument("--match", type=int, default=1)
    parser.add_argument("--mismatch", type=int, default=-1)
    parser.add_argument("--gap", type=int, default=-1)
    parser.add_argument("--no-plot", action="store_true")
    args = parser.parse_args()

    s1, s2 = args.s1.upper(), args.s2.upper()
    M, paths, row1, row2, path = align(s1, s2, args.match, args.mismatch, args.gap)

    print(f"S1 = {s1}  ({len(s1)} letters)")
    print(f"S2 = {s2}  ({len(s2)} letters)")
    print(f"Scores: match {args.match:+d}, mismatch {args.mismatch:+d}, gap {args.gap:+d}")

    print("\n1. SCORE MATRIX  ([x] = cell on the traceback path)\n")
    print_matrix(s1, s2, M, path)

    print("\n2. TRACEBACK PATH (row, column), from the top-left corner to the bottom-right")
    print("   " + " -> ".join(f"({i},{j})" for i, j in path))

    matches, mismatches, gaps = count_kinds(row1, row2)
    print("\n3. ALIGNMENT\n")
    print("   S1  " + row1)
    print("       " + middle_line(row1, row2))
    print("   S2  " + row2)
    print(f"\n   score {M[-1][-1]}, matches {matches}, mismatches {mismatches}, gaps {gaps}, "
          f"identity {matches / len(row1) * 100:.1f}%")
    print(f"   different alignments with this best score: {paths[-1][-1]}")
    assert M[-1][-1] == matches * args.match + mismatches * args.mismatch + gaps * args.gap, "score check"

    print("\n4. DIFFERENT SCORES, DIFFERENT ALIGNMENT")
    for x, y in COMPARE:
        print(f"\n   {x}  vs  {y}")
        print(f"   {'match':>5} {'mism.':>5} {'gap':>4}  {'score':>5}  {'ident':>5}  {'gaps':>4}  alignment")
        for match, mismatch, gap in SETTINGS:
            _, _, r1, r2, _ = align(x, y, match, mismatch, gap)
            ok, bad, holes = count_kinds(r1, r2)
            score = ok * match + bad * mismatch + holes * gap
            print(f"   {match:>+5} {mismatch:>+5} {gap:>+4}  {score:>5}  {ok / len(r1) * 100:>4.0f}%  {holes:>4}  {r1}")
            print(f"   {'':>33}{r2}")

    if not args.no_plot:
        draw_matrix(s1, s2, M, path, row1, row2, "alignment_matrix.png")
        print("\nMatrix picture saved: alignment_matrix.png")


if __name__ == "__main__":
    main()
