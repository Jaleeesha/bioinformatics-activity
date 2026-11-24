"""
Lab 08, part 2 - DNA patterns: C+G % and information content.

Every stretch of DNA can be described by two numbers:
  C+G %               share of the letters C and G
  information content how little the sequence repeats itself (100 = no
                      repetition at all, 0 = the same letter everywhere)

How it works:
  1. C+G % = (number of C + number of G) / length x 100.
  2. Information content: shift a copy of the sequence u places against
     itself (u = 1 ... n-1) and count how many of the overlapping letters are
     the same. As a percentage of the overlap, this is the "self match" for
     shift u. The average self match over all shifts says how repetitive the
     sequence is:
         information content = 100 - average self match
     A sequence like AAAAAA matches itself at every shift (information content
     0), a sequence with no repeated pattern matches only by chance.
  3. Sliding window: a window of 30 letters moves one letter at a time along
     the sequence, and C+G % and information content are computed for each
     window. A sequence of n letters gives n - 29 windows. Plotting each window
     as a point (x = C+G %, y = information content) gives the PATTERN of the
     sequence.
  4. Center of weight: the average of all the points of a pattern, one point
     that summarises the whole sequence.
  5. Check: for the whole lab sequence S the board values are
     C+G = 29.27 and information content = 27.53.
  6. The same is done for human promoter sequences (promoters.fasta) and the
     centers of weight are plotted together.

Run:
  python part2_dna_patterns.py
  python part2_dna_patterns.py --window 40 --promoter TP53_1
  python part2_dna_patterns.py --seq ACGTACGTTTGACCA
Saves pattern.png and centers.png (add --no-plot to skip them).
"""

import argparse
import os

# the lab sequence: 15 letters + 27 A + 40 letters = 82 letters
S = "CGGACTGATCTATCT" + "A" * 27 + "CGTAGCATCTATCGATCTATCTAGCGATCTATCTACTACG"
BOARD_CG = 29.27
BOARD_IC = 27.53
# label offsets (points) so that close centers do not hide each other's names
LABEL_SHIFT = {"TP53": (-7, -13), "HBB": (7, 8), "BRCA1": (-4, -14), "GAPDH": (7, 8), "INS": (7, -13)}


def cg_percent(seq):
    return (seq.count("C") + seq.count("G")) / len(seq) * 100


def self_match(seq):
    """Average over all shifts u of the % of equal letters between seq and seq shifted by u."""
    n = len(seq)
    total = 0.0
    for u in range(1, n):
        same = sum(1 for i in range(n - u) if seq[i] == seq[i + u])
        total += same / (n - u) * 100
    return total / (n - 1)


def information_content(seq):
    return 100 - self_match(seq)


def pattern(seq, size):
    """One point per window: (start position from 1, C+G %, information content)."""
    return [(i + 1, cg_percent(seq[i:i + size]), information_content(seq[i:i + size]))
            for i in range(len(seq) - size + 1)]


def center_of_weight(points):
    return (sum(p[1] for p in points) / len(points), sum(p[2] for p in points) / len(points))


def read_fasta(path):
    """{name: sequence}. The name is the gene tag, e.g. GAPDH_1, from headers like '>EP 5636 (+) GAPDH_1; range ...'."""
    records, name = {}, None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                parts = line[1:].split()
                name = (parts[3] if len(parts) > 3 else parts[0]).rstrip(";")
                records[name] = ""
            elif name:
                records[name] += line.upper()
    return records


def draw_pattern(ax, points, center, title):
    ax.scatter([p[1] for p in points], [p[2] for p in points], c=range(len(points)), cmap="viridis", s=14)
    ax.plot(*center, marker="X", markersize=13, color="#c0392b", markeredgecolor="white")
    ax.annotate(f"center ({center[0]:.1f}, {center[1]:.1f})", center, textcoords="offset points",
                xytext=(8, 8), fontsize=8, color="#c0392b")
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.set_xlabel("C+G %")
    ax.set_ylabel("Information content")
    ax.set_title(title, fontsize=10)
    ax.grid(alpha=0.3)


def main():
    parser = argparse.ArgumentParser(description="C+G % and information content in sliding windows.")
    parser.add_argument("--seq", default=S)
    parser.add_argument("--window", type=int, default=30)
    parser.add_argument("--promoters", default="promoters.fasta")
    parser.add_argument("--promoter", default="GAPDH_1", help="promoter drawn next to S")
    parser.add_argument("--no-plot", action="store_true")
    args = parser.parse_args()
    seq = args.seq.upper()

    print(f"S = {seq}")
    print(f"Length {len(seq)}, window {args.window}, {len(seq) - args.window + 1} windows")

    cg, ic = cg_percent(seq), information_content(seq)
    print("\n1. CHECK ON THE WHOLE S")
    print(f"   C+G %               = {cg:.2f}   (board {BOARD_CG})  {'OK' if abs(cg - BOARD_CG) < 0.01 else 'differs'}")
    print(f"   information content = {ic:.2f}   (board {BOARD_IC})  {'OK' if abs(ic - BOARD_IC) < 0.01 else 'differs'}")

    points = pattern(seq, args.window)
    center = center_of_weight(points)
    print(f"\n2. PATTERN OF S ({len(points)} windows)")
    print(f"   {'window':>6}  {'C+G %':>7}  {'info':>7}   sequence")
    for pos, c, i in points:
        print(f"   {pos:>6}  {c:>7.2f}  {i:>7.2f}   {seq[pos - 1:pos - 1 + args.window]}")
    print(f"\n3. CENTER OF WEIGHT OF S: C+G = {center[0]:.2f}, information content = {center[1]:.2f}")

    centers = {"S": center}
    promoters = read_fasta(args.promoters) if os.path.exists(args.promoters) else {}
    print("\n4. HUMAN PROMOTERS")
    if not promoters:
        print(f"   {args.promoters} not found")
    for name, s in promoters.items():
        pts = pattern(s, args.window)
        centers[name] = center_of_weight(pts)
        print(f"   {name:<8} {len(s)} bp, {len(pts)} windows   center: C+G {centers[name][0]:6.2f}   info {centers[name][1]:6.2f}")

    if args.no_plot:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    shown = args.promoter in promoters
    fig, axes = plt.subplots(1, 2 if shown else 1, figsize=(12 if shown else 6, 5.5), squeeze=False)
    draw_pattern(axes[0][0], points, center, "Pattern of S (colour = position of the window)")
    if shown:
        draw_pattern(axes[0][1], pattern(promoters[args.promoter], args.window), centers[args.promoter],
                     f"Pattern of the {args.promoter.split('_')[0]} promoter")
    plt.tight_layout()
    plt.savefig("pattern.png", dpi=140)
    plt.close()

    plt.figure(figsize=(7, 5.5))
    for name, (x, y) in centers.items():
        plt.scatter(x, y, s=70, color="#c0392b" if name == "S" else "#1f5fbf")
        label = name.split("_")[0]
        dx, dy = LABEL_SHIFT.get(label, (6, 6))
        plt.annotate(label, (x, y), textcoords="offset points", xytext=(dx, dy), fontsize=9,
                     ha="right" if dx < 0 else "left")
    plt.xlim(0, 100)
    plt.ylim(0, 100)
    plt.xlabel("C+G % (center of weight)")
    plt.ylabel("Information content (center of weight)")
    plt.title("Centers of weight of the patterns")
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("centers.png", dpi=140)
    plt.close()
    print("\nCharts saved: pattern.png, centers.png")


if __name__ == "__main__":
    main()
