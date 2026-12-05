"""
Lab 09 - DNA patterns of gene promoters: C+G % and Kappa Index of Coincidence.

A window of 30 letters slides one letter at a time along a DNA sequence. For
every window two numbers are computed, and the window becomes one point
(x = C+G %, y = Kappa IC). All the points together are the PATTERN.

  C+G %      (number of C + number of G) / length x 100
  Kappa IC   shift a copy of the sequence u places against itself
             (u = 1 ... n-1), take the percentage of equal letters in the
             overlap, and average these percentages over all n-1 shifts.
             A repetitive sequence (AAAA...) has a high value (100), a
             varied sequence a low one.

The center of weight is the average of all points of a pattern. The centers of
all sequences are plotted together on a second chart.

PromKappa mode (--promkappa) copies two details of the original VB6 program so
that the numbers can be compared with it:
  - its IC function keeps the running total in a whole-number (Long) variable,
    so the total is rounded after every shift;
  - its window loop runs to n - window, one window less than usual.

Check values from the assignment for the whole S: C+G = 29.27, IC = 27.53.

Run:
  python dna_patterns.py
  python dna_patterns.py --promoter TP53_1
  python dna_patterns.py --promkappa
Saves pattern.png and centers.png (add --no-plot to skip them).
"""

import argparse

S = ("CGGACTGATCTATCTAAAAAAAAAAAAAAAAAAAAAAAAAAACGTAGCATCTATCGATCTATCTAGCGATCT"
     "ATCTACTACG")
BOARD_CG = 29.27
BOARD_IC = 27.53
# label offsets (points) so that close centers do not hide each other's names
LABEL_SHIFT = {"TP53": (-7, -13), "HBB": (7, 8), "BRCA1": (-4, -14), "GAPDH": (7, 8), "INS": (7, -13)}


def cg_percent(seq):
    return (seq.count("C") + seq.count("G")) / len(seq) * 100


def kappa_ic(seq, promkappa=False):
    """Kappa Index of Coincidence in percent."""
    n = len(seq)
    total = 0
    for u in range(1, n):
        same = sum(1 for i in range(n - u) if seq[i] == seq[i + u])
        total += same / (n - u) * 100
        if promkappa:
            total = round(total)  # VB6 Long variable: rounds half to even, like Python
    return total / (n - 1)


def pattern(seq, size, promkappa=False):
    """One point per window: (start position from 1, C+G %, Kappa IC)."""
    windows = len(seq) - size + (0 if promkappa else 1)
    return [(i + 1, cg_percent(seq[i:i + size]), kappa_ic(seq[i:i + size], promkappa))
            for i in range(windows)]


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


def draw_charts(patterns, centers, shown):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # chart 1: the pattern of S and of one promoter
    names = ["S"] + ([shown] if shown in patterns else [])
    fig, axes = plt.subplots(1, len(names), figsize=(6 * len(names), 5.5), squeeze=False)
    for ax, name in zip(axes[0], names):
        points = patterns[name]
        ax.plot([p[1] for p in points], [p[2] for p in points], color="#bbbbbb", linewidth=0.5, zorder=1)
        ax.scatter([p[1] for p in points], [p[2] for p in points], c=range(len(points)),
                   cmap="viridis", s=14, zorder=2)
        ax.plot(*centers[name], marker="X", markersize=13, color="#c0392b", markeredgecolor="white")
        ax.set_xlim(0, 100)
        ax.set_ylim(0, 100)
        ax.set_xlabel("C+G %")
        ax.set_ylabel("Kappa Index of Coincidence")
        ax.set_title(f"Pattern of {name.split('_')[0]}  (center {centers[name][0]:.1f}, {centers[name][1]:.1f})",
                     fontsize=10)
        ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("pattern.png", dpi=140)
    plt.close()

    # chart 2: only the centers of weight
    plt.figure(figsize=(7, 5.5))
    for name, (x, y) in centers.items():
        label = name.split("_")[0]
        dx, dy = LABEL_SHIFT.get(label, (6, 6))
        plt.scatter(x, y, s=70, color="#c0392b" if name == "S" else "#1f5fbf")
        plt.annotate(label, (x, y), textcoords="offset points", xytext=(dx, dy), fontsize=9,
                     ha="right" if dx < 0 else "left")
    plt.xlim(0, 100)
    plt.ylim(0, 100)
    plt.xlabel("C+G % (center of weight)")
    plt.ylabel("Kappa IC (center of weight)")
    plt.title("Centers of weight of the patterns")
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("centers.png", dpi=140)
    plt.close()


def main():
    parser = argparse.ArgumentParser(description="DNA patterns: C+G % and Kappa IC in sliding windows.")
    parser.add_argument("--window", type=int, default=30)
    parser.add_argument("--promoters", default="promoters.fasta")
    parser.add_argument("--promoter", default="GAPDH_1", help="promoter drawn next to S")
    parser.add_argument("--promkappa", action="store_true", help="copy the rounding and window count of PromKappa")
    parser.add_argument("--no-plot", action="store_true")
    args = parser.parse_args()

    print(f"S = {S}")
    print(f"Length {len(S)}, window {args.window}" + ("  (PromKappa mode)" if args.promkappa else ""))

    cg, ic = cg_percent(S), kappa_ic(S, args.promkappa)
    print("\n1. CHECK ON THE WHOLE S")
    print(f"   C+G %    = {cg:.2f}   (assignment {BOARD_CG})  {'OK' if abs(cg - BOARD_CG) < 0.005 else 'differs'}")
    print(f"   Kappa IC = {ic:.2f}   (assignment {BOARD_IC})  {'OK' if abs(ic - BOARD_IC) < 0.005 else 'differs'}")

    patterns = {"S": pattern(S, args.window, args.promkappa)}
    print(f"\n2. PATTERN OF S ({len(patterns['S'])} windows)")
    print(f"   {'window':>6}  {'C+G %':>7}  {'IC':>7}   sequence")
    for pos, c, i in patterns["S"]:
        print(f"   {pos:>6}  {c:>7.2f}  {i:>7.2f}   {S[pos - 1:pos - 1 + args.window]}")

    for name, seq in read_fasta(args.promoters).items():
        patterns[name] = pattern(seq, args.window, args.promkappa)
    centers = {name: center_of_weight(points) for name, points in patterns.items()}

    print("\n3. CENTERS OF WEIGHT")
    print(f"   {'sequence':<9}{'windows':>8}{'C+G %':>9}{'Kappa IC':>10}")
    for name, (x, y) in centers.items():
        print(f"   {name:<9}{len(patterns[name]):>8}{x:>9.2f}{y:>10.2f}")

    if not args.no_plot:
        draw_charts(patterns, centers, args.promoter)
        print("\nCharts saved: pattern.png, centers.png")


if __name__ == "__main__":
    main()
