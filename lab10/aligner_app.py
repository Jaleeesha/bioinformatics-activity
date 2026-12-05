"""
Lab 10 - Needleman-Wunsch alignment application.

Aligns two DNA sequences and shows the result like the example on the lab sheet:
  - boxes for the two sequences and the Gap, Match and Mismatch scores
  - preset buttons with different score settings
  - the score matrix as a colour picture (dark = low score, red = high score)
  - the traceback path on a grid (a straight diagonal means no gaps)
  - the alignment, number of matches, length, similarity and the score matrix

How the algorithm works:
  1. Matrix with one row per letter of S1 and one column per letter of S2, plus
     an empty first row and column filled with 0, gap, 2*gap, ...
  2. Each cell is the best of: diagonal + match/mismatch, above + gap,
     left + gap.
  3. Traceback from the bottom-right cell to the top-left one, following the
     cell each value came from (diagonal first when there is a tie).
  4. Similarity = matches / length of the alignment.

Run:
  python aligner_app.py            opens the window
  python aligner_app.py --text     prints the result in the terminal instead
"""

import argparse
import tkinter as tk

S1 = "ACCGTGAAGCCAATAC"
S2 = "AGCGTGCAGCCAATAC"
GAP, MATCH, MISMATCH = 0, 1, -1  # the values in the example on the lab sheet

# (gap, match, mismatch)
PRESETS = [(0, 1, -1), (-1, 1, -1), (-2, 1, -1), (-1, 2, -1),
           (-2, 2, -1), (-1, 1, 0), (-2, 1, -2), (-5, 1, -1)]
PICTURE = 340  # size of the two pictures in pixels


def align(s1, s2, gap, match, mismatch):
    """Returns (matrix, aligned S1, aligned S2, path as a list of (row, column))."""
    n, m = len(s1), len(s2)
    M = [[i * gap if j == 0 else j * gap if i == 0 else 0 for j in range(m + 1)] for i in range(n + 1)]

    def pair(i, j):
        return match if s1[i - 1] == s2[j - 1] else mismatch

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            M[i][j] = max(M[i - 1][j - 1] + pair(i, j), M[i - 1][j] + gap, M[i][j - 1] + gap)

    i, j = n, m
    top, bottom, path = [], [], [(i, j)]
    while i > 0 or j > 0:
        if i > 0 and j > 0 and M[i][j] == M[i - 1][j - 1] + pair(i, j):
            top.append(s1[i - 1])
            bottom.append(s2[j - 1])
            i, j = i - 1, j - 1
        elif i > 0 and M[i][j] == M[i - 1][j] + gap:
            top.append(s1[i - 1])
            bottom.append("-")
            i -= 1
        else:
            top.append("-")
            bottom.append(s2[j - 1])
            j -= 1
        path.append((i, j))
    return M, "".join(reversed(top)), "".join(reversed(bottom)), path[::-1]


def report(s1, s2, M, top, bottom):
    """The text shown under the pictures."""
    bars = "".join("|" if a == b else " " for a, b in zip(top, bottom))
    matches = bars.count("|")
    width = max(3, max(len(str(v)) for row in M for v in row)) + 1
    lines = ["Show Alignment:", "", top, bars, bottom, "",
             f"Matches    = {matches}",
             f"Length     = {len(top)}",
             f"Similarity = {int(matches * 100 / len(top))} %",
             f"Score      = {M[-1][-1]}",
             "", f"Tracing back: M[{len(s1)},{len(s2)}]", "",
             " " * 2 + "".join(f"{c:>{width}}" for c in "-" + s2)]
    for label, row in zip("-" + s1, M):
        lines.append(f"{label} " + "".join(f"{v:>{width}}" for v in row))
    return "\n".join(lines)


def heat_colour(value, low, high):
    """Dark blue for the lowest score, red for the highest."""
    f = (value - low) / (high - low) if high > low else 0
    return f"#{int(5 + 250 * f):02x}00{int(50 - 5 * f):02x}"


class AlignerApp:
    def __init__(self, root):
        root.title("Lab 10 - Needleman-Wunsch alignment")
        left = tk.Frame(root, padx=8, pady=8)
        left.grid(row=0, column=0, rowspan=2, sticky="n")

        box = tk.LabelFrame(left, text="Sequences", padx=6, pady=6)
        box.pack(fill="x")
        self.seq1 = self.entry(box, "Sq 1 =", S1, 0, 24)
        self.seq2 = self.entry(box, "Sq 2 =", S2, 1, 24)

        box = tk.LabelFrame(left, text="Parameters", padx=6, pady=6)
        box.pack(fill="x", pady=6)
        self.gap = self.entry(box, "Gap =", GAP, 0, 6)
        self.match = self.entry(box, "Match =", MATCH, 1, 6)
        self.mismatch = self.entry(box, "Mismatch =", MISMATCH, 2, 6)

        tk.Button(left, text="Align", command=self.run).pack(fill="x")
        box = tk.LabelFrame(left, text="Presets (gap / match / mismatch)", padx=6, pady=6)
        box.pack(fill="x", pady=6)
        for n, values in enumerate(PRESETS):
            tk.Button(box, text=" / ".join(map(str, values)), width=12,
                      command=lambda v=values: self.preset(v)).grid(row=n // 2, column=n % 2)

        self.heat = self.picture(root, "Score matrix (dark = low, red = high)", 1)
        self.trace = self.picture(root, "Traceback path", 2)

        self.text = tk.Text(root, height=18, width=90, font=("Consolas", 10), wrap="none")
        self.text.grid(row=1, column=1, columnspan=2, sticky="nsew", padx=8, pady=8)
        self.run()

    @staticmethod
    def entry(parent, label, value, row, width):
        tk.Label(parent, text=label).grid(row=row, column=0, sticky="e")
        field = tk.Entry(parent, width=width)
        field.insert(0, str(value))
        field.grid(row=row, column=1, sticky="w")
        return field

    @staticmethod
    def picture(root, title, column):
        box = tk.LabelFrame(root, text=title, padx=6, pady=6)
        box.grid(row=0, column=column, padx=6, pady=8)
        canvas = tk.Canvas(box, width=PICTURE, height=PICTURE, highlightthickness=0)
        canvas.pack()
        return canvas

    def preset(self, values):
        for field, value in zip((self.gap, self.match, self.mismatch), values):
            field.delete(0, "end")
            field.insert(0, str(value))
        self.run()

    def show(self, message):
        self.text.delete("1.0", "end")
        self.text.insert("1.0", message)

    def run(self):
        s1 = self.seq1.get().strip().upper()
        s2 = self.seq2.get().strip().upper()
        if not s1 or not s2 or set(s1 + s2) - set("ACGT"):
            self.show("Both sequences must be non-empty and use only A, C, G, T.")
            return
        if max(len(s1), len(s2)) > 200:
            self.show("Please use sequences of at most 200 letters (the pictures would be unreadable).")
            return
        try:
            gap, match, mismatch = (int(f.get()) for f in (self.gap, self.match, self.mismatch))
        except ValueError:
            self.show("Gap, match and mismatch must be whole numbers.")
            return

        M, top, bottom, path = align(s1, s2, gap, match, mismatch)
        self.draw(M, path)
        self.show(report(s1, s2, M, top, bottom))

    def draw(self, M, path):
        rows, cols = len(M), len(M[0])
        h, w = PICTURE / rows, PICTURE / cols
        low, high = min(map(min, M)), max(map(max, M))
        on_path = set(path)
        self.heat.delete("all")
        self.trace.delete("all")
        for i in range(rows):
            for j in range(cols):
                cell = (j * w, i * h, (j + 1) * w, (i + 1) * h)
                self.heat.create_rectangle(*cell, fill=heat_colour(M[i][j], low, high), width=0)
                self.trace.create_rectangle(*cell, fill="#c8282d" if (i, j) in on_path else "#ffffc8",
                                            outline="#333333")


def main():
    parser = argparse.ArgumentParser(description="Needleman-Wunsch alignment application.")
    parser.add_argument("--text", action="store_true", help="print the result instead of opening the window")
    args = parser.parse_args()
    if args.text:
        M, top, bottom, _ = align(S1, S2, GAP, MATCH, MISMATCH)
        print(report(S1, S2, M, top, bottom))
        return
    root = tk.Tk()
    AlignerApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()
