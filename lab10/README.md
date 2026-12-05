# Lab 10 - Needleman-Wunsch Alignment Application

## Task

Implement a software application that aligns two DNA sequences with the Needleman-Wunsch algorithm.

- S1 = `ACCGTGAAGCCAATAC`
- S2 = `AGCGTGCAGCCAATAC`

## Run

```
python aligner_app.py
python aligner_app.py --text
```

The first command opens the window, the second prints the result in the terminal. Only the standard library is needed (the window uses `tkinter`).

## The window

- Boxes for the two sequences and for the Gap, Match and Mismatch scores, and an **Align** button.
- **Preset** buttons with other score settings (my own choice of values).
- **Score matrix** as a colour picture: dark = low score, red = high score.
- **Traceback path** on a grid: a straight diagonal means no gaps, a step to the side or down is a gap.
- The alignment, matches, length, similarity, score and the full matrix.

## How it works

1. A matrix has one row per letter of S1 and one column per letter of S2, plus an empty first row and column filled with 0, gap, 2 x gap, ...
2. Each cell is the best of three moves: diagonal + match or mismatch, above + gap, left + gap.
3. Traceback goes from the bottom-right cell to the top-left cell, following where each value came from (diagonal first when there is a tie).
4. Similarity = matches / length of the alignment.

## Output (gap 0, match 1, mismatch -1, as in the example on the sheet)

```
Show Alignment:

A-CCGTG-AAGCCAATAC
|  ||||  |||||||||
AG-CGTGC-AGCCAATAC

Matches    = 14
Length     = 18
Similarity = 77 %
Score      = 14

Tracing back: M[16,16]

     -   A   G   C   G   T   G   C   A   G   C   C   A   A   T   A   C
-    0   0   0   0   0   0   0   0   0   0   0   0   0   0   0   0   0
A    0   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1   1
C    0   1   1   2   2   2   2   2   2   2   2   2   2   2   2   2   2
C    0   1   1   2   2   2   2   3   3   3   3   3   3   3   3   3   3
G    0   1   2   2   3   3   3   3   3   4   4   4   4   4   4   4   4
T    0   1   2   2   3   4   4   4   4   4   4   4   4   4   5   5   5
G    0   1   2   2   3   4   5   5   5   5   5   5   5   5   5   5   5
A    0   1   2   2   3   4   5   5   6   6   6   6   6   6   6   6   6
A    0   1   2   2   3   4   5   5   6   6   6   6   7   7   7   7   7
G    0   1   2   2   3   4   5   5   6   7   7   7   7   7   7   7   7
C    0   1   2   3   3   4   5   6   6   7   8   8   8   8   8   8   8
C    0   1   2   3   3   4   5   6   6   7   8   9   9   9   9   9   9
A    0   1   2   3   3   4   5   6   7   7   8   9  10  10  10  10  10
A    0   1   2   3   3   4   5   6   7   7   8   9  10  11  11  11  11
T    0   1   2   3   3   4   5   6   7   7   8   9  10  11  12  12  12
A    0   1   2   3   3   4   5   6   7   7   8   9  10  11  12  13  13
C    0   1   2   3   3   4   5   6   7   7   8   9  10  11  12  13  14
```

The alignment, the number of matches (14), the length (18) and the similarity (77 %) are the same as in the example on the lab sheet.

With a gap score of -1 the same two sequences align without any gap (14 matches, 2 mismatches): when gaps cost something, two mismatches are cheaper than opening gaps.
