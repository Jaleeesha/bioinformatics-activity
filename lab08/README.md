# Lab 08 - Sequence Alignment and DNA Patterns

## Files

| File | What it does |
|---|---|
| `needleman_wunsch.py` | Part 1: global alignment of two DNA sequences, score matrix, traceback, comparison of scores. Saves `alignment_matrix.png` |
| `part2_dna_patterns.py` | Part 2: C+G % and information content in 30-letter sliding windows, patterns, centers of weight. Saves `pattern.png` and `centers.png` |
| `promoters.fasta` | 6 human promoter sequences (GAPDH, ACTB, TP53, BRCA1, INS, HBB), 600 bp each, from the Eukaryotic Promoter Database |

## Run

```
pip install matplotlib
python needleman_wunsch.py
python needleman_wunsch.py --s1 GATTACA --s2 GCATGCU --match 2 --mismatch -1 --gap -2
python part2_dna_patterns.py
python part2_dna_patterns.py --window 40 --promoter TP53_1
```

---

## Part 1 - Needleman-Wunsch alignment

S1 = `ACCGTGAAGCCAATAC`, S2 = `AGCGTGCAGCCAATAC`.

### How it works

1. **Matrix**: rows are the letters of S1, columns the letters of S2, with one empty row and column at the start. Cell (i, j) holds the best score for aligning the first i letters of S1 with the first j letters of S2.
2. **Start**: i letters against nothing cost i gaps, so the first row and column are 0, gap, 2 x gap, ...
3. **Fill**: each cell is the best of three moves:
   - diagonal: `M[i-1][j-1]` + match or mismatch (the two letters are aligned)
   - up: `M[i-1][j]` + gap (a letter of S1 against a gap)
   - left: `M[i][j-1]` + gap (a letter of S2 against a gap)
4. The bottom-right cell is the score of the best alignment.
5. **Traceback**: start at the bottom-right cell and walk back to the top-left corner, each time to the cell the value came from (diagonal first if there is a tie). The letters passed, read backwards, are the alignment.
6. The program also counts how many different paths give the best score.

### Output (the matrix is in the picture)

```
S1 = ACCGTGAAGCCAATAC  (16 letters)
S2 = AGCGTGCAGCCAATAC  (16 letters)
Scores: match +1, mismatch -1, gap -1

2. TRACEBACK PATH (row, column), from the top-left corner to the bottom-right
   (0,0) -> (1,1) -> (2,2) -> (3,3) -> (4,4) -> (5,5) -> (6,6) -> (7,7) -> (8,8) -> (9,9) -> (10,10) -> (11,11) -> (12,12) -> (13, ...

3. ALIGNMENT

   S1  ACCGTGAAGCCAATAC
       |.||||.|||||||||
   S2  AGCGTGCAGCCAATAC

   score 12, matches 14, mismatches 2, gaps 0, identity 87.5%
   different alignments with this best score: 1

4. DIFFERENT SCORES, DIFFERENT ALIGNMENT

   ACCGTGAAGCCAATAC  vs  AGCGTGCAGCCAATAC
   match mism.  gap  score  ident  gaps  alignment
      +1    -1   -1     12    88%     0  ACCGTGAAGCCAATAC
                                    AGCGTGCAGCCAATAC
      +2    -1   -2     26    88%     0  ACCGTGAAGCCAATAC
                                    AGCGTGCAGCCAATAC
      +1    -2   -2     10    88%     0  ACCGTGAAGCCAATAC
                                    AGCGTGCAGCCAATAC
      +1    +0   -1     14    88%     0  ACCGTGAAGCCAATAC
                                    AGCGTGCAGCCAATAC
      +3    -1   -1     40    88%     0  ACCGTGAAGCCAATAC
                                    AGCGTGCAGCCAATAC
      +1    -1   -3     12    88%     0  ACCGTGAAGCCAATAC
                                    AGCGTGCAGCCAATAC
      +1    -1   +0     14    78%     4  A-CCGTG-AAGCCAATAC
                                    AG-CGTGC-AGCCAATAC

   GATTACA  vs  GCATGCU
   match mism.  gap  score  ident  gaps  alignment
      +1    -1   -1      0    50%     2  G-ATTACA
                                    GCA-TGCU
      +2    -1   -2      2    43%     0  GATTACA
                                    GCATGCU
      +1    -2   -2     -4    50%     2  G-ATTACA
                                    GCA-TGCU
      +1    +0   -1      3    43%     0  GATTACA
                                    GCATGCU
      +3    -1   -1      8    50%     2  G-ATTACA
                                    GCA-TGCU
      +1    -1   -3     -1    43%     0  GATTACA
                                    GCATGCU
      +1    -1   +0      4    40%     6  G-AT-TAC-A
                                    GCATG--CU-

   AGCTTGACCGTA  vs  AGCTGACCCGTAA
   match mism.  gap  score  ident  gaps  alignment
      +1    -1   -1      8    79%     3  AGCTTGA-CCGT-A
                                    AGC-TGACCCGTAA
      +2    -1   -2     16    79%     3  AGCTTGA-CCGT-A
                                    AGC-TGACCCGTAA
      +1    -2   -2      5    79%     3  AGCTTGA-CCGT-A
                                    AGC-TGACCCGTAA
      +1    +0   -1      8    69%     1  AGCTTGACCGT-A
                                    AGCTGACCCGTAA
      +3    -1   -1     30    79%     3  AGCTTGA-CCGT-A
                                    AGC-TGACCCGTAA
      +1    -1   -3      3    69%     1  AGCTTGACCGT-A
                                    AGCTGACCCGTAA
      +1    -1   +0     11    79%     3  AGCTTGA-CCGT-A
                                    AGC-TGACCCGTAA
```

![matrix](alignment_matrix.png)

The two sequences differ in only 2 places (position 2 and position 7), so the best path is the straight diagonal and no gap is needed: 14 matches, 2 mismatches, score 14 - 2 = 12.

### Different scores, different alignment

For the lab pair every setting gives the same diagonal alignment, apart from gap = 0 (a free gap makes it worth opening gaps to line up more letters). The other two pairs need gaps, and there the settings matter:

- When a gap is cheap compared with a match (match +1 and gap -1, or match +3 and gap -1), the algorithm opens gaps to line up more letters: `G-ATTACA / GCA-TGCU`.
- When a gap is expensive compared with a match (gap -3 with match +1, or gap -2 with match +2), it prefers mismatches and fewer gaps: `GATTACA / GCATGCU` with no gap at all.

So the "best" alignment is only best for the scores that were chosen. The scores must fit the biology: in DNA, a gap (insertion or deletion) is usually rarer than a point mutation, so it should cost more than a mismatch.

I checked the algorithm on 500 random pairs of short sequences against an independent recursive calculation of the best score, and checked that removing the gaps from each alignment gives back the original sequences. There were no differences.

---

## Part 2 - DNA patterns

> **Correction:** this part uses "100 - average self match" as information content. The Kappa Index of Coincidence is the average self match itself. The corrected version is in [Lab 09](../lab09/README.md).

### What is measured

- **C+G %**: the share of C and G letters.
- **Information content**: how little a sequence repeats itself. Shift a copy of the sequence u places against itself (u = 1 ... n-1) and count the share of equal letters in the overlap, the self match for shift u. Then

```
information content = 100 - average self match over all shifts
```

  A sequence of one repeated letter matches itself at every shift (information content 0).
- **Pattern**: a window of 30 letters slides one letter at a time. Every window is one point (x = C+G %, y = information content). A sequence of n letters gives n - 29 windows.
- **Center of weight**: the average of all points of a pattern, one point that summarises the sequence.

### The check on the whole S

S = `CGGACTGATCTATCT` + 27 x `A` + `CGTAGCATCTATCGATCTATCTAGCGATCTATCTACTACG` (82 letters).

```
   C+G %               = 29.27   (board 29.27)  OK
   information content = 70.55   (board 27.53)  differs

```

**The C+G % matches the board value (29.27). The information content does not: I get 70.55, the board value is 27.53.** I tried several other ways to average the shifts (all shifts pooled, circular shifts, other normalisations) and none gives 27.53, so I could not find which formula the board value comes from. The values below use the self match definition above. If the formula in the assignment is different, only `information_content` has to change.

### Output

```
S = CGGACTGATCTATCTAAAAAAAAAAAAAAAAAAAAAAAAAAACGTAGCATCTATCGATCTATCTAGCGATCTATCTACTACG
Length 82, window 30, 53 windows

1. CHECK ON THE WHOLE S
   C+G %               = 29.27   (board 29.27)  OK
   information content = 70.55   (board 27.53)  differs

2. PATTERN OF S (53 windows)
   window    C+G %     info   sequence
        1    23.33    69.51   CGGACTGATCTATCTAAAAAAAAAAAAAAA
        2    20.00    65.60   GGACTGATCTATCTAAAAAAAAAAAAAAAA
        3    16.67    60.52   GACTGATCTATCTAAAAAAAAAAAAAAAAA
        4    13.33    53.17   ACTGATCTATCTAAAAAAAAAAAAAAAAAA
   ...

3. CENTER OF WEIGHT OF S: C+G = 23.08, information content = 59.59

4. HUMAN PROMOTERS
   GAPDH_1  600 bp, 571 windows   center: C+G  63.15   info  71.69
   ACTB_1   600 bp, 571 windows   center: C+G  69.70   info  68.47
   TP53_1   600 bp, 571 windows   center: C+G  44.31   info  72.73
   BRCA1_1  600 bp, 571 windows   center: C+G  57.86   info  72.35
   INS_1    600 bp, 571 windows   center: C+G  64.45   info  69.50
   HBB_1    600 bp, 571 windows   center: C+G  45.21   info  73.78
```

![pattern](pattern.png)

The pattern of S is spread out along a curve: the windows with a low C+G % are the ones that contain the run of 27 A's, and the windows from the more varied end of S have a higher C+G % and a higher information content. The GAPDH promoter is rich in C and G (about 63%) and its points form a compact cloud.

![centers](centers.png)

The centers of weight of the promoters lie close together (C+G 44 to 70 %, information content 68 to 74), and S is clearly separate because of its long run of A's. TP53 and HBB have the lowest C+G % of the promoters (44 and 45), ACTB the highest (70).

### What I could not check

The original project that this method comes from (PromKappa) was not available to me, so I could not compare my values with its output.
