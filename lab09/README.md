# Lab 09 - DNA Patterns of Gene Promoters

## Task

Make DNA patterns from gene promoter sequences: compute the C+G % and the Kappa Index of Coincidence of each 30-letter sliding window, plot the pattern, compute its center of weight, plot the centers on a second chart, and compare a promoter pattern with PromKappa.

## Files

| File | What it does |
|---|---|
| `dna_patterns.py` | Computes both values per window, the patterns and the centers of weight, and draws the charts |
| `promoters.fasta` | 6 human promoters (GAPDH, ACTB, TP53, BRCA1, INS, HBB), 600 bp each, from the Eukaryotic Promoter Database |
| `pattern.png` | Pattern of S and of one promoter |
| `centers.png` | Centers of weight of all patterns |

## Run

```
pip install matplotlib
python dna_patterns.py
python dna_patterns.py --promoter TP53_1
python dna_patterns.py --promkappa
```

## How it works

- **C+G %** = (number of C + number of G) / length x 100.
- **Kappa Index of Coincidence**: shift a copy of the sequence u places against itself (u = 1 ... n-1), take the percentage of equal letters in the overlap, and average over all n-1 shifts.

```
IC = (1 / (n-1)) * sum over u of ( 100 * matches(u) / (n-u) )
```

- **Sliding window** of 30 letters, moving one letter at a time: n - 29 windows.
- **Pattern**: one point per window, x = C+G %, y = IC.
- **Center of weight**: the average x and the average y of the points.

## Check on S

| Value | Assignment | My result |
|---|---|---|
| C+G % | 29.27 | 29.27 |
| Kappa IC | 27.53 | **29.45** (29.43 with PromKappa's rounding) |

**The Kappa IC does not match the assignment value.** I compared my formula with the `IC` function in the published PromKappa source ([Kappa.bas](https://github.com/Gagniuc/PromKappa-3.0-Objective-Digital-Stains-in-VB6/blob/main/Kappa.bas)): it is the same calculation. That function keeps the running total in a whole-number variable, which gives 29.43 for S, still not 27.53. I checked that S is the sequence on the assignment sheet (82 letters, a run of 27 A). I do not know where 27.53 comes from.

## Output

```
S = CGGACTGATCTATCTAAAAAAAAAAAAAAAAAAAAAAAAAAACGTAGCATCTATCGATCTATCTAGCGATCTATCTACTACG
Length 82, window 30

1. CHECK ON THE WHOLE S
   C+G %    = 29.27   (assignment 29.27)  OK
   Kappa IC = 29.45   (assignment 27.53)  differs

2. PATTERN OF S (53 windows)
   window    C+G %       IC   sequence
        1    23.33    30.49   CGGACTGATCTATCTAAAAAAAAAAAAAAA
        2    20.00    34.40   GGACTGATCTATCTAAAAAAAAAAAAAAAA
        3    16.67    39.48   GACTGATCTATCTAAAAAAAAAAAAAAAAA
        4    13.33    46.83   ACTGATCTATCTAAAAAAAAAAAAAAAAAA
        5    13.33    39.03   CTGATCTATCTAAAAAAAAAAAAAAAAAAA
   ...

3. CENTERS OF WEIGHT
   sequence  windows    C+G %  Kappa IC
   S              53    23.08     40.41
   GAPDH_1       571    63.15     28.31
   ACTB_1        571    69.70     31.53
   TP53_1        571    44.31     27.27
   BRCA1_1       571    57.86     27.65
   INS_1         571    64.45     30.50
   HBB_1         571    45.21     26.22
```

![pattern](pattern.png)

![centers](centers.png)

- S has a long run of 27 A, so many of its windows are very repetitive (high IC) and poor in C and G. Its pattern is a long curve.
- The promoter patterns are compact clouds with low IC values (centers 26 to 32).
- ACTB has the highest C+G % (70) and TP53 the lowest (44).

## Comparison with PromKappa

PromKappa is a Visual Basic 6 program. I did not run it, so I have not compared the pictures. `--promkappa` copies two details of its source code: the rounding of the running total in the IC function, and a window loop that gives one window less. On the GAPDH promoter the two modes differ by at most 0.16 in any window.

To finish step 8, open PromKappa with a promoter from `promoters.fasta` and compare its pattern with `python dna_patterns.py --promkappa --promoter GAPDH_1`.
