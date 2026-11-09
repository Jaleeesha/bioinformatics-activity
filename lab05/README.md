# Lab 05 - Gel Electrophoresis and Repeats

## Sequence used

*Ageratum yellow vein China virus*, NCBI RefSeq NC_021202.1, 2,739 nt (the task asks for 1000 to 3000 nt). The file is in `genomes/`.

| File | What it does |
|---|---|
| `ex1_gel_electrophoresis.py` | Exercise 1: takes 10 random fragments and simulates the gel, saves `gel.png` |
| `ex2_tandem_repeats.py` | Exercise 2: finds repeats of 6-10 bases made of a 3-5 base unit |
| `gel.png` | Gel picture made by exercise 1 |

## Run

```
pip install matplotlib
python ex1_gel_electrophoresis.py
python ex2_tandem_repeats.py
```

Both read the virus sequence by default; give another FASTA file as the first argument to use a different one. Exercise 1 also takes `--seed N` for a different set of fragments.

---

## Exercise 1 - Gel electrophoresis

1. Read the sequence from the FASTA file.
2. Take 10 samples: each gets a random length between 100 and 3000 (never longer than the sequence, 2,739) and a random start. The pieces are stored in a list.
3. Simulate the migration. DNA is negatively charged, so it moves toward the + end. The gel works like a net: short pieces pass easily and travel far, long pieces are held back and stay near the well.
4. The distance follows the logarithm of the length, not the length itself:

```
distance = TOP + RANGE * (log10(3000) - log10(length)) / (log10(3000) - log10(100))
```

   So 3000 bp stays near the well and 100 bp runs near the bottom. Two long fragments of similar size end up close together, two short ones far apart.
5. Draw the gel with one lane per sample and a ladder lane (100, 200, 500, 1000, 2000, 3000 bp) for comparison.

### Output

```
Sequence: NC_021202.1 Ageratum Yellow vein China virus - OX1, complete genome
Length  : 2,739 nt

Array of samples (lengths): [2651, 1568, 218, 1120, 312, 563, 2021, 1659, 2450, 153]

Migration (the gel from top to bottom):
Rank  Sample    Length  Distance   Position in the gel
--------------------------------------------------------------
1     S1          2651     11.0        =
2     S9          2450     12.9         =
3     S7          2021     17.5           =
4     S8          1659     22.3              =
5     S2          1568     23.6              =
6     S4          1120     31.8                  =
7     S6           563     48.3                           =
8     S5           312     62.6                                  =
9     S3           218     71.2                                      =
10    S10          153     79.7                                          =
```

![gel](gel.png)

The four longest fragments (1659 to 2651) are crowded in the top part of the gel, while the short ones (153, 218, 312) are clearly separated. Real gels behave the same way, which is why long DNA needs a lower agarose concentration to be separated well.

---

## Exercise 2 - Repeats

Look for a block of 6 to 10 bases made of a unit of 3, 4 or 5 bases written two or more times in a row.

| Example | Unit | Copies | Length |
|---|---|---|---|
| ATG ATG | ATG | 2 | 6 |
| ATG ATG ATG | ATG | 3 | 9 |
| GATC GATC | GATC | 2 | 8 |
| ACGTT ACGTT | ACGTT | 2 | 10 |

### How it works

1. For each unit length k (3, 4, 5), compare every letter with the letter k places later. A run of matches means the sequence repeats itself with period k.
2. The repeated block is that run plus k letters. It is kept if it is 6 to 10 bases long and has at least 2 full copies.
3. Units that are a smaller repeat (AAA is just A, ATAT is just AT) are skipped.
4. Counting runs, and not every 3-letter word, means `ATGATGATG` is reported once and not several times.
5. As a control, the same letters are shuffled 100 times and the repeats are counted again.

### Output (first 10 repeats and the summary)

```
Sequence: NC_021202.1 Ageratum Yellow vein China virus - OX1, complete genome
Length  : 2,739 nt
Looking for blocks of 6-10 bases made of a 3-5 base unit repeated 2 or more times

#    Start   End  Len  Unit   Copies  Repeat
----------------------------------------------------
1       32    40    9  CAC         3  CACCACCAC
2       50    55    6  TCC         2  TCCTCC
3      220   227    8  ATAC        2  ATACATAC
4      305   310    6  CCG         2  CCGCCG
5      381   389    9  TGC         3  TGCTGCTGC
6      406   414    9  ACAA        2  ACAAACAAA
7      415   420    6  AGG         2  AGGAGG
8      536   541    6  ATG         2  ATGATG
9      678   683    6  GAA         2  GAAGAA
10     751   756    6  CAG         2  CAGCAG
  ...

Repeats found      : 45
  with 3-base unit : 37
  with 4-base unit : 8
  with 5-base unit : 0
Bases in repeats   : 312 of 2739 (11.4%)
Most common units  : GAA x5, AGG x3, ATG x3

Control: same letters shuffled 100 times
  repeats in random DNA: average 41.2, range 26 to 53
  real sequence: 45 (inside the random range: about what chance gives)
```

The virus has 45 repeats, and shuffled DNA with the same letters has 26 to 53 (average about 41). So these short repeats are about what chance gives, and the virus has no special repeat regions. Repeats with a 3-base unit are the most common, which is expected: a 3-letter unit repeating by chance has probability (1/4)^3, a 5-letter unit (1/4)^5, which is 16 times smaller.
