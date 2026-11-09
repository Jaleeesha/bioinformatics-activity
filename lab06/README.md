# Lab 06 - Transposable Elements

## Task

1. Make an artificial DNA sequence of 200-400 bases with 3-4 transposable elements in it.
2. Write a program that detects the position (start, end) of each transposable element in that sequence.
3. Note from the task: let two or three transposons intersect, to see how the algorithm behaves.

## What a transposon is

A transposon ("jumping gene") is a piece of DNA that can move to another place in the genome. It has two signs that make it recognisable:

- **Inverted repeats (IR)** at its two ends. The right end is the reverse complement of the left end (read it backwards and swap A with T, C with G).
- **Direct repeats** around it. When a transposon is inserted, the host DNA is cut with a few bases between the strands. After the gaps are filled, those bases appear on both sides of the transposon (target site duplication).

```
host   ...TAGC [ATGCA] CAG...
after  ...TAGC [ATGCA][GATTACA ..... TGTAATC][ATGCA] CAG...
                direct   inverted           inverted  direct
                repeat   repeat             repeat    repeat
```

## Files

| File | What it does |
|---|---|
| `ex1_make_sequence.py` | Builds the sequence. Saves `artificial_dna.fasta` and the true positions in `answer_key.txt` |
| `ex2_detect_transposons.py` | Reads only the FASTA file and finds the transposons. Reads the answer key only at the end, to check |
| `test_accuracy.py` | Runs the detector on thousands of random sequences and counts hits and false hits |
| `separate_dna.fasta`, `separate_key.txt` | A second example where no transposons intersect |

## Run

```
python ex1_make_sequence.py
python ex2_detect_transposons.py --key answer_key.txt
python test_accuracy.py
```

More options: `--seed N`, `--count 3|4`, `--nested N` (how many transposons go inside another one, default 2, use 0 for none), and for the detector `--min-ir` and `--min-tsd`.

---

## Exercise 1 - Making the sequence

1. Make 3 or 4 transposons. Each is a random left IR (8-10 bases), a random middle (15-35 bases) and the reverse complement of the left IR.
2. Choose the total length (200-400) and make random host DNA that leaves exactly enough room.
3. Insert the transposons one by one. An insertion copies the 5 host bases at that point and puts one copy on each side of the transposon (the direct repeat). The positions of the transposons already placed are updated.
4. **Intersection**: with `--nested 2` (the default), two transposons are inserted *inside* an earlier one, so they intersect, as the task note asks. A new transposon is never put into an IR or a direct repeat, so the others stay intact.
5. The sequence goes to a FASTA file and the true positions to a separate answer key, so the check at the end of the detector is fair.

```
Sequence of 215 bases with 3 transposons saved to artificial_dna.fasta
True positions saved to answer_key.txt (the detector does not read it while searching)

#   Start   End  Len  Left IR    Right IR   Direct repeat
1      37   191  155  GCGGAATCAT ATGATTCCGC AGTGA  (contains #2, #3)
2      77   176  100  TCTGGCACTA TAGTGCCAGA CACCG  (contains #3)
3      99   150   52  TCGGTCAAAA TTTTGACCGA GATGC
```

```
>artificial_dna_with_3_transposons length=215
GCCTGCCGTACGCGAATTCTATTGAGGCCGGAGTGAGCGGAATCATGGCTAATCATATATTCGTCTCGGT
ACACCGTCTGGCACTATGATTTGGATGCTCGGTCAAAAAACGAATCTTCCGGGGGTGCGACTGGACGAGG
TTTTGACCGAGATGCATTATCACTTATAGTGCCAGACACCGATGATTCCGCAGTGATTAGAGCTATCTGT
CTAGG
```

True positions (`answer_key.txt`):

```
number	start	end	length	inverted_repeat	direct_repeat
1	37	191	155	GCGGAATCAT	AGTGA
2	77	176	100	TCTGGCACTA	CACCG
3	99	150	52	TCGGTCAAAA	GATGC
```

## Exercise 2 - Detecting them

1. **Index**: every 7-letter word of the sequence is saved in a dictionary with its positions.
2. **IR pairs**: for each word, its reverse complement is looked up. If it occurs 24-250 bases further to the right, the stretch between could be a transposon.
3. **Grow**: the match is extended outwards and inwards while the letters are still reverse complements, to get the whole IR.
4. **Direct repeats**: the 4-10 bases right before the start must equal the bases right after the end. If not, the edges may be 1 or 2 bases too wide (a base outside matched by chance), so both edges are moved inwards and tested again.
5. **Score** = IR length + 2 x direct repeat length.
6. **Overlaps**: two candidates that cross each other (neither contains the other) are in conflict, so only the better score is kept. A candidate completely inside another one is a nested transposon and both are kept.
7. Start and end are printed counting from 1.

### Result: intersecting transposons (default)

```
Sequence: artificial_dna.fasta, 215 bases
Transposons found: 3

#   Start   End  Len  Left IR     Right IR    Direct repeat Note
1      37   191  155  GCGGAATCAT  ATGATTCCGC  AGTGA         contains #2, #3
2      77   176  100  TCTGGCACTAT ATAGTGCCAGA CACCG         contains #3
3      99   150   52  TCGGTCAAAA  TTTTGACCGA  GATGC         

Check against answer_key.txt: 3 of 3 exact (start and end), 0 false hits
```

The first transposon (37-191) contains the second (77-176), which contains the third (99-150). All three are found with the exact start and end, and the nesting is reported.

### Result: separate transposons

```
Sequence: separate_dna.fasta, 334 bases
Transposons found: 4

#   Start   End  Len  Left IR     Right IR    Direct repeat Note
1      48    93   46  CGTGGTTAAA  TTTAACCACG  AGGAC         
2     132   171   40  AGCACGAG    CTCGTGCT    CTGCA         
3     182   235   54  ATCACTCCTG  CAGGAGTGAT  GGTTG         
4     276   322   47  ACATCCTTT   AAAGGATGT   CTTAG         

Check against separate_key.txt: 4 of 4 exact (start and end), 0 false hits
```

### Accuracy on many sequences

```
no intersecting         : 10492 of 10505 transposons found with exact start and end (99.88%), 36 false hits in 3000 sequences
2 nested inside others  : 10491 of 10505 transposons found with exact start and end (99.87%), 39 false hits in 3000 sequences
```

The few misses and false hits come from chance: random bases next to a transposon sometimes look like both a longer IR and a direct repeat, and in plain host DNA a random IR pair (a 7-base word has 4^7 = 16,384 possibilities) sometimes has a matching direct repeat nearby.

## What I noticed

- One signal alone is not enough: random 7-base inverted repeats appear a few times in every sequence. Only IR **and** direct repeat together make the detection reliable (about 0.01 false hits per sequence).
- The direct repeats are the best clue for finding the exact edges.
- Nesting is handled by the overlap rule: inside is fine, crossing is a conflict. Without this rule the outer transposon would be thrown away.
- The dictionary makes the search fast: one sequence takes well under a millisecond.

## Limitations

- My IRs are perfect copies. In real genomes old transposons collect mutations.
- Only DNA transposons (cut and paste) are simulated. Retrotransposons look different.
- The minimum direct repeat is 4 bases, but some real families duplicate only 2 bases.
