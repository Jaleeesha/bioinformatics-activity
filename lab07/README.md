# Lab 07 - Restriction Enzymes

## Task

Take a DNA sequence from NCBI and cut it with 5 restriction enzymes.

- **Input:** the recognition site of each enzyme and the DNA to be cut.
- **Output:** (1) the number of cuts for each enzyme, (2) the cut positions and the fragment lengths, (3) a simulated electrophoresis gel based on the enzymes used.

## DNA used

*Yersinia pestis* plasmid pPCP1, NCBI RefSeq NC_005816.1, 9,609 bp, circular. It is long enough that all 5 enzymes cut it. The file is in `genomes/`.

## Enzymes

| Enzyme | Site | Cut | Ends | From |
|---|---|---|---|---|
| EcoRI | GAATTC | G^AATTC | sticky | *Escherichia coli* RY13 |
| BamHI | GGATCC | G^GATCC | sticky | *Bacillus amyloliquefaciens* H |
| HindIII | AAGCTT | A^AGCTT | sticky | *Haemophilus influenzae* Rd |
| TaqI | TCGA | T^CGA | sticky | *Thermus aquaticus* |
| HaeIII | GGCC | GG^CC | blunt | *Haemophilus aegyptius* |

The name comes from the bacterium: **Eco**RI is from ***E****scherichia* ***co****li*, strain R, the first (I) enzyme found there. `^` marks where the enzyme cuts inside the site.

## Files

| File | What it does |
|---|---|
| `restriction_digest.py` | Finds the sites, cuts, measures the fragments and draws the gel |
| `gel_digest.png` | Gel picture made by the script |
| `genomes/NC_005816.fasta` | The plasmid |

## Run

```
pip install matplotlib
python restriction_digest.py
python restriction_digest.py --mix EcoRI,TaqI --mix EcoRI,BamHI,HindIII
python restriction_digest.py --linear
python restriction_digest.py genomes/other.fasta
```

`--mix` cuts with several enzymes at once and can be used several times. Without it the script runs EcoRI + BamHI, EcoRI + HindIII and BamHI + HindIII. `--linear` treats the DNA as a straight piece instead of a ring.

## How it works

| Function | What it does |
|---|---|
| `read_fasta` | Reads the FASTA file into one string |
| `find_sites` | Searches the site word and returns where each one starts |
| `cut_positions` | Adds the cut offset (EcoRI cuts after the first G, so +1) |
| `fragments` | Measures the distance from one cut to the next |
| `digest` | Puts the cuts of several enzymes in one sorted list and remembers which enzyme made each cut |
| `distance`, `draw_gel` | Gel: the distance depends on the logarithm of the length |

- **Both strands:** all 5 sites are palindromes (the reverse complement of GAATTC is GAATTC again), so a site on one strand is also on the other at the same place. One search is enough, and the program checks it for each enzyme.
- **Circular DNA:** n cuts give n fragments (on a straight piece n cuts give n + 1), because the last piece goes around the end back to the first cut. A site can lie across the end of the text (for example `GA` at the end and `ATTC` at the start), so the search also looks at the first letters appended to the end. One cut only opens the ring: one fragment of 9,609 bp.
- **Check:** for every digest the fragments must add up to exactly 9,609 bp. The script stops if they do not.

## Output

```
DNA     : gi|45478711|ref|NC_005816.1| Yersinia pestis biovar Microtus str. 91001 plasmid pPCP1, complete sequence
Length  : 9,609 bp, circular (plasmid)

Enzymes
  Name     Site    Cut      Ends    Palindrome
  EcoRI    GAATTC  G^AATTC  sticky  yes
  BamHI    GGATCC  G^GATCC  sticky  yes
  HindIII  AAGCTT  A^AGCTT  sticky  yes
  TaqI     TCGA    T^CGA    sticky  yes
  HaeIII   GGCC    GG^CC    blunt   yes

1. EACH ENZYME ALONE

EcoRI (GAATTC)
  cuts      : 3
  positions : 546, 1962, 8753  (cut after this base)
  fragments : 3  ->  6,791 + 1,416 + 1,402 = 9,609 bp

BamHI (GGATCC)
  cuts      : 1
  positions : 6900  (cut after this base)
  fragments : 1  ->  9,609 = 9,609 bp  (the ring is only opened)

HindIII (AAGCTT)
  cuts      : 1
  positions : 7835  (cut after this base)
  fragments : 1  ->  9,609 = 9,609 bp  (the ring is only opened)

TaqI (TCGA)
  cuts      : 20
  positions : 433, 544, 862, 964, 1045, 1329, 1834, 2309, 2501, 2515, 3572, 4032, 4834, 5181, 5515, 5786, 6565, 8215, 9238, 9466  (cut after ...
  fragments : 20  ->  1,650 + 1,057 + 1,023 + 802 + 779 + 576 + 505 + 475 + 460 + 347 + 334 + 318 + 284 + 271 + 228 + 192 + 111 + 102 + 81 + ...

HaeIII (GGCC)
  cuts      : 21
  positions : 942, 1435, 1563, 1598, 1856, 1908, 2102, 2147, 3030, 3515, 4404, 4917, 5748, 6251, 6305, 7265, 8244, 8312, 9003, 9033, 9421  ( ...
  fragments : 21  ->  1,130 + 979 + 960 + 889 + 883 + 831 + 691 + 513 + 503 + 493 + 485 + 388 + 258 + 194 + 128 + 68 + 54 + 52 + 45 + 35 + 3 ...

2. SEVERAL ENZYMES AT ONCE

EcoRI + BamHI
  cuts      : 4
  made by   : 546 (EcoRI), 1962 (EcoRI), 6900 (BamHI), 8753 (EcoRI)
  fragments : 4  ->  4,938 + 1,853 + 1,416 + 1,402 = 9,609 bp

EcoRI + HindIII
  cuts      : 4
  made by   : 546 (EcoRI), 1962 (EcoRI), 7835 (HindIII), 8753 (EcoRI)
  fragments : 4  ->  5,873 + 1,416 + 1,402 + 918 = 9,609 bp

BamHI + HindIII
  cuts      : 2
  made by   : 6900 (BamHI), 7835 (HindIII)
  fragments : 2  ->  8,674 + 935 = 9,609 bp

3. ALL 5 TOGETHER

All 5 enzymes
  cuts      : 46
  made by   : 433 (TaqI), 544 (TaqI), 546 (EcoRI), 862 (TaqI), 942 (HaeIII), 964 (TaqI), 1045 (TaqI), 1329 (TaqI), 1435 (HaeIII), 1563 (HaeI ...
  fragments : 46  ->  576 + 570 + 515 + 485 + 465 + 460 + 441 + 430 + 380 + 372 + 365 + 335 + 334 + 316 + 284 + 264 + 260 + 250 + 236 + 233  ...
  smallest / largest fragment: 2 / 576 bp
```

### Gel

![gel](gel_digest.png)

- EcoRI shows 2 bands, not 3: the 1,416 and 1,402 bp pieces are only 14 bp apart and sit on top of each other.
- BamHI and HindIII show one band at 9,609 bp, the opened ring.
- TaqI and HaeIII give many bands. The mixes show more bands than each enzyme alone.
- BamHI + HindIII is a good check: alone each one only opens the ring, together they cut out a piece of 935 bp, which is the distance between their sites (7,835 - 6,900).
- A band is brighter when it holds more DNA (mass), so long pieces or several pieces of the same size look brighter.

### How many cuts are expected?

A site of k letters is expected about once per 4^k bases. With the real letter frequencies of this plasmid (G+C = 45.3%) the expectation is length x p1 x p2 x ... x pk:

| Enzyme | Site | Cuts found | Expected by chance |
|---|---|---|---|
| EcoRI | GAATTC | 3 | 2.7 |
| BamHI | GGATCC | 1 | 1.9 |
| HindIII | AAGCTT | 1 | 2.7 |
| TaqI | TCGA | 20 | 36.7 |
| HaeIII | GGCC | 21 | 25.1 |

TaqI cuts far less than chance predicts. I do not know why; one idea is that bacteria avoid short palindromes that restriction enzymes could cut.

### Overlapping sites

With EcoRI + TaqI the program gives a fragment of only 2 bp:

```
EcoRI + TaqI: 23 cuts, 23 fragments, smallest fragment = 2 bp (cuts after base 544 and 546)
```

TaqI cuts after base 544 and EcoRI after base 546 because their sites overlap in `TCGAATTC`. The program lets both enzymes cut. In a real tube the first cut might stop the second enzyme from binding.

## Limitations

- Every site is assumed to be cut. In a real lab methylation can block sites and digests can be incomplete.
- An opened circle is drawn like a normal straight piece. Uncut or nicked circular DNA moves differently on a real gel.
- The gel uses a simple log formula, not real physics.
