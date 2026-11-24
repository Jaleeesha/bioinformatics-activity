"""
Lab 07 - Restriction enzymes: cut a plasmid and simulate the gel.

Input : the recognition site of each enzyme and a DNA sequence (FASTA).
Output: 1. the number of cuts of each enzyme
        2. the cut positions and the fragment lengths
        3. a simulated electrophoresis gel (each enzyme, mixes, all 5 together)

The 5 enzymes (site, and where the enzyme cuts inside the site):

    EcoRI    G^AATTC   sticky ends
    BamHI    G^GATCC   sticky ends
    HindIII  A^AGCTT   sticky ends
    TaqI     T^CGA     sticky ends
    HaeIII   GG^CC     blunt ends

How it works:
  1. Find sites: search the sequence for the site word. A cut is made
     `offset` letters after the start of the site (EcoRI: after the first G).
  2. Both strands: all 5 sites are palindromes (the reverse complement of the
     site is the site itself), so a site on one strand is also on the other
     one at the same place. One search is enough; the program checks this.
  3. Circular DNA: a plasmid is a ring. A site can lie across the "end" of the
     text (GA at the end, ATTC at the start), so the search also covers the
     first letters appended at the end. n cuts give n fragments (on a straight
     piece n cuts give n + 1). One cut just opens the ring: one fragment with
     the full length. No cut: the ring stays closed.
  4. Fragments: the distance from one cut to the next; the last fragment goes
     around the end of the text back to the first cut.
  5. Several enzymes: the cuts of all chosen enzymes are put in one sorted list,
     remembering which enzyme made each cut.
  6. Gel: the distance a fragment travels depends on the LOGARITHM of its
     length (short = far, long = near the well). One lane per digest and one
     ladder lane. Band brightness follows the amount of DNA (mass).
  7. Check: for every digest the fragments must add up to the plasmid length.

Run:
  python restriction_digest.py
  python restriction_digest.py genomes/other.fasta --linear
  python restriction_digest.py --mix EcoRI,TaqI --mix EcoRI,BamHI,HindIII
Saves the gel as gel_digest.png (add --no-plot to skip it).
"""

import argparse
import gzip
import math

DEFAULT_FILE = "genomes/NC_005816.fasta"

# name: (site, cut offset inside the site, end type)
ENZYMES = {
    "EcoRI": ("GAATTC", 1, "sticky"),
    "BamHI": ("GGATCC", 1, "sticky"),
    "HindIII": ("AAGCTT", 1, "sticky"),
    "TaqI": ("TCGA", 1, "sticky"),
    "HaeIII": ("GGCC", 2, "blunt"),
}
COMPLEMENT = str.maketrans("ACGT", "TGCA")
LADDER = [250, 500, 1000, 2000, 3000, 5000, 10000]
SMALLEST, LARGEST = 20, 10000


def read_fasta(path):
    opener = gzip.open if path.endswith(".gz") else open
    name, parts = "", []
    with opener(path, "rt") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                name = name or line[1:]
            else:
                parts.append(line.upper())
    return name, "".join(parts)


def is_palindrome(site):
    return site.translate(COMPLEMENT)[::-1] == site


def find_sites(dna, site, circular=True):
    """Start positions (0-based) of every site. On a ring, sites across the end count too."""
    text = dna + dna[:len(site) - 1] if circular else dna
    found, i = [], text.find(site)
    while i != -1 and i < len(dna):
        found.append(i)
        i = text.find(site, i + 1)
    return found


def cut_positions(dna, enzyme, circular=True):
    """A cut at position p means: between base p and base p + 1 (counting from 1)."""
    site, offset, _ = ENZYMES[enzyme]
    return sorted((start + offset) % len(dna) or len(dna) for start in find_sites(dna, site, circular))


def fragments(cuts, length, circular=True):
    """Lengths of the pieces between neighbouring cuts."""
    cuts = sorted(set(cuts))
    if not cuts:
        return [length]
    pieces = [b - a for a, b in zip(cuts, cuts[1:])]
    if circular:
        pieces.append(length - cuts[-1] + cuts[0])   # around the end of the ring
    else:
        pieces = [cuts[0]] + pieces + [length - cuts[-1]]
    return pieces


def digest(dna, enzymes, circular=True):
    """Cut with several enzymes at once. Returns {cut position: [enzymes that cut there]}."""
    cuts = {}
    for enzyme in enzymes:
        for p in cut_positions(dna, enzyme, circular):
            cuts.setdefault(p, []).append(enzyme)
    return dict(sorted(cuts.items()))


def distance(length):
    """Position in the gel in percent of its height: 0 = well, 100 = bottom."""
    span = math.log10(LARGEST) - math.log10(SMALLEST)
    return 6 + 88 * (math.log10(LARGEST) - math.log10(max(length, SMALLEST))) / span


def draw_gel(lanes, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(1.0 * len(lanes) + 2, 7))
    ax.set_facecolor("#1d1d2b")
    for x, (label, sizes) in enumerate(lanes):
        ax.add_patch(plt.Rectangle((x - 0.35, 0), 0.7, 4, color="#05050a"))
        biggest, last_label = max(sizes), -99
        for size in sorted(set(sizes), reverse=True):
            mass = size * sizes.count(size)
            if label == "ladder":
                color, alpha = "#7fd6ff", 0.9
            else:
                color, alpha = "#ffe27a", 0.35 + 0.65 * min(1.0, mass / (0.5 * sum(sizes)) if len(sizes) > 1 else 1.0)
            y = distance(size)
            ax.add_patch(plt.Rectangle((x - 0.35, y - 0.6), 0.7, 1.2, color=color, alpha=alpha))
            if (label == "ladder" or len(sizes) <= 4 or size == biggest) and y - last_label > 2.5:
                ax.text(x + 0.38, y, str(size), va="center", fontsize=6, color="white")
                last_label = y
    ax.set_xlim(-0.6, len(lanes) - 0.1)
    ax.set_ylim(100, 0)
    ax.set_xticks(range(len(lanes)))
    ax.set_xticklabels([label.replace("+", "+\n") for label, _ in lanes], fontsize=7)
    ax.set_yticks([])
    ax.xaxis.tick_top()
    ax.set_title("Simulated gel: restriction digest of the plasmid (sizes in bp)", fontsize=10, pad=34)
    plt.tight_layout()
    plt.savefig(path, dpi=130)
    plt.close()


def report(dna, enzymes, circular, title):
    cuts = digest(dna, enzymes, circular)
    pieces = fragments(list(cuts), len(dna), circular)
    assert sum(pieces) == len(dna), "fragments must add up to the plasmid length"
    print(f"\n{title}")
    print(f"  cuts      : {len(cuts)}")
    if len(enzymes) > 1:
        print("  made by   : " + ", ".join(f"{p} ({'/'.join(e)})" for p, e in cuts.items()))
    else:
        print("  positions : " + (", ".join(map(str, cuts)) if cuts else "none") + "  (cut after this base)")
    if not cuts:
        print(f"  fragments : none, the plasmid stays whole ({len(dna):,} bp)")
    else:
        note = "  (the ring is only opened)" if circular and len(cuts) == 1 else ""
        print(f"  fragments : {len(pieces)}  ->  " + " + ".join(f"{p:,}" for p in sorted(pieces, reverse=True)) + f" = {sum(pieces):,} bp{note}")
    return sorted(pieces, reverse=True)


def main():
    parser = argparse.ArgumentParser(description="Cut DNA with restriction enzymes and simulate the gel.")
    parser.add_argument("fasta", nargs="?", default=DEFAULT_FILE)
    parser.add_argument("--linear", action="store_true", help="treat the DNA as a straight piece, not a ring")
    parser.add_argument("--mix", action="append", default=[],
                        help="enzymes cutting together, e.g. EcoRI,TaqI (can be used several times)")
    parser.add_argument("--no-plot", action="store_true")
    args = parser.parse_args()

    name, dna = read_fasta(args.fasta)
    circular = not args.linear
    print("DNA     :", name)
    print("Length  :", f"{len(dna):,} bp, " + ("circular (plasmid)" if circular else "linear"))

    print("\nEnzymes")
    print(f"  {'Name':<9}{'Site':<8}{'Cut':<9}{'Ends':<8}Palindrome")
    for enzyme, (site, offset, ends) in ENZYMES.items():
        cut_site = site[:offset] + "^" + site[offset:]
        print(f"  {enzyme:<9}{site:<8}{cut_site:<9}{ends:<8}{'yes' if is_palindrome(site) else 'NO'}")
    assert all(is_palindrome(site) for site, _, _ in ENZYMES.values()), "one strand is not enough"

    print("\n1. EACH ENZYME ALONE")
    lanes = [("ladder", LADDER)]
    for enzyme in ENZYMES:
        pieces = report(dna, [enzyme], circular, f"{enzyme} ({ENZYMES[enzyme][0]})")
        lanes.append((enzyme, pieces))

    mixes = [m.split(",") for m in args.mix] or [["EcoRI", "BamHI"], ["EcoRI", "HindIII"], ["BamHI", "HindIII"]]
    print("\n2. SEVERAL ENZYMES AT ONCE")
    for mix in mixes:
        unknown = [e for e in mix if e not in ENZYMES]
        if unknown:
            print("  unknown enzyme:", ", ".join(unknown), "- choose from", ", ".join(ENZYMES))
            continue
        pieces = report(dna, mix, circular, " + ".join(mix))
        lanes.append((" + ".join(mix), pieces))

    print("\n3. ALL 5 TOGETHER")
    pieces = report(dna, list(ENZYMES), circular, "All 5 enzymes")
    lanes.append(("all 5", pieces))
    print(f"  smallest / largest fragment: {min(pieces)} / {max(pieces)} bp")

    if not args.no_plot:
        draw_gel(lanes, "gel_digest.png")
        print("\nGel picture saved: gel_digest.png")


if __name__ == "__main__":
    main()
