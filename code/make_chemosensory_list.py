#!/usr/bin/env python3
"""List the chemosensory genes in the course ortholog table, by family.

The families and their sizes follow Shiao et al. 2015 (Results): 51 Obp, 48 Or,
45 Gr, 34 Ir, 20 CheA/B and 4 Csp genes. The program stops if the counts differ.
"""

import argparse
import csv
import re
import sys
from collections import Counter
from pathlib import Path

PATTERNS = {
    "Obp": r"Obp\d+[a-z]+",
    "Or": r"Or\d+[a-z]+|Orco",
    "Gr": r"Gr\d+[a-z]+",
    "Ir": r"Ir\d+[a-z]+",
    "CheAB": r"Che[AB]\d+[a-z]+",
}
# Genes whose symbol does not show the family. The paper names all five. The gene
# called "Csp" is not listed: it is cysteine string protein, not a chemosensory one.
SPECIAL = {"lush": "Obp", "a10": "Csp", "CG30172": "Csp", "PebIII": "Csp", "Phk-3": "Csp"}
PAPER_COUNTS = {"Obp": 51, "Or": 48, "Gr": 45, "Ir": 34, "CheAB": 20, "Csp": 4}


def family_of(symbol: str) -> str | None:
    if symbol in SPECIAL:
        return SPECIAL[symbol]
    for family, pattern in PATTERNS.items():
        if re.fullmatch(pattern, symbol):
            return family
    return None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orthologs", type=Path,
                        default=Path("data/reference/all_3spe-exist+noDup_paper1.csv"))
    parser.add_argument("--output", type=Path,
                        default=Path("data/metadata/chemosensory_orthologs.tsv"))
    args = parser.parse_args()

    with args.orthologs.open(encoding="utf-8-sig", newline="") as handle:
        symbols = [row["#gene"].strip() for row in csv.DictReader(handle)]
    genes = [(symbol, family_of(symbol)) for symbol in symbols if family_of(symbol)]
    counts = dict(Counter(family for _, family in genes))
    if counts != PAPER_COUNTS:
        print(f"Family counts {counts} differ from the paper {PAPER_COUNTS}", file=sys.stderr)
        return 1

    genes.sort(key=lambda gene: (list(PAPER_COUNTS).index(gene[1]), gene[0]))
    with args.output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["ortholog_id", "family"])
        writer.writerows(genes)
    print(f"Wrote {len(genes)} genes to {args.output}: {counts}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
