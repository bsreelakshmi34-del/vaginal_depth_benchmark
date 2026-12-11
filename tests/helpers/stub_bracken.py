#!/usr/bin/env python3
"""Write a synthetic Bracken species table for `-stub` runs.

Each sample gets a fixed random vaginal community (seeded by its name); each
profile is a multinomial draw from it, so low depths lose rare species and
drift from the full-depth profile, as real subsamples do. Standard library
only, so it runs in any environment. Used only by the
stub blocks of the KRAKEN2 / BRACKEN processes, never in a real run.
"""

from __future__ import annotations

import argparse
import random
import zlib
from collections import Counter

SPECIES = [
    ("Lactobacillus crispatus", 47770),
    ("Lactobacillus iners", 147802),
    ("Lactobacillus gasseri", 1596),
    ("Lactobacillus jensenii", 109790),
    ("Gardnerella vaginalis", 2702),
    ("Fannyhessea vaginae", 82135),
    ("Prevotella bivia", 28125),
    ("Sneathia amnii", 187101),
    ("Megasphaera lornae", 1871339),
    ("Streptococcus agalactiae", 1311),
    ("Ureaplasma parvum", 134821),
    ("Bifidobacterium breve", 1685),
    ("Mobiluncus mulieris", 2052),
    ("Aerococcus christensenii", 87541),
]

HEADER = ("name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\t"
          "added_reads\tnew_est_reads\tfraction_total_reads")


def community(sample: str) -> list[float]:
    """Dirichlet draw with one dominant taxon among the first five."""
    rng = random.Random(zlib.crc32(sample.encode()))
    alpha = [0.15] * len(SPECIES)
    alpha[rng.randrange(5)] = 4.0
    draws = [rng.gammavariate(a, 1.0) for a in alpha]
    total = sum(draws)
    return [d / total for d in draws]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--sample", required=True)
    parser.add_argument("--depth", required=True, help="read pairs, or 'full'")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--full-depth", type=int, default=3_000_000,
                        help="nominal read pairs at full depth")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    depth = args.full_depth if args.depth == "full" else int(args.depth)
    rng = random.Random(zlib.crc32(f"{args.sample}|{args.depth}|{args.seed}".encode()))
    picks = Counter(rng.choices(range(len(SPECIES)), community(args.sample), k=int(depth * 0.6)))
    reads = [picks.get(i, 0) for i in range(len(SPECIES))]
    total = sum(reads)
    with open(args.out, "w") as handle:
        handle.write(HEADER + "\n")
        for (name, taxid), n in zip(SPECIES, reads):
            if n == 0:
                continue
            kraken = int(n * 0.7)
            handle.write(f"{name}\t{taxid}\tS\t{kraken}\t{n - kraken}\t{n}\t{n / total:.5f}\n")


if __name__ == "__main__":
    main()
