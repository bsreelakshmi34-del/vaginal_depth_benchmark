#!/usr/bin/env python3
"""Write the tiny synthetic paired-end FASTQs used by the test profile.

The reads are random sequence (seeded, so the files are reproducible). They
exercise the pipeline's plumbing; they are not expected to classify to any
real taxon. Run from the repository root:

    python tests/helpers/make_synthetic_reads.py --outdir tests/data
"""

from __future__ import annotations

import argparse
import gzip
import random
from pathlib import Path


def write_pair(outdir: Path, sample: str, n_pairs: int, read_len: int, seed: int) -> None:
    rng = random.Random(seed)
    # A fixed mtime keeps the gzip bytes identical between runs.
    paths = [outdir / f"{sample}_R{i}.fastq.gz" for i in (1, 2)]
    handles = [gzip.GzipFile(p, "wb", mtime=0) for p in paths]
    try:
        for n in range(n_pairs):
            for mate, handle in enumerate(handles, start=1):
                seq = "".join(rng.choice("ACGT") for _ in range(read_len))
                qual = "".join(rng.choice("?@ABCDEFGHI") for _ in range(read_len))
                handle.write(f"@{sample}.{n + 1} {mate}:N:0:SYNTH\n{seq}\n+\n{qual}\n".encode())
    finally:
        for handle in handles:
            handle.close()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--outdir", type=Path, default=Path("tests/data"))
    parser.add_argument("--pairs", type=int, default=1000)
    parser.add_argument("--read-len", type=int, default=100)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    for i, sample in enumerate(("SYN01", "SYN02"), start=1):
        write_pair(args.outdir, sample, args.pairs, args.read_len, seed=i)


if __name__ == "__main__":
    main()
