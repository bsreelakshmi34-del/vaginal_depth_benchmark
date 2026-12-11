#!/usr/bin/env python3
"""Pick a reproducible subset of samples for the depth benchmark.

Samples are chosen from a samplesheet using ENA run metadata (read counts):

1. Samples listed with ``--include`` (e.g. ones already processed) are
   always kept.
2. The remaining samples must have at least ``--min-pairs`` read pairs, so
   that every subsampling depth can be reached and every depth is averaged
   over the same samples. The default (2.5M) leaves a margin above the
   largest default depth (2M) for reads lost in QC and host removal.
   ENA's ``read_count`` is the number of read pairs for some projects and
   the number of reads (both mates) for others: compare it with the
   ``read_pairs_raw`` the pipeline reports for one run, and pass
   ``--count-unit reads`` if ENA's number is twice as large.
3. Eligible samples are sorted by read count and split into equal-sized
   bins, one per sample still to pick; one sample is drawn from each bin
   (seeded), so the subset spans the whole range of sequencing depths.

Get the metadata with (replace the project accession):

    curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB51898&result=read_run&fields=run_accession,read_count,base_count&format=tsv" > assets/ena_runs.tsv

Then:

    select_subset.py --samplesheet assets/samplesheet_full.csv \\
        --metadata assets/ena_runs.tsv --n 25 \\
        --include assets/samplesheet_first5.csv \\
        --output assets/samplesheet_subset.csv
"""

from __future__ import annotations

import argparse
import csv
import random
import sys
from pathlib import Path


def read_samplesheet(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f"{path} is empty")
        rows = [row for row in reader if any((v or "").strip() for v in row.values())]
        return list(reader.fieldnames), rows


def read_counts(path: Path, unit: str = "pairs") -> dict[str, int]:
    """run_accession -> read pairs, from an ENA filereport TSV's read_count.

    ``unit`` says what read_count counts: "pairs", or "reads" (both mates,
    halved here).
    """
    counts: dict[str, int] = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or not {"run_accession", "read_count"} <= set(reader.fieldnames):
            raise ValueError(f"{path}: needs 'run_accession' and 'read_count' columns")
        for row in reader:
            value = (row["read_count"] or "").strip()
            if value:
                n = int(value)
                counts[row["run_accession"].strip()] = n // 2 if unit == "reads" else n
    return counts


def bins(items: list, k: int) -> list[list]:
    """Split a list into k contiguous, nearly equal parts (like numpy.array_split)."""
    size, extra = divmod(len(items), k)
    out, start = [], 0
    for i in range(k):
        end = start + size + (1 if i < extra else 0)
        out.append(items[start:end])
        start = end
    return out


def select(
    rows: list[dict[str, str]],
    counts: dict[str, int],
    n: int,
    min_pairs: int,
    include: set[str],
    seed: int,
) -> tuple[list[dict[str, str]], dict[str, str]]:
    """Return (selected rows in samplesheet order, reason per selected sample)."""
    reasons: dict[str, str] = {}
    for row in rows:
        if row["sample"] in include:
            reasons[row["sample"]] = "included"
    missing = include - set(reasons)
    if missing:
        print(f"WARNING: --include samples not in the samplesheet: {', '.join(sorted(missing))}",
              file=sys.stderr)

    eligible = [
        row for row in rows
        if row["sample"] not in reasons and counts.get(row["run_accession"], 0) >= min_pairs
    ]
    no_meta = [row["sample"] for row in rows if row["run_accession"] not in counts]
    if no_meta:
        print(f"WARNING: {len(no_meta)} samples have no ENA read count and were not considered",
              file=sys.stderr)

    k = max(0, n - len(reasons))
    if k > len(eligible):
        print(f"WARNING: only {len(eligible)} samples have >= {min_pairs} read pairs; "
              f"taking all of them ({len(reasons) + len(eligible)} in total, not {n})",
              file=sys.stderr)
        k = len(eligible)
    if k:
        rng = random.Random(seed)
        ranked = sorted(eligible, key=lambda r: (counts[r["run_accession"]], r["sample"]))
        for part in bins(ranked, k):
            pick = rng.choice(part)
            reasons[pick["sample"]] = "read-count bin"
    selected = [row for row in rows if row["sample"] in reasons]
    return selected, reasons


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Pick a reproducible subset of samples, "
                                                 "spread over sequencing depth.")
    parser.add_argument("--samplesheet", required=True, type=Path,
                        help="Full samplesheet (sample,run_accession,bioproject,fastq_1_url,fastq_2_url).")
    parser.add_argument("--metadata", required=True, type=Path,
                        help="ENA filereport TSV with run_accession and read_count.")
    parser.add_argument("--n", type=int, default=25, help="Samples in the subset (default 25).")
    parser.add_argument("--min-pairs", type=int, default=2_500_000,
                        help="Minimum ENA read count (read pairs) for a sample to be eligible "
                             "(default 2,500,000).")
    parser.add_argument("--count-unit", choices=["pairs", "reads"], default="pairs",
                        help="What ENA's read_count counts in this project: read pairs, or reads "
                             "(both mates; halved). Check against the pipeline's read_pairs_raw "
                             "for one run (default: pairs).")
    parser.add_argument("--include", type=Path, default=None,
                        help="Samplesheet whose samples are always kept (e.g. already processed).")
    parser.add_argument("--seed", type=int, default=1, help="Random seed (default 1).")
    parser.add_argument("--output", required=True, type=Path, help="Output samplesheet.")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    header, rows = read_samplesheet(args.samplesheet)
    counts = read_counts(args.metadata, args.count_unit)
    include: set[str] = set()
    if args.include:
        include = {row["sample"] for row in read_samplesheet(args.include)[1]}
    selected, reasons = select(rows, counts, args.n, args.min_pairs, include, args.seed)

    with open(args.output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header)
        writer.writeheader()
        writer.writerows(selected)

    log = args.output.with_suffix(".selection.tsv")
    with open(log, "w") as handle:
        handle.write("sample\trun_accession\tread_pairs\treason\n")
        for row in sorted(selected, key=lambda r: counts.get(r["run_accession"], 0)):
            handle.write(f"{row['sample']}\t{row['run_accession']}\t"
                         f"{counts.get(row['run_accession'], 'NA')}\t"
                         f"{reasons[row['sample']].replace(' ', '_')}\n")

    pairs = sorted(counts.get(r["run_accession"], 0) for r in rows)
    if pairs:
        print("Read pairs per sample: " + ", ".join(
            f">= {t:,}: {sum(p >= t for p in pairs)}"
            for t in (50_000, 100_000, 250_000, 500_000, 1_000_000, 2_000_000)), file=sys.stderr)
    eligible_total = sum(1 for r in rows if counts.get(r["run_accession"], 0) >= args.min_pairs)
    print(f"{len(rows)} samples in {args.samplesheet}; {eligible_total} with >= {args.min_pairs} "
          f"read pairs; selected {len(selected)} -> {args.output} (details: {log})",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
