#!/usr/bin/env python3
"""Convert Bracken species-level output to the VALENCIA input format.

VALENCIA (France et al. 2020, Microbiome) expects a CSV with one row per
sample: the first two columns are ``sampleID`` and ``read_count``; every
further column is a taxon with its read count. Taxon names follow the
VALENCIA reference centroids: species as ``Genus_species`` (for example
``Lactobacillus_crispatus``) and higher ranks with a rank prefix
(``g_Prevotella``).

The VALENCIA centroids were built from 16S rRNA amplicon data and use older
taxonomy, whereas Kraken2/Bracken with the Standard database use current NCBI
names. This script therefore

1. renames known synonyms (for example ``Fannyhessea vaginae`` ->
   ``Atopobium_vaginae``),
2. if a reference centroid file is given (``--reference``), keeps a species
   only when the reference has a column for it, otherwise adds its reads to
   the matching genus column (``g_<Genus>``) when the reference has one. Taxa
   the reference does not know are kept as their own columns: VALENCIA ignores
   them for the similarity, but they still count in ``read_count``.

``read_count`` is the total of Bracken's ``new_est_reads`` over all species
in the sample, so the relative abundances VALENCIA computes are fractions of
all species-level reads.

Sample IDs are taken from the Bracken file name: everything before the first
``.bracken`` / ``.breport`` / ``.tsv`` / ``.txt`` suffix.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import OrderedDict
from pathlib import Path

BRACKEN_COLUMNS = (
    "name",
    "taxonomy_id",
    "taxonomy_lvl",
    "kraken_assigned_reads",
    "added_reads",
    "new_est_reads",
    "fraction_total_reads",
)

# Current NCBI name -> candidate VALENCIA column names, in order of
# preference. With a reference, the first candidate present in it is used;
# without one, the first candidate is used.
DEFAULT_SYNONYMS: dict[str, list[str]] = {
    "Fannyhessea vaginae": ["Atopobium_vaginae"],
    "Candidatus Lachnocurva vaginae": [
        "BVAB1",
        "Lachnospiraceae_BVAB1",
        "Ca._Lachnocurva_vaginae",
        "Candidatus_Lachnocurva_vaginae",
    ],
    # The 16S-derived centroids cannot split Gardnerella into the newer
    # species, so they are all counted as Gardnerella vaginalis.
    "Gardnerella leopoldii": ["Gardnerella_vaginalis"],
    "Gardnerella piotii": ["Gardnerella_vaginalis"],
    "Gardnerella swidsinskii": ["Gardnerella_vaginalis"],
    "Gardnerella greenwoodii": ["Gardnerella_vaginalis"],
    "Gardnerella pickettii": ["Gardnerella_vaginalis"],
}

_SUFFIXES = (".bracken", ".breport", ".tsv", ".txt")


def clean_name(name: str) -> str:
    """Turn a taxon name into a VALENCIA-style column name.

    >>> clean_name("Lactobacillus crispatus")
    'Lactobacillus_crispatus'
    >>> clean_name("[Eubacterium] siraeum")
    'Eubacterium_siraeum'
    """
    name = name.strip().replace("[", "").replace("]", "")
    name = re.sub(r"\s+", "_", name)
    return name


def genus_of(name: str) -> str:
    """Return the genus of a binomial, skipping a leading 'Candidatus'."""
    parts = name.replace("[", "").replace("]", "").split()
    if not parts:
        return ""
    if parts[0] == "Candidatus" and len(parts) > 1:
        return parts[1]
    return parts[0]


def sample_id_from_path(path: Path) -> str:
    name = path.name
    for suffix in _SUFFIXES:
        idx = name.find(suffix)
        if idx > 0:
            return name[:idx]
    return path.stem


def read_bracken(path: Path) -> "OrderedDict[str, float]":
    """Read a Bracken output table into {species name: new_est_reads}.

    Only species-level rows (taxonomy_lvl == 'S') are kept. A file with a
    header but no rows gives an empty dict.
    """
    counts: "OrderedDict[str, float]" = OrderedDict()
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            return counts
        missing = {"name", "new_est_reads"} - set(reader.fieldnames)
        if missing:
            raise ValueError(
                f"{path}: not a Bracken output table (missing columns: "
                f"{', '.join(sorted(missing))})"
            )
        for row in reader:
            level = (row.get("taxonomy_lvl") or "S").strip()
            if level != "S":
                continue
            reads = float(row["new_est_reads"] or 0)
            name = row["name"].strip()
            counts[name] = counts.get(name, 0.0) + reads
    return counts


def read_reference_taxa(path: Path) -> set[str]:
    """Return the taxon columns of a VALENCIA centroid file."""
    with open(path, newline="") as handle:
        header = next(csv.reader(handle))
    return {col.strip() for col in header[1:] if col.strip()}


def read_synonyms(path: Path) -> dict[str, list[str]]:
    """Read a two-column TSV: NCBI name <tab> VALENCIA column name.

    A name may appear on several lines to give several candidates.
    Lines starting with '#' are ignored.
    """
    synonyms: dict[str, list[str]] = {}
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                raise ValueError(f"{path}: expected two tab-separated columns: {line!r}")
            synonyms.setdefault(fields[0].strip(), []).append(fields[1].strip())
    return synonyms


def map_taxon(
    name: str,
    reference: set[str] | None,
    synonyms: dict[str, list[str]],
) -> str:
    """Map one Bracken species name to a VALENCIA column name."""
    candidates = list(synonyms.get(name, [])) + [clean_name(name)]
    if reference is None:
        return candidates[0]
    for cand in candidates:
        if cand in reference:
            return cand
    genus_col = f"g_{clean_name(genus_of(name))}"
    if genus_col in reference:
        return genus_col
    return candidates[0]


def convert(
    bracken_files: list[Path],
    reference: set[str] | None = None,
    synonyms: dict[str, list[str]] | None = None,
    min_reads: float = 0,
) -> tuple[list[str], list["OrderedDict[str, float]"], list[str]]:
    """Build VALENCIA rows from Bracken files.

    Returns (taxon columns, rows, skipped sample IDs). Samples with no
    species-level reads are skipped, since VALENCIA divides by read_count.
    """
    if synonyms is None:
        synonyms = DEFAULT_SYNONYMS
    rows: list["OrderedDict[str, float]"] = []
    skipped: list[str] = []
    taxa_totals: dict[str, float] = {}
    seen_ids: set[str] = set()
    for path in bracken_files:
        sample_id = sample_id_from_path(path)
        if sample_id in seen_ids:
            raise ValueError(f"duplicate sample ID {sample_id!r} (from {path})")
        seen_ids.add(sample_id)
        counts = read_bracken(path)
        total = sum(counts.values())
        if total <= 0:
            skipped.append(sample_id)
            continue
        mapped: "OrderedDict[str, float]" = OrderedDict()
        for name, reads in counts.items():
            if reads < min_reads or reads <= 0:
                continue
            col = map_taxon(name, reference, synonyms)
            mapped[col] = mapped.get(col, 0.0) + reads
        for col, reads in mapped.items():
            taxa_totals[col] = taxa_totals.get(col, 0.0) + reads
        row: "OrderedDict[str, float]" = OrderedDict()
        row["sampleID"] = sample_id  # type: ignore[assignment]
        row["read_count"] = total
        row.update(mapped)
        rows.append(row)
    # Most abundant taxa first, ties by name, for a readable table.
    taxa = sorted(taxa_totals, key=lambda t: (-taxa_totals[t], t))
    return taxa, rows, skipped


def _fmt(value: float) -> str:
    if float(value).is_integer():
        return str(int(value))
    return f"{value:.2f}"


def write_valencia(path: Path, taxa: list[str], rows: list["OrderedDict[str, float]"]) -> None:
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["sampleID", "read_count", *taxa])
        for row in rows:
            writer.writerow(
                [row["sampleID"], _fmt(row["read_count"])]
                + [_fmt(row.get(t, 0.0)) for t in taxa]
            )


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Convert Bracken species-level output files to one VALENCIA input CSV.",
    )
    parser.add_argument(
        "-i",
        "--input",
        nargs="+",
        required=True,
        type=Path,
        help="Bracken output files (sample ID = file name before .bracken/.tsv/.txt).",
    )
    parser.add_argument("-o", "--output", required=True, type=Path, help="Output CSV for VALENCIA.")
    parser.add_argument(
        "-r",
        "--reference",
        type=Path,
        default=None,
        help="VALENCIA centroid CSV (e.g. CST_centroids_012920.csv). If given, taxa "
        "missing from it are rolled up to their genus column (g_<Genus>) when it exists.",
    )
    parser.add_argument(
        "-s",
        "--synonyms",
        type=Path,
        default=None,
        help="Optional TSV of extra synonyms (NCBI name <tab> VALENCIA name). "
        "Adds to the built-in list; entries here are tried first.",
    )
    parser.add_argument(
        "--min-reads",
        type=float,
        default=0,
        help="Drop taxa with fewer estimated reads than this in a sample (default 0). "
        "Dropped reads still count in read_count.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    synonyms = {k: list(v) for k, v in DEFAULT_SYNONYMS.items()}
    if args.synonyms:
        for name, cands in read_synonyms(args.synonyms).items():
            synonyms[name] = cands + [c for c in synonyms.get(name, []) if c not in cands]
    reference = read_reference_taxa(args.reference) if args.reference else None
    taxa, rows, skipped = convert(args.input, reference, synonyms, args.min_reads)
    for sample_id in skipped:
        print(f"WARNING: {sample_id}: no species-level reads, left out of VALENCIA input",
              file=sys.stderr)
    write_valencia(args.output, taxa, rows)
    print(f"Wrote {len(rows)} samples x {len(taxa)} taxa to {args.output}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
