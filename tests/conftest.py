import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for sub in ("bin", "tests/helpers"):
    path = str(ROOT / sub)
    if path not in sys.path:
        sys.path.insert(0, path)

HEADER = ("name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\t"
          "added_reads\tnew_est_reads\tfraction_total_reads\n")


def write_bracken(path: Path, rows: dict[str, float], level: str = "S") -> Path:
    """Write a minimal Bracken table {species name: new_est_reads}."""
    total = sum(rows.values()) or 1
    with open(path, "w") as handle:
        handle.write(HEADER)
        for i, (name, reads) in enumerate(rows.items(), start=1):
            handle.write(f"{name}\t{i}\t{level}\t{reads}\t0\t{reads}\t{reads / total:.5f}\n")
    return path
