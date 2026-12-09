import csv
import subprocess
import sys

import select_subset as ss
from conftest import ROOT

SCRIPT = ROOT / "bin" / "select_subset.py"
HEADER = "sample,run_accession,bioproject,fastq_1_url,fastq_2_url\n"


def make_inputs(tmp_path, n=40):
    sheet = tmp_path / "full.csv"
    meta = tmp_path / "ena.tsv"
    lines = [HEADER]
    meta_lines = ["run_accession\tread_count\tbase_count\n"]
    for i in range(n):
        run = f"ERR{i:04d}"
        lines.append(f"{run},{run},PRJ,u{i}_1,u{i}_2\n")
        meta_lines.append(f"{run}\t{(i + 1) * 250_000}\t0\n")  # 250k .. 10M pairs
    sheet.write_text("".join(lines))
    meta.write_text("".join(meta_lines))
    return sheet, meta


def test_bins_split_evenly():
    parts = ss.bins(list(range(10)), 3)
    assert [len(p) for p in parts] == [4, 3, 3]
    assert sum(parts, []) == list(range(10))


def test_select_spreads_over_depth_and_respects_min_pairs(tmp_path):
    sheet, meta = make_inputs(tmp_path)
    _, rows = ss.read_samplesheet(sheet)
    counts = ss.read_counts(meta)
    selected, reasons = ss.select(rows, counts, n=10, min_pairs=2_500_000, include=set(), seed=1)
    assert len(selected) == 10
    picked = sorted(counts[r["run_accession"]] for r in selected)
    assert picked[0] >= 2_500_000
    # One per bin: spans low and high ends of the eligible range
    assert picked[0] < 3_500_000 and picked[-1] > 9_000_000
    # Reproducible
    again, _ = ss.select(rows, counts, n=10, min_pairs=2_500_000, include=set(), seed=1)
    assert again == selected


def test_included_samples_kept_and_counted(tmp_path):
    sheet, meta = make_inputs(tmp_path)
    _, rows = ss.read_samplesheet(sheet)
    counts = ss.read_counts(meta)
    selected, reasons = ss.select(rows, counts, n=5, min_pairs=2_500_000,
                                  include={"ERR0000", "ERR0001"}, seed=1)
    assert len(selected) == 5
    assert reasons["ERR0000"] == reasons["ERR0001"] == "included"  # below min_pairs, kept anyway


def test_too_few_eligible(tmp_path, capsys):
    sheet, meta = make_inputs(tmp_path, n=12)  # 10 eligible at >= 750k
    _, rows = ss.read_samplesheet(sheet)
    counts = ss.read_counts(meta)
    selected, _ = ss.select(rows, counts, n=30, min_pairs=750_000, include=set(), seed=1)
    assert len(selected) == 10
    assert "only 10 samples" in capsys.readouterr().err


def test_cli(tmp_path):
    sheet, meta = make_inputs(tmp_path)
    include = tmp_path / "first.csv"
    include.write_text(HEADER + "ERR0003,ERR0003,PRJ,u3_1,u3_2\n")
    out = tmp_path / "subset.csv"
    subprocess.run([sys.executable, str(SCRIPT), "--samplesheet", str(sheet), "--metadata", str(meta),
                    "--n", "8", "--include", str(include), "--output", str(out)],
                   check=True, capture_output=True, text=True)
    with open(out, newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 8 and "ERR0003" in {r["sample"] for r in rows}
    log = (tmp_path / "subset.selection.tsv").read_text().splitlines()
    assert log[0] == "sample\trun_accession\tread_pairs\treason" and len(log) == 9


def test_count_unit_reads_halves(tmp_path):
    meta = tmp_path / "ena.tsv"
    meta.write_text("run_accession\tread_count\nERR1\t10762608\n")
    assert ss.read_counts(meta)["ERR1"] == 10762608
    assert ss.read_counts(meta, "reads")["ERR1"] == 5381304
