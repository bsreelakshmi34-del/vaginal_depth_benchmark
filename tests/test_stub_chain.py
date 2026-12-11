"""Run the pipeline's Python steps the way `-profile test -stub` does.

This mirrors the stub run end to end without Nextflow: synthetic Bracken
tables -> bracken_to_valencia.py -> stand-in VALENCIA -> compare_depths.py.
It also checks the committed test data and samplesheets.
"""

import csv
import gzip
import subprocess
import sys

import pandas as pd

from conftest import ROOT

SAMPLESHEET_COLUMNS = ["sample", "run_accession", "bioproject", "fastq_1_url", "fastq_2_url"]


def run(*args):
    return subprocess.run([sys.executable, *map(str, args)], check=True,
                          capture_output=True, text=True)


def test_samplesheet_headers():
    for path in (ROOT / "assets" / "samplesheet.csv", ROOT / "tests" / "data" / "samplesheet_test.csv"):
        with open(path, newline="") as handle:
            assert next(csv.reader(handle)) == SAMPLESHEET_COLUMNS, path


def test_test_reads_are_paired_fastq():
    with open(ROOT / "tests" / "data" / "samplesheet_test.csv", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 2
    for row in rows:
        names = []
        for col in ("fastq_1_url", "fastq_2_url"):
            path = ROOT / "tests" / "data" / row[col]
            with gzip.open(path, "rt") as handle:
                lines = handle.read().splitlines()
            assert len(lines) == 4 * 1000
            assert all(line.startswith("@") for line in lines[0::4])
            assert all(line == "+" for line in lines[2::4])
            assert all(len(s) == len(q) for s, q in zip(lines[1::4], lines[3::4]))
            names.append([line.split()[0] for line in lines[0::4]])
        assert names[0] == names[1], "R1/R2 read names must match"


def test_stub_chain(tmp_path):
    helpers = ROOT / "tests" / "helpers"
    bracken = []
    for sample in ("SYN01", "SYN02"):
        for depth, seeds in (("full", [0]), ("100", [1, 2]), ("250", [1, 2]), ("500", [1, 2])):
            for seed in seeds:
                out = tmp_path / f"{sample}__{depth}__s{seed}.bracken"
                run(helpers / "stub_bracken.py", "--sample", sample, "--depth", depth,
                    "--seed", seed, "--full-depth", 800, "--out", out)
                bracken.append(out)

    # The stub is deterministic
    again = tmp_path / "again.bracken"
    run(helpers / "stub_bracken.py", "--sample", "SYN01", "--depth", "100", "--seed", 1,
        "--full-depth", 800, "--out", again)
    assert again.read_text() == (tmp_path / "SYN01__100__s1.bracken").read_text()

    vin = tmp_path / "valencia_input.csv"
    run(ROOT / "bin" / "bracken_to_valencia.py", "-i", *bracken, "-o", vin)
    run(helpers / "fake_valencia.py", "-ref", "none", "-i", vin, "-o", tmp_path / "valencia_run")
    vout = tmp_path / "valencia_run.csv"
    calls = pd.read_csv(vout)
    assert {"sampleID", "read_count", "subCST", "score", "CST"} <= set(calls.columns)
    assert len(calls) == len(bracken)

    outdir = tmp_path / "comparison"
    run(ROOT / "bin" / "compare_depths.py", "--bracken", *bracken, "--valencia", vout,
        "--outdir", outdir)
    tidy = pd.read_csv(outdir / "depth_comparison.csv")
    assert len(tidy) == 2 * 3 * 2
    assert set(tidy["depth"]) == {100, 250, 500}
    assert tidy["bray_curtis"].between(0, 1).all()
    assert tidy["species_recall"].between(0, 1).all()
    assert tidy["cst_agree"].isin([0, 1]).all()
    assert (outdir / "metrics_vs_depth.png").exists()
