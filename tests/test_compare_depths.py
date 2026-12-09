import math
import subprocess
import sys

import pandas as pd
import pytest

import compare_depths as cd
from conftest import ROOT, write_bracken

SCRIPT = ROOT / "bin" / "compare_depths.py"


def series(d):
    return pd.Series(d, dtype=float)


@pytest.mark.parametrize(
    "pid, expected",
    [
        ("HV01__50000__s2", ("HV01", "50000", 2)),
        ("HV01__full__s0", ("HV01", "full", 0)),
        ("my_sample.1__1000000__s3", ("my_sample.1", "1000000", 3)),
    ],
)
def test_parse_profile_id(pid, expected):
    assert cd.parse_profile_id(pid) == expected


@pytest.mark.parametrize("pid", ["HV01", "HV01__50k__s1", "HV01__50000__1", "__full__s0"])
def test_parse_profile_id_rejects_bad_ids(pid):
    with pytest.raises(ValueError):
        cd.parse_profile_id(pid)


def test_bray_curtis():
    a = series({"x": 0.5, "y": 0.5})
    assert cd.bray_curtis(a, a) == 0
    assert cd.bray_curtis(a, series({"z": 1.0})) == 1
    # |0.5-0.25| + |0.5-0.75| = 0.5 ; sum = 2 -> 0.25
    assert cd.bray_curtis(a, series({"x": 0.25, "y": 0.75})) == pytest.approx(0.25)
    assert math.isnan(cd.bray_curtis(series({}), series({})))


def test_species_recall_uses_full_depth_threshold():
    full = series({"a": 0.6, "b": 0.3, "c": 0.0995, "d": 0.0005})
    sub = series({"a": 0.7, "c": 0.3})
    # Present at full depth (>= 0.001): a, b, c ; detected: a, c
    assert cd.species_recall(full, sub, 0.001) == pytest.approx(2 / 3)
    assert cd.species_recall(full, sub, 0.0) == pytest.approx(2 / 4)
    assert math.isnan(cd.species_recall(series({}), sub, 0.001))


def test_lactobacillus_abundance():
    import re
    rel = series({"Lactobacillus crispatus": 0.5, "Lactobacillus iners": 0.2,
                  "Limosilactobacillus reuteri": 0.1, "Gardnerella vaginalis": 0.2})
    assert cd.lactobacillus_abundance(rel, re.compile(r"^Lactobacillus\b")) == pytest.approx(0.7)
    assert cd.lactobacillus_abundance(rel, re.compile(r"lactobacillus", re.I)) == pytest.approx(0.8)
    assert math.isnan(cd.lactobacillus_abundance(series({}), re.compile("x")))


def make_inputs():
    profiles = {
        "A__full__s0": series({"Lactobacillus crispatus": 900, "Gardnerella vaginalis": 90,
                               "Sneathia amnii": 10}),
        "A__1000__s1": series({"Lactobacillus crispatus": 95, "Gardnerella vaginalis": 5}),
        "A__1000__s2": series({"Gardnerella vaginalis": 60, "Lactobacillus crispatus": 40}),
        "B__full__s0": series({"Lactobacillus iners": 500, "Prevotella bivia": 500}),
        "B__1000__s1": series({}),
    }
    valencia = pd.DataFrame(
        {"CST": ["I", "I", "IV", "III"], "subCST": ["I-A", "I-B", "IV-B", "III-B"]},
        index=["A__full__s0", "A__1000__s1", "A__1000__s2", "B__full__s0"],
    )
    return profiles, valencia


def test_compare_metrics():
    profiles, valencia = make_inputs()
    tidy, full = cd.compare(profiles, valencia, min_abundance=0.001)
    assert list(tidy.columns) == cd.TIDY_COLUMNS
    assert len(tidy) == 3
    a1 = tidy[(tidy["sample"] == "A") & (tidy["seed"] == 1)].iloc[0]
    assert a1["depth"] == 1000
    assert a1["cst_agree"] == 1.0
    assert a1["subcst_agree"] == 0.0
    assert a1["species_recall"] == pytest.approx(2 / 3)
    assert a1["lactobacillus_full"] == pytest.approx(0.9)
    assert a1["lactobacillus_sub"] == pytest.approx(0.95)
    assert a1["lactobacillus_error"] == pytest.approx(0.05)
    assert a1["lactobacillus_abs_error"] == pytest.approx(0.05)
    # BC on relative abundances: |0.9-0.95| + |0.09-0.05| + |0.01-0| = 0.1 ; /2
    assert a1["bray_curtis"] == pytest.approx(0.05)
    a2 = tidy[(tidy["sample"] == "A") & (tidy["seed"] == 2)].iloc[0]
    assert a2["cst_agree"] == 0.0
    assert a2["lactobacillus_error"] == pytest.approx(-0.5)
    # Empty subsample, no VALENCIA call: metrics are NaN, not errors
    b = tidy[tidy["sample"] == "B"].iloc[0]
    assert math.isnan(b["cst_agree"])
    assert b["species_recall"] == 0.0
    assert math.isnan(b["bray_curtis"]) or b["bray_curtis"] == 1.0
    assert set(full["sample"]) == {"A", "B"}
    assert full.set_index("sample").loc["A", "cst"] == "I"


def test_compare_skips_samples_without_full_depth(capsys):
    profiles = {"C__1000__s1": series({"Lactobacillus iners": 10})}
    tidy, full = cd.compare(profiles, None)
    assert tidy.empty and full.empty
    assert "no full-depth profile" in capsys.readouterr().err


def test_summarise():
    profiles, valencia = make_inputs()
    tidy, _ = cd.compare(profiles, valencia)
    summary = cd.summarise(tidy)
    assert list(summary["depth"]) == [1000]
    row = summary.iloc[0]
    assert row["n_samples"] == 2
    assert row["n_subsamples"] == 3
    assert row["cst_agree_mean"] == pytest.approx(0.5)  # NaN for B is ignored
    assert cd.summarise(tidy.iloc[0:0]).empty


def test_depth_label():
    assert cd._depth_label(50000) == "50k"
    assert cd._depth_label(2000000) == "2M"
    assert cd._depth_label(250) == "250"


def test_cli_end_to_end(tmp_path):
    bdir = tmp_path / "bracken"
    bdir.mkdir()
    write_bracken(bdir / "A__full__s0.bracken", {"Lactobacillus crispatus": 900, "Gardnerella vaginalis": 100})
    write_bracken(bdir / "A__500__s1.bracken", {"Lactobacillus crispatus": 280, "Gardnerella vaginalis": 20})
    write_bracken(bdir / "A__500__s2.bracken", {"Lactobacillus crispatus": 270, "Gardnerella vaginalis": 30})
    write_bracken(bdir / "A__100__s1.bracken", {"Lactobacillus crispatus": 60})
    valencia = tmp_path / "valencia_output.csv"
    valencia.write_text(
        "sampleID,read_count,Lactobacillus_crispatus,subCST,score,CST\n"
        "A__full__s0,1000,900,I-A,0.9,I\n"
        "A__500__s1,300,280,I-A,0.9,I\n"
        "A__500__s2,300,270,I-A,0.9,I\n"
        "A__100__s1,60,60,I-A,1.0,I\n"
    )
    host = tmp_path / "A.host_stats.tsv"
    host.write_text(
        "sample\trun_accession\tbioproject\tread_pairs_raw\tread_pairs_qc\t"
        "read_pairs_microbial\tread_pairs_host\thost_fraction\n"
        "A\tSRR1\tPRJ1\t10000\t9000\t1000\t8000\t0.888889\n"
    )
    out = tmp_path / "out"
    subprocess.run(
        [sys.executable, str(SCRIPT), "--bracken", *map(str, sorted(bdir.iterdir())),
         "--valencia", str(valencia), "--host-stats", str(host), "--outdir", str(out)],
        check=True, capture_output=True, text=True,
    )
    for name in ("depth_comparison.csv", "depth_summary.csv", "full_depth_profiles.csv",
                 "host_stats.csv", "metrics_vs_depth.png", "metrics_vs_depth.pdf",
                 "cst_agreement_heatmap.png", "host_fraction.png"):
        assert (out / name).stat().st_size > 0, name
    tidy = pd.read_csv(out / "depth_comparison.csv")
    assert len(tidy) == 3
    assert tidy["cst_agree"].eq(1).all()
    assert tidy["host_fraction"].round(3).eq(0.889).all()
    assert list(tidy["depth"]) == [100, 500, 500]
    summary = pd.read_csv(out / "depth_summary.csv")
    assert list(summary["depth"]) == [100, 500]


def test_cli_without_valencia_or_plots(tmp_path):
    write_bracken(tmp_path / "A__full__s0.bracken", {"Lactobacillus iners": 10})
    write_bracken(tmp_path / "A__5__s1.bracken", {"Lactobacillus iners": 5})
    out = tmp_path / "out"
    subprocess.run(
        [sys.executable, str(SCRIPT), "-b", str(tmp_path / "A__full__s0.bracken"),
         str(tmp_path / "A__5__s1.bracken"), "-o", str(out), "--no-plots"],
        check=True, capture_output=True, text=True,
    )
    tidy = pd.read_csv(out / "depth_comparison.csv")
    assert tidy.loc[0, "bray_curtis"] == 0
    assert not list(out.glob("*.png"))


def test_cli_with_empty_valencia_output(tmp_path):
    """The pipeline writes a header-only VALENCIA output when it skips VALENCIA."""
    write_bracken(tmp_path / "A__full__s0.bracken", {})
    write_bracken(tmp_path / "A__5__s1.bracken", {})
    valencia = tmp_path / "valencia_output.csv"
    valencia.write_text("sampleID,read_count,subCST,score,CST\n")
    out = tmp_path / "out"
    subprocess.run(
        [sys.executable, str(SCRIPT), "-b", str(tmp_path / "A__full__s0.bracken"),
         str(tmp_path / "A__5__s1.bracken"), "-v", str(valencia), "-o", str(out)],
        check=True, capture_output=True, text=True,
    )
    tidy = pd.read_csv(out / "depth_comparison.csv")
    assert len(tidy) == 1
    assert tidy["cst_full"].isna().all() and tidy["cst_agree"].isna().all()


def test_human_reads_dropped_from_profiles(tmp_path):
    path = write_bracken(tmp_path / "A__full__s0.bracken",
                         {"Lactobacillus crispatus": 80, "Homo sapiens": 900, "Gardnerella vaginalis": 20})
    counts = cd.read_bracken_counts(path)
    assert "Homo sapiens" not in counts.index
    assert counts.sum() == 100
    assert "Homo sapiens" in cd.read_bracken_counts(path, exclude=()).index
