import csv
import subprocess
import sys

import pytest

import bracken_to_valencia as b2v
from conftest import ROOT, write_bracken

SCRIPT = ROOT / "bin" / "bracken_to_valencia.py"


def read_csv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


@pytest.mark.parametrize(
    "name, expected",
    [
        ("Lactobacillus crispatus", "Lactobacillus_crispatus"),
        ("[Eubacterium] siraeum", "Eubacterium_siraeum"),
        ("Candidatus  Lachnocurva vaginae", "Candidatus_Lachnocurva_vaginae"),
        ("Prevotella sp. ICM33", "Prevotella_sp._ICM33"),
    ],
)
def test_clean_name(name, expected):
    assert b2v.clean_name(name) == expected


def test_genus_of_skips_candidatus():
    assert b2v.genus_of("Lactobacillus iners") == "Lactobacillus"
    assert b2v.genus_of("Candidatus Lachnocurva vaginae") == "Lachnocurva"
    assert b2v.genus_of("") == ""


def test_sample_id_from_path(tmp_path):
    assert b2v.sample_id_from_path(tmp_path / "S1__50000__s1.bracken") == "S1__50000__s1"
    assert b2v.sample_id_from_path(tmp_path / "S1.bracken.tsv") == "S1"
    assert b2v.sample_id_from_path(tmp_path / "S1.txt") == "S1"


def test_map_taxon_without_reference_uses_synonyms():
    syn = b2v.DEFAULT_SYNONYMS
    assert b2v.map_taxon("Lactobacillus crispatus", None, syn) == "Lactobacillus_crispatus"
    assert b2v.map_taxon("Fannyhessea vaginae", None, syn) == "Atopobium_vaginae"
    assert b2v.map_taxon("Gardnerella swidsinskii", None, syn) == "Gardnerella_vaginalis"


def test_map_taxon_with_reference_rolls_up_to_genus():
    ref = {"Lactobacillus_crispatus", "g_Prevotella", "Atopobium_vaginae", "Lachnospiraceae_BVAB1"}
    syn = b2v.DEFAULT_SYNONYMS
    assert b2v.map_taxon("Lactobacillus crispatus", ref, syn) == "Lactobacillus_crispatus"
    # Not in the reference as a species, but its genus is
    assert b2v.map_taxon("Prevotella timonensis", ref, syn) == "g_Prevotella"
    # Synonym: first candidate present in the reference wins
    assert b2v.map_taxon("Candidatus Lachnocurva vaginae", ref, syn) == "Lachnospiraceae_BVAB1"
    assert b2v.map_taxon("Fannyhessea vaginae", ref, syn) == "Atopobium_vaginae"
    # Unknown to the reference at any level: kept as its own column
    assert b2v.map_taxon("Escherichia coli", ref, syn) == "Escherichia_coli"


def test_read_bracken_keeps_species_rows_only(tmp_path):
    path = tmp_path / "x.bracken"
    write_bracken(path, {"Lactobacillus crispatus": 90, "Gardnerella vaginalis": 10})
    with open(path, "a") as handle:
        handle.write("Lactobacillus\t1578\tG\t100\t0\t100\t1.0\n")
    counts = b2v.read_bracken(path)
    assert dict(counts) == {"Lactobacillus crispatus": 90.0, "Gardnerella vaginalis": 10.0}


def test_read_bracken_rejects_other_tables(tmp_path):
    path = tmp_path / "bad.bracken"
    path.write_text("a\tb\n1\t2\n")
    with pytest.raises(ValueError, match="not a Bracken output table"):
        b2v.read_bracken(path)


def test_convert_sums_synonyms_and_skips_empty(tmp_path):
    a = write_bracken(tmp_path / "A__full__s0.bracken", {
        "Lactobacillus iners": 60,
        "Gardnerella vaginalis": 20,
        "Gardnerella leopoldii": 15,
        "Fannyhessea vaginae": 5,
    })
    empty = write_bracken(tmp_path / "B__full__s0.bracken", {})
    taxa, rows, skipped = b2v.convert([a, empty])
    assert skipped == ["B__full__s0"]
    assert len(rows) == 1
    row = rows[0]
    assert row["sampleID"] == "A__full__s0"
    assert row["read_count"] == 100
    assert row["Gardnerella_vaginalis"] == 35
    assert row["Atopobium_vaginae"] == 5
    # Most abundant first
    assert taxa[0] == "Lactobacillus_iners"


def test_convert_rejects_duplicate_ids(tmp_path):
    (tmp_path / "x").mkdir()
    a = write_bracken(tmp_path / "S.bracken", {"Lactobacillus iners": 1})
    b = write_bracken(tmp_path / "x" / "S.bracken", {"Lactobacillus iners": 1})
    with pytest.raises(ValueError, match="duplicate"):
        b2v.convert([a, b])


def test_min_reads_drops_taxa_but_keeps_read_count(tmp_path):
    a = write_bracken(tmp_path / "A.bracken", {"Lactobacillus iners": 95, "Sneathia amnii": 5})
    taxa, rows, _ = b2v.convert([a], min_reads=10)
    assert taxa == ["Lactobacillus_iners"]
    assert rows[0]["read_count"] == 100


def test_cli_writes_valencia_csv(tmp_path):
    ref = tmp_path / "centroids.csv"
    ref.write_text("sub_CST,Lactobacillus_crispatus,Lactobacillus_iners,g_Prevotella\nI-A,0.9,0.1,0\n")
    syn = tmp_path / "syn.tsv"
    syn.write_text("# extra synonyms\nMy weird name\tLactobacillus_iners\n")
    write_bracken(tmp_path / "S1__full__s0.bracken", {
        "Lactobacillus crispatus": 80, "Prevotella bivia": 15, "My weird name": 5,
    })
    write_bracken(tmp_path / "S1__50000__s1.bracken", {"Lactobacillus crispatus": 50})
    out = tmp_path / "valencia_input.csv"
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "-i",
         str(tmp_path / "S1__full__s0.bracken"), str(tmp_path / "S1__50000__s1.bracken"),
         "-o", str(out), "-r", str(ref), "-s", str(syn)],
        capture_output=True, text=True, check=True,
    )
    assert "Wrote 2 samples" in result.stderr
    with open(out) as handle:
        header = handle.readline().strip().split(",")
    assert header[:2] == ["sampleID", "read_count"]
    rows = {r["sampleID"]: r for r in read_csv(out)}
    assert rows["S1__full__s0"]["read_count"] == "100"
    assert rows["S1__full__s0"]["Lactobacillus_crispatus"] == "80"
    assert rows["S1__full__s0"]["g_Prevotella"] == "15"
    assert rows["S1__full__s0"]["Lactobacillus_iners"] == "5"
    assert rows["S1__50000__s1"]["g_Prevotella"] == "0"


def test_cli_help():
    result = subprocess.run([sys.executable, str(SCRIPT), "--help"],
                            capture_output=True, text=True, check=True)
    assert "--reference" in result.stdout


@pytest.mark.parametrize("name", ["Gardnerella nova", "Gardnerella bivia", "Gardnerella sp. DNF01141"])
def test_all_gardnerella_counted_as_vaginalis(name):
    syn = b2v.DEFAULT_SYNONYMS
    assert b2v.map_taxon(name, None, syn) == "Gardnerella_vaginalis"
    ref = {"Gardnerella_vaginalis", "g_Prevotella"}
    assert b2v.map_taxon(name, ref, syn) == "Gardnerella_vaginalis"


def test_prevotella_split_genera_go_to_g_prevotella():
    ref = {"g_Prevotella", "Prevotella_bivia"}
    syn = b2v.DEFAULT_SYNONYMS
    assert b2v.map_taxon("Hoylesella buccalis", ref, syn) == "g_Prevotella"
    assert b2v.map_taxon("Segatella copri", ref, syn) == "g_Prevotella"
    # A species with its own column keeps it
    assert b2v.map_taxon("Prevotella bivia", ref, syn) == "Prevotella_bivia"


def test_bvab_synonyms_follow_reference():
    syn = b2v.DEFAULT_SYNONYMS
    assert b2v.map_taxon("Mageeibacillus indolicus", {"BVAB3"}, syn) == "BVAB3"
    assert b2v.map_taxon("Mageeibacillus indolicus", {"Mageeibacillus_indolicus"}, syn) == "Mageeibacillus_indolicus"
    assert b2v.map_taxon("Candidatus Amygdalobacter indicium", {"BVAB2"}, syn) == "BVAB2"


def test_human_reads_excluded_from_read_count(tmp_path):
    a = write_bracken(tmp_path / "A.bracken", {
        "Lactobacillus iners": 60, "Homo sapiens": 900, "Gardnerella nova": 40,
    })
    taxa, rows, _ = b2v.convert([a])
    assert "Homo_sapiens" not in taxa
    assert rows[0]["read_count"] == 100
    assert rows[0]["Gardnerella_vaginalis"] == 40
    # Opt out
    taxa, rows, _ = b2v.convert([a], exclude=())
    assert "Homo_sapiens" in taxa and rows[0]["read_count"] == 1000


def test_human_only_sample_is_skipped(tmp_path):
    a = write_bracken(tmp_path / "A.bracken", {"Homo sapiens": 50})
    _, rows, skipped = b2v.convert([a])
    assert rows == [] and skipped == ["A"]


def test_cli_unmatched_report(tmp_path):
    ref = tmp_path / "centroids.csv"
    ref.write_text("sub_CST,Lactobacillus_iners,Gardnerella_vaginalis\nIII-A,0.9,0.1\n")
    write_bracken(tmp_path / "S__full__s0.bracken", {
        "Lactobacillus iners": 91.5, "Umbribacter vaginalis": 8, "Escherichia coli": 0.5,
    })
    report = tmp_path / "unmatched.tsv"
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "-i", str(tmp_path / "S__full__s0.bracken"),
         "-o", str(tmp_path / "v.csv"), "-r", str(ref), "--unmatched-report", str(report)],
        capture_output=True, text=True, check=True,
    )
    lines = report.read_text().splitlines()
    assert lines[0] == "taxon\ttotal_reads\tmax_relative_abundance\tn_samples"
    assert lines[1].split("\t") == ["Umbribacter_vaginalis", "8", "0.080000", "1"]
    assert lines[2].startswith("Escherichia_coli\t0.50\t0.005000\t1")
    assert "Umbribacter_vaginalis reaches 8.0%" in result.stderr
    assert "Escherichia_coli reaches" not in result.stderr


# Column names seen in the VALENCIA centroid file (CST_centroids_012920.csv)
VALENCIA_LIKE = {
    "Prevotella_buccalis", "Prevotella_bivia", "Prevotella_timonensis", "g_Prevotella",
    "Lactobacillus_reuteri", "g_Lactobacillus", "g_Escherichia.Shigella",
    "g_Corynebacterium_1", "Atopobium_vaginae", "Gardnerella_vaginalis",
}


@pytest.mark.parametrize(
    "name, expected",
    [
        ("Hoylesella buccalis", "Prevotella_buccalis"),      # old species name exists
        ("Hoylesella timonensis", "Prevotella_timonensis"),
        ("Segatella copri", "g_Prevotella"),                  # only the old genus exists
        ("Limosilactobacillus reuteri", "Lactobacillus_reuteri"),
        ("Limosilactobacillus vaginalis", "g_Lactobacillus"),
        ("Fannyhessea vaginae", "Atopobium_vaginae"),
        ("Escherichia coli", "g_Escherichia.Shigella"),
        ("Shigella flexneri", "g_Escherichia.Shigella"),
        ("Corynebacterium amycolatum", "g_Corynebacterium_1"),
        ("Gardnerella sp. KA00288", "Gardnerella_vaginalis"),
        ("Treponema denticola", "Treponema_denticola"),       # no match: own column
    ],
)
def test_map_taxon_old_genus_names(name, expected):
    assert b2v.map_taxon(name, VALENCIA_LIKE, b2v.DEFAULT_SYNONYMS) == expected


def test_map_taxon_old_genus_names_without_reference():
    syn = b2v.DEFAULT_SYNONYMS
    assert b2v.map_taxon("Hoylesella buccalis", None, syn) == "Prevotella_buccalis"
    assert b2v.map_taxon("Limosilactobacillus reuteri", None, syn) == "Lactobacillus_reuteri"
    assert b2v.map_taxon("Lactobacillus iners", None, syn) == "Lactobacillus_iners"


@pytest.mark.parametrize(
    "name",
    ["Amygdalobacter indicium", "Candidatus Amygdalobacter indicium",
     "Amygdalobacter nucleatus", "Mageeibacillus indolicus"],
)
def test_bvab2_bvab3_combined_column(name):
    ref = {"BVAB1", "BVAB2/BVAB3", "BVAB_TM7", "f_Lachnospiraceae"}
    assert b2v.map_taxon(name, ref, b2v.DEFAULT_SYNONYMS) == "BVAB2/BVAB3"


def test_bvab1_column():
    ref = {"BVAB1", "BVAB2/BVAB3"}
    assert b2v.map_taxon("Candidatus Lachnocurva vaginae", ref, b2v.DEFAULT_SYNONYMS) == "BVAB1"


def test_combined_column_written_to_csv(tmp_path):
    a = write_bracken(tmp_path / "S__full__s0.bracken",
                      {"Amygdalobacter indicium": 30, "Mageeibacillus indolicus": 20, "Lactobacillus iners": 50})
    taxa, rows, _ = b2v.convert([a], reference={"BVAB2/BVAB3", "Lactobacillus_iners"})
    assert rows[0]["BVAB2/BVAB3"] == 50
    out = tmp_path / "v.csv"
    b2v.write_valencia(out, taxa, rows)
    assert out.read_text().splitlines()[0] == "sampleID,read_count,BVAB2/BVAB3,Lactobacillus_iners"
