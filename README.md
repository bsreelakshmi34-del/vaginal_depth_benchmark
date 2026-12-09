# vaginal-depth-benchmark

Vaginal shotgun samples are often more than 90% human reads. How do sequencing
depth and host-read removal affect the results people report, such as community
state type (CST), *Lactobacillus* dominance, species richness and diversity?

`vaginal-depth-benchmark` is a Nextflow DSL2 pipeline for paired-end vaginal
shotgun metagenomes. For each sample it removes host reads, subsamples the
remaining microbial reads to fixed depths, profiles every subsample and the
full-depth reads, and measures how far each subsample is from full depth.

## Pipeline

```
assets/samplesheet.csv (ENA URLs)
  │
  ├─ 0. download FASTQs (curl)
  ├─ 1. fastp                   adapter/quality trimming
  ├─ 2. Hostile                 host read removal → host read fraction per sample
  │                             (raw + trimmed FASTQs deleted afterwards)
  ├─ 3. seqtk sample            50k, 100k, 250k, 500k, 1M, 2M read pairs × 3 seeds,
  │                             plus full depth
  ├─ 4. Kraken2                 Standard-8 database
  ├─ 5. Bracken                 species level
  ├─ 6. bin/bracken_to_valencia.py
  ├─ 7. VALENCIA                CST / sub-CST assignment
  └─ 8. bin/compare_depths.py   each subsample vs full depth → tidy CSV + figures
```

Depths are counted in **read pairs** of host-depleted (microbial) reads. A depth
at or above the number of microbial pairs a sample has is skipped for that
sample (it would just be the full depth again); the log says which.

Steps 3 and 4 run in the same task (`SUBSAMPLE_KRAKEN2`): seqtk writes the
subsample into the task directory, Kraken2 classifies it, and the subsample is
deleted straight away. This keeps disk use to one subsample at a time, and it
means `-resume` can skip finished Kraken2 runs. With a separate seqtk task whose
output had been deleted, Nextflow would redo the subsampling and then every
Kraken2 run after it.

## Installation (WSL2 Ubuntu, 16 GB laptop)

### 1. Give WSL2 enough memory

WSL2 gets half of the Windows RAM by default (8 GB on a 16 GB laptop), and
Kraken2 with the Standard-8 database needs about 8–10 GB. In Windows, create or
edit `%UserProfile%\.wslconfig`:

```ini
[wsl2]
memory=14GB
processors=8
swap=8GB
```

Then, in PowerShell:

```bash
wsl --shutdown
```

Reopen Ubuntu and check with `free -g`. The pipeline's limits
(`conf/base.config`) assume 14 GB and 8 CPUs; lower them there if yours differ.
If you cannot give WSL2 12 GB or more, run with `--kraken2_memory_mapping true`
(Kraken2 then reads the database from disk; slower, but much less RAM).

Keep the project, the databases and the `work/` directory inside the Linux file
system (for example `~/`), not under `/mnt/c/`: it is much faster.

### 2. Java, Nextflow and conda

```bash
sudo apt update && sudo apt install -y openjdk-17-jre-headless curl git
```

```bash
curl -s https://get.nextflow.io | bash && mkdir -p ~/bin && mv nextflow ~/bin/
```

```bash
curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh && bash Miniforge3-Linux-x86_64.sh -b
```

```bash
~/miniforge3/bin/conda init bash && exec bash
```

```bash
conda config --set channel_priority strict
```

Nextflow 24.04 or newer is needed (`nextflow -version`).

### 3. Get the pipeline

```bash
git clone https://github.com/bsreelakshmi34-del/vaginal_depth_benchmark.git && cd vaginal_depth_benchmark
```

### 4. Databases

The defaults in `nextflow.config` expect:

| What | Default path | Parameter |
|---|---|---|
| Kraken2 Standard-8 (with Bracken files) | `~/databases/kraken2` | `--kraken2_db` |
| Hostile index | Hostile's own default index and cache | `--hostile_index`, `--hostile_cache_dir` |
| VALENCIA clone | `~/databases/VALENCIA` | `--valencia_dir`, `--valencia_ref` |

**Kraken2 Standard-8.** Pick the latest `k2_standard_08gb_<date>.tar.gz` from
<https://benlangmead.github.io/aws-indexes/k2> and unpack it so that
`hash.k2d` sits directly in `~/databases/kraken2`:

```bash
mkdir -p ~/databases/kraken2 && cd ~/databases/kraken2 && wget https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08gb_<date>.tar.gz && tar -xzf k2_standard_08gb_<date>.tar.gz && cd -
```

The archive already includes the Bracken `database<length>mers.kmer_distrib`
files. The pipeline uses the 150-mer file by default; set `--bracken_read_len`
to match your reads (for example 100) — the pipeline checks the file exists
before it starts.

**Hostile.** The pipeline uses Hostile's default index unless you set
`--hostile_index`. Download it once (from inside the Hostile conda environment,
or any environment with Hostile installed):

```bash
hostile index fetch
```

Add `--hostile_airplane true` to make sure the pipeline never downloads an
index during a run.

**VALENCIA.**

```bash
git clone https://github.com/ravel-lab/VALENCIA.git ~/databases/VALENCIA
```

The pipeline runs `Valencia.py` with the centroid file
`CST_centroids_012920.csv` from that folder. If your clone has a different
centroid file name, pass it with `--valencia_ref`.

### 5. Conda environments

With `-profile conda`, Nextflow builds one environment per step from
`envs/*.yml` the first time it runs and caches them in `~/.nextflow/conda`.
The first run therefore takes a while longer. `-profile mamba` does the same
with mamba.

| Environment | Used by | Contents |
|---|---|---|
| `envs/download.yml` | DOWNLOAD_FASTQ | curl |
| `envs/fastp.yml` | FASTP | fastp |
| `envs/hostile.yml` | HOSTILE | hostile (bowtie2, minimap2) |
| `envs/kraken2.yml` | SUBSAMPLE_KRAKEN2 | kraken2, seqtk |
| `envs/bracken.yml` | BRACKEN | bracken |
| `envs/python.yml` | BRACKEN_TO_VALENCIA, COMPARE_DEPTHS | pandas, numpy, matplotlib, pytest |
| `envs/valencia.yml` | VALENCIA | pandas, numpy, scipy, matplotlib, seaborn |

## Input

`assets/samplesheet.csv`, one row per sequencing run, paired-end only:

```csv
sample,run_accession,bioproject,fastq_1_url,fastq_2_url
VAG001,SRR0000001,PRJNA000000,ftp.sra.ebi.ac.uk/vol1/fastq/SRR000/001/SRR0000001/SRR0000001_1.fastq.gz,ftp.sra.ebi.ac.uk/vol1/fastq/SRR000/001/SRR0000001/SRR0000001_2.fastq.gz
```

(The accessions above only show the format.) The file in the repository has
the header only: add your own runs.

* `sample` must be unique and use only letters, digits, `.`, `_` and `-`,
  without `__` (the pipeline uses `__` to separate sample, depth and seed).
* The URLs can be `https://`, `http://` or `ftp://`, or ENA's `fastq_ftp` paths
  without a scheme (`ftp.sra.ebi.ac.uk/...`), which are fetched over HTTPS
  (`--ena_protocol`).
* Local paths also work; relative paths are relative to the samplesheet's
  folder. Local files are never deleted.

To build rows from an ENA project:

```bash
curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA000000&result=read_run&fields=run_accession,study_accession,library_layout,fastq_ftp&format=tsv" | awk -F'\t' 'NR>1 && $3=="PAIRED" {n=split($4,f,";"); r1=r2=""; for(i=1;i<=n;i++){if(f[i]~/_1\.fastq\.gz$/)r1=f[i]; if(f[i]~/_2\.fastq\.gz$/)r2=f[i]} if(r1!=""&&r2!="") print $1","$1","$2","r1","r2}' >> assets/samplesheet.csv
```

This uses the run accession as the sample name; edit the first column if you
want other names. If one biological sample has several runs, either list them
as separate samples or merge them first.

### Choosing a subset of samples

On a laptop, a well-chosen subset (20–30 samples) is usually enough.
`bin/select_subset.py` picks one from your samplesheet using ENA read counts
(ENA counts reads, not pairs, for some projects: compare one run with the
pipeline's `read_pairs_raw` and add `--count-unit reads` if ENA's number is double):
it keeps only samples with at least `--min-pairs` read pairs (default
2,500,000, so every depth up to 2M is reached and every depth is averaged over
the same samples), and draws one sample from each read-count bin, so the
subset spans the range of sequencing depths. The choice is seeded and logged
in `<output>.selection.tsv`.

```bash
curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB51898&result=read_run&fields=run_accession,read_count,base_count&format=tsv" > assets/ena_runs.tsv
```

```bash
python3 bin/select_subset.py --samplesheet assets/samplesheet_full.csv --metadata assets/ena_runs.tsv --n 25 --output assets/samplesheet_subset.csv
```

Add `--include <samplesheet>` to keep samples you have already processed.

## Usage

Full run:

```bash
nextflow run main.nf -profile conda
```

With other database locations and a resume after an interruption:

```bash
nextflow run main.nf -profile conda --kraken2_db /data/k2_standard_08gb --valencia_dir ~/tools/VALENCIA --outdir results -resume
```

Different depths or seeds:

```bash
nextflow run main.nf -profile conda --depths 10000,50000,100000 --seeds 1,2,3,4,5
```

### Test profile

Two tiny synthetic samples (1,000 random read pairs each, `tests/data/`):

```bash
nextflow run main.nf -profile test -stub
```

`-stub` needs no tools or databases. Kraken2, Bracken and VALENCIA are replaced
by small scripts in `tests/helpers/` that write synthetic profiles. The rest
runs for real: samplesheet parsing, read counting, the subsampling job list
(the 2,000-pair depth is above the 800 microbial pairs per test sample, so it
is skipped), FASTQ clean-up, `bracken_to_valencia.py` and `compare_depths.py`.
Results go to `results_test/`.

```bash
nextflow run main.nf -profile test,conda
```

This runs the real tools on the same reads with your databases. The reads are
random sequence, so expect almost nothing to be classified (Bracken then
writes empty tables and the comparison is mostly empty): it checks that the
tools and databases work together, not the biology.

### Python tests

```bash
conda env create -f envs/python.yml && conda activate vdb-python
```

```bash
pytest tests
```

### Main parameters

| Parameter | Default | Meaning |
|---|---|---|
| `--input` | `assets/samplesheet.csv` | Samplesheet |
| `--outdir` | `results` | Output folder |
| `--depths` | `50000,…,2000000` | Subsampling depths (read pairs) |
| `--seeds` | `1,2,3` | seqtk seeds per depth |
| `--skip_depths_above_available` | `true` | Skip depths ≥ a sample's microbial read pairs |
| `--fastp_args` | `--detect_adapter_for_pe --length_required 50` | Extra fastp options |
| `--hostile_index` | Hostile default | Hostile index name or path |
| `--hostile_aligner` | `bowtie2` | Hostile aligner |
| `--hostile_cache_dir` | Hostile default | Sets `HOSTILE_CACHE_DIR` |
| `--hostile_airplane` | `false` | Never download a Hostile index |
| `--delete_raw_fastq` | `true` | Delete downloaded + trimmed FASTQs after host removal |
| `--microbial_reads_dir` | `<outdir>/microbial_reads` | Where host-depleted reads are kept |
| `--kraken2_db` | `~/databases/kraken2` | Kraken2 database folder |
| `--kraken2_confidence` | `0.0` | Kraken2 `--confidence` |
| `--kraken2_memory_mapping` | `false` | Kraken2 `--memory-mapping` (less RAM) |
| `--bracken_read_len` | `150` | Bracken read length (k-mer distribution file) |
| `--bracken_threshold` | `10` | Bracken `-t` minimum reads |
| `--valencia_dir` | `~/databases/VALENCIA` | VALENCIA clone |
| `--valencia_ref` | `<valencia_dir>/CST_centroids_012920.csv` | VALENCIA centroids |
| `--valencia_synonyms` | none | Extra taxon-name synonyms (TSV) |
| `--exclude_taxa` | `Homo sapiens` | Species dropped from every profile (comma-separated) |
| `--min_abundance` | `0.001` | Full-depth abundance for a species to count in recall |
| `--lacto_regex` | `^Lactobacillus\b` | Species names counted as *Lactobacillus* |

Resources per step are in `conf/base.config`. Kraken2 and Hostile run one job
at a time, so their memory never overlaps.

## Outputs

```
results/
├── fastp/                     <sample>.fastp.{json,html,log}
├── microbial_reads/           <sample>.microbial_R{1,2}.fastq.gz   host-depleted reads
│                              <sample>.host_stats.tsv              read counts, host fraction
│                              <sample>.hostile.json                Hostile's own log
├── kraken2/                   <sample>__<depth>__s<seed>.kraken2.{report,log}
├── bracken/                   <sample>__<depth>__s<seed>.{bracken,breport}
├── valencia/                  valencia_input.csv, valencia_output.csv, valencia.log,
│                              valencia_unmatched_taxa.tsv (taxa VALENCIA ignores)
├── comparison/
│   ├── depth_comparison.csv   tidy: one row per sample × depth × seed
│   ├── depth_summary.csv      per depth: mean and SD of each metric
│   ├── full_depth_profiles.csv per sample: full-depth CST, Lactobacillus, host stats
│   ├── host_stats.csv         all samples' host stats
│   ├── metrics_vs_depth.png/.pdf
│   ├── cst_agreement_heatmap.png
│   └── host_fraction.png
└── pipeline_info/             Nextflow report, timeline and trace
```

Profile IDs are `<sample>__<depth>__s<seed>`; full depth is
`<sample>__full__s0`.

`host_stats.tsv` columns (read pairs): `read_pairs_raw`, `read_pairs_qc` (after
fastp), `read_pairs_microbial` (after Hostile), `read_pairs_host`, and
`host_fraction` = host pairs / pairs after QC.

`depth_comparison.csv` columns:

| Column | Meaning |
|---|---|
| `sample`, `depth`, `seed` | Subsample |
| `species_reads_sub`, `species_reads_full` | Bracken species-level reads |
| `cst_full`, `cst_sub`, `cst_agree` | VALENCIA CST at full depth / in the subsample; 1 if equal |
| `subcst_full`, `subcst_sub`, `subcst_agree` | Same for sub-CST |
| `bray_curtis` | Bray–Curtis dissimilarity of species relative abundances (0 = identical) |
| `n_species_full`, `n_species_sub` | Species at ≥ `--min_abundance` |
| `species_recall` | Share of full-depth species (≥ `--min_abundance`) detected (> 0 reads) in the subsample |
| `lactobacillus_full`, `lactobacillus_sub` | *Lactobacillus* relative abundance |
| `lactobacillus_error`, `lactobacillus_abs_error` | Subsample − full depth, and its absolute value |
| `host_fraction`, `read_pairs_microbial` | From the sample's host stats |

Relative abundances are fractions of all Bracken species-level reads, after
dropping `--exclude_taxa` (by default *Homo sapiens*: human reads that got past
Hostile and were classified by Kraken2).

### Re-running and disk space

Downloaded and trimmed FASTQs are deleted as soon as Hostile has finished with
a sample. The host-depleted reads are kept in `results/microbial_reads/`
(Nextflow `storeDir`). When you run the pipeline again, any sample that already
has its files there skips download, QC and host removal, and with `-resume` its
finished Kraken2 and Bracken jobs are reused too.

To redo host removal for a sample, delete its files in
`results/microbial_reads/`. After a successful run you can free the space used
by `work/` with `nextflow clean -f` (this also turns off `-resume` for that run).

## Notes and caveats

* **VALENCIA taxonomy.** VALENCIA's centroids come from 16S rRNA data and use
  older names. `bracken_to_valencia.py` renames known synonyms (for example
  *Fannyhessea vaginae* → `Atopobium_vaginae`, *Ca.* Lachnocurva vaginae →
  BVAB1), counts every *Gardnerella* species (named or `sp.`) as
  `Gardnerella_vaginalis`, puts genera split off *Prevotella* (*Hoylesella*,
  *Segatella*, …) in `g_Prevotella`, and adds other species missing from the
  centroid file to their genus column (`g_<Genus>`) when one exists. Add your
  own renames with `--valencia_synonyms` (a TSV of
  `NCBI name<TAB>VALENCIA column`). Taxa that still have no column are listed
  in `valencia/valencia_unmatched_taxa.tsv`, and the run warns about any that
  reach 1% of a sample: check that file on real data.
* **Lactobacillus** means the genus in its current, narrow sense
  (`^Lactobacillus\b`): *L. crispatus*, *iners*, *gasseri*, *jensenii* and
  others, but not *Limosilactobacillus* or *Lactiplantibacillus*. Change it with
  `--lacto_regex`.
* **Species recall** treats the full-depth profile as the truth, so it measures
  what is lost by sequencing less, not classification accuracy.
* **Host fraction** is measured after QC, against Hostile's index.

## Repository layout

```
main.nf                 workflow
nextflow.config         parameters and profiles
conf/base.config        resources (16 GB WSL2 laptop)
conf/test.config        test profile
modules/                one process per file
envs/                   one conda environment per process
bin/                    bracken_to_valencia.py, compare_depths.py
assets/samplesheet.csv  your samples
tests/                  pytest tests, synthetic data and stub helpers
```

## Citation

See `CITATION.cff`. Please also cite the tools the pipeline runs: fastp (Chen
et al. 2018), Hostile (Constantinides et al. 2023), seqtk (Li,
<https://github.com/lh3/seqtk>), Kraken2 (Wood et al. 2019), Bracken (Lu et
al. 2017), VALENCIA (France et al. 2020) and Nextflow (Di Tommaso et al. 2017).

## License

MIT — see `LICENSE`.
