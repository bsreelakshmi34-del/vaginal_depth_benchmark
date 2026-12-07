/*
 * Remove host (human) reads with Hostile and record the host read fraction.
 *
 * Outputs go to a permanent store (storeDir), not the work directory: the
 * raw and trimmed FASTQs are deleted after this step, and on a re-run the
 * pipeline starts each finished sample from these files without downloading
 * it again (see main.nf).
 *
 * host_stats.tsv columns (all counts are read pairs):
 *   sample, run_accession, bioproject, read_pairs_raw, read_pairs_qc,
 *   read_pairs_microbial, read_pairs_host, host_fraction
 * host_fraction = host pairs / pairs after QC.
 */
process HOSTILE {
    tag "${meta.id}"
    conda "${moduleDir}/../envs/hostile.yml"
    storeDir "${params.microbial_reads_dir ?: params.outdir + '/microbial_reads'}"

    input:
    tuple val(meta), path(r1), path(r2), path(fastp_json)

    output:
    tuple val(meta), path("${meta.id}.microbial_R1.fastq.gz"), path("${meta.id}.microbial_R2.fastq.gz"), path("${meta.id}.host_stats.tsv"), emit: reads
    path "${meta.id}.hostile.json", emit: json

    script:
    def index    = params.hostile_index ? "--index '${params.hostile_index}'" : ''
    def airplane = params.hostile_airplane ? '--airplane' : ''
    def cache    = params.hostile_cache_dir ? "export HOSTILE_CACHE_DIR='${params.hostile_cache_dir}'" : ''
    """
    set -euo pipefail
    ${cache}
    hostile clean \\
        --fastq1 ${r1} --fastq2 ${r2} \\
        --aligner ${params.hostile_aligner} \\
        ${index} ${airplane} \\
        --threads ${task.cpus} \\
        --out-dir hostile_out \\
        ${params.hostile_args} \\
        > ${meta.id}.hostile.json

    out1=( hostile_out/*_1.fastq.gz )
    out2=( hostile_out/*_2.fastq.gz )
    if [ \${#out1[@]} -ne 1 ] || [ \${#out2[@]} -ne 1 ] || [ ! -e "\${out1[0]}" ] || [ ! -e "\${out2[0]}" ]; then
        echo "Could not find Hostile's two output FASTQs in hostile_out/:" >&2
        ls -l hostile_out >&2
        exit 1
    fi
    mv "\${out1[0]}" ${meta.id}.microbial_R1.fastq.gz
    mv "\${out2[0]}" ${meta.id}.microbial_R2.fastq.gz

    ${hostStats(meta)}
    """

    stub:
    """
    set -euo pipefail
    # Pretend the first 20% of read pairs are host.
    n=\$(( \$(zcat ${r1} | wc -l) / 4 ))
    skip=\$(( n / 5 ))
    zcat ${r1} | tail -n +\$(( skip * 4 + 1 )) | gzip -c > ${meta.id}.microbial_R1.fastq.gz
    zcat ${r2} | tail -n +\$(( skip * 4 + 1 )) | gzip -c > ${meta.id}.microbial_R2.fastq.gz
    echo '{"stub": true}' > ${meta.id}.hostile.json
    ${hostStats(meta)}
    """
}

// Shell + Python that writes <id>.host_stats.tsv. Microbial pairs are counted
// from the output FASTQ; raw and post-QC pairs come from the fastp JSON.
def hostStats(meta) {
    """
    n_microbial=\$(( \$(zcat ${meta.id}.microbial_R1.fastq.gz | wc -l) / 4 ))
    python3 - ${meta.id}.fastp.json "\$n_microbial" > ${meta.id}.host_stats.tsv <<'PY'
import json, sys
summary = json.load(open(sys.argv[1]))["summary"]
raw = summary["before_filtering"]["total_reads"] // 2
qc = summary["after_filtering"]["total_reads"] // 2
microbial = int(sys.argv[2])
host = qc - microbial
fraction = host / qc if qc else float("nan")
cols = ["sample", "run_accession", "bioproject", "read_pairs_raw", "read_pairs_qc",
        "read_pairs_microbial", "read_pairs_host", "host_fraction"]
vals = ["${meta.id}", "${meta.run_accession}", "${meta.bioproject}", raw, qc, microbial, host,
        f"{fraction:.6f}"]
print("\\t".join(cols))
print("\\t".join(str(v) for v in vals))
PY
    """
}
