/*
 * Download one run's paired FASTQs (ENA URLs) into the task work directory.
 * The files are deleted again once host reads have been removed
 * (see CLEANUP_FASTQ), so only the host-depleted reads are kept.
 */
process DOWNLOAD_FASTQ {
    tag "${meta.id}"
    conda "${moduleDir}/../envs/download.yml"

    input:
    tuple val(meta), val(url1), val(url2)

    output:
    tuple val(meta), path("${meta.id}_R1.fastq.gz"), path("${meta.id}_R2.fastq.gz"), emit: reads

    script:
    """
    set -euo pipefail
    fetch() {
        curl -fsSL --retry 5 --retry-delay 15 --retry-all-errors \\
            --connect-timeout 60 -o "\$2" "\$1"
        gzip -t "\$2"
    }
    fetch '${url1}' ${meta.id}_R1.fastq.gz
    fetch '${url2}' ${meta.id}_R2.fastq.gz
    """

    stub:
    """
    printf '' | gzip -c > ${meta.id}_R1.fastq.gz
    printf '' | gzip -c > ${meta.id}_R2.fastq.gz
    """
}
