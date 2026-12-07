/*
 * Subsample microbial read pairs with seqtk (unless depth == 'full') and
 * classify them with Kraken2.
 *
 * seqtk runs inside this task rather than as its own process on purpose:
 * the subsampled FASTQs are written to the task directory, classified, and
 * deleted straight away. That keeps disk use to one subsample at a time and
 * lets `-resume` skip finished Kraken2 runs (a separate seqtk task whose
 * outputs had been deleted would be re-run, and with it every Kraken2 run).
 *
 * The same seed is used for R1 and R2, so mates stay paired. Two-pass mode
 * (-2) keeps seqtk's memory low for the 2M-pair subsamples.
 */
process SUBSAMPLE_KRAKEN2 {
    tag "${meta.pid}"
    conda "${moduleDir}/../envs/kraken2.yml"

    input:
    tuple val(meta), path(r1), path(r2)
    val db

    output:
    tuple val(meta), path("${meta.pid}.kraken2.report"), emit: report
    path "${meta.pid}.kraken2.log",                      emit: log

    script:
    def mmap = params.kraken2_memory_mapping ? '--memory-mapping' : ''
    def subsample = meta.depth != 'full'
    def sampleCmd = subsample ? """
    seqtk sample -2 -s ${meta.seed} ${r1} ${meta.depth} > sub_R1.fastq
    seqtk sample -2 -s ${meta.seed} ${r2} ${meta.depth} > sub_R2.fastq
    n1=\$(( \$(wc -l < sub_R1.fastq) / 4 ))
    n2=\$(( \$(wc -l < sub_R2.fastq) / 4 ))
    if [ "\$n1" -ne "\$n2" ]; then
        echo "seqtk gave \$n1 R1 reads but \$n2 R2 reads" >&2
        exit 1
    fi
    echo "Subsampled \$n1 read pairs (seed ${meta.seed})" > ${meta.pid}.kraken2.log
    """ : """
    echo "Full depth: ${meta.n_pairs} read pairs" > ${meta.pid}.kraken2.log
    """
    def reads = subsample ? 'sub_R1.fastq sub_R2.fastq' : "--gzip-compressed ${r1} ${r2}"
    """
    set -euo pipefail
    ${sampleCmd}
    kraken2 \\
        --db '${db}' \\
        --threads ${task.cpus} \\
        ${mmap} \\
        --confidence ${params.kraken2_confidence} \\
        --paired \\
        --report ${meta.pid}.kraken2.report \\
        --output /dev/null \\
        ${params.kraken2_args} \\
        ${reads} \\
        2>> ${meta.pid}.kraken2.log
    rm -f sub_R1.fastq sub_R2.fastq
    """

    stub:
    """
    printf '100.00\\t1\\t0\\tU\\t0\\tunclassified\\n' > ${meta.pid}.kraken2.report
    echo stub > ${meta.pid}.kraken2.log
    """
}
