/*
 * Adapter and quality trimming with fastp.
 */
process FASTP {
    tag "${meta.id}"
    conda "${moduleDir}/../envs/fastp.yml"

    input:
    tuple val(meta), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}.qc_R1.fastq.gz"), path("${meta.id}.qc_R2.fastq.gz"), path("${meta.id}.fastp.json"), emit: reads
    tuple val(meta), path("${meta.id}.fastp.json"), path("${meta.id}.fastp.html"),                                         emit: report
    path "${meta.id}.fastp.log",                                                                                           emit: log

    script:
    """
    fastp \\
        --in1 ${r1} --in2 ${r2} \\
        --out1 ${meta.id}.qc_R1.fastq.gz --out2 ${meta.id}.qc_R2.fastq.gz \\
        --json ${meta.id}.fastp.json --html ${meta.id}.fastp.html \\
        --report_title '${meta.id}' \\
        --thread ${task.cpus} \\
        --compression 2 \\
        ${params.fastp_args} \\
        2> ${meta.id}.fastp.log
    """

    stub:
    """
    cp ${r1} ${meta.id}.qc_R1.fastq.gz
    cp ${r2} ${meta.id}.qc_R2.fastq.gz
    n=\$(( \$(zcat ${r1} | wc -l) / 2 ))
    printf '{"summary": {"before_filtering": {"total_reads": %d}, "after_filtering": {"total_reads": %d}}}\\n' \$n \$n > ${meta.id}.fastp.json
    echo '<html><body>stub</body></html>' > ${meta.id}.fastp.html
    echo 'stub' > ${meta.id}.fastp.log
    """
}
