/*
 * Re-estimate species abundances from a Kraken2 report with Bracken.
 *
 * Bracken exits with an error when no reads reach the species level (common
 * for tiny test inputs). That case gives a header-only table and a warning,
 * so one empty profile does not stop the run.
 */
process BRACKEN {
    tag "${meta.pid}"
    conda "${moduleDir}/../envs/bracken.yml"

    input:
    tuple val(meta), path(report)
    val db

    output:
    tuple val(meta), path("${meta.pid}.bracken"), emit: bracken
    path "${meta.pid}.breport",                   emit: report
    path "${meta.pid}.bracken.log",               emit: log

    script:
    """
    if ! bracken \\
        -d '${db}' \\
        -i ${report} \\
        -o ${meta.pid}.bracken \\
        -w ${meta.pid}.breport \\
        -r ${params.bracken_read_len} \\
        -l S \\
        -t ${params.bracken_threshold} \\
        > ${meta.pid}.bracken.log 2>&1 || [ ! -s ${meta.pid}.bracken ]; then
        echo "WARNING: Bracken produced no species estimates for ${meta.pid}; writing an empty table" | tee -a ${meta.pid}.bracken.log >&2
        printf 'name\\ttaxonomy_id\\ttaxonomy_lvl\\tkraken_assigned_reads\\tadded_reads\\tnew_est_reads\\tfraction_total_reads\\n' > ${meta.pid}.bracken
        : > ${meta.pid}.breport
    fi
    """

    stub:
    """
    python3 ${moduleDir}/../tests/helpers/stub_bracken.py \\
        --sample '${meta.id}' --depth ${meta.depth} --seed ${meta.seed} \\
        --full-depth ${meta.n_pairs} --out ${meta.pid}.bracken
    : > ${meta.pid}.breport
    echo stub > ${meta.pid}.bracken.log
    """
}
