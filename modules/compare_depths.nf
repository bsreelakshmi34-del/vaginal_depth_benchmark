/*
 * Compare each subsample with full depth (bin/compare_depths.py).
 * No stub block: the real script also runs under -stub.
 */
process COMPARE_DEPTHS {
    conda "${moduleDir}/../envs/python.yml"

    input:
    path bracken_files
    path valencia_csv
    path host_stats

    output:
    path "*.csv", emit: csv
    path "*.png", emit: png, optional: true
    path "*.pdf", emit: pdf, optional: true

    script:
    """
    export MPLCONFIGDIR=\$PWD/.mplconfig
    compare_depths.py \\
        --bracken ${bracken_files} \\
        --valencia ${valencia_csv} \\
        --host-stats ${host_stats} \\
        --min-abundance ${params.min_abundance} \\
        --lacto-regex '${params.lacto_regex}' \\
        --exclude '${params.exclude_taxa}' \\
        --outdir .
    """
}
