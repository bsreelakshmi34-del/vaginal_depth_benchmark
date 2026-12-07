/*
 * Assign community state types (CSTs) with VALENCIA
 * (https://github.com/ravel-lab/VALENCIA), run from a local clone.
 */
process VALENCIA {
    conda "${moduleDir}/../envs/valencia.yml"

    input:
    path input_csv
    val valencia_dir
    val reference

    output:
    path "valencia_output.csv", emit: csv
    path "valencia.log",        emit: log

    script:
    """
    set -euo pipefail
    python3 '${valencia_dir}/Valencia.py' \\
        -ref '${reference}' \\
        -i ${input_csv} \\
        -o valencia_run \\
        > valencia.log 2>&1 || { cat valencia.log >&2; exit 1; }
    # VALENCIA writes <prefix>.csv; take whatever CSV it produced.
    out=\$(ls -t valencia_run*.csv 2>/dev/null | head -n 1 || true)
    if [ -z "\$out" ]; then
        echo "VALENCIA produced no CSV output" >&2
        cat valencia.log >&2
        exit 1
    fi
    mv "\$out" valencia_output.csv
    """

    stub:
    """
    python3 ${moduleDir}/../tests/helpers/fake_valencia.py -i ${input_csv} -o valencia_run > valencia.log 2>&1
    mv valencia_run.csv valencia_output.csv
    """
}
