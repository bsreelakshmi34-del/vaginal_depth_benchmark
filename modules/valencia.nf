/*
 * Assign community state types (CSTs) with VALENCIA
 * (https://github.com/ravel-lab/VALENCIA), run from a local clone.
 *
 * If valencia_input.csv has no samples (every Bracken table was empty, as
 * with the random test reads), VALENCIA is not run: it fails on an empty
 * table. A header-only valencia_output.csv is written instead, so the
 * comparison step still runs and reports CSTs as missing.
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
    ${skipIfEmpty(input_csv)}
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
    set -euo pipefail
    ${skipIfEmpty(input_csv)}
    python3 ${moduleDir}/../tests/helpers/fake_valencia.py -i ${input_csv} -o valencia_run > valencia.log 2>&1
    mv valencia_run.csv valencia_output.csv
    """
}

// Shell that writes an empty VALENCIA output and ends the task when the
// input CSV has a header but no sample rows.
def skipIfEmpty(input_csv) {
    """
    n_samples=\$(tail -n +2 ${input_csv} | grep -c . || true)
    if [ "\$n_samples" -eq 0 ]; then
        echo "WARNING: ${input_csv} has no samples (no species-level reads); skipping VALENCIA" | tee valencia.log >&2
        echo 'sampleID,read_count,subCST,score,CST' > valencia_output.csv
        exit 0
    fi
    """
}
