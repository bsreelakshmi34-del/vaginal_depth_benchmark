/*
 * Merge all Bracken tables into one VALENCIA input CSV
 * (bin/bracken_to_valencia.py). No stub block: the real script also runs
 * under -stub.
 */
process BRACKEN_TO_VALENCIA {
    conda "${moduleDir}/../envs/python.yml"

    input:
    path bracken_files
    val reference

    output:
    path "valencia_input.csv", emit: csv

    script:
    def ref = reference && file(reference).exists() ? "--reference '${reference}'" : ''
    def syn = params.valencia_synonyms ? "--synonyms '${params.valencia_synonyms}'" : ''
    """
    bracken_to_valencia.py \\
        --input ${bracken_files} \\
        --output valencia_input.csv \\
        ${ref} ${syn} \\
        --min-reads ${params.valencia_min_reads}
    """
}
