/*
 * Delete raw (downloaded) and trimmed FASTQs once Hostile has finished with
 * a sample. Only files inside the Nextflow work directory are deleted, so
 * local input FASTQs (for example the test data) are never touched.
 *
 * The paths are passed as values, not staged, so this task removes the real
 * files in the upstream tasks' work directories.
 */
process CLEANUP_FASTQ {
    tag "${meta.id}"
    executor 'local'
    cache false
    cpus 1
    memory 100.MB

    input:
    tuple val(meta), val(files), val(done)

    output:
    val(meta), emit: done

    script:
    def work = workflow.workDir.toAbsolutePath().normalize().toString()
    def list = files.collect { f -> "'" + f.toAbsolutePath().normalize().toString() + "'" }.join(' ')
    """
    for f in ${list}; do
        case "\$f" in
            '${work}'/*)
                if [ -e "\$f" ]; then
                    echo "Deleting \$f"
                    rm -f "\$f"
                fi
                ;;
            *)
                echo "Keeping \$f (outside the work directory)"
                ;;
        esac
    done
    """
}
