#!/usr/bin/env nextflow
/*
 * vaginal-depth-benchmark
 *
 * How does sequencing depth change the vaginal microbiome results people
 * report from shotgun metagenomes? For each sample the pipeline downloads
 * the reads, trims them (fastp), removes host reads (Hostile), subsamples
 * the remaining microbial read pairs to fixed depths with several seeds
 * (seqtk), profiles every subsample and the full-depth reads (Kraken2 +
 * Bracken), assigns CSTs (VALENCIA), and compares each subsample with full
 * depth (bin/compare_depths.py).
 */

// DSL2 (the default since Nextflow 22.12; no feature flag needed).

include { DOWNLOAD_FASTQ      } from './modules/download_fastq'
include { FASTP               } from './modules/fastp'
include { HOSTILE             } from './modules/hostile'
include { CLEANUP_FASTQ       } from './modules/cleanup_fastq'
include { SUBSAMPLE_KRAKEN2   } from './modules/subsample_kraken2'
include { BRACKEN             } from './modules/bracken'
include { BRACKEN_TO_VALENCIA } from './modules/bracken_to_valencia'
include { VALENCIA            } from './modules/valencia'
include { COMPARE_DEPTHS      } from './modules/compare_depths'

/*
 * ---------------------------------------------------------------------------
 * Helpers
 * ---------------------------------------------------------------------------
 */

// Accept a list or a comma-separated string ("50000,100000") for depths/seeds.
def parseIntList(value, String name) {
    def items = value instanceof List ? value : value.toString().split(',')
    def out = items.collect { item -> item.toString().trim() }.findAll { item -> item }.collect { s ->
        if (!(s ==~ /\d+/)) {
            error "--${name}: '${s}' is not a positive whole number"
        }
        s.toLong()
    }
    if (!out) {
        error "--${name} is empty"
    }
    return out.unique().sort()
}

def isRemote(String s) {
    return s ==~ /^(https?|ftp):\/\/.+/
}

// ENA's fastq_ftp field has no scheme ("ftp.sra.ebi.ac.uk/vol1/...").
def normaliseUrl(String raw) {
    def s = raw.trim()
    if (isRemote(s)) {
        return s
    }
    if (s ==~ /^(ftp\.sra\.ebi\.ac\.uk|ftp\.ebi\.ac\.uk|ftp\.era\.ebi\.ac\.uk)\/.+/) {
        return "${params.ena_protocol}://${s}"
    }
    return s
}

def readSamplesheet(path) {
    def sheet = file(path, checkIfExists: true)
    def required = ['sample', 'run_accession', 'bioproject', 'fastq_1_url', 'fastq_2_url']
    def rows = sheet.splitCsv(header: true, strip: true)
    if (!rows) {
        error "Samplesheet ${sheet} has no samples. Add one row per run (see README)."
    }
    def missing = required.findAll { col -> !(col in rows[0].keySet()) }
    if (missing) {
        error "Samplesheet ${sheet} is missing column(s): ${missing.join(', ')}"
    }
    def seen = [] as Set
    return (0..<rows.size()).collect { i ->
        def row = rows[i]
        def line = i + 2
        def id = row.sample
        if (!id) {
            error "Samplesheet line ${line}: empty 'sample'"
        }
        if (!(id ==~ /[A-Za-z0-9][A-Za-z0-9._-]*/) || id.contains('__')) {
            error "Samplesheet line ${line}: sample '${id}' may only use letters, digits, '.', '_' and '-', and must not contain '__'"
        }
        if (!seen.add(id)) {
            error "Samplesheet line ${line}: duplicate sample '${id}' (merge its runs or give each run its own sample name)"
        }
        def u1 = normaliseUrl(row.fastq_1_url ?: '')
        def u2 = normaliseUrl(row.fastq_2_url ?: '')
        if (!u1 || !u2) {
            error "Samplesheet line ${line}: sample '${id}' needs both fastq_1_url and fastq_2_url (paired-end only)"
        }
        if (isRemote(u1) != isRemote(u2)) {
            error "Samplesheet line ${line}: give both FASTQs as URLs or both as local paths"
        }
        def meta = [
            id           : id,
            run_accession: row.run_accession ?: '',
            bioproject   : row.bioproject ?: '',
            remote       : isRemote(u1),
        ]
        if (!meta.remote) {
            // Local paths are relative to the samplesheet's directory.
            u1 = (u1.startsWith('/') ? file(u1) : sheet.parent.resolve(u1)).toString()
            u2 = (u2.startsWith('/') ? file(u2) : sheet.parent.resolve(u2)).toString()
        }
        [meta, u1, u2]
    }
}

// True if a sample's host-depleted reads and host stats are already stored.
def isStored(String id, microbialDir) {
    def suffixes = ['microbial_R1.fastq.gz', 'microbial_R2.fastq.gz', 'host_stats.tsv']
    return suffixes.every { suffix -> microbialDir.resolve("${id}.${suffix}").exists() }
}

// The 'stored' flag only routes samples; drop it so the sample metadata (and
// so the task hashes -resume relies on) is the same whichever route it took.
def dropStored(meta) {
    return meta.findAll { entry -> entry.key != 'stored' }
}

def checkDatabases(String valenciaRef) {
    def problems = []
    def db = file(params.kraken2_db)
    if (!db.resolve('hash.k2d').exists()) {
        problems << "Kraken2 database not found: no hash.k2d in ${db} (set --kraken2_db)"
    }
    else if (!db.resolve("database${params.bracken_read_len}mers.kmer_distrib").exists()) {
        problems << "Bracken file database${params.bracken_read_len}mers.kmer_distrib not found in ${db} (set --bracken_read_len to a length your database has)"
    }
    if (!file("${params.valencia_dir}/Valencia.py").exists()) {
        problems << "VALENCIA not found: no Valencia.py in ${params.valencia_dir} (set --valencia_dir)"
    }
    if (!file(valenciaRef).exists()) {
        problems << "VALENCIA reference centroids not found: ${valenciaRef} (set --valencia_ref)"
    }
    if (problems) {
        error problems.join('\n')
    }
}

/*
 * ---------------------------------------------------------------------------
 * Workflow
 * ---------------------------------------------------------------------------
 */

workflow {
    def depths = parseIntList(params.depths, 'depths')
    def seeds = parseIntList(params.seeds, 'seeds')
    def valenciaRef = params.valencia_ref ?: "${params.valencia_dir}/CST_centroids_012920.csv"
    def microbialDir = file(params.microbial_reads_dir ?: "${params.outdir}/microbial_reads")

    if (!workflow.stubRun) {
        checkDatabases(valenciaRef)
    }

    log.info """
    vaginal-depth-benchmark
    =======================
    samplesheet   : ${params.input}
    outdir        : ${params.outdir}
    microbial dir : ${microbialDir}
    depths (pairs): ${depths.join(', ')} + full
    seeds         : ${seeds.join(', ')}
    kraken2 db    : ${params.kraken2_db}
    hostile index : ${params.hostile_index ?: '(Hostile default)'}
    valencia      : ${params.valencia_dir}
    """.stripIndent()

    // Samples whose host-depleted reads are already in the store (from an
    // earlier run) skip download, QC and host removal. Their reads keep the
    // same paths, so -resume reuses their Kraken2/Bracken results too.
    def samples = readSamplesheet(params.input).collect { row ->
        def meta = row[0] + [stored: isStored(row[0].id, microbialDir)]
        [meta, row[1], row[2]]
    }

    ch_samples = channel.fromList(samples)
        .branch { meta, _u1, _u2 ->
            done: meta.stored
            remote: meta.remote
            local: true
        }

    ch_done = ch_samples.done.map { stored_meta, _u1, _u2 ->
        def meta = dropStored(stored_meta)
        log.info "${meta.id}: host-depleted reads found in ${microbialDir}, skipping download/QC/host removal"
        [
            meta,
            microbialDir.resolve("${meta.id}.microbial_R1.fastq.gz"),
            microbialDir.resolve("${meta.id}.microbial_R2.fastq.gz"),
            microbialDir.resolve("${meta.id}.host_stats.tsv"),
        ]
    }

    // 0. Download from ENA (local paths, e.g. the test data, are used as-is)
    DOWNLOAD_FASTQ(ch_samples.remote.map { meta, u1, u2 -> [dropStored(meta), u1, u2] })
    ch_raw = DOWNLOAD_FASTQ.out.reads
        .mix(ch_samples.local.map { meta, u1, u2 -> [dropStored(meta), file(u1, checkIfExists: true), file(u2, checkIfExists: true)] })

    // 1. QC
    FASTP(ch_raw)

    // 2. Host read removal (+ host read fraction)
    HOSTILE(FASTP.out.reads)

    // Delete raw and trimmed FASTQs once Hostile is done with a sample.
    if (params.delete_raw_fastq) {
        ch_to_delete = ch_raw
            .map { meta, r1, r2 -> [meta.id, [r1, r2]] }
            .join(FASTP.out.reads.map { meta, r1, r2, _json -> [meta.id, [r1, r2]] })
            .join(HOSTILE.out.reads.map { meta, _r1, _r2, _stats -> [meta.id, meta] })
            .map { _id, raw, trimmed, meta -> [meta, raw + trimmed, true] }
        CLEANUP_FASTQ(ch_to_delete)
    }

    ch_microbial = HOSTILE.out.reads.mix(ch_done)

    // 3. Subsampling jobs: full depth plus each depth x seed below the number
    //    of microbial read pairs the sample has.
    ch_jobs = ch_microbial.flatMap { meta, r1, r2, stats ->
        def row = stats.splitCsv(sep: '\t', header: true)[0]
        def nPairs = row.read_pairs_microbial.toString().toLong()
        def m = meta + [n_pairs: nPairs]
        def jobs = [[m + [depth: 'full', seed: 0, pid: "${meta.id}__full__s0".toString()], r1, r2]]
        depths.each { d ->
            if (params.skip_depths_above_available && d >= nPairs) {
                log.warn "${meta.id}: only ${nPairs} microbial read pairs; skipping depth ${d}"
                return
            }
            seeds.each { s ->
                jobs << [m + [depth: d, seed: s, pid: "${meta.id}__${d}__s${s}".toString()], r1, r2]
            }
        }
        jobs
    }

    // 3 + 4. seqtk subsampling and Kraken2 classification
    SUBSAMPLE_KRAKEN2(ch_jobs, params.kraken2_db)

    // 5. Bracken, species level
    BRACKEN(SUBSAMPLE_KRAKEN2.out.report, params.kraken2_db)

    ch_bracken_files = BRACKEN.out.bracken.map { _meta, f -> f }.collect(sort: true)

    // 6. Bracken -> VALENCIA input
    BRACKEN_TO_VALENCIA(ch_bracken_files, valenciaRef)

    // 7. CST assignment
    VALENCIA(BRACKEN_TO_VALENCIA.out.csv, params.valencia_dir, valenciaRef)

    // 8. Compare every subsample with full depth
    ch_host_stats = ch_microbial.map { _meta, _r1, _r2, stats -> stats }.collect(sort: true)
    COMPARE_DEPTHS(ch_bracken_files, VALENCIA.out.csv, ch_host_stats)
}
