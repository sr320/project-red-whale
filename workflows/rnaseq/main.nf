#!/usr/bin/env nextflow
/*
 * Red Whale :: RNA-seq workflow — FASTQ in, gene and transcript abundance out,
 * for the studies whose methylation has paired RNA-seq (PLAN.md §7.2, Goal 2).
 *
 *   FASTQC
 *   FASTP -> SALMON_QUANT (decoy-aware index: rna.fna + genomic.fna as decoys,
 *            built once per assembly by SALMON_INDEX and cached like the Bismark index)
 *         -> GENE_MATRICES (tximport-style: transcript -> gene with tx2gene.tsv)
 *         -> RNASEQ_QC (qc_summary.tsv, the gate) -> MULTIQC -> MANIFEST
 *
 * Inputs come from the reference bundle (`whale fetch-reference --rnaseq`
 * adds rna.fna and tx2gene.tsv; docs/reference_bundle.md) and the study's
 * RNA-seq sample sheet, data/studies/<STUDY_ID>/rnaseq/samplesheet.tsv
 * (`whale fetch-rnaseq-samplesheet`), with columns sample_id, run_accession,
 * fastq_1, fastq_2 (empty for single-end). FASTQ paths are relative to
 * ${params.rnaseq_raw_dir} (default ${params.raw_dir}/<STUDY_ID>/rnaseq/) unless absolute.
 *
 * Everything is published under ${params.outdir}/<STUDY_ID>/rnaseq/:
 *   salmon/<sample>/          quant.sf, aux_info/, lib_format_counts.json, logs/
 *   matrices/                 gene_{tpm,counts,length}.tsv.gz, transcript_{tpm,counts}.tsv.gz
 *   qc/                       FastQC and fastp reports
 *   qc_summary.tsv, multiqc_report.html, run_manifest.json
 *
 * When a run succeeds it records itself with `whale record-rnaseq` (gene
 * matrices, QC table and manifest committed under data/studies/<STUDY_ID>/rnaseq/,
 * per-sample files uploaded to the data host); --record_status false turns that off.
 *
 *   nextflow run workflows/rnaseq -c config/<STUDY_ID>.config -profile raven
 *   nextflow run workflows/rnaseq -profile test -stub         # smoke test
 *   nextflow run workflows/rnaseq -profile test,docker        # every tool, simulated reads
 */

nextflow.enable.dsl = 2

include { FASTQC }        from '../../modules/rnaseq/fastqc.nf'
include { FASTP }         from '../../modules/rnaseq/fastp.nf'
include { SALMON_INDEX }  from '../../modules/rnaseq/salmon.nf'
include { SALMON_QUANT }  from '../../modules/rnaseq/salmon.nf'
include { GENE_MATRICES } from '../../modules/rnaseq/matrices.nf'
include { RNASEQ_QC }     from '../../modules/rnaseq/matrices.nf'
include { MULTIQC }       from '../../modules/rnaseq/multiqc.nf'
include { MANIFEST }      from '../../modules/rnaseq/manifest.nf'
include { runAssemblies } from '../../modules/common/species.nf'

def bundleDir(String asm) {
    return "${params.reference_dir}/${asm}"
}

// One assembly's quantification: <outdir>/<STUDY_ID>/<ASSEMBLY>/rnaseq (FastQC and
// fastp reports, which no assembly changes, stay in <outdir>/<STUDY_ID>/rnaseq/qc).
def rnaseqOutdir(String asm) {
    return "${params.outdir}/${params.study_id}/${asm}/rnaseq"
}

// From the command line (--salmon_decoys false) the value arrives as a string.
def decoysOn() {
    return !(params.salmon_decoys.toString().toLowerCase() in ['false', '0', 'no'])
}

def indexName() {
    return decoysOn() ? 'salmon_index' : 'salmon_index_nodecoy'
}

def rawDir() {
    return params.rnaseq_raw_dir ?: "${params.raw_dir}/${params.study_id}/rnaseq"
}

def resolveFastq(String p) {
    if (!p) return null
    def f = p.startsWith('/') ? file(p) : file("${rawDir()}/${p}")
    if (!f.exists()) error "FASTQ not found: ${f}"
    return f
}

def bundleFile(String asm, String name) {
    def f = file("${bundleDir(asm)}/${name}")
    if (!f.exists()) {
        error "${f} is missing. RNA-seq needs the reference bundle's transcript files: " +
              "whale fetch-reference --rnaseq (docs/reference_bundle.md)."
    }
    return f
}

// A cached Salmon index must have been built from the bundle's current
// rna.fna (and genomic.fna, for the decoys) with this run's settings.
def checkCachedIndex(String asm) {
    def index = file("${params.salmon_index_dir ? "${params.salmon_index_dir}/${asm}" : bundleDir(asm)}/${indexName()}")
    def info  = index.resolve('whale_index.json')
    if (!info.exists()) return
    def built = new groovy.json.JsonSlurper().parse(info.toFile())
    def stale = []
    if (built.kmer != params.salmon_kmer) stale << "k ${built.kmer}, not ${params.salmon_kmer}"
    if ((built.index_args ?: '') != (params.salmon_index_args ?: '')) stale << "index args '${built.index_args}'"
    def prov = file("${bundleDir(asm)}/reference_provenance.json")
    if (prov.exists()) {
        def files = new groovy.json.JsonSlurper().parse(prov.toFile()).files
        def rna_sha = files.find { it.file == 'rna.fna' }?.sha256
        def genome_sha = files.find { it.file == 'genomic.fna' }?.sha256
        if (rna_sha && built.transcripts_sha256 != rna_sha) stale << 'a different rna.fna'
        if (built.decoys && genome_sha && built.genome_sha256 != genome_sha) stale << 'a different genomic.fna'
    }
    if (stale) {
        error "The Salmon index ${index} was built with ${stale.join(', ')} than this run uses. " +
              "Delete ${index} to rebuild it."
    }
}

def gitCommit() {
    try {
        def proc = ['git', '-C', projectDir.toString(), 'rev-parse', 'HEAD'].execute()
        proc.waitFor()
        return proc.exitValue() == 0 ? proc.text.trim() : null
    } catch (Exception ignored) {
        return null
    }
}

// Run `whale record-rnaseq` in the checkout the run was launched from. A
// failure is reported but does not fail the run; it can be repeated by hand.
def recordRun(String asm) {
    def results = rnaseqOutdir(asm)
    def cmd = [params.whale_cmd, 'record-rnaseq', '--results', results.toString(), '--run-name', workflow.runName]
    log.info "Recording the run: ${cmd.join(' ')}"
    try {
        def pb = new ProcessBuilder(cmd).directory(workflow.launchDir.toFile()).redirectErrorStream(true)
        def proc = pb.start()
        proc.inputStream.eachLine { log.info "  ${it}" }
        if (proc.waitFor() != 0) {
            log.warn "whale record-rnaseq failed (exit ${proc.exitValue()}); fix the cause and run: ${cmd.join(' ')}"
        }
    } catch (Exception e) {
        log.warn "Could not run ${params.whale_cmd} (${e.message}); is it on PATH in the head job? Then run: ${cmd.join(' ')}"
    }
}

workflow {
    main:
    if (!params.study_id) error "params.study_id is not set (study config)"
    def samplesheet = file(params.rnaseq_samplesheet ?: "data/studies/${params.study_id}/rnaseq/samplesheet.tsv")
    if (!samplesheet.exists()) {
        error "No RNA-seq sample sheet at ${samplesheet}; build it with whale fetch-rnaseq-samplesheet (docs/rnaseq.md)."
    }
    // The assembly is a dimension of the run (PLAN.md §4.1): reads are trimmed once,
    // then quantified against each assembly's own transcripts and gene IDs.
    def assemblies = runAssemblies()
    log.info "Quantifying against ${assemblies.size()} annotation${assemblies.size() == 1 ? '' : 's'}: ${assemblies.join(', ')}"
    def bundles = assemblies.collectEntries { asm ->
        checkCachedIndex(asm)
        [asm, [transcripts: bundleFile(asm, 'rna.fna'), tx2gene: bundleFile(asm, 'tx2gene.tsv'),
               genome: decoysOn() ? bundleFile(asm, 'genomic.fna') : []]]
    }

    def rows = samplesheet.splitCsv(header: true, sep: '\t')
    def ids = rows*.sample_id
    def dupes = ids.findAll { id -> ids.count(id) > 1 }.unique()
    if (dupes) error "sample_id repeated in ${samplesheet}: ${dupes}"

    reads_ch = Channel
        .fromList(rows)
        .map { row ->
            def reads = [resolveFastq(row.fastq_1), resolveFastq(row.fastq_2)].findAll { it != null }
            if (!reads) error "no FASTQ for sample ${row.sample_id}"
            tuple(row.sample_id, reads)
        }

    // Shared by every assembly.
    FASTQC(reads_ch)
    FASTP(reads_ch)
    fastp_json = FASTP.out.json.map { sid, f -> f }.collect().map { files -> [files] }      // one item: the list
    fastqc_zip = FASTQC.out.zip.map { sid, f -> f }.flatten().collect().map { files -> [files] }

    // Per assembly from here on. Every channel item below starts with its assembly.
    SALMON_INDEX(Channel.fromList(assemblies.collect { asm -> tuple(asm, bundles[asm].transcripts, bundles[asm].genome) }),
                 indexName())
    index_ch = SALMON_INDEX.out.index                                       // (asm, index)
    quant_in = FASTP.out.reads
        .map { sample_id, reads -> tuple(sample_id, [reads].flatten()) }
        .combine(index_ch)
        .map { sample_id, reads, asm, index -> tuple(asm, sample_id, reads, index) }
    SALMON_QUANT(quant_in)

    quant_dirs = SALMON_QUANT.out.quant.map { asm, sid, dir -> tuple(asm, dir) }.groupTuple()   // (asm, [dirs])
    tx2gene_ch = Channel.fromList(assemblies.collect { asm -> tuple(asm, bundles[asm].tx2gene) })
    GENE_MATRICES(quant_dirs.combine(tx2gene_ch, by: 0), samplesheet)
    RNASEQ_QC(quant_dirs.combine(fastp_json)
                  .map { asm, dirs, jsons -> tuple(asm, dirs + jsons) }
                  .join(GENE_MATRICES.out.dir),
              samplesheet)
    MULTIQC(quant_dirs.combine(fastp_json).combine(fastqc_zip)
                .map { asm, dirs, jsons, zips -> tuple(asm, dirs + jsons + zips) })

    versions_ch = FASTQC.out.versions
        .mix(FASTP.out.versions, SALMON_QUANT.out.versions, MULTIQC.out.versions)
        .collect()
    def commit = workflow.commitId ?: gitCommit()
    manifest_in = Channel.fromList(assemblies.collect { asm ->
        tuple(asm, bundles[asm].transcripts, bundles[asm].tx2gene, groovy.json.JsonOutput.toJson([
            study_id: params.study_id, workflow: 'rnaseq', genome_assembly: asm, assemblies_in_run: assemblies,
            salmon_decoys: decoysOn(),
            salmon_kmer: params.salmon_kmer, salmon_index_args: params.salmon_index_args,
            salmon_quant_args: params.salmon_quant_args, fastp_args: params.fastp_args,
            se_adapter: params.se_adapter, tag_seq: params.tag_seq,
            rnaseq_min_mapping: params.rnaseq_min_mapping, rnaseq_min_mapped: params.rnaseq_min_mapped,
            rnaseq_min_genes: params.rnaseq_min_genes, profile: workflow.profile,
            nextflow_version: nextflow.version.toString(), run_name: workflow.runName,
            commit: commit, session: workflow.sessionId.toString(),
        ]))
    })
    // Hold each assembly's manifest until its QC table is written: the manifest marks the run complete.
    MANIFEST(manifest_in.join(index_ch).join(GENE_MATRICES.out.dir).join(RNASEQ_QC.out.summary)
                 .map { asm, transcripts, tx2gene, run_params, index, matrices, qc ->
                     tuple(asm, transcripts, tx2gene, index, matrices, run_params) },
             versions_ch, samplesheet)

    onComplete:
    if (workflow.success && params.record_status && !workflow.stubRun) {
        runAssemblies().each { asm -> recordRun(asm) }
    }
}
