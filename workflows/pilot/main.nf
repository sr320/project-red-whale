#!/usr/bin/env nextflow
/*
 * Red Whale :: pilot step — the library type, before any full run.
 *
 * PLAN.md §6, lessons 1 to 3: a study aligned in the wrong Bismark mode maps
 * a third of its reads, a synthetic tail on a read raises its methylation,
 * and mates deposited the wrong way round map nothing. All three show in a
 * slice of a few libraries, so this runs first, on the lead assembly:
 *
 *   PILOT_SUBSAMPLE (slice, base composition, trim)
 *     -> PILOT_ALIGN x {directional, non_directional, pbat} (+ M-bias)
 *     -> PILOT_REPORT -> <outdir>/<STUDY_ID>/pilot/<ASSEMBLY>/pilot.{json,tsv}
 *
 * Then, from the study's worktree, `whale record-pilot` writes the choice to
 * data/studies/<STUDY_ID>/pilot.yaml. The methylation workflow will not start
 * a study without it, or with settings that differ from it.
 *
 * It reads the study config, so it uses the chemistry preset, trim_args and
 * --score_min of the full run, and FASTQ as deposited (swap_mates is not
 * applied: a swapped library is what it is looking for).
 *
 *   nextflow run workflows/pilot -c config/<STUDY_ID>.config -profile klone
 *   nextflow run workflows/pilot -profile test -stub
 *
 *   --pilot_samples  sample_ids, comma-separated, or `all` (default: the first two in the sheet)
 *   --pilot_reads    reads (pairs) taken from each library   (default 1,000,000)
 *   --pilot_skip     reads skipped at the start of each file (default 250,000)
 */

nextflow.enable.dsl = 2

include { BISMARK_GENOME_PREPARATION } from '../../modules/methylation/bismark.nf'
include { PILOT_SUBSAMPLE }            from '../../modules/methylation/pilot.nf'
include { PILOT_ALIGN }                from '../../modules/methylation/pilot.nf'
include { PILOT_REPORT }               from '../../modules/methylation/pilot.nf'
include { runAssemblies }              from '../../modules/common/species.nf'

// The trim preset of each base-resolution chemistry (workflows/methylation).
def trimPreset(String chemistry) {
    return chemistry == 'rrbs' ? '--rrbs' : ''
}

def resolveFastq(String p) {
    if (!p) return null
    def f = p.startsWith('/') ? file(p) : file("${params.raw_dir}/${params.study_id}/${p}")
    if (!f.exists()) error "FASTQ not found: ${f}"
    return f
}

// The mode is what the pilot varies, so a mode already in the study config is dropped.
def baseAlignArgs() {
    return (params.bismark_align_args ?: '').toString()
        .replaceAll(/--(non_directional|pbat)\b/, '').trim().replaceAll(/\s+/, ' ')
}

workflow {
    main:
    if (!params.study_id)    error "params.study_id is not set (study config)"
    if (!params.samplesheet) error "params.samplesheet is not set (study config)"
    if (!params.chemistry)   error "params.chemistry is not set (study config)"

    // One assembly: the lead (the first listed), unless --genome_assembly names another.
    def asm = runAssemblies()[0]
    def samplesheet = file(params.samplesheet, checkIfExists: true)
    def rows = samplesheet.splitCsv(header: true, sep: '\t')
    def wanted = params.pilot_samples == 'all' ? rows*.sample_id
        : params.pilot_samples ? params.pilot_samples.toString().split(',').collect { it.trim() }.findAll { it }
        : rows*.sample_id.take(2)
    def unknown = wanted.findAll { !(it in rows*.sample_id) }
    if (unknown) error "pilot_samples lists samples not in the sample sheet: ${unknown}"
    log.info "Pilot of ${params.study_id} on ${asm}: ${wanted.join(', ')} " +
             "(${params.pilot_reads as int} reads each, after skipping ${params.pilot_skip as int})"

    reads_ch = Channel.fromList(rows.findAll { it.sample_id in wanted }.collect { row ->
        def reads = [resolveFastq(row.fastq_1), resolveFastq(row.fastq_2)].findAll { it != null }
        if (!reads) error "no FASTQ for sample ${row.sample_id}"
        tuple(row.sample_id, reads)
    })

    def trim_args = [trimPreset(params.chemistry), params.trim_args].findAll { it }.join(' ')
    PILOT_SUBSAMPLE(reads_ch, trim_args)

    BISMARK_GENOME_PREPARATION(Channel.of(tuple(asm, file("${params.reference_dir}/${asm}/genomic.fna", checkIfExists: true))))

    modes_ch = Channel.of(['directional', ''], ['non_directional', '--non_directional'], ['pbat', '--pbat'])
    align_in = PILOT_SUBSAMPLE.out.reads
        .map { sample_id, reads -> tuple(sample_id, [reads].flatten()) }
        .combine(modes_ch)
        .combine(BISMARK_GENOME_PREPARATION.out.genome_dir)
        .map { sample_id, reads, mode, mode_args, a, genome_dir -> tuple(a, sample_id, mode, mode_args, reads, genome_dir) }
    PILOT_ALIGN(align_in, baseAlignArgs())

    report_in = PILOT_ALIGN.out.reports
        .map { a, report, mbias -> tuple(a, [report, mbias]) }
        .groupTuple()
        .map { a, files -> tuple(a, files.flatten()) }
        .combine(PILOT_SUBSAMPLE.out.composition.collect().map { [it] })
        .map { a, files, composition -> tuple(a, files + composition) }
    PILOT_REPORT(report_in, groovy.json.JsonOutput.toJson([
        chemistry: params.chemistry, pilot_samples: wanted,
        pilot_reads: params.pilot_reads as int, pilot_skip: params.pilot_skip as int,
        bismark_align_args: baseAlignArgs(), trim_preset: trimPreset(params.chemistry),
        trim_args: (params.trim_args ?: '').toString().trim(),
        non_conversion_filter: params.filter_non_conversion ? params.non_conversion_args : null,
        nextflow_version: nextflow.version.toString(), run_name: workflow.runName,
    ]))

    onComplete:
    if (workflow.success) {
        def dir = "${params.outdir}/${params.study_id}/pilot/${runAssemblies()[0]}"
        log.info "Pilot written to ${dir}. Read pilot.tsv, then record the choice from the study's worktree:\n" +
                 "  ${params.whale_cmd} record-pilot --results ${dir}"
    }
}
