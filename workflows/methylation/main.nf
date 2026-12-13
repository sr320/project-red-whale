#!/usr/bin/env nextflow
/*
 * Red Whale :: methylation workflow — FASTQ in, per-sample methylome out.
 *
 * Still to come (PLAN.md §5): 1 kb tiles and the study report.
 *
 *   FASTQC -> TRIM_GALORE -> BISMARK_ALIGN -> BISMARK_DEDUPLICATE (not RRBS)
 *     -> BISMARK_FILTER_NON_CONVERSION (only with params.filter_non_conversion)
 *     -> BISMARK_METHYLATION_EXTRACTOR -> CPG_SUMMARY -> QC_GATE
 *                                      -> FEATURE_SUMMARY (genes) -> MANIFEST
 *
 * With params.align_chunk_pairs > 0 (the klone profile), alignment and
 * deduplication run as COUNT_READ_PAIRS -> BISMARK_ALIGN_CHUNK (one task per
 * chunk of that many read pairs) -> MERGE_ALIGN_CHUNKS; see bismark.nf.
 *
 * When a run on a study branch succeeds, it records itself: `whale
 * record-run` commits qc_summary.tsv, run_manifest.json, the methylome
 * manifest and the study summary, uploads the methylomes to the data host,
 * moves status.yaml on (aligned, called, qc_passed, summarized) and pushes.
 * The dashboard then shows the stage and the study's findings. Turn it off
 * with --record_status false.
 *
 * The sample sheet (data/studies/<STUDY_ID>/samplesheet.tsv) has columns
 * sample_id, run_accession, fastq_1, fastq_2 (empty for single-end). FASTQ
 * paths are relative to ${params.raw_dir}/<STUDY_ID>/ unless absolute.
 * Libraries in params.swap_mates were deposited with read 1 and read 2
 * exchanged; their fastq_2 is used as read 1 (the samplesheet stays as ENA
 * has it).
 *
 *   nextflow run workflows/methylation -c config/<STUDY_ID>.config -profile raven,docker
 *   nextflow run workflows/methylation -profile test -stub        # smoke test
 *   nextflow run workflows/methylation -profile test,docker       # every tool, simulated reads (make real-run)
 */

nextflow.enable.dsl = 2

include { FASTQC }                        from '../../modules/methylation/fastqc.nf'
include { TRIM_GALORE }                   from '../../modules/methylation/trim_galore.nf'
include { BISMARK_GENOME_PREPARATION }    from '../../modules/methylation/bismark.nf'
include { BISMARK_ALIGN }                 from '../../modules/methylation/bismark.nf'
include { BISMARK_DEDUPLICATE }           from '../../modules/methylation/bismark.nf'
include { COUNT_READ_PAIRS }              from '../../modules/methylation/bismark.nf'
include { BISMARK_ALIGN_CHUNK }           from '../../modules/methylation/bismark.nf'
include { MERGE_ALIGN_CHUNKS }            from '../../modules/methylation/bismark.nf'
include { BISMARK_METHYLATION_EXTRACTOR } from '../../modules/methylation/bismark.nf'
include { BISMARK_FILTER_NON_CONVERSION } from '../../modules/methylation/bismark.nf'
include { CPG_SUMMARY }                   from '../../modules/methylation/qc.nf'
include { QC_GATE }                       from '../../modules/methylation/qc.nf'
include { FEATURE_SUMMARY }               from '../../modules/methylation/features.nf'
include { MANIFEST }                      from '../../modules/methylation/manifest.nf'
include { runAssemblies; assemblyOutdir } from '../../modules/common/species.nf'

// Mirrors registry/controlled_vocabularies/assay_chemistry.yaml (base-resolution terms).
def chemistries() {
    return [
        wgbs : [deduplicate: true,  trim: '',       align: ''],
        emseq: [deduplicate: true,  trim: '',       align: ''],
        pbat : [deduplicate: true,  trim: '',       align: '--pbat'],
        rrbs : [deduplicate: false, trim: '--rrbs', align: ''],
        // epiGBS: AseI/NsiI digest, not MspI, so no --rrbs end-trimming; duplicates kept.
        // Reduced representation reads only next to the cut sites, so far fewer
        // CpGs reach 5x than in whole-genome data. PROVISIONAL: set 2026-12-07
        // after one study (JOHNSON2020_DERMO_GILL_EPIGBS: 17k-893k CpGs at 5x,
        // median 337k; 28 of 40 libraries pass). Review when a second epiGBS
        // study has run.
        epigbs: [deduplicate: false, trim: '', align: '', qc: [min_cpgs_5x: 100000]],
        // MBD-enriched bisulfite: random-sheared after capture, so duplicates are removed.
        // Its QC gate differs from whole-genome data on two thresholds. Only
        // the methylated part of the genome is captured, so far fewer CpGs
        // reach 5x; and conversion, estimated from non-CpG methylation with no
        // spike-in, carries the read-end artefact of the library kits used.
        // PROVISIONAL: set 2026-12-02 after seeing one study
        // (VENKATARAMAN2020_OA_GONAD_MBDBS: 0.52-0.91 million CpGs at 5x,
        // conversion 97.6-98.0%). Review when a second MBD-BS study has run.
        mbd_bs: [deduplicate: true, trim: '', align: '', qc: [min_conversion: 97.5, min_cpgs_5x: 500000]],
        // Capture of bisulfite-converted DNA: random-sheared, so duplicates are
        // PCR copies and are removed; no trim or align preset.
        bs_capture: [deduplicate: true, trim: '', align: ''],
    ]
}

// The QC gate's thresholds: the general defaults, then the chemistry's own,
// then any value set in params (base.config, a study config or the command line).
def qcGate(Map chem) {
    def gate = [min_mapping: 20.0, min_conversion: 98.0, min_cpgs_5x: 1000000]
    gate.putAll(chem.qc ?: [:])
    if (params.qc_min_mapping != null)    gate.min_mapping    = params.qc_min_mapping as BigDecimal
    if (params.qc_min_conversion != null) gate.min_conversion = params.qc_min_conversion as BigDecimal
    if (params.qc_min_cpgs_5x != null)    gate.min_cpgs_5x    = params.qc_min_cpgs_5x as Integer
    return gate
}

def resolveFastq(String p) {
    if (!p) return null
    def f = p.startsWith('/') ? file(p) : file("${params.raw_dir}/${params.study_id}/${p}")
    if (!f.exists()) error "FASTQ not found: ${f}"
    return f
}

// A library in params.swap_mates, read 1 and read 2 exchanged. Nextflow's task
// hash does not see the order of a task's input files, so the pair is linked
// under its own names (work/swap_mates/<id>/<id>_swapped_{1,2}.fastq.gz): its
// tasks then miss the -resume cache of a run that read it unswapped.
def swapMates(String sample_id, List reads) {
    def dir = file("${workflow.workDir}/swap_mates/${sample_id}")
    dir.mkdirs()
    return [reads[1], reads[0]].withIndex().collect { f, i ->
        f.mklink(dir.resolve("${sample_id}_swapped_${i + 1}.fastq.gz"), overwrite: true)
    }
}

// A cached Bismark index must have been built from the bundle's current
// genomic.fna (fetch-reference may have replaced it since).
def checkCachedIndex(String asm) {
    def index = file("${params.bismark_index_dir ? "${params.bismark_index_dir}/${asm}" : "${params.reference_dir}/${asm}"}/bismark_genome")
    def built = index.resolve('genome.sha256')
    def prov  = file("${params.reference_dir}/${asm}/reference_provenance.json")
    if (!built.exists() || !prov.exists()) return
    def want = new groovy.json.JsonSlurper().parse(prov.toFile()).files.find { it.file == 'genomic.fna' }?.sha256
    def have = built.text.trim()
    if (want && have != want) {
        error "The Bismark index ${index} was built from a different genomic.fna than " +
              "${asm}'s reference bundle now holds. Delete ${index} to rebuild it."
    }
}

// The commit the pipeline code came from. workflow.commitId is only set for
// runs of a remote repository (nextflow run <github repo>), never for a run
// from a checkout, which is how every study runs.
def gitCommit() {
    try {
        def proc = ['git', '-C', projectDir.toString(), 'rev-parse', 'HEAD'].execute()
        proc.waitFor()
        return proc.exitValue() == 0 ? proc.text.trim() : null
    } catch (Exception ignored) {
        return null
    }
}

// Run `whale record-run` in the checkout the run was launched from, once for
// one assembly's results. A failure here is reported but does not fail the
// run: its outputs are complete, and record-run can be repeated by hand.
def recordRun(String asm) {
    def results = assemblyOutdir(asm)
    def cmd = [params.whale_cmd, 'record-run', '--results', results.toString(), '--run-name', workflow.runName]
    log.info "Recording the run: ${cmd.join(' ')}"
    try {
        def pb = new ProcessBuilder(cmd).directory(workflow.launchDir.toFile()).redirectErrorStream(true)
        def proc = pb.start()
        proc.inputStream.eachLine { log.info "  ${it}" }
        if (proc.waitFor() != 0) {
            log.warn "whale record-run failed (exit ${proc.exitValue()}); fix the cause and run: ${cmd.join(' ')}"
        }
    } catch (Exception e) {
        log.warn "Could not run ${params.whale_cmd} (${e.message}); is it on PATH in the head job? Then run: ${cmd.join(' ')}"
    }
}

// C/T SNP masks (one per assembly, each called on that assembly): params.snp_mask
// is a mask folder, or several comma-separated. Each is matched to its assembly
// by its own mask_manifest.json, so a mask is never applied to another
// assembly's calls. Returns assembly -> [bed, info]; assemblies without a mask
// are run unmasked and recorded as such.
def snpMasks(List assemblies) {
    def out = [:]
    if (!params.snp_mask) return out
    params.snp_mask.toString().split(',').collect { it.trim() }.findAll { it }.each { dir ->
        def bed = file("${dir}/cpg_mask.bed.gz", checkIfExists: true)
        def mm = new groovy.json.JsonSlurper().parse(file("${dir}/mask_manifest.json", checkIfExists: true).toFile())
        def asm = mm.params.genome_assembly
        if (!(asm in assemblies)) {
            error "SNP mask ${mm.params.mask_id} is for ${asm}, which this run does not align to (${assemblies})"
        }
        if (out.containsKey(asm)) error "two SNP masks given for ${asm}: ${out[asm].info.mask_id} and ${mm.params.mask_id}"
        out[asm] = [bed: bed, info: [mask_id: mm.params.mask_id, sha256: mm.outputs['cpg_mask.bed.gz'],
                                     cpgs_masked: mm.counts.cpgs_masked]]
    }
    return out
}

// No full run without the pilot step (PLAN.md §6, lessons 1 to 3; workflows/pilot):
// data/studies/<STUDY_ID>/pilot.yaml, written by `whale record-pilot`, holds the
// Bismark mode, the clipping and the swapped libraries a person chose from the
// pilot, and this run must use them.
def modeFlags(Object s) {
    return (s ?: '').toString().split(/\s+/).findAll { it in ['--non_directional', '--pbat'] }.sort()
}

def argWords(Object s) {
    return (s ?: '').toString().trim().split(/\s+/).findAll { it }.join(' ')
}

def checkPilot() {
    if (!params.require_pilot) return
    def f = file("${workflow.launchDir}/data/studies/${params.study_id}/pilot.yaml")
    if (!f.exists()) {
        error "No pilot is recorded for ${params.study_id} (${f}). Run workflows/pilot with this study's " +
              "config, then `whale record-pilot` (docs/adding_a_study.md, step 7)."
    }
    def pilot = new org.yaml.snakeyaml.Yaml().load(f.text)
    def problems = []
    if (modeFlags(params.bismark_align_args) != modeFlags(pilot.bismark_mode_args)) {
        problems << "bismark_align_args has mode ${modeFlags(params.bismark_align_args) ?: '(directional)'}, the pilot recorded ${modeFlags(pilot.bismark_mode_args) ?: '(directional)'}"
    }
    if (argWords(params.trim_args) != argWords(pilot.trim_args)) {
        problems << "trim_args is '${argWords(params.trim_args)}', the pilot recorded '${argWords(pilot.trim_args)}'"
    }
    if ((params.swap_mates ?: []).collect { it.toString() }.sort() != (pilot.swap_mates ?: []).collect { it.toString() }.sort()) {
        problems << "swap_mates is ${params.swap_mates ?: []}, the pilot recorded ${pilot.swap_mates ?: []}"
    }
    if (problems) {
        error "config/${params.study_id}.config does not match the recorded pilot (${f}):\n  - " + problems.join('\n  - ')
    }
}

workflow {
    main:
    if (!params.study_id)    error "params.study_id is not set (study config)"
    if (!params.samplesheet) error "params.samplesheet is not set (study config)"
    def known = chemistries()
    if (!known.containsKey(params.chemistry)) {
        error "params.chemistry must be one of ${known.keySet()} (enrichment assays use their own workflow); got ${params.chemistry}"
    }
    def chem = known[params.chemistry]
    checkPilot()
    def gate = qcGate(chem)
    log.info "QC gate (${params.chemistry}): mapping >= ${gate.min_mapping}%, conversion >= ${gate.min_conversion}%, CpGs at >=5x >= ${gate.min_cpgs_5x}"

    // The assembly is a dimension of the run (PLAN.md §4.1): reads are trimmed
    // once, then everything from alignment on is done per assembly and
    // published under <outdir>/<STUDY_ID>/<ASSEMBLY>/.
    def assemblies = runAssemblies()
    log.info "Aligning to ${assemblies.size()} assembl${assemblies.size() == 1 ? 'y' : 'ies'}: ${assemblies.join(', ')}"
    def samplesheet = file(params.samplesheet, checkIfExists: true)
    def masks = snpMasks(assemblies)
    def bundles = assemblies.collectEntries { asm ->
        checkCachedIndex(asm)
        [asm, [fasta   : file("${params.reference_dir}/${asm}/genomic.fna", checkIfExists: true),
               features: file("${params.reference_dir}/${asm}/features", checkIfExists: true)]]
    }

    def sample_ids = samplesheet.splitCsv(header: true, sep: '\t')*.sample_id
    def unknown = params.swap_mates.findAll { !(it in sample_ids) }
    if (unknown) error "swap_mates lists samples not in the sample sheet: ${unknown}"

    reads_ch = Channel
        .fromPath(samplesheet)
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            def reads = [resolveFastq(row.fastq_1), resolveFastq(row.fastq_2)].findAll { it != null }
            if (!reads) error "no FASTQ for sample ${row.sample_id}"
            if (row.sample_id in params.swap_mates) {
                if (reads.size() != 2) error "swap_mates lists ${row.sample_id}, which is not paired-end"
                reads = swapMates(row.sample_id, reads)
            }
            tuple(row.sample_id, reads)
        }

    // Shared by every assembly.
    FASTQC(reads_ch)
    TRIM_GALORE(reads_ch, [chem.trim, params.trim_args].findAll { it }.join(' '))

    // Per assembly from here on. Every channel item below starts with its assembly.
    BISMARK_GENOME_PREPARATION(Channel.fromList(assemblies.collect { asm -> tuple(asm, bundles[asm].fasta) }))
    genome_ch = BISMARK_GENOME_PREPARATION.out.genome_dir                  // (asm, genome_dir)

    def align_args = [chem.align, params.bismark_align_args].findAll { it }.join(' ')
    def chunk_pairs = (params.align_chunk_pairs ?: 0) as long
    def bam_ch
    def align_reports
    def dedup_reports
    def align_versions
    if (chunk_pairs > 0) {
        // Each library as chunks of chunk_pairs read pairs, then joined (and
        // deduplicated) per library; outputs as from the unchunked steps.
        COUNT_READ_PAIRS(TRIM_GALORE.out.reads.map { sample_id, reads -> tuple(sample_id, [reads].flatten()) })
        chunks_ch = COUNT_READ_PAIRS.out.counted.flatMap { sample_id, reads, n_text ->
            def n = n_text.trim() as long
            if (n < 1) error "no reads counted for ${sample_id} after trimming"
            def n_chunks = ((n + chunk_pairs - 1) / chunk_pairs) as int
            (0..<n_chunks).collect { i ->
                tuple(sample_id, n_chunks, String.format('chunk%04d', i + 1), i * chunk_pairs + 1, Math.min((i + 1) * chunk_pairs, n), reads)
            }
        }
        align_in = chunks_ch
            .combine(genome_ch)
            .map { sample_id, n_chunks, chunk_id, first, last, reads, asm, genome_dir ->
                tuple(asm, sample_id, chunk_id, first, last, reads, genome_dir) }
        n_chunks_ch = chunks_ch.map { sample_id, n_chunks, chunk_id, first, last, reads -> tuple(sample_id, n_chunks) }.unique()
        BISMARK_ALIGN_CHUNK(align_in, align_args)
        // Wait for every chunk of a library (per assembly) before joining.
        merge_in = BISMARK_ALIGN_CHUNK.out.bam
            .map { asm, sample_id, chunk_id, bam, report -> tuple(sample_id, asm, chunk_id, bam, report) }
            .combine(n_chunks_ch, by: 0)
            .map { sample_id, asm, chunk_id, bam, report, n_chunks -> tuple(groupKey([asm, sample_id], n_chunks), chunk_id, bam, report) }
            .groupTuple()
            .map { key, chunk_ids, bams, reports -> def k = key.getGroupTarget(); tuple(k[0], k[1], chunk_ids, bams, reports) }
        MERGE_ALIGN_CHUNKS(merge_in, chem.deduplicate)
        bam_ch = MERGE_ALIGN_CHUNKS.out.bam
        align_reports = MERGE_ALIGN_CHUNKS.out.report
        dedup_reports = Channel.empty()
        align_versions = BISMARK_ALIGN_CHUNK.out.versions
    } else {
        align_in = TRIM_GALORE.out.reads
            .map { sample_id, reads -> tuple(sample_id, [reads].flatten()) }
            .combine(genome_ch)
            .map { sample_id, reads, asm, genome_dir -> tuple(asm, sample_id, reads, genome_dir) }
        BISMARK_ALIGN(align_in, align_args)
        align_reports = BISMARK_ALIGN.out.report
        align_versions = BISMARK_ALIGN.out.versions
        if (chem.deduplicate) {
            BISMARK_DEDUPLICATE(BISMARK_ALIGN.out.bam)
            bam_ch = BISMARK_DEDUPLICATE.out.bam
            dedup_reports = BISMARK_DEDUPLICATE.out.report
        } else {
            bam_ch = BISMARK_ALIGN.out.bam
            dedup_reports = Channel.empty()
        }
    }

    def filter_reports = Channel.empty()
    if (params.filter_non_conversion) {
        log.info "Non-conversion filter: filter_non_conversion ${params.non_conversion_args}"
        BISMARK_FILTER_NON_CONVERSION(bam_ch, params.non_conversion_args)
        bam_ch = BISMARK_FILTER_NON_CONVERSION.out.bam
        filter_reports = BISMARK_FILTER_NON_CONVERSION.out.report
    }

    BISMARK_METHYLATION_EXTRACTOR(bam_ch.combine(genome_ch, by: 0))        // (asm, sample, bam, genome_dir)

    CPG_SUMMARY(BISMARK_METHYLATION_EXTRACTOR.out.cpg)
    qc_inputs = align_reports
        .mix(dedup_reports, filter_reports,
             BISMARK_METHYLATION_EXTRACTOR.out.qc.map { asm, sid, mbias, splitting -> tuple(asm, splitting) },
             CPG_SUMMARY.out.summary)
        .groupTuple()
        .map { asm, files -> tuple(asm, files.flatten()) }
    QC_GATE(qc_inputs, samplesheet, gate)

    features_ch = Channel.fromList(assemblies.collect { asm ->
        tuple(asm, bundles[asm].features, masks[asm]?.bed ?: [])
    })
    FEATURE_SUMMARY(BISMARK_METHYLATION_EXTRACTOR.out.cpg.combine(features_ch, by: 0))

    versions_ch = FASTQC.out.versions
        .mix(TRIM_GALORE.out.versions, align_versions, BISMARK_METHYLATION_EXTRACTOR.out.versions)
        .collect()

    def commit = workflow.commitId ?: gitCommit()
    manifest_in = Channel.fromList(assemblies.collect { asm ->
        tuple(asm, bundles[asm].fasta, bundles[asm].features, groovy.json.JsonOutput.toJson([
            study_id: params.study_id, part: params.part, chemistry: params.chemistry,
            genome_assembly: asm, assemblies_in_run: assemblies,
            bismark_align_args: params.bismark_align_args, align_chunk_pairs: chunk_pairs ?: null,
            chemistry_align_args: chem.align,
            extractor_args: params.extractor_args, ignore_r2: params.ignore_r2, trim_args: params.trim_args,
            swap_mates: params.swap_mates,
            non_conversion_filter: params.filter_non_conversion ? params.non_conversion_args : null,
            qc_min_mapping: gate.min_mapping, qc_min_conversion: gate.min_conversion,
            qc_min_cpgs_5x: gate.min_cpgs_5x, snp_mask: masks[asm]?.info,
            deduplicate: chem.deduplicate, profile: workflow.profile,
            nextflow_version: nextflow.version.toString(), run_name: workflow.runName,
            commit: commit, session: workflow.sessionId.toString(),
        ]))
    })
    // Hold each assembly's manifest until its QC table is written: the manifest marks the run complete.
    MANIFEST(manifest_in.join(QC_GATE.out.summary).map { asm, fasta, features, run_params, qc -> tuple(asm, fasta, features, run_params) },
             versions_ch, samplesheet)

    onComplete:
    if (workflow.success && params.record_status && !workflow.stubRun) {
        // Lead first: the study's stage follows the lead assembly.
        runAssemblies().each { asm -> recordRun(asm) }
    }
}
