// Bismark genome preparation, alignment, deduplication and methylation
// extraction. Container pins as used by AREE's methylation workflow.

// Built once per assembly and kept (storeDir) as <index dir>/bismark_genome,
// by default inside the reference bundle, so later runs on the machine reuse it
// instead of spending hours rebuilding it. Its genome.sha256 records the FASTA
// it was built from, which main.nf checks against the bundle.
process BISMARK_GENOME_PREPARATION {
    tag "${asm}"
    label 'process_high'
    container 'quay.io/biocontainers/bismark:0.24.2--hdfd78af_0'
    // One index per assembly: <WHALE_BISMARK_INDEX>/<ASSEMBLY>/bismark_genome, or in the assembly's bundle.
    storeDir "${params.bismark_index_dir ? "${params.bismark_index_dir}/${asm}" : "${params.reference_dir}/${asm}"}"

    input:
    tuple val(asm), path(fasta)

    output:
    tuple val(asm), path("bismark_genome"), emit: genome_dir

    script:
    // Bismark only recognises .fa/.fasta(.gz) files, and NCBI's genome is
    // genomic.fna, so it goes in under a name Bismark accepts. It is copied,
    // not linked: later tasks see this folder inside their own container,
    // where the staged input's real path (the reference drive) is not mounted.
    // --parallel N runs each of Bismark's two indexing processes on N threads
    // and must be 2 or more, so tasks with fewer than 4 CPUs (the test
    // profile) leave it off and use Bismark's default.
    def parallel = (task.cpus as int).intdiv(2)
    def parallel_arg = parallel >= 2 ? "--parallel ${parallel}" : ''
    """
    mkdir bismark_genome
    cp -L ${fasta} bismark_genome/genome.fa
    sha256sum bismark_genome/genome.fa | cut -d' ' -f1 > bismark_genome/genome.sha256
    bismark_genome_preparation ${parallel_arg} bismark_genome
    """

    stub:
    """
    mkdir -p bismark_genome/Bisulfite_Genome
    cp -L ${fasta} bismark_genome/genome.fa
    sha256sum bismark_genome/genome.fa | cut -d' ' -f1 > bismark_genome/genome.sha256
    """
}

// `align_args` carries the chemistry preset (--pbat for PBAT libraries) plus
// params.bismark_align_args.
process BISMARK_ALIGN {
    tag "${asm}:${sample_id}"
    label 'process_high'
    container 'quay.io/biocontainers/bismark:0.24.2--hdfd78af_0'
    publishDir path: { "${params.outdir}/${params.study_id}${params.part ? '/parts/' + params.part : ''}/${asm}/qc" }, mode: params.publish_mode, pattern: "*report.txt"

    input:
    tuple val(asm), val(sample_id), path(reads), path(genome_dir)
    val align_args

    output:
    tuple val(asm), val(sample_id), path("${sample_id}.bam"), emit: bam
    tuple val(asm), path("*report.txt"), emit: report
    path "versions.yml", emit: versions

    script:
    def paired = reads instanceof List && reads.size() == 2
    def input = paired ? "-1 ${reads[0]} -2 ${reads[1]}" : "${reads}"
    // A directional Bismark instance runs 2 bowtie2 processes (~3 busy threads
    // with its own work): --multicore = cpus / 3. --non_directional runs 4
    // (all four strands), so cpus / 5 there, and each library takes about
    // twice as long.
    def per_instance = align_args.contains('--non_directional') ? 5 : 3
    def multicore = Math.max(1, (task.cpus as int) / per_instance as int)
    // No --basename: Bismark 0.24 refuses it together with --multicore, so
    // outputs are named after the first input file and renamed here.
    """
    bismark --genome ${genome_dir} --multicore ${multicore} --temp_dir . ${align_args} \\
        ${input}
    mv *_bismark_bt2*.bam ${sample_id}.bam
    for r in *_bismark_bt2*_report.txt; do mv "\$r" "${sample_id}_\${r#*_bismark_bt2_}"; done
    printf 'BISMARK_ALIGN:\\n  bismark: "%s"\\n' "\$(bismark --version | grep -Eo 'v[0-9.]+' | head -1)" > versions.yml
    """

    stub:
    """
    touch ${sample_id}.bam ${sample_id}_PE_report.txt
    printf 'BISMARK_ALIGN:\\n  bismark: "stub"\\n' > versions.yml
    """
}

// Chunked alignment (params.align_chunk_pairs > 0; the klone profile turns it
// on). One deep library aligned as one task needs hundreds of GB of temporary
// files and runs longer than klone's 4.5 h checkpoint limit, so it can neither
// fit a node's local disk nor finish there. Instead each library's trimmed
// reads are aligned as chunks of that many read pairs, in parallel, and the
// chunk BAMs are joined afterwards. The approach follows AREE's
// modules/methylation/bismark_chunked.nf.
//
//   COUNT_READ_PAIRS       trimmed read 1 -> number of pairs (or reads)
//   BISMARK_ALIGN_CHUNK    records [first, last] of each mate -> Bismark -> chunk BAM
//   MERGE_ALIGN_CHUNKS     samtools cat in chunk order (mates stay adjacent),
//                          chunk reports summed into one Bismark report, then
//                          deduplicate_bismark when the chemistry wants it
//
// MERGE_ALIGN_CHUNKS emits what BISMARK_ALIGN (+ BISMARK_DEDUPLICATE) would:
// <S>.bam or <S>.dedup.bam, <S>_PE_report.txt / <S>_SE_report.txt and
// <S>.dedup.deduplication_report.txt, so everything downstream is unchanged.
// The merged, not yet deduplicated BAM exists only in its scratch directory.

process COUNT_READ_PAIRS {
    tag "${sample_id}"
    label 'process_low'
    container 'quay.io/biocontainers/bismark:0.24.2--hdfd78af_0'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path(reads), stdout, emit: counted

    script:
    def r1 = reads instanceof List ? reads[0] : reads
    """
    gzip -dc ${r1} | awk 'END { printf "%d", NR / 4 }'
    """

    stub:
    """
    printf '25'
    """
}

process BISMARK_ALIGN_CHUNK {
    tag "${asm}:${sample_id}:${chunk_id}"
    label 'process_high'
    container 'quay.io/biocontainers/bismark:0.24.2--hdfd78af_0'

    input:
    tuple val(asm), val(sample_id), val(chunk_id), val(first), val(last), path(reads), path(genome_dir)
    val align_args

    output:
    tuple val(asm), val(sample_id), val(chunk_id), path("${sample_id}.${chunk_id}.bam"), path("${sample_id}.${chunk_id}_*_report.txt"), emit: bam
    path "versions.yml", emit: versions

    script:
    def paired = reads instanceof List && reads.size() == 2
    def mates = paired ? reads : [reads].flatten()
    def per_instance = align_args.contains('--non_directional') ? 5 : 3
    def multicore = Math.max(1, (task.cpus as int) / per_instance as int)
    // Records [first, last] (1-based) of each mate file; the mates list pairs
    // in the same order, so they stay in step. awk stops reading after the
    // last record, which ends gzip with SIGPIPE: `|| true` keeps that from
    // failing the task under pipefail. The count check catches a short file.
    def first_line = ((first as long) - 1) * 4 + 1
    def last_line  = (last as long) * 4
    def n          = (last as long) - (first as long) + 1
    def chunk_files = mates.withIndex().collect { f, i -> "${sample_id}.${chunk_id}_R${i + 1}.fq.gz" }
    def extract = [mates, chunk_files].transpose().collect { src, dst ->
        """extract ${src} ${dst}
    test \$(( \$(gzip -dc ${dst} | wc -l) / 4 )) -eq ${n} || { echo "${dst}: expected ${n} records" >&2; exit 1; }"""
    }.join('\n    ')
    def input = paired ? "-1 ${chunk_files[0]} -2 ${chunk_files[1]}" : "${chunk_files[0]}"
    """
    extract() {
        ( gzip -dc "\$1" || true ) | awk -v s=${first_line} -v e=${last_line} 'NR > e { exit } NR >= s' | gzip -1 > "\$2"
    }
    ${extract}

    bismark --genome ${genome_dir} --multicore ${multicore} --temp_dir . ${align_args} \\
        ${input}
    rm ${chunk_files.join(' ')}
    mv *_bismark_bt2*.bam ${sample_id}.${chunk_id}.bam
    for r in *_bismark_bt2*_report.txt; do mv "\$r" "${sample_id}.${chunk_id}_\${r#*_bismark_bt2_}"; done
    printf 'BISMARK_ALIGN:\\n  bismark: "%s"\\n' "\$(bismark --version | grep -Eo 'v[0-9.]+' | head -1)" > versions.yml
    """

    stub:
    def paired = reads instanceof List && reads.size() == 2
    """
    touch ${sample_id}.${chunk_id}.bam
    printf 'Bismark report for: stub (version: v0.24.2)\\nSequence pairs analysed in total:\\t10\\nNumber of paired-end alignments with a unique best hit:\\t5\\nMapping efficiency:\\t50.0%%\\n' > ${sample_id}.${chunk_id}_${paired ? 'PE' : 'SE'}_report.txt
    printf 'BISMARK_ALIGN:\\n  bismark: "stub"\\n' > versions.yml
    """
}

process MERGE_ALIGN_CHUNKS {
    tag "${asm}:${sample_id}"
    label 'process_medium'
    container 'quay.io/biocontainers/bismark:0.24.2--hdfd78af_0'
    publishDir path: { "${params.outdir}/${params.study_id}${params.part ? '/parts/' + params.part : ''}/${asm}/qc" }, mode: params.publish_mode, pattern: "*report.txt"
    publishDir path: { "${params.outdir}/${params.study_id}${params.part ? '/parts/' + params.part : ''}/${asm}/bam" }, mode: params.publish_mode, pattern: "*.dedup.bam", enabled: params.publish_bams

    input:
    tuple val(asm), val(sample_id), val(chunk_ids), path(bams), path(reports)
    val deduplicate

    output:
    tuple val(asm), val(sample_id), path("${sample_id}*.bam"), emit: bam
    tuple val(asm), path("*report.txt"), emit: report

    script:
    // Chunk order comes from the zero-padded chunk ids, not the order the
    // tasks finished in, so mates and read order are as in the FASTQ.
    def order = [chunk_ids, bams].transpose().sort { it[0] }.collect { it[1] }.join(' ')
    def kind = reports.toString().contains('_PE_report.txt') ? 'PE' : 'SE'
    def sorted_reports = [chunk_ids, [reports].flatten()].transpose().sort { it[0] }.collect { it[1] }.join(' ')
    def dedup = deduplicate ? """
    deduplicate_bismark --bam --output_dir . --outfile ${sample_id}.dedup ${sample_id}.bam
    mv ${sample_id}.dedup*.bam ${sample_id}.dedup.bam
    rm ${sample_id}.bam""" : ''
    """
    sum_bismark_reports.sh ${sample_id} ${sorted_reports} > ${sample_id}_${kind}_report.txt
    samtools cat -o ${sample_id}.bam ${order}
    ${dedup}
    """

    stub:
    def kind = reports.toString().contains('_PE_report.txt') ? 'PE' : 'SE'
    """
    sum_bismark_reports.sh ${sample_id} ${[reports].flatten().join(' ')} > ${sample_id}_${kind}_report.txt
    ${deduplicate ? "touch ${sample_id}.dedup.bam ${sample_id}.dedup.deduplication_report.txt" : "touch ${sample_id}.bam"}
    """
}

process BISMARK_DEDUPLICATE {
    tag "${asm}:${sample_id}"
    label 'process_medium'
    container 'quay.io/biocontainers/bismark:0.24.2--hdfd78af_0'
    publishDir path: { "${params.outdir}/${params.study_id}${params.part ? '/parts/' + params.part : ''}/${asm}/qc" }, mode: params.publish_mode, pattern: "*report.txt"
    publishDir path: { "${params.outdir}/${params.study_id}${params.part ? '/parts/' + params.part : ''}/${asm}/bam" }, mode: params.publish_mode, pattern: "*.dedup.bam", enabled: params.publish_bams

    input:
    tuple val(asm), val(sample_id), path(bam)

    output:
    tuple val(asm), val(sample_id), path("${sample_id}.dedup.bam"), emit: bam
    tuple val(asm), path("*report.txt"), emit: report

    script:
    """
    deduplicate_bismark --bam --output_dir . --outfile ${sample_id}.dedup ${bam}
    mv ${sample_id}.dedup*.bam ${sample_id}.dedup.bam
    """

    stub:
    """
    touch ${sample_id}.dedup.bam ${sample_id}.deduplication_report.txt
    """
}

// Optional (params.filter_non_conversion): drops reads, or whole pairs, with
// params.non_conversion_args methylated non-CpG calls, which in oyster mark
// DNA that bisulfite never converted. Runs on the deduplicated BAM (Bismark's
// read order, which the filter needs for pairs); the filtered BAM keeps the
// input's name, so the extractor's reports are named as without the filter.
process BISMARK_FILTER_NON_CONVERSION {
    tag "${asm}:${sample_id}"
    label 'process_medium'
    container 'quay.io/biocontainers/bismark:0.24.2--hdfd78af_0'
    publishDir path: { "${params.outdir}/${params.study_id}${params.part ? '/parts/' + params.part : ''}/${asm}/qc" }, mode: params.publish_mode, pattern: "*.non-conversion_filtering.txt"

    input:
    tuple val(asm), val(sample_id), path(bam)
    val filter_args

    // The filtered BAM keeps the input's name, in filtered/ so it does not
    // collide with the staged input. filter_non_conversion writes its outputs
    // next to its input, here the task directory.
    output:
    tuple val(asm), val(sample_id), path("filtered/${bam.name}"), emit: bam
    tuple val(asm), path("${sample_id}.non-conversion_filtering.txt"), emit: report

    script:
    def stem = bam.name.replaceAll(/\.bam$/, '')
    """
    FLAG=\$(samtools view ${bam} 2>/dev/null | head -1 | cut -f2)
    MODE="--single"
    if [ -n "\$FLAG" ] && [ \$(( FLAG & 1 )) -eq 1 ]; then MODE="--paired"; fi
    # The biocontainer's script starts #!/usr/bin/perl, which the image lacks.
    perl \$(command -v filter_non_conversion) \$MODE ${filter_args} ${bam}
    mkdir -p filtered
    mv ${stem}.nonCG_filtered.bam filtered/${bam.name}
    mv ${stem}.non-conversion_filtering.txt ${sample_id}.non-conversion_filtering.txt
    rm -f ${stem}.nonCG_removed_seqs.bam
    """

    stub:
    """
    mkdir -p filtered
    touch filtered/${bam.name}
    printf 'Analysed sequences (single-end) in file >> %s <<  in total:\t100\nSequences removed because of apparent non-bisulfite conversion (at least 3 non-CG calls per read):\t10 (10.00%%)\n' ${bam} > ${sample_id}.non-conversion_filtering.txt
    """
}

process BISMARK_METHYLATION_EXTRACTOR {
    tag "${asm}:${sample_id}"
    label 'process_high'
    container 'quay.io/biocontainers/bismark:0.24.2--hdfd78af_0'
    publishDir path: { "${params.outdir}/${params.study_id}${params.part ? '/parts/' + params.part : ''}/${asm}/qc" }, mode: params.publish_mode, pattern: "*.txt"
    publishDir path: { "${params.outdir}/${params.study_id}${params.part ? '/parts/' + params.part : ''}/${asm}/cpg" }, mode: params.publish_mode, pattern: "*.cov.gz"

    input:
    tuple val(asm), val(sample_id), path(bam), path(genome_dir)

    output:
    tuple val(asm), val(sample_id), path("*.CpG_report.merged_CpG_evidence.cov.gz"), emit: cpg
    tuple val(asm), val(sample_id), path("*.M-bias.txt"), path("*splitting_report.txt"), emit: qc
    path "versions.yml", emit: versions

    script:
    // Strand-merged CpG calls are the per-sample unit of the shared matrices
    // (PLAN.md §6.2). Non-CpG context files are kept for the CHH-based
    // conversion estimate when a study has no spike-in.
    // params.ignore_r2: the first bases of read 2 come from end repair with
    // unmethylated cytosines and read as unmethylated in every library type
    // (the M-bias plots of every paired study show it), so they are left out
    // of the calls. Paired-end only: read 1 has no such bias.
    def ignore_r2 = (params.ignore_r2 as int) > 0 ? "--ignore_r2 ${params.ignore_r2 as int}" : ''
    """
    # Paired-end if the first read's SAM flag has bit 1 set. Plain shell
    # arithmetic: awk's and() is GNU-only and the container's awk may not be.
    PE=""
    FLAG=\$(samtools view ${bam} 2>/dev/null | head -1 | cut -f2)
    if [ -n "\$FLAG" ] && [ \$(( FLAG & 1 )) -eq 1 ]; then PE="--paired-end --no_overlap ${ignore_r2}"; fi
    bismark_methylation_extractor \$PE --gzip --bedGraph --comprehensive --merge_non_CpG \\
        --genome_folder ${genome_dir} --multicore ${Math.max(1, (task.cpus as int) / 3 as int)} \\
        ${params.extractor_args} ${bam}
    coverage2cytosine --merge_CpG --zero_based --gzip --genome_folder ${genome_dir} \\
        -o ${sample_id} *.bismark.cov.gz
    printf 'BISMARK_METHYLATION_EXTRACTOR:\\n  bismark: "%s"\\n' "\$(bismark --version | grep -Eo 'v[0-9.]+' | head -1)" > versions.yml
    """

    stub:
    """
    echo "" | gzip > ${sample_id}.CpG_report.merged_CpG_evidence.cov.gz
    touch ${sample_id}.M-bias.txt ${sample_id}_splitting_report.txt
    printf 'BISMARK_METHYLATION_EXTRACTOR:\\n  bismark: "stub"\\n' > versions.yml
    """
}
