// The pilot step (PLAN.md §6, lessons 1 to 3; workflows/pilot): a slice of a
// few libraries, aligned in every Bismark mode on one assembly, to settle the
// library type, swapped mates and read-end clipping before a full run.

// Slice each FASTQ, record its base composition, then trim it as the full run
// will (same chemistry preset and trim_args).
process PILOT_SUBSAMPLE {
    tag "${sample_id}"
    label 'process_medium'
    container 'quay.io/biocontainers/trim-galore:0.6.10--hdfd78af_0'

    input:
    tuple val(sample_id), path(reads)
    val extra_args

    output:
    tuple val(sample_id), path("*_val_*.fq.gz"), emit: reads
    path "${sample_id}.base_composition.tsv", emit: composition

    script:
    def paired = reads instanceof List && reads.size() == 2
    def cores = Math.max(1, (task.cpus as int) / 4 as int)
    if (paired) {
        """
        pilot_subsample.sh ${sample_id} ${params.pilot_reads as int} ${params.pilot_skip as int} ${reads[0]} ${reads[1]}
        trim_galore --paired --cores ${cores} --gzip --basename ${sample_id} ${extra_args} pilot_${sample_id}_1.fastq.gz pilot_${sample_id}_2.fastq.gz
        """
    } else {
        """
        pilot_subsample.sh ${sample_id} ${params.pilot_reads as int} ${params.pilot_skip as int} ${reads}
        trim_galore --cores ${cores} --gzip --basename ${sample_id} ${extra_args} pilot_${sample_id}_1.fastq.gz
        mv ${sample_id}_trimmed.fq.gz ${sample_id}_val_1.fq.gz
        """
    }

    stub:
    def paired = reads instanceof List && reads.size() == 2
    """
    touch ${sample_id}_val_1.fq.gz ${paired ? "${sample_id}_val_2.fq.gz" : ''}
    printf 'sample_id\\tread\\tbases\\tpct_A\\tpct_C\\tpct_G\\tpct_T\\n${sample_id}\\t1\\t100\\t30.00\\t1.00\\t19.00\\t50.00\\n' > ${sample_id}.base_composition.tsv
    ${paired ? "printf '${sample_id}\\t2\\t100\\t50.00\\t19.00\\t1.00\\t30.00\\n' >> ${sample_id}.base_composition.tsv" : ''}
    """
}

// One library in one mode: align, then the M-bias table only (no calls).
process PILOT_ALIGN {
    tag "${asm}:${sample_id}:${mode}"
    label 'process_high'
    container 'quay.io/biocontainers/bismark:0.24.2--hdfd78af_0'
    publishDir path: { "${params.outdir}/${params.study_id}/pilot/${asm}/reports" }, mode: params.publish_mode, pattern: "*.txt"

    input:
    tuple val(asm), val(sample_id), val(mode), val(mode_args), path(reads), path(genome_dir)
    val align_args

    output:
    tuple val(asm), path("${sample_id}.${mode}.align_report.txt"), path("${sample_id}.${mode}.M-bias.txt"), emit: reports
    path "versions.yml", emit: versions

    script:
    def paired = reads instanceof List && reads.size() == 2
    def input = paired ? "-1 ${reads[0]} -2 ${reads[1]}" : "${reads}"
    def per_instance = mode == 'non_directional' ? 5 : 3
    def multicore = Math.max(1, (task.cpus as int) / per_instance as int)
    def stem = "${sample_id}.${mode}"
    """
    bismark --genome ${genome_dir} --multicore ${multicore} --temp_dir . ${align_args} ${mode_args} \\
        ${input}
    mv *_bismark_bt2*.bam ${stem}.bam
    mv *_bismark_bt2*_report.txt ${stem}.align_report.txt
    # A mode that maps nothing (directional, for a library with mates swapped)
    # leaves no alignments to extract from.
    if [ "\$(samtools view -c ${stem}.bam)" -gt 0 ]; then
        bismark_methylation_extractor ${paired ? '--paired-end --no_overlap' : ''} --mbias_only \\
            --multicore ${Math.max(1, (task.cpus as int) / 3 as int)} ${stem}.bam
    fi
    [ -f ${stem}.M-bias.txt ] || : > ${stem}.M-bias.txt
    printf 'PILOT_ALIGN:\\n  bismark: "%s"\\n' "\$(bismark --version | grep -Eo 'v[0-9.]+' | head -1)" > versions.yml
    """

    stub:
    // A directional library: all alignments on the original strands.
    def comp = mode == 'pbat' ? 0 : 500
    def orig = mode == 'pbat' ? 0 : 500
    """
    cat > ${sample_id}.${mode}.align_report.txt <<END
Sequence pairs analysed in total:\t2000
Mapping efficiency:\t${mode == 'pbat' ? '0.0' : '50.0'}%
CT/GA/CT:\t${orig}\t((converted) top strand)
GA/CT/CT:\t0\t(complementary to (converted) top strand)
GA/CT/GA:\t0\t(complementary to (converted) bottom strand)
CT/GA/GA:\t${comp}\t((converted) bottom strand)
C methylated in CpG context:\t80.0%
C methylated in CHG context:\t0.5%
C methylated in CHH context:\t0.5%
END
    : > ${sample_id}.${mode}.M-bias.txt
    printf 'PILOT_ALIGN:\\n  bismark: "stub"\\n' > versions.yml
    """
}

process PILOT_REPORT {
    tag "${asm}"
    label 'process_low'
    container 'quay.io/biocontainers/python:3.12.12'
    publishDir path: { "${params.outdir}/${params.study_id}/pilot/${asm}" }, mode: 'copy'

    input:
    tuple val(asm), path(files, stageAs: "files/*")
    val run_params

    output:
    tuple val(asm), path("pilot.json"), path("pilot.tsv"), path("pilot_mbias.tsv"), emit: pilot

    script:
    """
    pilot_report.py --study ${params.study_id} --assembly ${asm} --params '${run_params}' --out-dir . files/*
    """
}
