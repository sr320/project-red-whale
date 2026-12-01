// Per-sample methylation of every gene's body, promoter, exons and introns
// (workflows/methylation/bin/methylome_features.py), against the reference
// bundle's features/. Published per study under features/; `whale
// record-run` uploads each table with the sample's methylome and commits
// gene x sample matrices built from them.
process FEATURE_SUMMARY {
    tag "${asm}:${sample_id}"
    label 'process_low'
    container 'quay.io/biocontainers/python:3.12.12'
    publishDir path: { "${params.outdir}/${params.study_id}${params.part ? '/parts/' + params.part : ''}/${asm}/features" }, mode: params.publish_mode

    input:
    // features: this assembly's feature BEDs. mask: this assembly's SNP mask
    // (cpg_mask.bed.gz), or [] for none. Neither is ever another assembly's.
    tuple val(asm), val(sample_id), path(cov), path(features), path(mask)

    output:
    tuple val(asm), path("${sample_id}.features.tsv.gz"), emit: table

    script:
    """
    methylome_features.py ${sample_id} ${cov} ${features} ${sample_id}.features.tsv.gz ${mask ?: ''}
    """

    stub:
    """
    methylome_features.py ${sample_id} ${cov} ${features} ${sample_id}.features.tsv.gz ${mask ?: ''}
    """
}
