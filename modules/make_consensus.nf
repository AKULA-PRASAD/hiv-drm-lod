process MAKE_CONSENSUS {
    tag "$sample"
    publishDir "${params.outdir}/consensus", mode: 'copy'

    input:
    tuple val(sample), path(table)
    val threshold

    output:
    tuple val(sample), path("${sample}.t${threshold}.fasta"), emit: fasta

    script:
    """
    make_consensus.py \\
      --table ${table} --sample ${sample} \\
      --threshold ${threshold} --min-depth ${params.min_depth} \\
      --out ${sample}.t${threshold}.fasta
    """
}
