process CODON_VARIANTS {
    tag "$sample"
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    tuple val(sample), path(bam), path(bai)

    output:
    tuple val(sample), path("${sample}.codons.csv"), emit: table
    path "versions.yml",                             emit: versions

    script:
    """
    codon_variants.py \\
      --bam ${bam} \\
      --min-base-quality ${params.min_base_quality} \\
      --out ${sample}.codons.csv

    cat <<-VER > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
        pysam: \$(python -c 'import pysam; print(pysam.__version__)')
    VER
    """
}
