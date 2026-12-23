process ALIGN {
    tag "$sample"
    publishDir "${params.outdir}/align", mode: 'copy'

    input:
    tuple val(sample), path(reads)
    path reference

    output:
    tuple val(sample), path("${sample}.bam"), path("${sample}.bam.bai"), emit: bam
    path "versions.yml",                                                emit: versions

    script:
    """
    minimap2 -ax sr -t ${task.cpus} ${reference} ${reads[0]} ${reads[1]} \\
      | samtools sort -@ ${task.cpus} -o ${sample}.bam
    samtools index ${sample}.bam

    cat <<-VER > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version)
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    VER
    """
}
