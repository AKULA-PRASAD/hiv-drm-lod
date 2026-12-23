process HIVDB_SCORE {
    tag "$sample"
    publishDir "${params.outdir}/resistance", mode: 'copy'

    input:
    tuple val(sample), path(fasta)

    output:
    tuple val(sample), path("${sample}.hivdb.json"), emit: json
    path "versions.yml",                             emit: versions

    script:
    """
    sierralocal ${fasta} -o ${sample}.hivdb.json

    cat <<-VER > versions.yml
    "${task.process}":
        sierralocal: \$(python -c 'import sierralocal; print(sierralocal.__version__)')
        hivdb_algorithm: \$(python -c "import sierralocal,glob,os,re; p=glob.glob(os.path.join(os.path.dirname(sierralocal.__file__),'data','HIVDB*.xml'))[0]; print(re.search(r'HIVDB_(.+)\\.xml',p).group(1))")
    VER
    """
}
