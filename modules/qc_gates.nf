/*
 * Fail-closed QC. A sample that cannot be interpreted must stop here rather
 * than produce a resistance report nobody can trust.
 *
 *   coverage  - every scored codon at or above params.min_depth
 *   apobec    - DRMs that are explainable by APOBEC G-to-A hypermutation are
 *               flagged, not silently reported as resistance
 */
process QC_GATES {
    tag "$sample"
    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
    tuple val(sample), path(table)

    output:
    tuple val(sample), path("${sample}.qc.json"), emit: qc

    script:
    def apobec = params.apobec_list ? "--apobec-list ${params.apobec_list}" : ""
    """
    qc_gates.py \\
      --table ${table} \\
      --min-depth ${params.min_depth} \\
      --threshold ${params.report_threshold} \\
      ${apobec} \\
      --out ${sample}.qc.json
    """
}
