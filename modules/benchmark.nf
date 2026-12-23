process BENCHMARK {
    publishDir "${params.outdir}/benchmark", mode: 'copy'

    input:
    path tables
    path truth
    val threshold

    output:
    path "lod_table.csv", emit: table
    path "lod_curve.png", emit: figure

    script:
    """
    benchmark.py --variant-tables ${tables} --truth ${truth} \\
      --threshold ${threshold} --out lod_table.csv
    plot_lod.py --table lod_table.csv --out lod_curve.png
    """
}
