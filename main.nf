#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { ALIGN         } from './modules/align'
include { CODON_VARIANTS } from './modules/codon_variants'
include { QC_GATES      } from './modules/qc_gates'
include { MAKE_CONSENSUS } from './modules/make_consensus'
include { HIVDB_SCORE   } from './modules/hivdb_score'
include { BENCHMARK     } from './modules/benchmark'

workflow {
    if (!params.samplesheet) error "--samplesheet is required"
    if (!params.reference)   error "--reference (HXB2 K03455.1 FASTA) is required"

    reference = file(params.reference, checkIfExists: true)

    reads = Channel
        .fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            if (!row.sample || !row.fastq_1 || !row.fastq_2)
                error "samplesheet needs columns: sample,fastq_1,fastq_2"
            tuple(row.sample, [file(row.fastq_1, checkIfExists: true),
                               file(row.fastq_2, checkIfExists: true)])
        }

    // one sample must not appear twice: a duplicated row silently doubles depth
    reads
        .map { s, _f -> s }
        .toList()
        .map { ss -> if (ss.size() != ss.unique().size())
                         error "duplicate sample names in samplesheet: ${ss}" }

    ALIGN(reads, reference)
    CODON_VARIANTS(ALIGN.out.bam)
    QC_GATES(CODON_VARIANTS.out.table)
    MAKE_CONSENSUS(CODON_VARIANTS.out.table, params.report_threshold)
    HIVDB_SCORE(MAKE_CONSENSUS.out.fasta)

    if (params.truth) {
        BENCHMARK(CODON_VARIANTS.out.table.map { _s, t -> t }.collect(),
                  file(params.truth, checkIfExists: true),
                  params.report_threshold)
    }
}
