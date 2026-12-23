# Changelog

Format follows Keep a Changelog; versions follow Semantic Versioning.

## [0.1.0] - unreleased

### Added
- Nextflow DSL2 pipeline: minimap2 alignment to HXB2, per-codon amino acid
  frequencies, coverage and APOBEC QC gates, threshold-stamped amino acid FASTA,
  local Stanford HIVdb scoring via sierra-local.
- Container image built from this repository and published to GHCR, with every
  tool version pinned.
- Synthetic mixture generator with a planted truth table across the frequency
  ladder 50, 20, 10, 5, 2, 1 and 0.5 percent, plus a 0% control.
- Limit-of-detection benchmark: sensitivity, false-positive calls in the control,
  and frequency estimation error by planted frequency.
- nf-test suite with snapshot checks and a samplesheet duplicate-rejection test.
- Profiles for Docker, Singularity, Apptainer and SLURM.

## Planned

- [0.2.0] Confirmation on public clinical deep-sequencing data (SRP033482).
- [0.3.0] Host-side arm: single-cell RNA and ATAC of the latent reservoir.

### Day 2 (unreleased, towards 0.1.0)
- Codon caller records the nucleotide triplet alongside the amino acid, and makes
  a single pass over the BAM (947 codons in 2.5 s at 2000x; the per-codon refetch
  it replaced did not finish).
- `make_consensus.py` emits a nucleotide pol consensus, not protein: HIVdb
  returns an empty result for protein input with no error.
- `make_mixtures.py` completed: ART MiSeq v3 simulation, read-pair preserving
  mixing with origin recorded in every read name, truth table and samplesheet.
- `benchmark.py` reports sensitivity, frequency error and a false-positive rate
  measured in the 0% control.
- First end-to-end demonstration run: see README.
