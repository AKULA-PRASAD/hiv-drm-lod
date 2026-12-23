# hiv-drm-lod

HIV-1 drug resistance from deep sequencing, with a **benchmarked limit of detection**.

Minority drug-resistance variants below a few percent sit close to the sequencing
and PCR error floor, so a resistance call there may be signal or may be noise.
Most pipelines report those calls without saying which. This one measures where
the line falls, on mixtures where the answer is known in advance.

## Limit of detection

Planted mixtures of a wild-type and a DRM-carrying HIV-1 *pol* reference
(9 major DRMs across PR, RT and IN), ART MiSeq v3 simulated reads, reporting
threshold 1%.

**Demonstration run** (2000x target coverage, 1 replicate per level,
`docs/demo/lod_table_demo.csv`):

| Planted frequency | Sensitivity | Median frequency error |
|---|---|---|
| 20%  | 9/9 (1.00) | 0.013 |
| 5%   | 9/9 (1.00) | 0.003 |
| 2%   | 9/9 (1.00) | 0.004 |
| 1%   | 3/9 (0.33) | 0.003 |

False-positive minority calls in the 0% control: **1 per 947 codons scored
(1.06 per 1000)**.

Sensitivity holds to 2% and collapses at 1%. That is expected rather than
surprising: when the planted frequency equals the reporting threshold, roughly
half of the observed frequencies scatter below it, so about 50% is the ceiling
by construction. The usable detection limit at this coverage is therefore
**2%, not 1%**, and a 1% threshold buys sensitivity only above about 2%.

The published figures (3 replicates per level, full ladder down to 0.5%,
5000x coverage) replace this table at v0.2.0.

**These reads are simulated.** ART's error model has no PCR recombination and no
amplification bias, both of which generate false minority variants in real
clinical samples. Treat every number above as an optimistic bound on real-sample
performance, not as a clinical validation. Confirmation on public clinical data
(SRP033482) is planned for v0.2.0.

## What it does

FASTQ to HXB2 alignment (minimap2), per-codon amino acid frequencies from the
BAM, fail-closed QC (per-codon coverage floor, APOBEC hypermutation flagging),
a threshold-stamped amino acid FASTA, and resistance scoring with the Stanford
HIVdb algorithm run locally via sierra-local, so no sequence leaves the machine.

Every report states the reporting threshold and the HIVdb algorithm version it
was produced under. A resistance call without both is not interpretable.

## Quick start

```bash
nextflow run main.nf -profile test,docker
```

## Running your own data

```bash
nextflow run main.nf -profile docker \
  --samplesheet samplesheet.csv \
  --reference hxb2.fasta \
  --report_threshold 0.01
```

Samplesheet columns: `sample,fastq_1,fastq_2`. A sample listed twice is rejected.

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `--report_threshold` | 0.01 | minority-variant reporting threshold |
| `--min_depth` | 100 | per-codon coverage floor; below it a codon is masked `X`, never guessed |
| `--min_base_quality` | 20 | minimum base quality within a codon |
| `--apobec_list` | none | APOBEC-context DRM list (ships with sierralocal) |

### Profiles

`docker`, `singularity`, `apptainer`, `slurm`, `test`

## Container

Built and published from this repository:

```bash
docker pull ghcr.io/akula-prasad/hiv-drm-lod:0.1.0
```

## Regenerating the benchmark

```bash
make_mixtures.py --reference hxb2.fasta --panel assets/drm_panel.tsv --outdir bench/
nextflow run main.nf -profile docker --samplesheet bench/samplesheet.csv \
  --reference hxb2.fasta --truth bench/truth.tsv
```

## Limitations

- Simulated reads only in v0.1.0 (see above).
- Codons spanned by an indel are skipped and counted, not realigned.
- Subtype B reference only; non-B subtypes are not evaluated here.
- Not a clinical tool.

## Related work

QuasiFlow (Ssekagiri et al., *Bioinform Adv* 2022) is an established Nextflow
HIV drug resistance pipeline and reports concordance with the HIVdb web service.
This repository is not a replacement for it; the contribution here is the
detection-limit characterization, which that work does not provide.

## Licence

MIT
