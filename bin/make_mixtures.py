#!/usr/bin/env python3
"""Ground truth for the limit-of-detection benchmark.

Simulates reads from a wild-type and a DRM-carrying HXB2 pol reference with ART
(MiSeq v3 error profile), then mixes them at stated mutant fractions. Every
planted mutation, its region, codon and planted frequency is written to
truth.tsv before any analysis runs. Nothing downstream may infer the truth from
the data.

IMPORTANT, and stated in the README and every figure caption: ART's error model
has no PCR recombination and no amplification bias, both of which generate false
minority variants in real clinical samples. Sensitivity measured here is an
OPTIMISTIC BOUND on real-sample performance, not a clinical validation.
"""
import argparse
import csv
import gzip
import random
import shutil
import subprocess
import sys
from pathlib import Path

LEVELS = [0.50, 0.20, 0.10, 0.05, 0.02, 0.01, 0.005, 0.0]


def art(ref, prefix, fold, seed, read_len, frag_mean, frag_sd):
    if fold <= 0:
        return None
    cmd = ["art_illumina", "-ss", "MSv3", "-i", str(ref), "-p",
           "-l", str(read_len), "-f", f"{fold:.4f}",
           "-m", str(frag_mean), "-s", str(frag_sd),
           "-rs", str(seed), "-na", "-q", "-o", str(prefix)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"ART failed:\n{r.stdout}\n{r.stderr}")
    return prefix


def read_pairs(prefix):
    """Yield (r1_record, r2_record) as 4-line blocks, keeping pairs together."""
    with open(f"{prefix}1.fq") as f1, open(f"{prefix}2.fq") as f2:
        while True:
            a = [f1.readline() for _ in range(4)]
            b = [f2.readline() for _ in range(4)]
            if not a[0]:
                return
            yield a, b


def mix(sample, wt_prefix, mut_prefix, outdir, rng):
    """Concatenate both read sets, rename to avoid collisions, shuffle pairs."""
    pairs = []
    for origin, prefix in (("wt", wt_prefix), ("mut", mut_prefix)):
        if prefix is None:
            continue
        for i, (a, b) in enumerate(read_pairs(prefix)):
            name = f"@{sample}:{origin}:{i}"
            # keep the origin in the read name: it makes the mixture auditable
            a[0] = f"{name}/1\n"
            b[0] = f"{name}/2\n"
            pairs.append((a, b))
    rng.shuffle(pairs)
    with gzip.open(outdir / f"{sample}_1.fastq.gz", "wt") as o1, \
         gzip.open(outdir / f"{sample}_2.fastq.gz", "wt") as o2:
        for a, b in pairs:
            o1.writelines(a)
            o2.writelines(b)
    return len(pairs)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--reference", required=True, help="wild-type pol FASTA")
    p.add_argument("--mutant", required=True, help="DRM-carrying pol FASTA")
    p.add_argument("--panel", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--coverage", type=int, default=5000)
    p.add_argument("--replicates", type=int, default=3)
    p.add_argument("--levels", type=float, nargs="+", default=LEVELS)
    p.add_argument("--read-length", type=int, default=250)
    p.add_argument("--fragment-mean", type=int, default=400)
    p.add_argument("--fragment-sd", type=int, default=50)
    p.add_argument("--seed", type=int, default=20261223)
    a = p.parse_args()

    out = Path(a.outdir)
    tmp = out / "art_tmp"
    out.mkdir(parents=True, exist_ok=True)
    tmp.mkdir(exist_ok=True)

    panel = [r for r in csv.DictReader(
        (l for l in open(a.panel) if not l.startswith("#")), delimiter="\t")]
    if not panel:
        sys.exit("empty DRM panel")

    rng = random.Random(a.seed)
    truth, sheet = [], []

    for level in a.levels:
        for rep in range(1, a.replicates + 1):
            sample = f"mix{int(round(level * 10000)):05d}_r{rep}"
            seed = rng.randint(1, 10 ** 6)
            wt = art(a.reference, tmp / f"{sample}_wt", a.coverage * (1 - level),
                     seed, a.read_length, a.fragment_mean, a.fragment_sd)
            mu = art(a.mutant, tmp / f"{sample}_mut", a.coverage * level,
                     seed + 1, a.read_length, a.fragment_mean, a.fragment_sd)
            n = mix(sample, wt, mu, out, rng)
            print(f"{sample}: {n} read pairs at planted frequency {level}")
            sheet.append({"sample": sample,
                          "fastq_1": str((out / f'{sample}_1.fastq.gz').resolve()),
                          "fastq_2": str((out / f'{sample}_2.fastq.gz').resolve())})
            for row in panel:
                truth.append({"sample": sample, "replicate": rep,
                              "planted_frequency": level,
                              "region": row["region"], "codon": row["codon"],
                              "wt_aa": row["wt_aa"], "mut_aa": row["mut_aa"],
                              "drug_class": row["drug_class"]})

    with open(out / "truth.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(truth[0]), delimiter="\t")
        w.writeheader(); w.writerows(truth)
    with open(out / "samplesheet.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["sample", "fastq_1", "fastq_2"])
        w.writeheader(); w.writerows(sheet)

    shutil.rmtree(tmp)
    print(f"\nwrote {out}/truth.tsv and {out}/samplesheet.csv")


if __name__ == "__main__":
    main()
