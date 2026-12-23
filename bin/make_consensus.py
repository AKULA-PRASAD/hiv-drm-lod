#!/usr/bin/env python3
"""Nucleotide pol consensus at a stated minority-variant threshold.

HIVdb scores NUCLEOTIDE sequences. Given a protein FASTA, sierralocal returns an
empty result with no error at all, so this step must emit nucleotides. Verified
on day 1; see docs/PROVENANCE.md.

Emits the HXB2 pol frame 2253..5093 (PR + RT + IN, contiguous) as one record per
sample:

  primary   majority codon at every position
  minority  majority codon everywhere except positions where a second codon
            reaches the threshold, where the second codon is substituted

Both records carry the threshold and the coverage floor in the header, because a
resistance call is not interpretable without them. Positions below the coverage
floor are emitted as NNN: masked, never guessed as wild type. A missing call and
a wild-type call mean different things clinically.
"""
import argparse
import collections
import csv

from hxb2 import REGIONS

POL_ORDER = ["PR", "RT", "IN"]


def load(table_path):
    by_codon = collections.defaultdict(list)
    for r in csv.DictReader(open(table_path)):
        by_codon[(r["region"], int(r["codon"]))].append(
            (r["nt_codon"], float(r["frequency"]), int(r["depth"])))
    for key in by_codon:
        by_codon[key].sort(key=lambda t: -t[1])
    return by_codon


def sequences(by_codon, threshold, min_depth):
    primary, minority, masked, mixed = [], [], 0, 0
    for region in POL_ORDER:
        n_codons = REGIONS[region][2]
        for codon in range(1, n_codons + 1):
            obs = by_codon.get((region, codon), [])
            if not obs or obs[0][2] < min_depth:
                primary.append("NNN")
                minority.append("NNN")
                masked += 1
                continue
            primary.append(obs[0][0])
            second = [c for c, f, _ in obs[1:] if f >= threshold]
            if second:
                minority.append(second[0])
                mixed += 1
            else:
                minority.append(obs[0][0])
    return "".join(primary), "".join(minority), masked, mixed


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--table", required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--threshold", type=float, required=True)
    p.add_argument("--min-depth", type=int, default=100)
    p.add_argument("--out", required=True)
    a = p.parse_args()

    by_codon = load(a.table)
    pri, mino, masked, mixed = sequences(by_codon, a.threshold, a.min_depth)
    stamp = f"threshold={a.threshold} min_depth={a.min_depth} masked_codons={masked}"

    with open(a.out, "w") as fh:
        fh.write(f">{a.sample}|primary|{stamp}\n{pri}\n")
        if mixed:
            fh.write(f">{a.sample}|minority|{stamp} mixed_codons={mixed}\n{mino}\n")


if __name__ == "__main__":
    main()
