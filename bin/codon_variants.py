#!/usr/bin/env python3
"""Per-codon nucleotide and amino acid frequencies from a BAM aligned to HXB2.

Records the nucleotide triplet alongside the amino acid. This matters: HIVdb
scores nucleotide sequences, so the consensus step needs the actual codon, not
just the residue it encodes. Two reads encoding the same amino acid by different
codons are counted separately here and merged only at the amino acid level.

Deliberately simple. Reads with an indel inside a codon are skipped and counted
as `skipped_indel` rather than realigned, so the limitation is visible in the
output instead of hidden in the method.
"""
import argparse
import collections
import csv
import sys

import pysam
from Bio.Seq import Seq

from hxb2 import REGIONS, codon_positions


def build_table(bam_path, reference, min_bq):
    """One pass over the BAM.

    The naive version refetched the whole alignment for every codon, which is
    947 passes over the reads. This builds each read's reference-to-query map
    once and then reads off every codon that read covers.
    """
    # codon index: reference start position -> (region, codon number)
    index = {}
    for region in REGIONS:
        for codon_no, gstart in codon_positions(region):
            index[gstart - 1] = (region, codon_no)
    starts = sorted(index)

    counts = collections.defaultdict(collections.Counter)
    skipped = collections.Counter()

    bam = pysam.AlignmentFile(bam_path, "rb")
    for read in bam.fetch(reference):
        if read.is_unmapped or read.is_duplicate or read.query_qualities is None:
            continue
        ref_to_q = {r: q for q, r in read.get_aligned_pairs(matches_only=True)}
        if not ref_to_q:
            continue
        lo, hi = min(ref_to_q), max(ref_to_q)
        seq, qual = read.query_sequence, read.query_qualities
        for gs in starts:
            if gs < lo or gs + 2 > hi:
                continue
            key = index[gs]
            q0, q1, q2 = ref_to_q.get(gs), ref_to_q.get(gs + 1), ref_to_q.get(gs + 2)
            if q0 is None or q1 is None or q2 is None:
                continue
            if q2 - q0 != 2:                      # indel inside the codon
                skipped[key] += 1
                continue
            if qual[q0] < min_bq or qual[q1] < min_bq or qual[q2] < min_bq:
                continue
            triplet = seq[q0:q0 + 3].upper()
            if len(triplet) != 3 or set(triplet) - set("ACGT"):
                continue
            counts[key][triplet] += 1

    rows = []
    for region in REGIONS:
        for codon_no, _gstart in codon_positions(region):
            key = (region, codon_no)
            c = counts[key]
            depth = sum(c.values())
            if depth == 0:
                rows.append({"region": region, "codon": codon_no, "nt_codon": "NNN",
                             "aa": "X", "count": 0, "depth": 0, "frequency": 0.0,
                             "skipped_indel": skipped[key]})
                continue
            for triplet, n in sorted(c.items(), key=lambda kv: -kv[1]):
                rows.append({"region": region, "codon": codon_no,
                             "nt_codon": triplet, "aa": str(Seq(triplet).translate()),
                             "count": n, "depth": depth,
                             "frequency": round(n / depth, 6),
                             "skipped_indel": skipped[key]})
    return rows


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--bam", required=True)
    p.add_argument("--reference-name", default="K03455.1")
    p.add_argument("--min-base-quality", type=int, default=20)
    p.add_argument("--out", required=True)
    a = p.parse_args()

    rows = build_table(a.bam, a.reference_name, a.min_base_quality)
    if not rows:
        sys.exit("no codons covered: wrong reference name, or empty BAM")
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
