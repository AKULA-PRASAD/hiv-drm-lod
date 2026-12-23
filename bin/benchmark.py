#!/usr/bin/env python3
"""The deliverable: sensitivity and false-positive rate by planted frequency.

Joins the per-codon variant tables against truth.tsv and reports, per planted
frequency level:

  sensitivity     fraction of planted DRMs called at or above the reporting
                  threshold
  median_error    median |observed frequency - planted frequency| over the
                  DRMs that were called
  fp_per_1000     non-planted amino acid calls at or above the threshold in the
                  0% control, per 1000 codons scored. This is the error floor
                  the sensitivity numbers have to be read against.
"""
import argparse
import collections
import csv
import statistics


def load_observed(paths):
    """(sample, region, codon, aa) -> summed frequency, and per-sample depth."""
    freq = collections.defaultdict(float)
    for path in paths:
        sample = path.split("/")[-1].split(".")[0]
        for r in csv.DictReader(open(path)):
            if r["aa"] == "X":
                continue
            # several codons can encode the same residue: sum them
            freq[(sample, r["region"], int(r["codon"]), r["aa"])] += float(r["frequency"])
    return freq


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--variant-tables", nargs="+", required=True)
    p.add_argument("--truth", required=True)
    p.add_argument("--threshold", type=float, default=0.01)
    p.add_argument("--out", required=True)
    a = p.parse_args()

    freq = load_observed(a.variant_tables)
    truth = list(csv.DictReader(open(a.truth), delimiter="\t"))

    # majority residue per position per sample = the wild type actually observed
    wt_call = {}
    for (s, reg, cod, aa), f in freq.items():
        key = (s, reg, cod)
        if f > wt_call.get(key, (None, 0.0))[1]:
            wt_call[key] = (aa, f)

    by_level = collections.defaultdict(lambda: {"hit": 0, "n": 0, "err": []})
    controls = set()
    for t in truth:
        lvl = float(t["planted_frequency"])
        key = (t["sample"], t["region"], int(t["codon"]), t["mut_aa"])
        if lvl == 0:
            controls.add(t["sample"])
            continue
        f = freq.get(key, 0.0)
        d = by_level[lvl]
        d["n"] += 1
        if f >= a.threshold:
            d["hit"] += 1
            d["err"].append(abs(f - lvl))

    # false positives: minority residues above threshold in the 0% controls
    fp, scored = 0, 0
    for (s, reg, cod, aa), f in freq.items():
        if s not in controls:
            continue
        major = wt_call[(s, reg, cod)][0]
        if aa == major:
            scored += 1
            continue
        if f >= a.threshold:
            fp += 1
    fp_per_1000 = round(1000 * fp / scored, 2) if scored else ""

    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["planted_frequency", "n_planted", "n_called", "sensitivity",
                    "median_frequency_error"])
        for lvl in sorted(by_level, reverse=True):
            d = by_level[lvl]
            w.writerow([lvl, d["n"], d["hit"], round(d["hit"] / d["n"], 3),
                        round(statistics.median(d["err"]), 5) if d["err"] else ""])
        w.writerow([])
        w.writerow(["reporting_threshold", a.threshold])
        w.writerow(["control_samples", len(controls)])
        w.writerow(["false_positive_calls_in_control", fp])
        w.writerow(["codons_scored_in_control", scored])
        w.writerow(["false_positives_per_1000_codons", fp_per_1000])


if __name__ == "__main__":
    main()
