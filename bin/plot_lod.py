#!/usr/bin/env python3
"""One figure: sensitivity against planted frequency, with the error floor.

Deliberately one panel. The point of the figure is where the curve falls off and
how that compares with the false-positive floor measured in the 0% control.
"""
import argparse
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_table(path):
    levels, sens, meta = [], [], {}
    with open(path) as fh:
        for row in csv.reader(fh):
            if not row:
                continue
            if row[0] == "planted_frequency":
                continue
            try:
                levels.append(float(row[0]) * 100)
                sens.append(float(row[3]) * 100)
            except (ValueError, IndexError):
                if len(row) >= 2:
                    meta[row[0]] = row[1]
    return levels, sens, meta


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--table", required=True)
    p.add_argument("--out", required=True)
    a = p.parse_args()

    levels, sens, meta = read_table(a.table)
    order = sorted(range(len(levels)), key=lambda i: levels[i])
    levels = [levels[i] for i in order]
    sens = [sens[i] for i in order]

    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(levels, sens, marker="o", color="#1f4e79")
    thr = float(meta.get("reporting_threshold", 0.01)) * 100
    ax.axvline(thr, color="#999999", linestyle="--", linewidth=1)
    ax.text(thr, 5, f"  reporting threshold {thr:g}%", color="#666666", fontsize=8)

    ax.set_xscale("log")
    ax.set_xlabel("Planted variant frequency (%)")
    ax.set_ylabel("DRMs recovered (%)")
    ax.set_ylim(-5, 105)
    ax.set_title("Limit of detection for minority drug-resistance mutations")

    fp = meta.get("false_positives_per_1000_codons", "")
    caption = (f"Simulated reads (ART MiSeq v3): an optimistic bound, no PCR "
               f"recombination or amplification bias.\nFalse positives in the 0% "
               f"control: {fp} per 1000 codons.")
    fig.text(0.01, -0.06, caption, fontsize=7, color="#444444", va="top")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(a.out, dpi=200, bbox_inches="tight")


if __name__ == "__main__":
    main()
