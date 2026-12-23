#!/usr/bin/env python3
"""Fail-closed QC on a per-codon variant table.

A sample that cannot be interpreted must stop here rather than produce a
resistance report nobody can trust. Three gates:

  coverage   every scored codon at or above --min-depth. Codons below it are
             masked NNN downstream, never guessed as wild type, because a
             missing call and a wild-type call mean different things clinically.

  apobec     APOBEC3G/F hypermutation deaminates G to A on the minus strand and
             produces real G-to-A changes that are host editing, not viral drug
             resistance. HIVdb publishes the DRMs that are reachable this way
             (data/apobec_drms.json). Any of those seen here is FLAGGED, not
             silently reported as resistance.

  frame      the majority codon sequence must translate without an internal
             stop. A stop in PR, RT or IN means the frame is wrong or the
             sample is defective, and the resistance call is meaningless.

Exit status is 0 either way; the JSON carries pass/fail so Nextflow can decide.
"""
import argparse
import collections
import csv
import json
import os
import sys

from Bio.Seq import Seq

from hxb2 import REGIONS


def apobec_list(path):
    if path and os.path.exists(path):
        return {(r["gene"], int(r["position"]), r["aa"]) for r in json.load(open(path))}
    try:                                    # fall back to the copy inside sierralocal
        import sierralocal
        p = os.path.join(os.path.dirname(sierralocal.__file__), "data", "apobec_drms.json")
        return {(r["gene"], int(r["position"]), r["aa"]) for r in json.load(open(p))}
    except Exception:
        return set()


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--table", required=True)
    p.add_argument("--min-depth", type=int, default=100)
    p.add_argument("--threshold", type=float, default=0.01)
    p.add_argument("--apobec-list", default=None)
    p.add_argument("--max-masked-fraction", type=float, default=0.10)
    p.add_argument("--out", required=True)
    a = p.parse_args()

    rows = list(csv.DictReader(open(a.table)))
    by_codon = collections.defaultdict(list)
    for r in rows:
        by_codon[(r["region"], int(r["codon"]))].append(
            (r["nt_codon"], r["aa"], float(r["frequency"]), int(r["depth"])))
    for k in by_codon:
        by_codon[k].sort(key=lambda t: -t[2])

    apobec = apobec_list(a.apobec_list)
    masked, total, flags, stops = [], 0, [], []
    majority = collections.defaultdict(list)

    for region in ("PR", "RT", "IN"):
        for codon in range(1, REGIONS[region][2] + 1):
            total += 1
            obs = by_codon.get((region, codon), [])
            if not obs or obs[0][3] < a.min_depth:
                masked.append(f"{region}:{codon}")
                majority[region].append("NNN")
                continue
            majority[region].append(obs[0][0])
            for _nt, aa, f, _d in obs:
                if f >= a.threshold and (region, codon, aa) in apobec:
                    flags.append({"region": region, "codon": codon, "aa": aa,
                                  "frequency": round(f, 5)})

    for region, codons in majority.items():
        seq = "".join(c for c in codons if c != "NNN")
        aa = str(Seq(seq).translate())
        if "*" in aa:
            stops.append({"region": region, "positions": [i + 1 for i, c in enumerate(aa) if c == "*"]})

    masked_fraction = round(len(masked) / total, 4) if total else 1.0
    gates = {
        "coverage": {
            "pass": masked_fraction <= a.max_masked_fraction,
            "masked_codons": len(masked), "codons_scored": total,
            "masked_fraction": masked_fraction,
            "min_depth": a.min_depth,
            "examples": masked[:20],
        },
        "apobec": {
            # advisory: a flag does not fail the sample, it changes how the
            # resistance call must be read
            "pass": True, "flagged": flags, "n_flagged": len(flags),
            "list_size": len(apobec),
        },
        "frame": {"pass": not stops, "internal_stops": stops},
    }
    gates["overall_pass"] = all(g["pass"] for g in gates.values() if isinstance(g, dict))

    with open(a.out, "w") as fh:
        json.dump(gates, fh, indent=2)

    if not gates["overall_pass"]:
        print(f"QC FAILED for {a.table}", file=sys.stderr)


if __name__ == "__main__":
    main()
