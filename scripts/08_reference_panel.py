#!/usr/bin/env python3
"""Head-to-head comparison of linear references for ancient-DNA reads (same reads, four references).

For each sample, direct bwa-aln BAMs against hs37d5, GRCh38 no-alt, CHM13v2.0 maskedY_rCRS and CN1 v1.0.1 maskedY_rCRS:
  1. yield: primary nuclear reads with MAPQ >= Q, per reference
  2. on the SHARED read set (MAPQ >= Q in all four; random subsample of up to N reads):
       - mismatches per read split into deamination-type (ref C -> read T, ref G -> read A, i.e. C>T on either strand
         as seen on the forward reference) and all other mismatches
       - indel events per read
       - fraction of reads with zero non-deamination mismatches
     Non-deamination mismatches on the same reads measure how close each reference is to the sample (true divergence
     + reference errors), largely independent of post-mortem damage.
Output: results/reference_panel_yield.tsv, results/reference_panel_shared.tsv,
        results/reference_panel_paired_vs_hs37d5.tsv (per-read paired difference vs hs37d5, mean and 95% CI)
"""
import argparse
import collections
import os
import random

import pandas as pd
import pysam

NUC = {str(i) for i in range(1, 23)} | {"X", "Y"}
NUC |= {f"chr{c}" for c in NUC}


def confident(bam, q):
    d = {}
    n_tot = 0
    with pysam.AlignmentFile(bam) as f:
        for r in f.fetch(until_eof=True):
            if r.is_secondary or r.is_supplementary:
                continue
            n_tot += 1
            if not r.is_unmapped and r.mapping_quality >= q and r.reference_name in NUC:
                d[r.query_name] = None
    return d, n_tot


def mismatch_profile(bam, names):
    out = {}
    with pysam.AlignmentFile(bam) as f:
        for r in f.fetch(until_eof=True):
            if r.is_secondary or r.is_supplementary or r.query_name not in names:
                continue
            seq = r.query_sequence
            deam = other = 0
            for qp, rp, rb in r.get_aligned_pairs(matches_only=True, with_seq=True):
                if rb.islower():  # mismatch (MD-derived reference base is lower-case)
                    a, b = rb.upper(), seq[qp]
                    if (a == "C" and b == "T") or (a == "G" and b == "A"):
                        deam += 1
                    else:
                        other += 1
            indel = sum(1 for op, _ in r.cigartuples if op in (1, 2))
            out[r.query_name] = (deam, other, indel)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=os.path.join(os.path.dirname(__file__), ".."))
    ap.add_argument("--samples", nargs="+", required=True)
    ap.add_argument("--mapq", type=int, default=25)
    ap.add_argument("--n", type=int, default=200000)
    a = ap.parse_args()
    R, q = a.root, a.mapq
    arms = {"hs37d5": "bams/{s}/{s}.hs37d5.bam", "GRCh38_noalt": "bams/{s}/{s}.grch38.bam",
            "CHM13v2_maskedY_rCRS": "bams/{s}/{s}.chm13.bam", "CN1v1.0.1_maskedY_rCRS": "bams_cn1/{s}/{s}.cn1.bam"}
    yrows, srows, prow = [], [], []
    for s in a.samples:
        conf = {}
        for arm, pat in arms.items():
            p = f"{R}/{pat.format(s=s)}"
            if not os.path.exists(p):
                break
            conf[arm], tot = confident(p, q)
            yrows.append({"sample": s, "reference": arm, "reads": tot, f"nuclear_mapq{q}": len(conf[arm]),
                          f"pct_mapq{q}": round(100 * len(conf[arm]) / tot, 3)})
        if len(conf) < len(arms):
            print(f"{s}: missing arm(s), skipped shared-set analysis")
            continue
        shared = set.intersection(*(set(v) for v in conf.values()))
        random.seed(7)
        sub = set(random.sample(sorted(shared), min(a.n, len(shared))))
        profs = {}
        for arm, pat in arms.items():
            prof = profs[arm] = mismatch_profile(f"{R}/{pat.format(s=s)}", sub)
            v = list(prof.values())
            n = len(v)
            srows.append({"sample": s, "reference": arm, "shared_mapq_reads": len(shared), "analysed": n,
                          "deam_mm_per_read": round(sum(x[0] for x in v) / n, 5),
                          "other_mm_per_read": round(sum(x[1] for x in v) / n, 5),
                          "indels_per_read": round(sum(x[2] for x in v) / n, 5),
                          "pct_zero_other_mm": round(100 * sum(1 for x in v if x[1] == 0) / n, 3)})
        base = profs["hs37d5"]
        for arm in arms:
            if arm == "hs37d5":
                continue
            for k, lab in [(1, "other_mm"), (2, "indels")]:
                d = [profs[arm][n][k] - base[n][k] for n in sub if n in profs[arm] and n in base]
                m = sum(d) / len(d)
                sd = (sum((x - m) ** 2 for x in d) / (len(d) - 1)) ** 0.5
                se = sd / len(d) ** 0.5
                prow.append({"sample": s, "reference": arm, "metric": f"{lab}_per_read minus hs37d5",
                             "paired_reads": len(d), "mean_diff": round(m, 6), "ci95_low": round(m - 1.96 * se, 6),
                             "ci95_high": round(m + 1.96 * se, 6),
                             "rel_change_pct": round(100 * m / (sum(base[n][k] for n in sub if n in base) / len(base)), 2)})
        print(s, "done")
    os.makedirs(f"{R}/results", exist_ok=True)
    pd.DataFrame(yrows).to_csv(f"{R}/results/reference_panel_yield.tsv", sep="\t", index=False)
    pd.DataFrame(srows).to_csv(f"{R}/results/reference_panel_shared.tsv", sep="\t", index=False)
    pd.DataFrame(prow).to_csv(f"{R}/results/reference_panel_paired_vs_hs37d5.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
