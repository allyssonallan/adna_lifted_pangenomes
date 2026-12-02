#!/usr/bin/env python3
"""Collect the empirical aDNA profiles used by the simulator / ancientiser from the project's QC outputs.

 * 'typical' USER-like Lindo exome = the Lindo library closest (sum of z-scored absolute deviations) to the median
   5' C>T, 3' G>A and median fragment length of the 23 Lindo exomes (results/adna_qc/adna_qc_summary.tsv).
 * fragment-length distribution: DamageProfiler lgdistribution.txt (+ and - strand summed).
 * deamination: DamageProfiler 5pCtoT_freq.txt / 3pGtoA_freq.txt (positions 1..25 from each end);
   positions > 25 from the end keep the position-25 value (flat extrapolation).
 * base-quality pool (for sequencing error in S1): quality strings, in sequencing orientation, of MAPQ>=25 reads
   subsampled from the library's hs37d5 BAM, grouped by read length.
Usage: 02_profiles.py <R> <outdir>
"""
import sys, os, subprocess, json, collections
import numpy as np, pandas as pd
R, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
q = pd.read_csv(f"{R}/results/adna_qc/adna_qc_summary.tsv", sep="\t")
lin = q[q["sample"].str.startswith("Lindo")].copy()
cols = ["CtoT_5p_pos1", "GtoA_3p_pos1", "median_fragment_len"]
med = lin[cols].median(); sd = lin[cols].std()
lin["dist"] = ((lin[cols] - med).abs() / sd).sum(axis=1)
lin = lin.sort_values("dist")
lin[["sample"] + cols + ["dist"]].to_csv(f"{OUT}/lindo_typicality.tsv", sep="\t", index=False)
typ = lin.iloc[0]["sample"]
print("Lindo medians:", med.to_dict(), "-> typical library:", typ, flush=True)
libs = {"user": typ, "untreated": "Enoque65"}
prof = {}
for lvl, lib in libs.items():
    d = f"{R}/results/adna_qc/{lib}/damageprofiler"
    c5 = pd.read_csv(f"{d}/5pCtoT_freq.txt", sep="\t", comment="#")["5pC>T"].values[:25]
    g3 = pd.read_csv(f"{d}/3pGtoA_freq.txt", sep="\t", comment="#")["3pG>A"].values[:25]
    lg = pd.read_csv(f"{d}/lgdistribution.txt", sep="\t", comment="#").groupby("Length")["Occurrences"].sum()
    prof[lvl] = dict(library=lib, ctot5=[float(x) for x in c5], gtoa3=[float(x) for x in g3],
                     lengths=[int(x) for x in lg.index], length_counts=[int(x) for x in lg.values])
    # quality pool
    bam = f"{R}/full/bams/{lib}/{lib}.hs37d5.bam"
    n = sum(int(l.split()[2]) for l in subprocess.run(["samtools", "idxstats", bam], capture_output=True, text=True).stdout.splitlines())
    frac = min(0.999, 3_000_000 / n)
    p = subprocess.Popen(f"samtools view -@4 -q 25 -F 0x904 -s 11{str(frac)[1:8]} {bam} | cut -f2,11", shell=True, stdout=subprocess.PIPE, text=True)
    pool = collections.defaultdict(list)
    for l in p.stdout:
        f, qs = l.rstrip("\n").split("\t")
        if int(f) & 16: qs = qs[::-1]
        if len(pool[len(qs)]) < 20000: pool[len(qs)].append(qs)
    arr = {str(L): np.frombuffer("".join(v).encode(), dtype=np.uint8).reshape(len(v), L) - 33 for L, v in pool.items()}
    np.savez_compressed(f"{OUT}/qualpool_{lvl}.npz", **arr)
    prof[lvl]["qualpool_lengths"] = sorted(int(k) for k in arr)
    prof[lvl]["qualpool_n"] = int(sum(len(v) for v in pool.values()))
    allq = np.concatenate([a.ravel() for a in arr.values()])
    prof[lvl]["qualpool_mean_error"] = float(np.mean(10 ** (-allq.astype(float) / 10)))
    print(lvl, lib, "len median", int(np.repeat(lg.index.values, 1)[np.searchsorted(np.cumsum(lg.values), lg.values.sum() / 2)]),
          "qual pool reads", prof[lvl]["qualpool_n"], "mean per-base error from Q", round(prof[lvl]["qualpool_mean_error"], 5), flush=True)
json.dump(prof, open(f"{OUT}/profiles.json", "w"), indent=1)
