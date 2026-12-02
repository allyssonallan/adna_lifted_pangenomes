#!/usr/bin/env python3
"""Pool per-sample 10_full_compare.py outputs (results/full/<sample>/*.tsv) into cohort tables.

Outputs (results/full/):
  pooled_<table>.tsv            concatenation of each per-sample table (yield, newseq, clinvar, pattern, concord,
                                cn1_vs_chm13, damage, mismatch, paired), with a 'set' column:
                                primary_raw (23 Lindo exomes + Enoque65) or export_10pct (Brazil2, Brazil12)
  summary_per_sample.tsv        one row per library: reads, MAPQ>=25 yield per arm, mismatch change vs hs37d5 for
                                GRCh38/CHM13/CN1 and CN1 vs CHM13 (with CI), reads in sequence absent from hs37d5,
                                CN1-only vs CHM13-only placements (GRCh38 coordinates), damage
  summary_cohort.tsv            primary_raw set: median and range of the per-sample metrics; count of libraries
                                where the CI excludes 0 in each direction
Usage: 15_pool_compare.py <results_full_dir>
"""
import glob, os, sys
import pandas as pd

D = sys.argv[1]
EXPORT = {"Brazil2", "Brazil12"}
tabs = {}
for t in ("yield", "newseq", "clinvar", "pattern", "concord", "cn1_vs_chm13", "damage", "mismatch", "paired"):
    fs = sorted(glob.glob(f"{D}/*/{t}.tsv"))
    if not fs:
        continue
    x = pd.concat([pd.read_csv(f, sep="\t") for f in fs], ignore_index=True)
    x.insert(1, "set", ["export_10pct" if s in EXPORT else "primary_raw" for s in x["sample"]])
    x.to_csv(f"{D}/pooled_{t}.tsv", sep="\t", index=False)
    tabs[t] = x

Y = tabs["yield"].pivot_table(index="sample", columns="arm", values="pct_mapq25")
Y.columns = [f"pct_mapq25_{c}" for c in Y.columns]
reads = tabs["yield"][tabs["yield"].arm == "hs37d5"].set_index("sample").primary_reads.rename("reads")
P = tabs["paired"]; P = P[P.metric == "other_mm"]
pm = P.assign(k=P.reference + "_vs_" + P.baseline).pivot_table(index="sample", columns="k",
                                                                 values=["rel_change_pct", "ci95_low", "ci95_high"])
pm.columns = [f"othermm_{b}_{a}" for a, b in pm.columns]
Pi = tabs["paired"]; Pi = Pi[Pi.metric == "indels"]
pi = Pi.assign(k=Pi.reference + "_vs_" + Pi.baseline).pivot_table(index="sample", columns="k", values="rel_change_pct")
pi.columns = [f"indels_{c}_rel_change_pct" for c in pi.columns]
N = tabs["newseq"]
n = N[N.region_set.str.startswith(("absent_hs37d5", "absent_CHM13", "absent_CN1"))].pivot_table(
    index="sample", columns=["reference", "region_set"], values="pct_of_confident")
n.columns = [f"pct_reads_{a}_{b.split(' ')[0]}" for a, b in n.columns]
C = tabs["cn1_vs_chm13"]; C = C[C.coords == "grch38"].pivot_table(index="sample", columns="category", values="reads")
C = C.rename(columns=lambda c: f"grch38coords_{c}")
Dm = tabs["damage"]; Dm = Dm[Dm.reference == "chm13"].set_index("sample")[["CtoT_5p_pos1", "GtoA_3p_pos1", "mean_len"]]
S = pd.concat([reads, Y, pm, pi, n, C, Dm], axis=1).reset_index().rename(columns={"index": "sample"})
S.insert(1, "set", ["export_10pct" if s in EXPORT else "primary_raw" for s in S["sample"]])
S.to_csv(f"{D}/summary_per_sample.tsv", sep="\t", index=False)

prim = S[S.set == "primary_raw"]
rows = []
for c in [c for c in S.columns if c not in ("sample", "set")]:
    v = prim[c].dropna()
    if v.empty:
        continue
    r = {"metric": c, "n_libraries": len(v), "median": round(v.median(), 4), "min": round(v.min(), 4), "max": round(v.max(), 4)}
    if c.startswith("othermm_") and c.endswith("_rel_change_pct"):
        k = c[len("othermm_"):-len("_rel_change_pct")]
        lo, hi = prim.get(f"othermm_{k}_ci95_low"), prim.get(f"othermm_{k}_ci95_high")
        if lo is not None:
            r["n_ci_below_0"] = int((hi < 0).sum()); r["n_ci_above_0"] = int((lo > 0).sum())
    rows.append(r)
pd.DataFrame(rows).to_csv(f"{D}/summary_cohort.tsv", sep="\t", index=False)
print(pd.DataFrame(rows).to_string(index=False))
