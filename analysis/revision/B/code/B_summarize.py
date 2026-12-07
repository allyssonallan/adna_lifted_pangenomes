#!/usr/bin/env python3
"""Aggregate the per-library divergence tables (B_join_div.py outputs) into the B1/B2 deliverables.
  out/anc_divergence_by_population.tsv  four references (hs37d5, GRCh38, CHM13, CN1), shared-in-four read set
  out/anc_divergence_six_refs.tsv       six references (+ YAO, HG002), shared-in-six read set
  out/anc_interaction_test.tsv          the pre-specified contrast (cn1+yao vs chm13+hg002) by group and the
                                        American minus European/African difference
Rows: one per library x comparison x metric (read set dedup_5p_hs37d5; relative difference % with the 1-Mb block
bootstrap CI), then one per group x comparison x metric (median of library values, percentile bootstrap CI over
libraries with the definitions of analysis/coverage/code/cov_statfun.py: 10,000 resamples, seed 20261201).
No genotypes are involved; values are per-library aggregate mismatch rates.
Usage: B_summarize.py"""
import sys, glob, os, numpy as np, pandas as pd
sys.dont_write_bytecode = True  # never write __pycache__ into the repository
sys.path.insert(0, "/home/test1/adna_clinical/adna_lifted_pangenomes/analysis/coverage/code")
from cov_statfun import boot_ci, NBOOT, SEED
B = "/home/test1/adna_clinical/revision_tracks/B"
man = pd.read_csv(f"{B}/B_manifest.tsv", sep="\t")
GROUP = dict(zip(man.library_id, man.group))
def group_of(s):
    if s in GROUP: return GROUP[s]
    if s.startswith("Lindo"): return "Americas_exome"
    if s == "Enoque65": return "Americas_shotgun"
    return "other"
def subgroup(g, s):
    if g == "Americas": return "Americas_shotgun"
    return g
def load(*ds):
    fs = sorted(f for d in ds for f in glob.glob(f"{B}/work/{d}/*.tsv"))
    x = pd.concat([pd.read_csv(f, sep="\t") for f in fs], ignore_index=True)
    x = x[x["set"] == "dedup_5p_hs37d5"].copy()
    x["group"] = [subgroup(group_of(s), s) for s in x["sample"]]
    return x
def summarise(x):
    rows = []
    rel = x[x.baseline != "abs"]
    for (g, a, b, m), d in rel.groupby(["group", "reference", "baseline", "metric"]):
        v = d.rel.to_numpy()
        lo, hi = (d.rel_lo_block.iloc[0], d.rel_hi_block.iloc[0]) if len(v) == 1 else boot_ci(v)
        rows.append(dict(level="group", group=g, sample="", reference=a, baseline=b, metric=m, n_libraries=len(v),
                         rel_pct=np.median(v), ci_low=lo, ci_high=hi,
                         ci_type="block bootstrap (single library)" if len(v) == 1 else "bootstrap over libraries (median)",
                         libs_below0=int((v < 0).sum()), libs_ci_below0=int((d.rel_hi_block < 0).sum()),
                         libs_ci_above0=int((d.rel_lo_block > 0).sum()), median_reads=float(d.n.median())))
    lib = rel.assign(level="library", n_libraries=1, rel_pct=rel.rel, ci_low=rel.rel_lo_block, ci_high=rel.rel_hi_block,
                     ci_type="1-Mb block bootstrap", median_reads=rel.n)
    ab = x[x.baseline == "abs"].assign(level="library_absolute", n_libraries=1, rel_pct=np.nan, abs_mean=lambda t: t.base_mean, median_reads=lambda t: t.n)
    cols = ["level", "group", "sample", "reference", "baseline", "metric", "n_libraries", "rel_pct", "ci_low", "ci_high", "ci_type",
            "libs_below0", "libs_ci_below0", "libs_ci_above0", "median_reads", "abs_mean", "shared_all"]
    out = pd.concat([pd.DataFrame(rows), lib, ab], ignore_index=True)
    for c in cols:
        if c not in out: out[c] = np.nan
    return out[cols].sort_values(["level", "metric", "reference", "baseline", "group", "sample"])
def write(df, path):
    """restart-safe: write <path>.partial, then rename"""
    df.to_csv(path + ".partial", sep="\t", index=False, float_format="%.5g"); os.replace(path + ".partial", path)
def diff_ci(a, b):
    """median(a) - median(b), percentile bootstrap resampling each group (seed 20261201)."""
    rng = np.random.default_rng(SEED)
    ia = rng.integers(0, len(a), (NBOOT, len(a))); ib = rng.integers(0, len(b), (NBOOT, len(b)))
    d = np.median(a[ia], axis=1) - np.median(b[ib], axis=1)
    return np.median(a) - np.median(b), *np.percentile(d, [2.5, 97.5])
if __name__ == "__main__":
    os.makedirs(f"{B}/out", exist_ok=True)
    x4 = load("div4_primary", "div4_b1"); s4 = summarise(x4)
    write(s4, f"{B}/out/anc_divergence_by_population.tsv")
    if glob.glob(f"{B}/work/div6/*.tsv"):
        x6 = load("div6"); s6 = summarise(x6)
        write(s6, f"{B}/out/anc_divergence_six_refs.tsv")
        rows = []
        for m in ("other_mm", "indels"):
            for a, b in [("cn1+yao", "chm13+hg002"), ("cn1", "chm13"), ("yao", "chm13"), ("cn1", "hg002"), ("yao", "hg002"), ("yao", "cn1"), ("hg002", "chm13")]:
                d = x6[(x6.reference == a) & (x6.baseline == b) & (x6.metric == m)]
                amer = d[d.group.str.startswith("Americas")].rel.to_numpy()
                for lab, sel in [("Europe+Africa", d.group.isin(["Europe", "Africa"])), ("Europe", d.group == "Europe"), ("Africa", d.group == "Africa"),
                                 ("East Asia", d.group == "East Asia")]:
                    o = d[sel].rel.to_numpy()
                    if len(o) == 0 or len(amer) == 0: continue
                    dd, lo, hi = diff_ci(amer, o)
                    alo, ahi = boot_ci(amer)
                    glo, ghi = boot_ci(o) if len(o) > 1 else (d[sel].rel_lo_block.iloc[0], d[sel].rel_hi_block.iloc[0])
                    rows.append(dict(metric=m, reference=a, baseline=b, americas_n=len(amer), americas_median=np.median(amer),
                                     americas_ci_low=alo, americas_ci_high=ahi,
                                     comparison_group=lab, group_n=len(o), group_median=np.median(o), group_ci_low=glo, group_ci_high=ghi,
                                     americas_minus_group=dd, diff_ci_low=lo, diff_ci_high=hi))
        write(pd.DataFrame(rows), f"{B}/out/anc_interaction_test.tsv")
    print("written")
