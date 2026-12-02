#!/usr/bin/env python3
"""MHC track, step 5: paired per-library comparisons between arms (median relative difference, bootstrap 95% CI of the median,
Wilcoxon signed-rank p, libraries improved / worse / tied). Headline set = 24 primary libraries; Brazil2/Brazil12 are excluded.
Usage: mhc_05_paired_stats.py <tables_dir>"""
import sys
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
T = sys.argv[1]; rng = np.random.default_rng(20261201); NB = 10000
reg = pd.read_csv(f"{T}/mhc_region_by_arm.tsv", sep="\t"); gene = pd.read_csv(f"{T}/mhc_gene_by_arm.tsv", sep="\t"); mm = pd.read_csv(f"{T}/mhc_mismatch_by_arm.tsv", sep="\t")
COMP = [("chm13_to_hs37d5", "hs37d5"), ("cn1_to_hs37d5", "hs37d5"), ("chm13", "hs37d5"), ("cn1", "hs37d5"), ("grch38", "hs37d5"),
        ("chm13_to_grch38", "grch38"), ("cn1_to_grch38", "grch38"), ("chm13", "grch38"), ("cn1", "grch38"),
        ("cn1", "chm13"), ("cn1_to_hs37d5", "chm13_to_hs37d5"), ("cn1_to_grch38", "chm13_to_grch38")]
REQ = "HLA-A HLA-B HLA-C HLA-E HLA-F HLA-G HLA-DRA HLA-DRB1 HLA-DRB3 HLA-DRB4 HLA-DRB5 HLA-DQA1 HLA-DQA2 HLA-DQB1 HLA-DQB2 HLA-DPA1 HLA-DPB1 HLA-DMA HLA-DMB HLA-DOA HLA-DOB MICA MICB TAP1 TAP2 C4A C4B CYP21A2 TNXB C2 CFB TNF LTA".split()
obs = []   # long: library, arm, unit, metric, value, higher_is_better
for m, hb in [("reads_conf_dedup", 1), ("bases_ge1x", 1), ("bases_ge3x", 1), ("mean_depth", 1), ("frac_reads_mapq_lt25_raw", 0)]:
    x = reg[["library", "arm", "region", m]].rename(columns={"region": "unit", m: "value"}); x["metric"] = m; x["hb"] = hb; obs.append(x)
for rs in mm.readset.unique():
    for m in ("mm_other_per_aligned_base", "indel_events_per_aligned_base", "mm_deam_per_aligned_base"):
        x = mm[mm.readset == rs][["library", "arm", "region", m]].rename(columns={"region": "unit", m: "value"}); x["metric"] = f"{m}[{rs}]"; x["hb"] = 0; obs.append(x)
g = gene[gene.feature == "cds"]
for m, hb in [("reads_conf_dedup", 1), ("bases_ge1x", 1), ("bases_ge3x", 1), ("mean_depth", 1), ("frac_reads_mapq_lt25_raw", 0)]:
    x = g[["library", "arm", "gene", m]].rename(columns={"gene": "unit", m: "value"}); x["unit"] = "gene_cds:" + x.unit; x["metric"] = m; x["hb"] = hb; obs.append(x)
obs = pd.concat(obs, ignore_index=True)
SETS = {"primary24": lambda l: l not in ("Brazil2", "Brazil12"), "lindo23_exomes": lambda l: l.startswith("Lindo")}
rows = []
for (unit, metric), d in obs.groupby(["unit", "metric"], sort=False):
    hb = int(d.hb.iloc[0]); w = d.pivot(index="library", columns="arm", values="value")
    for arm, base in COMP:
        if arm not in w or base not in w: continue          # gene absent from one reference annotation
        for sname, f in SETS.items():
            x = w.loc[[l for l in w.index if f(l)], [arm, base]].dropna()
            if len(x) == 0: continue
            a, b = x[arm].values.astype(float), x[base].values.astype(float); dif = a - b
            ok = b > 0; rel = 100 * dif[ok] / b[ok]
            med = np.median(rel) if ok.any() else np.nan
            if ok.sum() >= 2:
                bs = np.median(rel[rng.integers(0, len(rel), (NB, len(rel)))], axis=1); lo, hi = np.percentile(bs, [2.5, 97.5])
            else: lo = hi = np.nan
            try: p = wilcoxon(dif).pvalue if np.any(dif != 0) and len(dif) >= 6 else np.nan
            except ValueError: p = np.nan
            better = dif > 0 if hb else dif < 0; worse = dif < 0 if hb else dif > 0
            rows.append(dict(unit=unit, metric=metric, arm=arm, baseline=base, library_set=sname, n_libraries=len(x), n_with_baseline_gt0=int(ok.sum()),
                             median_arm=np.median(a), median_baseline=np.median(b), median_abs_diff=np.median(dif), median_rel_diff_pct=med,
                             boot95_low_pct=lo, boot95_high_pct=hi, wilcoxon_p=p, n_improved=int(better.sum()), n_worse=int(worse.sum()),
                             n_tied=int((dif == 0).sum()), higher_is_better=hb, sum_arm=a.sum(), sum_baseline=b.sum(),
                             pooled_rel_diff_pct=100 * (a.sum() - b.sum()) / b.sum() if b.sum() > 0 else np.nan))
st = pd.DataFrame(rows)
# Benjamini-Hochberg q within library_set over all tests with a p-value
st["bh_q"] = np.nan
for s, i in st[st.wilcoxon_p.notna()].groupby("library_set").groups.items():
    p = st.loc[i, "wilcoxon_p"].values; o = np.argsort(p); q = p[o] * len(p) / (np.arange(len(p)) + 1); q = np.minimum.accumulate(q[::-1])[::-1]
    qq = np.empty(len(p)); qq[o] = np.minimum(q, 1); st.loc[i, "bh_q"] = qq
st["requested_gene"] = st.unit.str.replace("gene_cds:", "").isin(REQ) & st.unit.str.startswith("gene_cds:")
st.to_csv(f"{T}/mhc_paired_stats.tsv", sep="\t", index=False, float_format="%.6g")
print(st.shape)
