"""Pool join_div.py outputs: per read set and comparison (other mismatches), cohort median and range of the relative
change, and the number of libraries with the normal-approximation or block-bootstrap CI below or above zero; Wilcoxon
signed-rank test for CN1 vs CHM13. Usage: summarize_div.py (reads $REVIEW_OUT/div/, writes div_summary_24.tsv)"""
import os, glob, pandas as pd
from scipy.stats import wilcoxon
OUT = os.environ.get("REVIEW_OUT", os.path.join(os.environ.get("LEVIOSAM2_ADNA_ROOT", "."), "results", "review_checks"))
d = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(os.path.join(OUT, "div", "*.tsv")))])
d = d[d.metric == "other_mm"].assign(neg=lambda x: x.rel < 0, naive_lt0=lambda x: x.rel_hi_naive < 0, naive_gt0=lambda x: x.rel_lo_naive > 0,
                                       block_lt0=lambda x: x.rel_hi_block < 0, block_gt0=lambda x: x.rel_lo_block > 0)
g = d.groupby(["set", "reference", "baseline"]).agg(libs=("sample", "size"), median=("rel", "median"), min=("rel", "min"), max=("rel", "max"),
    neg=("neg", "sum"), naive_lt0=("naive_lt0", "sum"), naive_gt0=("naive_gt0", "sum"), block_lt0=("block_lt0", "sum"),
    block_gt0=("block_gt0", "sum"), median_n=("n", "median")).round(2)
g.to_csv(os.path.join(OUT, "div_summary_24.tsv"), sep="\t")
for s in sorted(d.set.unique()):
    x = d[(d.set == s) & (d.reference == "cn1") & (d.baseline == "chm13")].rel
    print(s, "CN1 vs CHM13 Wilcoxon p", f"{wilcoxon(x).pvalue:.2e}")
