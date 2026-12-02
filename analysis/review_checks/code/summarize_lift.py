"""Pool join_lift.py outputs over libraries. Usage: summarize_lift.py (reads $REVIEW_OUT/lift/)"""
import os, pandas as pd, glob, numpy as np
OUT = os.environ.get("REVIEW_OUT", os.path.join(os.environ.get("LEVIOSAM2_ADNA_ROOT", "."), "results", "review_checks"))
d = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(os.path.join(OUT, "lift", "*.summary.tsv")))])
num = [c for c in d.columns if c not in ("sample", "lift")]
p = d.groupby("lift")[num].sum()
out = pd.DataFrame({
  "libraries": d.groupby("lift").size(),
  "net_reads": p.net, "only_lifted": p.only_lifted, "only_direct": p.only_direct,
  "pct_only_lifted_amb_all3": 100 * p.only_lifted_amb_all3_others / p.only_lifted,
  "amb_all3_minus_net_pct_of_net": 100 * p.only_lifted_amb_all3_others / p.net,
  "pct_only_lifted_target_mapq0": 100 * p.only_lifted_target_mapq0 / p.only_lifted,
  "pct_only_lifted_segdup_or_lowmap": 100 * p.only_lifted_segdup_or_lowmap / p.only_lifted,
  "pct_only_lifted_in_defer": 100 * p.only_lifted_in_defer_bed / p.only_lifted,
  "only_lifted_unique5p": p.only_lifted_unique_5p,
  "net_if_amb_all3_removed": p.net - p.only_lifted_amb_all3_others,
  "libs_net_gt0": d.assign(g=d.net > 0).groupby("lift").g.sum(),
  "libs_net_gt0_without_amb": d.assign(g=(d.net - d.only_lifted_amb_all3_others) > 0).groupby("lift").g.sum(),
}).round(2)
pd.set_option("display.width", 250); print(out.T.to_string())
out.to_csv(os.path.join(OUT, "lift_summary_pooled.tsv"), sep="\t")
