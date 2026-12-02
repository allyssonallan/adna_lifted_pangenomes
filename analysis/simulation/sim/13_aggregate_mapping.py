#!/usr/bin/env python3
"""Collect the per-sample S1 score tables of both simulators into the deliverable tables.

 sim_mapping_accuracy.tsv   overall (stratum 'all'), per read set, fragment-length bin, MAPQ threshold
 sim_mapping_by_stratum.tsv the same within every stratum
 sim_mapping_paired.tsv     lifted arm versus direct mapping on the SAME reads: discordance counts,
                            delta sensitivity (lifted - direct, percentage points) with a 95% CI for paired
                            proportions (Wald interval on the discordant counts b, c: sqrt(b + c - (b-c)^2/n)/n),
                            exact two-sided McNemar p value, and the fate of the reads lost by the lifted arm.
Usage: 13_aggregate_mapping.py <out_dir> <simulator_label>=<score_dir> [...]
"""
import sys, os, glob
import numpy as np, pandas as pd
from scipy.stats import binomtest
OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
acc, strat, pair = [], [], []
for a in sys.argv[2:]:
    lab, d = a.split("=")
    for kind, lst in (("accuracy", acc), ("by_stratum", strat), ("paired", pair)):
        for f in sorted(glob.glob(f"{d}/*.{kind}.tsv")):
            t = pd.read_csv(f, sep="\t"); t.insert(0, "simulator", lab); lst.append(t)
acc = pd.concat(acc, ignore_index=True); strat = pd.concat(strat, ignore_index=True); pair = pd.concat(pair, ignore_index=True)
for t in (acc, strat):
    t.rename(columns={"length_bin": "read_length_bin_bp"}, inplace=True)
pair["sens_direct_pct"] = 100 * (pair.n_correct_both + pair.n_correct_direct_only) / pair.n_reads
pair["sens_lifted_pct"] = 100 * (pair.n_correct_both + pair.n_correct_lifted_only) / pair.n_reads
b = pair.n_correct_lifted_only.values.astype(float); c = pair.n_correct_direct_only.values.astype(float); n = pair.n_reads.values.astype(float)
pair["delta_sensitivity_pp"] = 100 * (b - c) / n
se = np.sqrt(np.maximum(b + c - (b - c) ** 2 / n, 0)) / n
pair["delta_ci95_lo_pp"] = 100 * ((b - c) / n - 1.96 * se); pair["delta_ci95_hi_pp"] = 100 * ((b - c) / n + 1.96 * se)
pair["mcnemar_exact_p"] = [binomtest(int(x), int(x + y), 0.5).pvalue if x + y > 0 else np.nan for x, y in zip(b, c)]
pair["error_rate_direct_pct"] = 100 * pair.n_incorrect_direct / (pair.n_correct_both + pair.n_correct_direct_only + pair.n_incorrect_direct).replace(0, np.nan)
pair["error_rate_lifted_pct"] = 100 * pair.n_incorrect_lifted / (pair.n_correct_both + pair.n_correct_lifted_only + pair.n_incorrect_lifted).replace(0, np.nan)
acc.to_csv(f"{OUT}/sim_mapping_accuracy.tsv", sep="\t", index=False, float_format="%.6g")
strat.to_csv(f"{OUT}/sim_mapping_by_stratum.tsv", sep="\t", index=False, float_format="%.6g")
pair.to_csv(f"{OUT}/sim_mapping_paired.tsv", sep="\t", index=False, float_format="%.6g")
print("rows", len(acc), len(strat), len(pair))
