#!/usr/bin/env python3
"""Print the numbers quoted in sim_RESULTS.md from the deliverable tables (nothing is computed here that is not in the
tables). Usage: 16_report_numbers.py <out_dir>"""
import sys
import pandas as pd
pd.set_option("display.width", 300); pd.set_option("display.max_rows", 600); pd.set_option("display.max_columns", 60)
O = sys.argv[1]
m = pd.read_csv(f"{O}/sim_variant_master.tsv", sep="\t")
c = ["ancientiser", "damage_level", "coord", "depth_label", "mean_target_depth_x", "callset", "match_level", "vtype", "arm", "n_truth", "tp_base", "fn", "fp",
     "precision", "recall", "f1", "errors_fp_plus_fn", "rel_change_errors_vs_direct_pct", "rel_change_ci95_lo_pct", "rel_change_ci95_hi_pct", "d_fp_vs_direct", "d_fn_vs_direct"]
v = m[(m.truthset == "v4.2.1_x_cds50")]
print("## V1. v4.2.1 x CDS50, stratum all, full depth, every ancientiser/level/callset, genotype + allele, SNV / INDEL / both")
x = v[(v.stratum == "all") & (v.depth_label == "full")]
print(x[c].round(4).to_string(index=False))
print("## V2. depth series (stratum all, SNV+INDEL, allele level)")
x = v[(v.stratum == "all") & (v.vtype == "SNV+INDEL") & (v.match_level == "allele")]
print(x[c].round(4).to_string(index=False))
print("## V3. strata (gargammel user, full depth, SNV+INDEL, allele level, lifted arms + direct counts)")
x = v[(v.stratum != "all") & (v.vtype == "SNV+INDEL") & (v.match_level == "allele") & (v.depth_label == "full") & (v.ancientiser == "gargammel") & (v.damage_level == "user")]
print(x[["coord", "callset", "stratum", "arm", "n_truth", "tp_base", "fn", "fp", "precision", "recall", "f1", "errors_fp_plus_fn", "direct_errors_fp_plus_fn",
         "rel_change_errors_vs_direct_pct", "rel_change_ci95_lo_pct", "rel_change_ci95_hi_pct"]].round(4).to_string(index=False))
print("## V4. CMRG (stratum all, all depths, SNV+INDEL, both match levels)")
x = m[m.truthset.str.startswith("cmrg") & (m.stratum == "all") & (m.vtype == "SNV+INDEL")]
print(x[["truthset"] + c].round(4).to_string(index=False))
print("## V5. depth / calls per arm")
x = m[(m.truthset == "v4.2.1_x_cds50") & (m.stratum == "all") & (m.vtype == "SNV+INDEL") & (m.match_level == "allele") & (m.callset == "qual30")]
print(x[["ancientiser", "damage_level", "coord", "depth_label", "arm", "mean_target_depth_x", "reads_after_dedup", "subsample_fraction", "median_dp_called", "n_calls_qual30", "n_calls_projectqc"]].to_string(index=False))
