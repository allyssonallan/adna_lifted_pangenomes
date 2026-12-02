#!/usr/bin/env python3
"""sim_runtime.tsv from the GNU time measurements of 10_time_cost.sh.
Adds, per reference, the total direct-mapping cost (bwa aln + samse/sort/index) and, per lift, the overhead of the lift
step relative to mapping the same reads to the source reference, and the cost of the whole T2T-first route
(map to T2T + lift) relative to mapping directly to the target.
Usage: 14_runtime_table.py <timings.tsv> <n_reads> <threads> <out.tsv>"""
import sys
import pandas as pd
t = pd.read_csv(sys.argv[1], sep="\t"); n, th, out = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
t["kind"] = "measured"
rows = []
tot = {}
for ref in ("hs37d5", "grch38", "chm13", "cn1"):
    a = t[t.step == f"map_{ref}__bwa_aln"].iloc[0]; b = t[t.step == f"map_{ref}__samse_sort"].iloc[0]
    tot[ref] = dict(wall_s=a.wall_s + b.wall_s, user_s=a.user_s + b.user_s, sys_s=a.sys_s + b.sys_s, cpu_s=a.cpu_s + b.cpu_s,
                    max_rss_gib=max(a.max_rss_gib, b.max_rss_gib))
    rows.append(dict(step=f"map_{ref}__total", kind="derived_sum", exit_status=max(a.exit_status, b.exit_status), **tot[ref]))
t = pd.concat([t, pd.DataFrame(rows)], ignore_index=True)
for c in ("lift_cpu_pct_of_source_mapping_cpu", "lift_wall_pct_of_source_mapping_wall", "t2t_route_cpu_pct_of_direct_target_cpu",
          "t2t_route_wall_pct_of_direct_target_wall"):
    t[c] = float("nan")
for i, r in t.iterrows():
    if r.step.startswith("lift_"):
        src, tgt = r.step.split("__")[0][5:].split("_to_")
        t.loc[i, "lift_cpu_pct_of_source_mapping_cpu"] = 100 * r.cpu_s / tot[src]["cpu_s"]
        t.loc[i, "lift_wall_pct_of_source_mapping_wall"] = 100 * r.wall_s / tot[src]["wall_s"]
        # the default wrapper also needs the direct target BAM (deferred reads are taken from it)
        extra_cpu = tot[tgt]["cpu_s"] if "deferred_from_direct" in r.step else 0
        extra_wall = tot[tgt]["wall_s"] if "deferred_from_direct" in r.step else 0
        t.loc[i, "t2t_route_cpu_pct_of_direct_target_cpu"] = 100 * (tot[src]["cpu_s"] + r.cpu_s + extra_cpu) / tot[tgt]["cpu_s"]
        t.loc[i, "t2t_route_wall_pct_of_direct_target_wall"] = 100 * (tot[src]["wall_s"] + r.wall_s + extra_wall) / tot[tgt]["wall_s"]
t.insert(1, "n_reads", n); t.insert(2, "threads", th)
t.to_csv(out, sep="\t", index=False, float_format="%.5g")
print(t.to_string(index=False))
