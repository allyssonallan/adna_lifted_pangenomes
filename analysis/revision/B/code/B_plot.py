#!/usr/bin/env python3
"""Interaction plot for the pre-specified contrast (cn1+yao vs chm13+hg002, read set dedup_5p_hs37d5) by group:
one point per library (relative difference %, 1-Mb block-bootstrap CI), group median as a bar with its percentile
bootstrap CI over libraries. Aggregate per-library rates only. Writes out/anc_interaction_plot.{png,pdf}.
Usage: B_plot.py"""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
B = "/home/test1/adna_clinical/revision_tracks/B"
t = pd.read_csv(f"{B}/out/anc_divergence_six_refs.tsv", sep="\t")
ORDER = ["Americas_exome", "Americas_shotgun", "Europe", "Africa", "East Asia"]
LABEL = {"Americas_exome": "Americas\n(exome capture)", "Americas_shotgun": "Americas\n(shotgun)", "Europe": "Europe",
         "Africa": "Africa", "East Asia": "East Asia\n(positive control)"}
COL = dict(zip(ORDER, ["#257de0", "#00b894", "#f47230", "#f2a600", "#ee7fac"]))  # fixed categorical order (validated)
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), sharey=False)
for ax, (m, title) in zip(axes, [("other_mm", "Non-damage mismatches per read"), ("indels", "Indels per read")]):
    d = t[(t.reference == "cn1+yao") & (t.baseline == "chm13+hg002") & (t.metric == m)]
    groups = [g for g in ORDER if g in set(d.group)]
    for i, g in enumerate(groups):
        lib = d[(d.level == "library") & (d.group == g)].sort_values("rel_pct")
        x = i + np.linspace(-0.25, 0.25, len(lib)) if len(lib) > 1 else np.array([i])
        ax.errorbar(x, lib.rel_pct, yerr=[lib.rel_pct - lib.ci_low, lib.ci_high - lib.rel_pct], fmt="o", ms=4,
                    color=COL[g], ecolor=COL[g], elinewidth=1, alpha=0.85, mec="white", mew=0.8)
        gr = d[(d.level == "group") & (d.group == g)].iloc[0]
        ax.hlines(gr.rel_pct, i - 0.35, i + 0.35, color="#191919", lw=2)
        ax.fill_between([i - 0.35, i + 0.35], gr.ci_low, gr.ci_high, color="#191919", alpha=0.08, lw=0)
    ax.axhline(0, color="#999999", lw=0.8, zorder=0)
    ax.set_xticks(range(len(groups)), [LABEL[g] for g in groups], fontsize=8.5, color="#191919")
    ax.set_title(title, fontsize=10, color="#191919", loc="left")
    ax.set_ylabel("CN1+YAO vs CHM13+HG002, relative difference (%)", fontsize=8.5, color="#666666")
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.grid(axis="y", color="#eeeeee", lw=0.6); ax.set_axisbelow(True)
fig.text(0.01, 0.01, "Points: libraries (1-Mb block bootstrap 95% CI). Bars: group median (bootstrap over libraries 95% CI; "
         "one-library groups: that library's CI).\nReads with MAPQ>=25 in all six references, deduplicated on the hs37d5 5' end.",
         fontsize=7, color="#666666")
fig.tight_layout(rect=(0, 0.07, 1, 1))
for ext in ("png", "pdf"):
    fig.savefig(f"{B}/out/anc_interaction_plot.{ext}.partial", dpi=200, format=ext)
    os.replace(f"{B}/out/anc_interaction_plot.{ext}.partial", f"{B}/out/anc_interaction_plot.{ext}")
print("plot written")
