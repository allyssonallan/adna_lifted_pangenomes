#!/usr/bin/env python3
"""Combine per-profile scores into cn1_chain_validation.tsv (+ _paired.tsv) and draw the two simulation plots."""
import pandas as pd, numpy as np, glob, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
E = "/home/test1/adna_clinical/revision_tracks/E"
R = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(f"{E}/sim/score/*/score.by_stratum.tsv"))])
P = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(f"{E}/sim/score/*/score.paired.tsv"))])
lab = {"user": "exome-like (Lindo300)", "untreated": "untreated (Enoque65)"}
R.to_csv(f"{E}/cn1_chain_validation.tsv", sep="\t", index=False); P.to_csv(f"{E}/cn1_chain_validation_paired.tsv", sep="\t", index=False)
ST = ["all", "notdifficult", "alldifficult", "segdups", "lowmappability", "MHC", "cds", "no_truth(no_homologue)"]
COL = {"direct": "#257de0", "cn1_to": "#f47230", "cn1off_to": "#00b894", "cn1d": "#6a4ce2"}
def colour(a):
    for k in ("cn1off_to", "cn1d", "cn1_to", "direct"):
        if a.startswith(k): return COL[k]
    return "#999999"
fig, axs = plt.subplots(2, 2, figsize=(13, 9), sharey=True)
for i, prof in enumerate(["user", "untreated"]):
    for j, coord in enumerate(["hs37d5", "grch38"]):
        ax = axs[i, j]; d = R[(R.profile == prof) & (R.coord == coord) & (R.truth_def == "ind") & R.stratum.isin(ST[:-1])]
        arms = sorted(d.arm.unique(), key=lambda a: (not a.startswith("direct"), a))
        w = 0.8 / len(arms); y = np.arange(len(ST) - 1)
        for k, a in enumerate(arms):
            v = d[d.arm == a].set_index("stratum").reindex(ST[:-1])
            ax.barh(y + k * w, v.error_rate_pct, height=w * 0.9, color=colour(a), label=a)
            for yy, val, n in zip(y + k * w, v.error_rate_pct, v.conf_incorrect):
                if pd.notna(val): ax.text(val, yy, f" {val:.2f}% (n={int(n)})", va="center", fontsize=6.5, color="#333333")
        ax.set_yticks(y + 0.4 - w / 2); ax.set_yticklabels(ST[:-1], fontsize=8); ax.invert_yaxis()
        ax.set_title(f"{lab[prof]} -> {coord}", fontsize=10); ax.set_xlabel("misplaced among confident (MAPQ>=25) reads, % (truth: independent tile alignment)", fontsize=8)
        ax.grid(axis="x", color="#e5e5e5"); ax.set_axisbelow(True); ax.legend(fontsize=7, frameon=False, loc="lower right")
fig.suptitle("CN1-origin simulated reads: error rate of confident placements by GRC stratum", fontsize=11)
fig.tight_layout(); fig.savefig(f"{E}/cn1_chain_validation_error_rates.png", dpi=160)
# gained confident reads (lifted vs direct)
fig, axs = plt.subplots(2, 2, figsize=(13, 9))
for i, prof in enumerate(["user", "untreated"]):
    for j, coord in enumerate(["hs37d5", "grch38"]):
        ax = axs[i, j]; d = P[(P.profile == prof) & (P.coord == coord) & (P.truth_def == "ind") & P.stratum.isin(ST)]
        arms = sorted(d.arm.unique()); y = np.arange(len(ST)); w = 0.8 / max(1, len(arms))
        for k, a in enumerate(arms):
            v = d[d.arm == a].set_index("stratum").reindex(ST)
            left = np.zeros(len(ST))
            for part, c in (("gained_correct", "#008a17"), ("gained_incorrect", "#ec4647"), ("gained_no_truth", "#999999")):
                ax.barh(y + k * w, v[part].fillna(0), left=left, height=w * 0.9, color=c, edgecolor="white", linewidth=0.5,
                        label=part.replace("gained_", "") if k == 0 else None)
                left += v[part].fillna(0).to_numpy()
            for yy, tot in zip(y + k * w, left): ax.text(tot, yy, f" {a}", va="center", fontsize=6.5, color="#333333")
        ax.set_yticks(y + 0.4 - w / 2); ax.set_yticklabels(ST, fontsize=8); ax.invert_yaxis()
        ax.set_title(f"{lab[prof]} -> {coord}", fontsize=10); ax.set_xlabel("reads confident only after the lift (not on direct mapping)", fontsize=8)
        ax.grid(axis="x", color="#e5e5e5"); ax.set_axisbelow(True); ax.legend(fontsize=7, frameon=False, loc="lower right")
fig.suptitle("Reads gained by each CN1 lift: placed at the true homologous position, misplaced, or with no unique homologue", fontsize=11)
fig.tight_layout(); fig.savefig(f"{E}/cn1_chain_validation_gained_reads.png", dpi=160)
print("ok")
