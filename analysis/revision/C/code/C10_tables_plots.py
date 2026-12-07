#!/usr/bin/env python3
"""Deliverable tables and plots of track C from sim/results/* and real/*.
Outputs (C/): lift_controls.tsv, lift_controls_real_libraries.tsv (+ _per_library), lift_threshold_sweep.tsv,
lift_damage_edit_distance.tsv, lift_equivalence_checks.tsv, plots/lift_*.png|pdf"""
import os, glob
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

C = "/home/test1/adna_clinical/revision_tracks/C"
R = f"{C}/sim/results"; P = f"{C}/plots"; os.makedirs(P, exist_ok=True)
BLUE, ORANGE, AQUA, GRAY, TXT, TXT2 = "#257de0", "#f47230", "#00b894", "#9c9c9c", "#191919", "#666666"
plt.rcParams.update({"font.size": 7, "axes.edgecolor": GRAY, "axes.labelcolor": TXT, "xtick.color": TXT2, "ytick.color": TXT2,
                     "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans"})

arms = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(f"{R}/C_arms.*.tsv"))], ignore_index=True)
order = ["length_profile", "damage_level", "coord", "kind", "arm", "source", "stratum"]
arms = arms[order + [c for c in arms.columns if c not in order]]
ctrl = arms[arms.kind != "damage_edit_distance"]
ctrl.to_csv(f"{C}/lift_controls.tsv", sep="\t", index=False, float_format="%.6g")
dmg = arms[arms.kind == "damage_edit_distance"]
dmg.to_csv(f"{C}/lift_damage_edit_distance.tsv", sep="\t", index=False, float_format="%.6g")
sw = [pd.read_csv(f, sep="\t") for f in sorted(glob.glob(f"{R}/C_sweep.*.tsv"))]
if sw:
    sw = pd.concat(sw, ignore_index=True)
    sw = sw[sw.damage_level.isin(["user", "untreated"])]
    first = ["length_profile", "damage_level", "source", "target", "nm_type", "commit_min_mapq", "commit_max_ed", "stratum"]
    sw = sw[first + [c for c in sw.columns if c not in first + ["arm"]]]
    sw.to_csv(f"{C}/lift_threshold_sweep.tsv", sep="\t", index=False, float_format="%.6g")
eq = [pd.read_csv(f, sep="\t") for f in sorted(glob.glob(f"{R}/C_equivalence.*.tsv"))]
if eq: pd.concat(eq).to_csv(f"{C}/lift_equivalence_checks.tsv", sep="\t", index=False)

LAB = {"chm13_to_hs37d5": "CHM13 → GRCh37 (wrapper)", "cn1_to_hs37d5": "CN1 → GRCh37 (wrapper)",
       "grch38_to_hs37d5": "GRCh38 → GRCh37 (wrapper, control)",
       "union_mapq_chm13": "union: GRCh37 | CHM13", "union_mapq_cn1": "union: GRCh37 | CN1", "union_mapq_grch38": "union: GRCh37 | GRCh38",
       "upstream_workflow_bwamem_chm13_to_hs37d5": "upstream levioSAM2, CHM13 (bwa mem)",
       "upstream_workflow_bwamem_cn1_to_hs37d5": "upstream levioSAM2, CN1 (bwa mem)", "direct_hs37d5_bwamem": "direct GRCh37, bwa mem"}
STR = [("notdifficult", "not difficult"), ("alldifficult", "all difficult"), ("segdups", "segmental duplications")]
PROF = [("user", "exome-like (Lindo300)"), ("untreated", "untreated (Enoque65)"), ("none", "no damage (Lindo300)")]

# Fig 1: net gained correct / incorrect placements per arm (hs37d5 coordinates), vs direct bwa aln GRCh37
a = ctrl[(ctrl.coord == "hs37d5") & ctrl.arm.isin(LAB)]
profs = [p for p in PROF if p[0] in set(a.damage_level)]
fig, ax = plt.subplots(len(profs), 3, figsize=(7.2, 1.0 + 1.6 * len(profs)), squeeze=False, sharey=True)
arml = [k for k in LAB if k in set(a.arm)]
for i, (d, dl) in enumerate(profs):
    for j, (s, sl) in enumerate(STR):
        t = a[(a.damage_level == d) & (a.stratum == s)].set_index("arm").reindex(arml)
        y = np.arange(len(arml))
        x = ax[i][j]
        x.barh(y + 0.2, t.gained_correct_net, 0.38, color=BLUE, label="gained correct (net)")
        x.barh(y - 0.2, t.gained_incorrect_net, 0.38, color=ORANGE, label="gained incorrect (net)")
        x.axvline(0, color=GRAY, lw=0.6); x.set_yticks(y); x.set_yticklabels([LAB[k] for k in arml]); x.invert_yaxis()
        x.grid(axis="x", color="#e5e5e5", lw=0.5); x.set_axisbelow(True)
        if i == 0: x.set_title(sl, color=TXT, fontsize=7.5)
        if j == 0: x.set_ylabel(dl, color=TXT)
        if i == len(profs) - 1: x.set_xlabel("reads (MAPQ ≥ 25) vs direct GRCh37, bwa aln")
ax[0][0].legend(frameon=False, loc="lower right", fontsize=6)
fig.suptitle("Placements gained or lost against direct GRCh37 mapping, simulated reads with known origin", color=TXT, fontsize=8)
fig.tight_layout(); fig.savefig(f"{P}/lift_controls_gained_placements.png", dpi=200); fig.savefig(f"{P}/lift_controls_gained_placements.pdf"); plt.close(fig)

# Fig 2: sweep heatmaps - share of incorrect among reads newly confident (1 - precision), NM rule
if len(sw):
    s0 = sw[sw.nm_type == "NM"]
    srcs = [x for x in ("chm13", "cn1", "grch38") if x in set(s0.source)]
    for metric, lab, cmap in (("precision_new_conf", "precision of newly confident reads", "Blues"),
                              ("gained_incorrect_net", "net gained incorrect placements", "Oranges")):
        fig, ax = plt.subplots(len(srcs) * 2, 3, figsize=(7.2, 1.55 * len(srcs) * 2), squeeze=False)
        for i, (src, d) in enumerate([(s, d) for s in srcs for d in ("user", "untreated")]):
            for j, (st, sl) in enumerate(STR):
                t = s0[(s0.source == src) & (s0.damage_level == d) & (s0.stratum == st)].pivot(index="commit_max_ed", columns="commit_min_mapq", values=metric)
                x = ax[i][j]; im = x.imshow(t.values, aspect="auto", origin="lower", cmap=cmap)
                x.set_xticks(range(0, t.shape[1], 3)); x.set_xticklabels(t.columns[::3]); x.set_yticks(range(0, t.shape[0], 2)); x.set_yticklabels(t.index[::2])
                cb = fig.colorbar(im, ax=x, fraction=0.05, pad=0.02); cb.ax.tick_params(labelsize=5.5)
                x.plot(list(t.columns).index(25), list(t.index).index(5), marker="o", ms=4, mfc="none", mec=TXT, mew=0.8)
                if i == 0: x.set_title(sl, fontsize=7.5, color=TXT)
                if j == 0: x.set_ylabel(f"{src} → GRCh37, {d}\nmax edit distance")
                if i == len(srcs) * 2 - 1: x.set_xlabel("min MAPQ to commit")
        fig.suptitle(f"Threshold sweep: {lab} (circle = project setting MAPQ 25, NM 5)", fontsize=8, color=TXT)
        fig.tight_layout(); fig.savefig(f"{P}/lift_threshold_sweep_{metric}.png", dpi=200); fig.savefig(f"{P}/lift_threshold_sweep_{metric}.pdf"); plt.close(fig)

# Fig 3: damage-aware edit distance at MAPQ 25 / ED 5
if len(dmg):
    NMT = ["NM", "NM_excl_terminal3", "NM_excl_terminal5", "NM_excl_all_CT_GA"]
    srcs = [x for x in ("chm13", "cn1") if x in set(dmg.source)]
    profs2 = [p for p in PROF[:2] if p[0] in set(dmg.damage_level)]
    fig, ax = plt.subplots(len(profs2) * len(srcs), 3, figsize=(7.2, 1.4 * len(profs2) * len(srcs)), squeeze=False, sharey=True)
    for i, (src, (d, dl)) in enumerate([(s, p) for s in srcs for p in profs2]):
        for j, (st, sl) in enumerate(STR):
            t = dmg[(dmg.source == src) & (dmg.damage_level == d) & (dmg.stratum == st)].copy()
            t["nm"] = t.arm.str.split("_hd5_").str[1]; t = t.set_index("nm").reindex(NMT)
            y = np.arange(len(NMT)); x = ax[i][j]
            x.barh(y + 0.2, t.gained_correct_net, 0.38, color=BLUE, label="gained correct (net)")
            x.barh(y - 0.2, t.gained_incorrect_net, 0.38, color=ORANGE, label="gained incorrect (net)")
            x.axvline(0, color=GRAY, lw=0.6); x.set_yticks(y); x.set_yticklabels(NMT); x.invert_yaxis()
            if i == 0: x.set_title(sl, fontsize=7.5, color=TXT)
            if j == 0: x.set_ylabel(f"{src} → GRCh37\n{dl}")
    ax[0][0].legend(frameon=False, fontsize=6, loc="lower right")
    fig.suptitle("Commit rule MAPQ ≥ 25 and edit distance ≤ 5: plain NM versus NM without damage-type mismatches", fontsize=8, color=TXT)
    fig.tight_layout(); fig.savefig(f"{P}/lift_damage_edit_distance.png", dpi=200); fig.savefig(f"{P}/lift_damage_edit_distance.pdf"); plt.close(fig)

# Fig 4: real libraries
rp = f"{C}/real/C_real_decomposition_pooled.tsv"
if os.path.exists(rp):
    import shutil
    shutil.copy(rp, f"{C}/lift_controls_real_libraries.tsv"); shutil.copy(rp.replace("_pooled", ""), f"{C}/lift_controls_real_libraries_per_library.tsv")
    t = pd.read_csv(rp, sep="\t")
    t["lab"] = t.lift.str.replace("_to_", " → ").str.replace("hs37d5", "GRCh37").str.replace("grch38", "GRCh38").str.replace("chm13", "CHM13").str.replace("cn1", "CN1")
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.4), sharey=True)
    y = np.arange(len(t))
    for x, col, lab in ((ax[0], "only_lifted", "reads confident only after lifting"), (ax[1], "net", "net confident reads (lifted − direct)")):
        x.barh(y, 100 * t[col] / t.conf_direct_target, 0.6, color=[GRAY if k == "negative_control" else BLUE for k in t.kind])
        x.axvline(0, color=GRAY, lw=0.6); x.set_title(lab + ",\n% of direct-target confident reads", fontsize=7.5, color=TXT)
        x.set_yticks(y); x.set_yticklabels(t.lab); x.grid(axis="x", color="#e5e5e5", lw=0.5); x.set_axisbelow(True)
    ax[0].invert_yaxis()
    fig.suptitle("Real libraries (24): T2T lifts (blue) and GRC → GRC negative controls (gray), same wrapper", fontsize=8, color=TXT)
    fig.tight_layout(); fig.savefig(f"{P}/lift_controls_real_libraries.png", dpi=200); fig.savefig(f"{P}/lift_controls_real_libraries.pdf"); plt.close(fig)
print("tables and plots written")
