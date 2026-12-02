#!/usr/bin/env python3
"""Aggregate the vcfeval counts of S2 into tidy tables, with the levioSAM2 statistic (relative change in errors,
FP+FN, of each lifted arm versus direct mapping) and a chromosome bootstrap CI.

precision = tp_call/(tp_call+fp); recall = tp_base/(tp_base+fn); F1 = harmonic mean (hap.py convention);
'SNV+INDEL' sums TP/FP/FN over both types (levioSAM2 Methods 4.5.1).
match_level 'genotype': zygosity errors are FP and FN; 'allele': zygosity errors count as TP.
Bootstrap: the 22 autosomes are resampled with replacement (B = 2000, seed 1); the CI is the 2.5-97.5 percentile of
100 * (E_lifted - E_direct) / E_direct computed on the SAME resampled chromosomes for both arms (paired).
Usage: 12_aggregate_variants.py <out_dir> <ancientiser_label>=<s2_dir>:<levels,comma> [...]
"""
import sys, os, glob, re
import numpy as np, pandas as pd
OUT = sys.argv[1]
RUNS = []
for a in sys.argv[2:]:
    lab, rest = a.split("="); d, lv = rest.split(":"); RUNS.append((lab, d, lv.split(",")))
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(1); B = 2000
CH = [str(i) for i in range(1, 23)]
BOOT = rng.integers(0, 22, (B, 22))
rows = []; depth = {}
for anc, S2, levels in RUNS:
    for lvl in levels:
        for f in sorted(glob.glob(f"{S2}/{lvl}/vc/calls/{lvl}/*.depth.tsv")):
            arm, lab = os.path.basename(f)[:-10].rsplit(".", 1)
            if lab[-1] != "x" and lab != "full":          # labels such as 0.5x contain a dot
                arm, lab = os.path.basename(f)[:-10].split(".", 1)
            d = dict(l.rstrip("\n").split("\t") for l in open(f))
            csf = f[:-10] + ".callstats.tsv"
            cs = dict(l.rstrip("\n").split("\t") for l in open(csf)) if os.path.exists(csf) else {}
            depth[(anc, lvl, arm, lab)] = dict(mean_target_depth_x=float(d["mean_target_depth"]), reads_after_dedup=int(d["reads_after_dedup"]),
                                               subsample_fraction=float(d["subsample_fraction"]), median_dp_called=int(cs.get("median_dp_records_dp_ge3", 0)),
                                               n_calls_qual30=int(cs.get("n_qual30", 0)), n_calls_projectqc=int(cs.get("n_projectqc", 0)))  # n_projectqc_nodepth is in callstats.tsv
        for f in sorted(glob.glob(f"{S2}/{lvl}/vc/bench/{lvl}/*.counts.tsv")):
            m = re.match(r"(.+?)\.(full|[0-9.]+x)\.(projectqc_nodepth|projectqc|qual30)\.(.+)\.counts\.tsv", os.path.basename(f))
            arm, lab, cs, ts = m.groups()
            t = pd.read_csv(f, sep="\t", dtype={"chrom": str})
            t["chrom"] = t.chrom.str.replace("chr", "", regex=False)
            t = t[t.chrom.isin(CH)]
            for k, v in dict(ancientiser=anc, damage_level=lvl, arm=arm, depth_label=lab, callset=cs, truthset=ts).items(): t[k] = v
            rows.append(t)
raw = pd.concat(rows, ignore_index=True)
gk = ["ancientiser", "damage_level", "arm", "depth_label", "callset", "truthset", "stratum", "chrom"]
both = raw.groupby(gk, as_index=False)[["tp_base", "fn", "fn_ca", "tp_call", "fp", "fp_ca"]].sum()
both["vtype"] = "SNV+INDEL"
raw = pd.concat([raw, both], ignore_index=True)
raw["coord"] = np.where(raw.arm.str.contains("grch38"), "grch38", "hs37d5")
key = ["ancientiser", "damage_level", "coord", "arm", "depth_label", "callset", "truthset", "stratum", "vtype"]
COLS = ("tp_base", "fn", "fn_ca", "tp_call", "fp", "fp_ca")
def mats(g):
    g = g.set_index("chrom").reindex(CH).fillna(0)
    return {c: g[c].values.astype(float) for c in COLS}
M = {k: mats(g) for k, g in raw.groupby(key)}
out = []
for k, m in M.items():
    anc, lvl, coord, arm, lab, cs, ts, st, vt = k
    dk = (anc, lvl, coord, f"direct_{coord}", lab, cs, ts, st, vt)
    for ml in ("genotype", "allele"):
        def cnt(mm):
            if ml == "genotype":
                return mm["tp_base"], mm["tp_call"], mm["fn"] + mm["fn_ca"], mm["fp"] + mm["fp_ca"]
            return mm["tp_base"] + mm["fn_ca"], mm["tp_call"] + mm["fp_ca"], mm["fn"], mm["fp"]
        tb, tc, fn, fp = cnt(m)
        TB, TC, FN, FP = tb.sum(), tc.sum(), fn.sum(), fp.sum()
        prec = TC / (TC + FP) if TC + FP else np.nan; rec = TB / (TB + FN) if TB + FN else np.nan
        f1 = 2 * prec * rec / (prec + rec) if (prec == prec and rec == rec and prec + rec > 0) else np.nan
        r = dict(zip(key, k)); r.update(depth.get((anc, lvl, arm, lab), {}))
        r.update(match_level=ml, n_truth=int(TB + FN), tp_base=int(TB), tp_call=int(TC), fn=int(FN), fp=int(FP),
                 precision=prec, recall=rec, f1=f1, errors_fp_plus_fn=int(FP + FN))
        if arm != f"direct_{coord}" and dk in M:
            _, _, dfn, dfp = cnt(M[dk]); e1 = fn + fp; e0 = dfn + dfp
            E0 = e0.sum()
            r["direct_errors_fp_plus_fn"] = int(E0)
            r["rel_change_errors_vs_direct_pct"] = 100 * (e1.sum() - E0) / E0 if E0 else np.nan
            b1 = e1[BOOT].sum(1); b0 = e0[BOOT].sum(1)
            with np.errstate(divide="ignore", invalid="ignore"):
                rc = np.where(b0 > 0, 100 * (b1 - b0) / b0, np.nan)
            if np.isfinite(rc).sum() >= 0.9 * B:
                r["rel_change_ci95_lo_pct"], r["rel_change_ci95_hi_pct"] = np.nanpercentile(rc, [2.5, 97.5])
            r["d_fp_vs_direct"] = int(fp.sum() - dfp.sum()); r["d_fn_vs_direct"] = int(fn.sum() - dfn.sum())
        out.append(r)
df = pd.DataFrame(out)
order = {"full": 0, "20x": 1, "10x": 2, "5x": 3, "2x": 4}
df["_o"] = df.depth_label.map(order).fillna(9)
df = df.sort_values(["ancientiser", "damage_level", "coord", "truthset", "callset", "match_level", "_o", "stratum", "vtype", "arm"]).drop(columns="_o")
df.to_csv(f"{OUT}/sim_variant_master.tsv", sep="\t", index=False, float_format="%.6g")
v = df[df.truthset == "v4.2.1_x_cds50"]
v[(v.stratum == "all") & (v.depth_label == "full")].to_csv(f"{OUT}/sim_variant_accuracy.tsv", sep="\t", index=False, float_format="%.6g")
v[(v.stratum != "all")].to_csv(f"{OUT}/sim_variant_by_stratum.tsv", sep="\t", index=False, float_format="%.6g")
df[df.truthset.str.startswith("cmrg")].to_csv(f"{OUT}/sim_cmrg_accuracy.tsv", sep="\t", index=False, float_format="%.6g")
df[(df.stratum == "all")].to_csv(f"{OUT}/sim_depth_series.tsv", sep="\t", index=False, float_format="%.6g")
print("rows:", len(df), "ancientisers:", df.ancientiser.unique(), "levels:", df.damage_level.unique(), "arms:", df.arm.nunique(), "depths:", df.depth_label.unique())
