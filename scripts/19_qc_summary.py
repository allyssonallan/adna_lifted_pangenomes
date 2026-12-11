#!/usr/bin/env python3
"""Collect per-library aDNA QC (16_adna_qc.sh, 16b_damage_fixup.sh, ANGSD chrX contamination, 17_mt_contamination.py)
into results/adna_qc/adna_qc_summary.tsv.
Columns: DamageProfiler terminal C->T / G->A, median fragment length, mapDamage2 Bayesian parameters (DeltaD = double-
strand deamination, DeltaS = single-strand overhang deamination, Lambda = overhang parameter), duplication rate,
deduplicated MAPQ>=25 reads, sex (chrY/autosome ratio), ANGSD chrX contamination (males; MoM, SE), mtDNA
contamination at haplogroup-diagnostic sites, and QC flags.
Usage: 19_qc_summary.py <qc_dir>
"""
import glob, os, re, sys
import pandas as pd

Q = sys.argv[1]
rows = []
for S in sorted(d for d in os.listdir(Q) if os.path.isdir(f"{Q}/{d}") and d != "xcontam"):
    r = {"sample": S}
    d = f"{Q}/{S}/damageprofiler"
    f = glob.glob(f"{d}/5pCtoT_freq.txt") + glob.glob(f"{d}/*/5pCtoT_freq.txt")
    if f:
        t = pd.read_csv(f[0], sep="\t", comment="#"); r["CtoT_5p_pos1"] = round(float(t.iloc[0, 1]), 4)
    f = glob.glob(f"{d}/3pGtoA_freq.txt") + glob.glob(f"{d}/*/3pGtoA_freq.txt")
    if f:
        t = pd.read_csv(f[0], sep="\t", comment="#"); r["GtoA_3p_pos1"] = round(float(t.iloc[0, 1]), 4)
    f = glob.glob(f"{d}/lgdistribution.txt") + glob.glob(f"{d}/*/lgdistribution.txt")
    if f:
        t = pd.read_csv(f[0], sep="\t", comment="#", header=None, names=["dir", "len", "n"], skiprows=1)
        t = t[pd.to_numeric(t.len, errors="coerce").notna()].astype({"len": int, "n": int})
        g = t.groupby("len").n.sum(); cs = g.cumsum(); r["median_fragment_len"] = int(g.index[(cs >= cs.iloc[-1] / 2).argmax()])
    f = f"{Q}/{S}/mapdamage/Stats_out_MCMC_iter_summ_stat.csv"
    if os.path.exists(f):
        m = pd.read_csv(f, index_col=0)
        for k in ("DeltaD", "DeltaS", "Lambda"):
            r[f"mapdamage_{k}"] = round(m.loc["Mean", k], 4)
    f = f"{Q}/{S}/markdup.txt"
    if os.path.exists(f):
        t = open(f).read(); a = re.search(r"READ: (\d+)", t); b = re.search(r"DUPLICATE TOTAL: (\d+)", t)
        if a and b:
            r["dup_rate"] = round(int(b.group(1)) / int(a.group(1)), 4)
    f = f"{Q}/{S}/dedup.log"
    if os.path.exists(f):
        m = re.search(r"Total removed: (\d+)", open(f).read()); r["dup_removed_dedup"] = int(m.group(1)) if m else None
    f = f"{Q}/{S}/{S}.qc_done.tsv"
    if os.path.exists(f):
        r["dedup_mapq25_reads"] = int(open(f).read().split()[-1])
    rows.append(r)
D = pd.DataFrame(rows)
X = pd.read_csv(f"{Q}/xchr_contamination.tsv", sep="\t")[["sample", "y_ratio", "sex", "n_snp_sites", "MoM", "SE_MoM"]].rename(
    columns={"n_snp_sites": "xcontam_sites", "MoM": "xcontam_MoM", "SE_MoM": "xcontam_SE"})
M = pd.read_csv(f"{Q}/mt_contamination.tsv", sep="\t")[["sample", "mt_mean_depth", "diagnostic_sites",
                                                       "contamination_rCRS_like", "ci95_high"]].rename(
    columns={"contamination_rCRS_like": "mt_contam", "ci95_high": "mt_contam_ci95_high"})
D = D.merge(X, on="sample", how="left").merge(M, on="sample", how="left")
# A missing estimate can be expected (e.g. female chrX or no informative
# mtDNA sites). Missing required authentication metrics must not be called OK.
required = ("CtoT_5p_pos1", "GtoA_3p_pos1", "median_fragment_len",
            "mapdamage_DeltaD", "mapdamage_DeltaS", "mapdamage_Lambda",
            "dedup_mapq25_reads", "sex", "diagnostic_sites", "mt_mean_depth")
for col in (*required, "dup_rate", "dup_removed_dedup"):
    if col not in D:
        D[col] = float("nan")
flags = []
for r in D.itertuples():
    f = []
    missing = [col for col in required if pd.isna(getattr(r, col))]
    if pd.isna(r.dup_rate) and pd.isna(r.dup_removed_dedup):
        missing.append("duplication")
    if r.sex == "M":
        if pd.isna(r.xcontam_sites):
            missing.append("xcontam_sites")
        elif r.xcontam_sites >= 50 and (pd.isna(r.xcontam_MoM) or pd.isna(r.xcontam_SE)):
            missing.append("xcontam_estimate")
    if r.diagnostic_sites >= 5 and pd.isna(r.mt_contam_ci95_high):
        missing.append("mt_contam_estimate")
    if missing:
        f.append("QC_INCOMPLETE:" + ",".join(missing))
    if r.xcontam_sites >= 50 and r.xcontam_MoM - 1.96 * r.xcontam_SE > 0.03:
        f.append("chrX_contamination>3%")
    if r.sex == "ambiguous":
        f.append("ambiguous_sex")
    if r.diagnostic_sites >= 5 and r.mt_contam_ci95_high > 0.05:
        f.append("mt_contamination_ci>5%")
    if r.dedup_mapq25_reads < 1e6:
        f.append("low_complexity(<1M_dedup_reads)")
    if getattr(r, "GtoA_3p_pos1", 0) > 0.2 and getattr(r, "CtoT_5p_pos1", 0) < 0.05:
        f.append("3p-only_damage(orientation)")
    flags.append(";".join(f) or "ok")
D["qc_flags"] = flags
D.to_csv(f"{Q}/adna_qc_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 260)
print(D[["sample", "CtoT_5p_pos1", "GtoA_3p_pos1", "median_fragment_len", "mapdamage_DeltaS", "dup_rate",
         "dedup_mapq25_reads", "sex", "xcontam_MoM", "xcontam_SE", "mt_contam", "qc_flags"]].to_string(index=False))
