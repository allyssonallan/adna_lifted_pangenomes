#!/usr/bin/env python3
"""Score simulated-read placements against their known origin (levioSAM2 Methods 4.4 definition):
a read is CORRECT if its leftmost mapped position (POS, first un-clipped base) is within 10 bp of the leftmost
base of its simulated origin on the same contig; INCORRECT if aligned elsewhere; UNALIGNED if flagged unmapped or
absent from the BAM. Sensitivity = correct with MAPQ>=q / all simulated reads; error rate = incorrect with
MAPQ>=q / aligned with MAPQ>=q.

Usage: 06_score_mapping.py <truth.tsv.gz> <truth_grch38.tsv|-> <strata.tsv: name<TAB>bed> <arms.tsv> <out_prefix>
  arms.tsv: length_profile, damage_level, arm, coord(hs37d5|grch38), bam
Writes <out_prefix>.accuracy.tsv, .by_stratum.tsv, .paired.tsv
"""
import sys, os, subprocess, io, re
import numpy as np, pandas as pd
TRUTH, T38, STRATA, ARMS, OUT = sys.argv[1:6]
TOL = 10; MQ = [0, 10, 25, 30]
tr = pd.read_csv(TRUTH, sep="\t", dtype={"contig": str})
n = len(tr)
tr["idx"] = np.arange(n)
bins = [(30, 39), (40, 49), (50, 59), (60, 79), (80, 99), (100, 10**6)]
binlab = ["30-39", "40-49", "50-59", "60-79", "80-99", ">=100"]
lb = np.zeros(n, np.int8)
for i, (a, b) in enumerate(bins): lb[(tr.length >= a) & (tr.length <= b)] = i
setc = (tr["set"] == "exome").astype(np.int8).values; setlab = ["gw", "exome"]
grp = setc.astype(np.int64) * len(bins) + lb; NG = 2 * len(bins)
# strata membership (any overlap of the true hs37d5 interval)
bed = OUT + ".truth.bed"
tr[["contig", "start0", "end", "idx"]].to_csv(bed, sep="\t", header=False, index=False)
strata = {"all": np.ones(n, bool)}
for l in open(STRATA):
    nm, b = l.rstrip("\n").split("\t")
    o = subprocess.run(f"bedtools intersect -u -a {bed} -b {b} | cut -f4", shell=True, capture_output=True, text=True, check=True).stdout
    m = np.zeros(n, bool)
    if o: m[np.array(o.split(), np.int64)] = True
    strata[nm] = m
prim = set([str(i) for i in range(1, 23)] + ["X"])
strata["contig_primary_1_22_X"] = tr.contig.isin(prim).values
strata["contig_GL_unplaced"] = tr.contig.str.startswith("GL").values
strata["contig_hs37d5_decoy"] = (tr.contig == "hs37d5").values
strata["read_has_deamination"] = ((tr.n_ct + tr.n_ga) > 0).values   # only meaningful for the damaged FASTQ
strata["read_start_in_donor_insertion"] = tr.in_insertion.values.astype(bool)
for c in tr.columns:                      # optional flag_* columns of the truth table become strata (gargammel truth)
    if c.startswith("flag_"): strata["read_" + c[5:]] = tr[c].values.astype(bool)
print("strata:", {k: int(v.sum()) for k, v in strata.items()}, flush=True)
os.remove(bed)
t38 = None
if T38 != "-":
    t38 = pd.read_csv(T38, sep="\t", dtype={"contig38": str}).set_index("idx").reindex(np.arange(n))
    strata["truth_liftable_to_GRCh38"] = t38.contig38.notna().values

def load(bam):
    """per-read arrays: aligned, contig, pos0, mapq, leading soft clip"""
    al = np.zeros(n, bool); ctg = np.empty(n, object); pos = np.full(n, -1, np.int64); mq = np.zeros(n, np.int16); sc = np.zeros(n, np.int32)
    seen = np.zeros(n, bool)
    p = subprocess.Popen(f"samtools view -@4 -F 0x900 {bam} | cut -f1-6", shell=True, stdout=subprocess.PIPE)
    for ch in pd.read_csv(p.stdout, sep="\t", header=None, names=["q", "f", "c", "p", "m", "cig"], dtype={"q": str, "c": str, "cig": str}, chunksize=2_000_000):
        i = ch.q.str.rsplit("_", n=1).str[1].astype(np.int64).values
        a = ((ch.f.values & 4) == 0)
        seen[i] = True; al[i] = a; ctg[i] = ch.c.values; pos[i] = ch.p.values - 1; mq[i] = ch.m.values
        lead = ch.cig.str.extract(r"^(\d+)S", expand=False).fillna("0").astype(np.int32).values
        sc[i] = lead
    p.wait()
    return al, ctg, pos, mq, sc, int(seen.sum())

arms = pd.read_csv(ARMS, sep="\t")
acc, strat, paired = [], [], []
res = {}
for _, a in arms.iterrows():
    al, ctg, pos, mq, sc, nseen = load(a.bam)
    if a.coord == "hs37d5":
        tc, tp = tr.contig.values, tr.start0.values; ev = np.ones(n, bool)
    else:
        tc, tp = t38.contig38.values, t38.start38.values; ev = t38.contig38.notna().values
    same = al & ev & (ctg == tc)
    d = np.abs(pos - np.where(ev, tp, 0))
    cor = same & (d <= TOL)
    cor_clip = same & ((d <= TOL) | (np.abs(pos - sc - np.where(ev, tp, 0)) <= TOL))
    cat = np.where(cor, 2, np.where(same, 3, np.where(al, 4, 1))).astype(np.int8)   # 1 unaligned/absent, 2 correct, 3 wrong position same contig, 4 other contig
    cat[pd.isna(pd.Series(ctg)).values] = 0                                       # 0 = read absent from the BAM
    res[(a.damage_level, a.arm)] = (al, cor, mq, ev, cat)
    print(a.length_profile, a.damage_level, a.arm, "records", nseen, "aligned", int(al.sum()), "correct", int(cor.sum()), flush=True)
    for sname, sm in strata.items():
        m = sm & ev
        g = grp[m]; N = np.bincount(g, minlength=NG)
        for q in MQ:
            pa = al[m] & (mq[m] >= q)
            A = np.bincount(g[pa], minlength=NG); C = np.bincount(g[pa & cor[m]], minlength=NG); CC = np.bincount(g[pa & cor_clip[m]], minlength=NG)
            for s in (0, 1):
                sl = slice(s * len(bins), (s + 1) * len(bins))
                rows = [("all", N[sl].sum(), A[sl].sum(), C[sl].sum(), CC[sl].sum())] + \
                       [(binlab[i], N[sl][i], A[sl][i], C[sl][i], CC[sl][i]) for i in range(len(bins))]
                for lab, nn, aa, cc, ccc in rows:
                    if nn == 0: continue
                    r = dict(length_profile=a.length_profile, damage_level=a.damage_level, read_set=setlab[s], coord=a.coord, arm=a.arm,
                             stratum=sname, length_bin=lab, mapq_min=q, n_reads=int(nn), n_reads_in_bam=nseen, n_aligned=int(aa), n_correct=int(cc),
                             n_incorrect=int(aa - cc), n_unaligned=int(nn - aa), sensitivity_pct=100 * cc / nn,
                             error_rate_pct=100 * (aa - cc) / aa if aa else np.nan, unaligned_pct=100 * (nn - aa) / nn,
                             n_correct_clipaware=int(ccc))
                    (acc if sname == "all" else strat).append(r)
# paired: lifted vs direct on the same reads
for lvl in arms.damage_level.unique():
    for coord, direct in (("hs37d5", "direct_hs37d5"), ("grch38", "direct_grch38")):
        if (lvl, direct) not in res: continue
        al0, c0, m0, ev0, cat0 = res[(lvl, direct)]
        for arm in arms[(arms.damage_level == lvl) & (arms.coord == coord) & (arms.arm != direct)].arm:
            al1, c1, m1, ev1, cat1 = res[(lvl, arm)]
            for sname, sm in strata.items():
                for s in (0, 1):
                    m = sm & ev0 & (setc == s)
                    if not m.any(): continue
                    for q in MQ:
                        x = c0[m] & (m0[m] >= q); y = c1[m] & (m1[m] >= q)
                        e0 = al0[m] & ~c0[m] & (m0[m] >= q); e1 = al1[m] & ~c1[m] & (m1[m] >= q)
                        paired.append(dict(length_profile=arms.length_profile.iloc[0], damage_level=lvl, read_set=setlab[s], coord=coord,
                                           lifted_arm=arm, direct_arm=direct, stratum=sname, mapq_min=q, n_reads=int(m.sum()),
                                           n_correct_both=int((x & y).sum()), n_correct_direct_only=int((x & ~y).sum()),
                                           n_correct_lifted_only=int((~x & y).sum()), n_correct_neither=int((~x & ~y).sum()),
                                           n_incorrect_direct=int(e0.sum()), n_incorrect_lifted=int(e1.sum()),
                                           n_incorrect_both=int((e0 & e1).sum()),
                                           # fate in the lifted arm of reads that are correct at MAPQ>=q only in the direct arm
                                           n_lost_absent_from_lifted_bam=int((x & ~y & (cat1[m] == 0)).sum()),
                                           n_lost_unaligned=int((x & ~y & (cat1[m] == 1)).sum()),
                                           n_lost_correct_but_mapq_below=int((x & ~y & (cat1[m] == 2)).sum()),
                                           n_lost_wrong_position_same_contig=int((x & ~y & (cat1[m] == 3)).sum()),
                                           n_lost_other_contig=int((x & ~y & (cat1[m] == 4)).sum())))
pd.DataFrame(acc).to_csv(OUT + ".accuracy.tsv", sep="\t", index=False)
pd.DataFrame(strat).to_csv(OUT + ".by_stratum.tsv", sep="\t", index=False)
pd.DataFrame(paired).to_csv(OUT + ".paired.tsv", sep="\t", index=False)
print("written", len(acc), len(strat), len(paired), flush=True)
