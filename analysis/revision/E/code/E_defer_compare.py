#!/usr/bin/env python3
"""Compare defer-target BEDs: (1) the CHM13 BEDs rebuilt with the levioSAM2 recipe (E_defer_build.sh) against the shipped
levioSAM2-experiments BEDs (recipe check); (2) the CN1-specific BEDs against the current CN1 BEDs (= CHM13 copies).
bp-level overlap on chr1-22, X, Y (contig names with or without 'chr') and on all contigs. Also the HLA-DQA1 exon windows
(+-100 bp, GRCh38 MANE / GRCh37 projection, dqa1/ex100_*.bed) covered by each BED.
Output: E/cn1_defer_bed_comparison.tsv, E/dqa1_defer_bed_overlap.tsv"""
import subprocess, os, pandas as pd, tempfile
E = "/home/test1/adna_clinical/revision_tracks/E"; C = "/home/test1/adna_clinical/leviosam2_experiments/chains_full"
BT = "/home/test1/.claude-science/conda/envs/leviosam/bin/bedtools"
PRIM = {str(i) for i in range(1, 23)} | {"X", "Y"}
def read(p, prim):
    rows = []
    for l in open(p):
        x = l.split("\t")
        if len(x) < 3: continue
        c = x[0][3:] if x[0].startswith("chr") else x[0]
        if prim and c not in PRIM: continue
        rows.append((x[0], int(x[1]), int(x[2])))
    return rows
def merged(rows):
    d = {}
    for c, a, b in sorted(rows):
        v = d.setdefault(c, [])
        if v and a <= v[-1][1]: v[-1][1] = max(v[-1][1], b)
        else: v.append([a, b])
    return d
def bp(m): return sum(b - a for v in m.values() for a, b in v)
def inter(m1, m2):
    t = 0
    for c in set(m1) & set(m2):
        A, B = m1[c], m2[c]; i = j = 0
        while i < len(A) and j < len(B):
            lo = max(A[i][0], B[j][0]); hi = min(A[i][1], B[j][1])
            if hi > lo: t += hi - lo
            if A[i][1] < B[j][1]: i += 1
            else: j += 1
    return t
pairs = [("CHM13->hs37d5 recipe check", f"{E}/defer/chm13v2-hs37d5.rebuilt_defer_target.bed", f"{C}/chm13v2-hs37d5.defer_target.bed"),
         ("CHM13->GRCh38 recipe check", f"{E}/defer/chm13v2-grch38.rebuilt_defer_target.bed", f"{C}/chm13v2-grch38.defer_target.bed"),
         ("CN1->hs37d5 (self-built chain): CN1-specific vs current", f"{E}/defer/cn1-hs37d5.selfbuilt.cn1_defer_target.bed", f"{C}/cn1-hs37d5.selfbuilt.defer_target.bed"),
         ("CN1->GRCh38 (self-built chain): CN1-specific vs current", f"{E}/defer/cn1-grch38.selfbuilt.cn1_defer_target.bed", f"{C}/cn1-grch38.selfbuilt.defer_target.bed"),
         ("CN1->GRCh38 (official v1.0 chain): CN1-specific vs current", f"{E}/defer/cn1-grch38.official.cn1_defer_target.bed", f"{C}/cn1-grch38.official.defer_target.bed"),
         ("CN1-specific hs37d5 vs rebuilt CHM13 hs37d5 (same recipe)", f"{E}/defer/cn1-hs37d5.selfbuilt.cn1_defer_target.bed", f"{E}/defer/chm13v2-hs37d5.rebuilt_defer_target.bed"),
         ("CN1-specific GRCh38 vs rebuilt CHM13 GRCh38 (same recipe)", f"{E}/defer/cn1-grch38.selfbuilt.cn1_defer_target.bed", f"{E}/defer/chm13v2-grch38.rebuilt_defer_target.bed")]
out = []
for lab, a, b in pairs:
    if not (os.path.exists(a) and os.path.exists(b)): continue
    for prim in (True, False):
        ra, rb = read(a, prim), read(b, prim); ma, mb = merged(ra), merged(rb); A, B, I = bp(ma), bp(mb), inter(ma, mb)
        out.append(dict(comparison=lab, contigs="chr1-22,X,Y" if prim else "all", A=os.path.basename(a), B=os.path.basename(b),
                        A_records=len(ra), B_records=len(rb), A_bp=A, B_bp=B, intersect_bp=I, A_only_bp=A - I, B_only_bp=B - I,
                        jaccard=round(I / (A + B - I), 4) if A + B - I else None, frac_A_in_B=round(I / A, 4) if A else None,
                        frac_B_in_A=round(I / B, 4) if B else None))
# intermediate sizes of the recipe
for f in sorted(os.listdir(f"{E}/defer/work")) if os.path.isdir(f"{E}/defer/work") else []:
    for part in ("src_unique", "lifted_unique", "tgt_lowmap"):
        p = f"{E}/defer/work/{f}/{part}.bed"
        if os.path.exists(p):
            m = merged(read(p, True)); out.append(dict(comparison=f"recipe intermediate: {f}", contigs="chr1-22,X,Y", A=f"{part}.bed", A_bp=bp(m), A_records=sum(len(v) for v in m.values())))
pd.DataFrame(out).to_csv(f"{E}/cn1_defer_bed_comparison.tsv", sep="\t", index=False)
# DQA1 windows
rows = []
win = {"hs37d5": f"{E}/dqa1/ex100_37.bed", "grch38": f"{E}/dqa1/ex100_38.bed"}
feat = f"{E}/dqa1/grch38_DQA1_MANE_features.bed"; sites = f"{E}/dqa1/sites38.bed"
beds = {"hs37d5": {"current (CHM13-derived, shipped)": f"{C}/cn1-hs37d5.selfbuilt.defer_target.bed",
                   "rebuilt CHM13 (this track)": f"{E}/defer/chm13v2-hs37d5.rebuilt_defer_target.bed",
                   "CN1-specific, self-built chain": f"{E}/defer/cn1-hs37d5.selfbuilt.cn1_defer_target.bed"},
        "grch38": {"current (CHM13-derived, shipped)": f"{C}/cn1-grch38.selfbuilt.defer_target.bed",
                   "rebuilt CHM13 (this track)": f"{E}/defer/chm13v2-grch38.rebuilt_defer_target.bed",
                   "CN1-specific, self-built chain": f"{E}/defer/cn1-grch38.selfbuilt.cn1_defer_target.bed",
                   "CN1-specific, official chain": f"{E}/defer/cn1-grch38.official.cn1_defer_target.bed"}}
q = {"hs37d5": [("DQA1 exons +-100 bp", win["hs37d5"])],
     "grch38": [("DQA1 exons +-100 bp", win["grch38"]), ("DQA1 CDS (MANE)", None), ("nine sites", sites)]}
for tg, bl in beds.items():
    for bn, bf in bl.items():
        if not os.path.exists(bf): continue
        mb = merged(read(bf, True))
        for qn, qf in q[tg]:
            if qf is None: rr = [(c, a, b) for c, a, b, *t in (l.split("\t") for l in open(feat).read().strip().split("\n")) if t and t[0].strip() == "CDS"]; rr = [(c, int(a), int(b)) for c, a, b in rr]
            else: rr = read(qf, True)
            mq = merged(rr); rows.append(dict(target=tg, defer_bed=bn, query=qn, query_bp=bp(mq), covered_bp=inter(mq, mb), frac_covered=round(inter(mq, mb) / bp(mq), 4)))
pd.DataFrame(rows).to_csv(f"{E}/dqa1_defer_bed_overlap.tsv", sep="\t", index=False)
print(pd.DataFrame(out).to_string()); print(pd.DataFrame(rows).to_string())
