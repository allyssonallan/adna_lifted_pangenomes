"""Divergence (T03 metric) with and without a 10-bp end clip, per library.
Same logic as analysis/review_checks/code/join_div.py (reads MAPQ>=25 on chr1-22,X,Y in all four direct references;
5'-position duplicate removal on hs37d5; relative change of the mean per-read count vs a baseline reference; 1-Mb
block bootstrap, 2,000 replicates, seed 11), computed for clip=0 (fields ot/ind, = current T03) and clip=10
(fields ot10/ind10: only mismatches/indels at query positions 10..L-11 are counted).
Usage: G22_join_clip.py <arr_dir> <sample> <out.tsv>"""
import sys, os, numpy as np, pandas as pd
A, S, OUT = sys.argv[1:4]
REFS = ["hs37d5", "grch38", "chm13", "cn1"]
COMP = [("grch38", "hs37d5"), ("chm13", "hs37d5"), ("cn1", "hs37d5"), ("cn1", "chm13")]
def load(arm):
    parts = [np.load(f"{A}/{S}.{arm}.{g}.npz") for g in range(6)]
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0].files}
def stats(diff, base, win, rng, nb=2000):
    n = len(diff); m = diff.mean(); bm = base.mean(); se = diff.std(ddof=1) / np.sqrt(n)
    out = dict(n=n, base_mean=bm, mean_diff=m, rel=100 * m / bm, rel_lo_naive=100 * (m - 1.96 * se) / bm, rel_hi_naive=100 * (m + 1.96 * se) / bm)
    u, inv = np.unique(win, return_inverse=True)
    sd = np.bincount(inv, weights=diff); sb = np.bincount(inv, weights=base)
    idx = rng.integers(0, len(u), size=(nb, len(u))); r = 100 * sd[idx].sum(1) / sb[idx].sum(1)
    out.update(rel_lo_block=np.percentile(r, 2.5), rel_hi_block=np.percentile(r, 97.5), n_windows=len(u))
    return out
rng = np.random.default_rng(11)
conf = {}
for r in REFS:
    D = load(r); m = D["mq"] >= 25; o = np.argsort(D["h"][m], kind="stable")
    conf[r] = {k: D[k][m][o] for k in D}
sh = conf["hs37d5"]["h"]
for r in REFS[1:]: sh = np.intersect1d(sh, conf[r]["h"], assume_unique=True)
X = {r: {k: conf[r][k][np.searchsorted(conf[r]["h"], sh)] for k in ("ot", "ind", "de", "ot10", "ind10", "de10", "ch", "p5", "st", "ql")} for r in REFS}
n_all = len(sh)
k = X["hs37d5"]["ch"].astype(np.uint64) << np.uint64(48) | X["hs37d5"]["p5"].astype(np.uint64) << np.uint64(16) | X["hs37d5"]["st"].astype(np.uint64) << np.uint64(15)
_, first = np.unique(k, return_index=True); keep = np.zeros(n_all, bool); keep[first] = True
rows = []
for lab, kp in (("all_reads_no_dedup", np.ones(n_all, bool)), ("dedup_5p_hs37d5", keep)):
    w = X["hs37d5"]["ch"][kp].astype(np.int64) * 1000 + X["hs37d5"]["p5"][kp] // 1_000_000
    for clip, sfx in ((0, ""), (10, "10")):
        for a, b in COMP:
            for met, name in (("ot", "other_mm"), ("ind", "indels")):
                d = X[a][met + sfx][kp].astype(np.float64) - X[b][met + sfx][kp]
                rows.append(dict(sample=S, set=lab, clip_bp_each_end=clip, reference=a, baseline=b, metric=name,
                                 **stats(d, X[b][met + sfx][kp].astype(np.float64), w, rng)))
        for r in REFS:
            rows.append(dict(sample=S, set=lab, clip_bp_each_end=clip, reference=r, baseline="", metric="deam_mm_per_read_level",
                             n=int(kp.sum()), base_mean=float(X[r]["de" + sfx][kp].mean())))
out = pd.DataFrame(rows); out["shared_all"] = n_all
out.to_csv(OUT, sep="\t", index=False); print(S, n_all, flush=True)
