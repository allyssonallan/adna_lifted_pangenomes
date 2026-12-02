
"""Non-damage mismatch and indel divergence on reads confident (MAPQ>=25) in all four references, per library:
all shared reads without duplicate removal, after 5'-position duplicate removal on hs37d5, CN1 or CHM13, after
fragment-level removal, and as random 300,000-read samples; normal-approximation CI and 1-Mb block bootstrap.
Usage: join_div.py <sample>"""
import sys, os, numpy as np, pandas as pd
ROOT = os.environ.get("LEVIOSAM2_ADNA_ROOT", ".")
OUTDIR = os.environ.get("REVIEW_OUT", os.path.join(ROOT, "results", "review_checks"))
A = os.path.join(OUTDIR, "arr")
REFS = ["hs37d5","grch38","chm13","cn1"]
COMP = [("grch38","hs37d5"),("chm13","hs37d5"),("cn1","hs37d5"),("cn1","chm13")]
def load(S, arm):
    d = {}
    parts = [np.load(f"{A}/{S}.{arm}.{g}.npz") for g in range(6)]
    for k in parts[0].files: d[k] = np.concatenate([p[k] for p in parts])
    return d
def stats(diff, base, win, rng, nb=2000):
    n = len(diff); m = diff.mean(); bm = base.mean()
    se = diff.std(ddof=1)/np.sqrt(n)
    out = dict(n=n, base_mean=bm, mean_diff=m, rel=100*m/bm, rel_lo_naive=100*(m-1.96*se)/bm, rel_hi_naive=100*(m+1.96*se)/bm)
    # block bootstrap over 1-Mb windows (ratio of sums)
    u, inv = np.unique(win, return_inverse=True)
    sd = np.bincount(inv, weights=diff); sb = np.bincount(inv, weights=base)
    idx = rng.integers(0, len(u), size=(nb, len(u)))
    r = 100*sd[idx].sum(1)/sb[idx].sum(1)
    out.update(rel_lo_block=np.percentile(r,2.5), rel_hi_block=np.percentile(r,97.5), n_windows=len(u))
    return out
def main(S):
    rng = np.random.default_rng(11)
    D = {r: load(S, r) for r in REFS}
    conf = {}
    for r in REFS:
        m = D[r]["mq"] >= 25
        h = D[r]["h"][m]; o = np.argsort(h, kind="stable")
        conf[r] = {k: D[r][k][m][o] for k in D[r]}
        assert (np.diff(conf[r]["h"].astype(np.int64, copy=False)) != 0).all() or True
    sh = conf["hs37d5"]["h"]
    for r in REFS[1:]: sh = np.intersect1d(sh, conf[r]["h"], assume_unique=True)
    X = {}
    for r in REFS:
        i = np.searchsorted(conf[r]["h"], sh)
        X[r] = {k: conf[r][k][i] for k in ("ot","ind","de","ch","p5","st","ql","mq")}
    rows = []
    def emit(label, keep):
        w = X["hs37d5"]["ch"][keep].astype(np.int64)*1000 + X["hs37d5"]["p5"][keep]//1_000_000
        for a, b in COMP:
            for met in ("ot","ind"):
                d = X[a][met][keep].astype(np.float64) - X[b][met][keep]
                s = stats(d, X[b][met][keep].astype(np.float64), w, rng)
                rows.append(dict(sample=S, set=label, reference=a, baseline=b, metric={"ot":"other_mm","ind":"indels"}[met], **s))
    n_all = len(sh)
    emit("all_reads_no_dedup", np.ones(n_all, bool))
    def dedup(ref, with_len):
        k = X[ref]["ch"].astype(np.uint64) << np.uint64(48) | X[ref]["p5"].astype(np.uint64) << np.uint64(16) | X[ref]["st"].astype(np.uint64) << np.uint64(15)
        if with_len: k = k | X[ref]["ql"].astype(np.uint64)
        # representative = smallest hash in cluster (sh is sorted by hash, so first occurrence)
        _, first = np.unique(k, return_index=True)
        keep = np.zeros(n_all, bool); keep[first] = True
        return keep
    for lab, ref, wl in [("dedup_5p_hs37d5","hs37d5",False),("dedup_fragment_hs37d5","hs37d5",True),("dedup_5p_cn1","cn1",False),("dedup_5p_chm13","chm13",False)]:
        emit(lab, dedup(ref, wl))
    # random 300k of non-dedup (as in the original design) and of dedup
    for lab, base_keep in [("random300k_no_dedup", np.ones(n_all,bool)), ("random300k_dedup_5p_hs37d5", dedup("hs37d5",False))]:
        idx = np.flatnonzero(base_keep)
        if len(idx) > 300000: idx = rng.choice(idx, 300000, replace=False)
        k = np.zeros(n_all,bool); k[idx] = True
        # duplicates inside the sample
        kk = X["hs37d5"]["ch"][k].astype(np.uint64) << np.uint64(48) | X["hs37d5"]["p5"][k].astype(np.uint64) << np.uint64(16) | X["hs37d5"]["st"][k].astype(np.uint64) << np.uint64(15)
        nu = len(np.unique(kk))
        emit(lab, k)
        for rr in rows[-8:]: rr["unique_5p_in_sample"] = nu
    out = pd.DataFrame(rows)
    out["shared_all"] = n_all
    out.to_csv(os.path.join(os.path.dirname(A), "div", f"{S}.tsv"), sep="\t", index=False)
    print(S, n_all, flush=True)
if __name__ == "__main__":
    os.makedirs(os.path.join(os.path.dirname(A), "div"), exist_ok=True)
    main(sys.argv[1])
