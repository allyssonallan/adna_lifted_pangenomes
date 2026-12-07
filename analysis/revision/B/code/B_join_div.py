#!/usr/bin/env python3
"""Divergence on reads confident (MAPQ>=25) in ALL listed references, per library, with the paper's definitions
(analysis/review_checks/code/join_div.py, whose stats() function is imported unchanged):
  * per-read records from extract.py (.npz, 6 chromosome groups);
  * shared set = intersection of hashed read names with MAPQ>=25 in every reference;
  * duplicate removal 'dedup_5p_hs37d5': 5' position + strand on hs37d5, representative = smallest name hash
    (the read set used in the manuscript); 'all_reads_no_dedup' is also reported;
  * relative difference of non-damage mismatches ('other_mm') and indels per read, test vs baseline, with the
    normal-approximation CI and the 1-Mb block bootstrap (windows on hs37d5, 2,000 replicates, rng seed 11).
Additions (not in join_div.py): any number of references; per-reference absolute means; the East-Asian-assembly
contrast 'cn1+yao vs chm13+hg002' (sum of the two per-read differences over the sum of the two baselines),
block-bootstrapped the same way.
Usage: B_join_div.py <arr_dir> <sample> <refs,comma> <out.tsv> [extra_arr_dir]"""
import sys, os, numpy as np, pandas as pd
sys.dont_write_bytecode = True  # never write __pycache__ into the repository
sys.path.insert(0, "/home/test1/adna_clinical/adna_lifted_pangenomes/analysis/review_checks/code")
from join_div import stats  # unchanged block-bootstrap / normal CI code of the paper
A, S, REFS, OUT = sys.argv[1], sys.argv[2], sys.argv[3].split(","), sys.argv[4]
A2 = sys.argv[5] if len(sys.argv) > 5 else A
def load(S, arm):
    d = {}
    for base in (A, A2):
        if os.path.exists(f"{base}/{S}.{arm}.0.npz"):
            parts = [np.load(f"{base}/{S}.{arm}.{g}.npz") for g in range(6)]
            for k in parts[0].files: d[k] = np.concatenate([p[k] for p in parts])
            return d
    raise FileNotFoundError(f"{S}.{arm}")
def main():
    rng = np.random.default_rng(11)
    D = {r: load(S, r) for r in REFS}
    conf = {}
    for r in REFS:
        m = D[r]["mq"] >= 25
        h = D[r]["h"][m]; o = np.argsort(h, kind="stable")
        conf[r] = {k: D[r][k][m][o] for k in D[r]}
    sh = conf["hs37d5"]["h"]
    for r in REFS[1:]: sh = np.intersect1d(sh, conf[r]["h"], assume_unique=True)
    X = {}
    for r in REFS:
        i = np.searchsorted(conf[r]["h"], sh)
        X[r] = {k: conf[r][k][i] for k in ("ot", "ind", "de", "ch", "p5", "st", "ql", "mq")}
    n_all = len(sh)
    comps = [(r, "hs37d5") for r in REFS if r != "hs37d5"]
    for a, b in [("cn1", "chm13"), ("yao", "chm13"), ("hg002", "chm13"), ("cn1", "hg002"), ("yao", "hg002"), ("yao", "cn1")]:
        if a in REFS and b in REFS: comps.append((a, b))
    rows = []
    def emit(label, keep):
        w = X["hs37d5"]["ch"][keep].astype(np.int64) * 1000 + X["hs37d5"]["p5"][keep] // 1_000_000
        for met in ("ot", "ind"):
            mname = {"ot": "other_mm", "ind": "indels"}[met]
            for r in REFS:
                rows.append(dict(sample=S, set=label, reference=r, baseline="abs", metric=mname, n=int(keep.sum()),
                                 base_mean=X[r][met][keep].astype(np.float64).mean()))
            for a, b in comps:
                d = X[a][met][keep].astype(np.float64) - X[b][met][keep]
                s = stats(d, X[b][met][keep].astype(np.float64), w, rng)
                rows.append(dict(sample=S, set=label, reference=a, baseline=b, metric=mname, **s))
            if all(r in REFS for r in ("cn1", "yao", "chm13", "hg002")):
                ea = X["cn1"][met][keep].astype(np.float64) + X["yao"][met][keep]
                nea = X["chm13"][met][keep].astype(np.float64) + X["hg002"][met][keep]
                s = stats(ea - nea, nea, w, rng)
                rows.append(dict(sample=S, set=label, reference="cn1+yao", baseline="chm13+hg002", metric=mname, **s))
    emit("all_reads_no_dedup", np.ones(n_all, bool))
    k = X["hs37d5"]["ch"].astype(np.uint64) << np.uint64(48) | X["hs37d5"]["p5"].astype(np.uint64) << np.uint64(16) | X["hs37d5"]["st"].astype(np.uint64) << np.uint64(15)
    _, first = np.unique(k, return_index=True)
    keep = np.zeros(n_all, bool); keep[first] = True
    emit("dedup_5p_hs37d5", keep)
    out = pd.DataFrame(rows); out["shared_all"] = n_all; out["refs"] = "+".join(REFS)
    out.to_csv(OUT + ".partial", sep="\t", index=False); os.replace(OUT + ".partial", OUT)  # restart-safe
    print(S, n_all, int(keep.sum()), flush=True)
if __name__ == "__main__":
    main()
