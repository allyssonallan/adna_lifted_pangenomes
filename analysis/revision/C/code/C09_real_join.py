#!/usr/bin/env python3
"""Real libraries: confident-read decomposition of every lift route (logic of
analysis/review_checks/code/join_lift_sym.py, the source of the referee's 'T38' numbers), with the two GRC<->GRC
negative-control lifts added.

Inputs: per-read arrays of the four direct arms and the four T2T-lifted arms written by review_checks/code/extract.py
(read-only, earlier project workspace), and the committed-read hashes of the GRC lifts (C08).
Lifted confident set for the GRC controls = committed confident U (direct-target confident minus all committed reads),
which is what the wrapper's final BAM contains (deferred reads take their record from the direct target BAM).
Usage: C09_real_join.py <out.tsv> [libraries...]
"""
import sys, os, numpy as np, pandas as pd
A = "/home/test1/adna_clinical/revision_tracks/_inputs/ws/3891b842-664c-4204-8501-b526bd957169/stage/crit/arr"
H = "/home/test1/adna_clinical/revision_tracks/C/real/hashes"
REFS = ["hs37d5", "grch38", "chm13", "cn1"]
def load(S, arm, keys=("h", "mq")):
    parts = [np.load(f"{A}/{S}.{arm}.{g}.npz") for g in range(6)]
    return {k: np.concatenate([p[k] for p in parts]) for k in keys}
def lookup(sh, vals, q):
    i = np.searchsorted(sh, q); i[i == len(sh)] = 0
    hit = sh[i] == q; out = np.full(len(q), -1, np.int16); out[hit] = vals[i[hit]]; return out
out = sys.argv[1]
libs = sys.argv[2:] or sorted({f.split(".")[0] for f in os.listdir(H) if f.endswith(".npz")})
rows = []
for S in libs:
    D = {}
    for r in REFS:
        d = load(S, r); o = np.argsort(d["h"], kind="stable"); D[r] = (d["h"][o], d["mq"][o].astype(np.int16))
    for src, tgt in [("chm13", "hs37d5"), ("cn1", "hs37d5"), ("grch38", "hs37d5"), ("chm13", "grch38"), ("cn1", "grch38"), ("hs37d5", "grch38")]:
        ct = D[tgt][0][D[tgt][1] >= 25]
        if src in ("chm13", "cn1"):
            hL = np.unique(load(S, f"{src}_to_{tgt}", ("h",))["h"]); kind = "t2t_lift"
        else:
            f = f"{H}/{S}.{src}_to_{tgt}.npz"
            if not os.path.exists(f): continue
            z = np.load(f); kind = "negative_control"
            hL = np.union1d(z["h_conf"], np.setdiff1d(ct, z["h_all"], assume_unique=True))
        only_l = np.setdiff1d(hL, ct, assume_unique=True); only_d = np.setdiff1d(ct, hL, assume_unique=True)
        amb_l = np.all([lookup(*D[r], only_l) < 25 for r in REFS if r != src], axis=0)
        amb_d = np.all([lookup(*D[r], only_d) < 25 for r in REFS if r != tgt], axis=0)
        rows.append(dict(sample=S, lift=f"{src}_to_{tgt}", kind=kind, conf_direct_target=len(ct), conf_lifted=len(hL),
                         only_lifted=len(only_l), only_lifted_amb_others=int(amb_l.sum()), only_direct=len(only_d),
                         only_direct_amb_others=int(amb_d.sum()), net=len(only_l) - len(only_d),
                         net_sym=int((len(only_l) - amb_l.sum()) - (len(only_d) - amb_d.sum()))))
    print(S, flush=True)
t = pd.DataFrame(rows); t.to_csv(out + ".partial", sep="\t", index=False); os.replace(out + ".partial", out)
g = t.groupby(["lift", "kind"]).agg(libraries=("sample", "count"), conf_direct_target=("conf_direct_target", "sum"), conf_lifted=("conf_lifted", "sum"),
                                     only_lifted=("only_lifted", "sum"), only_lifted_amb_others=("only_lifted_amb_others", "sum"),
                                     only_direct=("only_direct", "sum"), only_direct_amb_others=("only_direct_amb_others", "sum"),
                                     net=("net", "sum"), net_sym=("net_sym", "sum"), libs_net_gt0=("net", lambda x: int((x > 0).sum())),
                                     libs_netsym_gt0=("net_sym", lambda x: int((x > 0).sum()))).reset_index()
g["net_pct_of_direct"] = 100 * g.net / g.conf_direct_target
g["only_lifted_pct_of_direct"] = 100 * g.only_lifted / g.conf_direct_target
g["pct_only_lifted_amb_others"] = 100 * g.only_lifted_amb_others / g.only_lifted
po = out.replace(".tsv", "_pooled.tsv"); g.to_csv(po + ".partial", sep="\t", index=False, float_format="%.4f"); os.replace(po + ".partial", po)
print(g.to_string())
