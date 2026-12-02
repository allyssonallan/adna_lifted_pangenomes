"""Symmetric version of the lifted-only test: reads confident only after lifting AND reads confident only on the
direct target alignment, each split by whether all three other references give MAPQ<25 (or no nuclear placement);
plus reads confident (MAPQ>=25) in exactly one of the four direct references. Usage: join_lift_sym.py <sample>"""
import sys, os, numpy as np, pandas as pd
ROOT = os.environ.get("LEVIOSAM2_ADNA_ROOT", ".")
OUTDIR = os.environ.get("REVIEW_OUT", os.path.join(ROOT, "results", "review_checks"))
A = os.path.join(OUTDIR, "arr")
REFS = ["hs37d5", "grch38", "chm13", "cn1"]
def load(S, arm, keys=("h", "mq")):
    parts = [np.load(f"{A}/{S}.{arm}.{g}.npz") for g in range(6)]
    return {k: np.concatenate([p[k] for p in parts]) for k in keys}
def lookup(sh, vals, q):
    i = np.searchsorted(sh, q); i[i == len(sh)] = 0
    hit = sh[i] == q; out = np.full(len(q), -1, np.int16); out[hit] = vals[i[hit]]; return out
def main(S):
    D = {}
    for r in REFS:
        d = load(S, r); o = np.argsort(d["h"], kind="stable"); D[r] = (d["h"][o], d["mq"][o].astype(np.int16))
    rows = []
    for src in ("chm13", "cn1"):
        for tgt in ("hs37d5", "grch38"):
            hL = np.sort(load(S, f"{src}_to_{tgt}", ("h",))["h"])
            ct = D[tgt][0][D[tgt][1] >= 25]
            only_l = np.setdiff1d(hL, ct, assume_unique=True); only_d = np.setdiff1d(ct, hL, assume_unique=True)
            amb_l = np.all([lookup(*D[r], only_l) < 25 for r in REFS if r != src], axis=0)
            amb_d = np.all([lookup(*D[r], only_d) < 25 for r in REFS if r != tgt], axis=0)
            rows.append(dict(sample=S, lift=f"{src}_to_{tgt}", only_lifted=len(only_l), only_lifted_amb_others=int(amb_l.sum()),
                             only_direct=len(only_d), only_direct_amb_others=int(amb_d.sum()),
                             net=len(only_l) - len(only_d), net_sym=int((len(only_l) - amb_l.sum()) - (len(only_d) - amb_d.sum()))))
    allh = np.unique(np.concatenate([D[r][0] for r in REFS]))
    conf = np.vstack([lookup(*D[r], allh) >= 25 for r in REFS])
    single = conf.sum(0) == 1
    u = {f"unique_conf_{r}": int((single & conf[i]).sum()) for i, r in enumerate(REFS)}
    u["conf_all4"] = int((conf.sum(0) == 4).sum())
    for r in rows: r.update(u)
    os.makedirs(os.path.join(OUTDIR, "lift_sym"), exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(OUTDIR, "lift_sym", f"{S}.tsv"), sep="\t", index=False); print(S, flush=True)
if __name__ == "__main__":
    main(sys.argv[1])
