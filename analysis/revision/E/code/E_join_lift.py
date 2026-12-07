#!/usr/bin/env python3
"""T38-style decomposition for new lift arms (official chain; CN1-specific defer BED), next to the original arms.
Final record of a read in a re-run lift = committed lifted record (MAPQ>=25, chr1-22/X/Y) or, if deferred, its direct
target record (as in the project wrapper). Direct-arm and original-lift arrays are the read-only per-read arrays of
the review checks (analysis/review_checks/code/extract.py output, 6 chromosome groups per arm).
Per library and arm: conf_lifted, net, only_lifted (confident after lift, not on direct target), only_lifted_amb_all3
(of those, MAPQ<25 or no nuclear placement on all three other references: the T38 63.0%/68.1% class), only_direct and
its amb class (symmetric net), only_lifted reads in each defer BED, and the fate of the ORIGINAL arm's only-lifted reads.
Usage: E_join_lift.py <sample> <arm_label=newarr label:target:source:compare_to_original_arm> ... > rows"""
import sys, os, numpy as np, pandas as pd
CRIT = "/home/test1/adna_clinical/revision_tracks/_inputs/ws/3891b842-664c-4204-8501-b526bd957169/stage/crit/arr"
E = "/home/test1/adna_clinical/revision_tracks/E"; C = "/home/test1/adna_clinical/leviosam2_experiments/chains_full"
REFS = ["hs37d5", "grch38", "chm13", "cn1"]
CIDX = {c: i+1 for i, c in enumerate([str(i) for i in range(1, 23)] + ["X", "Y"])}
def load(S, arm, keys):
    parts = [np.load(f"{CRIT}/{S}.{arm}.{g}.npz") for g in range(6)]
    return {k: np.concatenate([p[k] for p in parts]) for k in keys}
def srt(d):
    o = np.argsort(d["h"], kind="stable"); return {k: v[o] for k, v in d.items()}
def lookup(sh, vals, q, default=-1):
    i = np.searchsorted(sh, q); i[i == len(sh)] = 0
    hit = sh[i] == q if len(sh) else np.zeros(len(q), bool)
    out = np.full(len(q), default, dtype=vals.dtype if vals.dtype != np.uint8 else np.int16); out[hit] = vals[i[hit]]; return out, hit
def bed(path):
    iv = {}
    for l in open(path):
        p = l.split("\t"); c = p[0].replace("chr", "")
        if c in CIDX: iv.setdefault(CIDX[c], []).append((int(p[1]), int(p[2])))
    out = {}
    for c, v in iv.items():
        v.sort(); s = np.array([a for a, _ in v]); e = np.maximum.accumulate(np.array([b for _, b in v])); out[c] = (s, e)
    return out
def inbed(B, ch, pos):
    r = np.zeros(len(ch), bool)
    for c in np.unique(ch):
        if c not in B: continue
        m = ch == c; s, e = B[c]; i = np.searchsorted(s, pos[m], side="right") - 1
        ok = i >= 0; rr = np.zeros(m.sum(), bool); rr[ok] = pos[m][ok] < e[i[ok]]; r[m] = rr
    return r
BEDS = {}
def beds_for(tgt):
    if tgt not in BEDS:
        d = {"current_defer": bed(f"{C}/cn1-{tgt}.selfbuilt.defer_target.bed")}
        for f in sorted(os.listdir(f"{E}/defer")):
            if f.startswith(f"cn1-{tgt}.") and f.endswith(".cn1_defer_target.bed"): d[f[:-4]] = bed(f"{E}/defer/{f}")
        BEDS[tgt] = d
    return BEDS[tgt]
def main(S, specs):
    D = {r: srt(load(S, r, ("h", "mq", "ch", "p5", "st"))) for r in REFS}
    for r in REFS: D[r]["mq"] = D[r]["mq"].astype(np.int16)
    rows = []
    for spec in specs:
        lab, tgt, src, orig = spec.split(":")
        if lab == "ORIG":
            L = srt(load(S, orig, ("h", "mq", "ch", "p5", "st"))); fin = L; ndef = -1; counts = [-1] * 4
        else:
            z = np.load(f"{E}/real/arr/{S}.{lab}.npz")
            comm = {k: z[k] for k in ("h", "mq", "ch", "p5", "st")}
            dh = np.unique(z["deferred"]); ndef = len(dh); counts = list(z["counts"])
            T = D[tgt]; mqd, hit = lookup(T["h"], T["mq"], dh)
            keep = hit & (mqd >= 25)
            i = np.searchsorted(T["h"], dh[keep])
            dfr = {k: T[k][i] for k in ("h", "mq", "ch", "p5", "st")}
            fin = srt({k: np.concatenate([comm[k], dfr[k]]) for k in comm})
        hL = fin["h"]
        mq = {r: lookup(D[r]["h"], D[r]["mq"], hL)[0] for r in REFS}
        conf_t = D[tgt]["h"][D[tgt]["mq"] >= 25]
        only_l = mq[tgt] < 25
        others = [r for r in REFS if r != src]
        amb3 = np.all([mq[r] < 25 for r in others], axis=0)
        only_d_h = np.setdiff1d(conf_t, hL)
        amb_d = np.all([lookup(D[r]["h"], D[r]["mq"], only_d_h)[0] < 25 for r in REFS if r != tgt], axis=0)
        row = dict(sample=S, arm=lab if lab != "ORIG" else orig + "(original)", target=tgt, n_deferred=ndef,
                   committed=counts[0], committed_unliftable_unmapped=counts[2],
                   conf_lifted=len(hL), conf_direct=len(conf_t), net=len(hL) - len(conf_t),
                   only_lifted=int(only_l.sum()), only_lifted_amb_all3=int((only_l & amb3).sum()),
                   only_direct=len(only_d_h), only_direct_amb_others=int(amb_d.sum()))
        row["net_sym"] = (row["only_lifted"] - row["only_lifted_amb_all3"]) - (row["only_direct"] - row["only_direct_amb_others"])
        for bn, B in beds_for(tgt).items():
            row[f"only_lifted_in_{bn}"] = int((only_l & inbed(B, fin["ch"], fin["p5"])).sum())
            row[f"only_lifted_amb_all3_in_{bn}"] = int((only_l & amb3 & inbed(B, fin["ch"], fin["p5"])).sum())
        if lab != "ORIG" and orig != "-":
            O = srt(load(S, orig, ("h", "mq", "ch", "p5", "st")))
            mo = lookup(D[tgt]["h"], D[tgt]["mq"], O["h"])[0]
            o_only = O["h"][mo < 25]
            o_amb = np.all([lookup(D[r]["h"], D[r]["mq"], o_only)[0] < 25 for r in REFS if r != src], axis=0)
            still = np.isin(o_only, hL[only_l])
            row.update(orig_only_lifted=len(o_only), orig_only_lifted_amb_all3=int(o_amb.sum()),
                       orig_only_lifted_still_only_lifted=int(still.sum()), orig_only_lifted_amb_all3_still=int((still & o_amb).sum()),
                       orig_only_lifted_now_deferred=int(np.isin(o_only, dh).sum()) if lab != "ORIG" else -1)
        rows.append(row)
    return rows
if __name__ == "__main__":
    S = sys.argv[1]; out = sys.argv[2]
    pd.DataFrame(main(S, sys.argv[3:])).to_csv(out, sep="\t", index=False); print(S, "ok")
