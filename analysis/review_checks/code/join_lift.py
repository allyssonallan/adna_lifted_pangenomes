
"""Decompose the confident-read difference between each lifted arm and direct mapping to its target: reads
confident only after lifting, their MAPQ on the target and on the other three references, segmental duplication,
low mappability and defer-BED overlap (GIAB v3.6 strata from the region pack), 1-Mb windows.
Usage: join_lift.py <sample>"""
import sys, os, numpy as np, pandas as pd
ROOT = os.environ.get("LEVIOSAM2_ADNA_ROOT", ".")
OUTDIR = os.environ.get("REVIEW_OUT", os.path.join(ROOT, "results", "review_checks"))
HERE = OUTDIR; A = HERE + "/arr"
PACK = os.environ.get("REGION_PACK", os.path.join(ROOT, "regions", "pack"))
REFS = ["hs37d5","grch38","chm13","cn1"]
CIDX = {c:i+1 for i,c in enumerate([str(i) for i in range(1,23)]+["X","Y"])}
def load(S, arm):
    parts = [np.load(f"{A}/{S}.{arm}.{g}.npz") for g in range(6)]
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0].files}
def bed(path):
    iv = {}
    for l in open(path):
        p = l.split("\t"); c = p[0].replace("chr","")
        if c in CIDX: iv.setdefault(CIDX[c], []).append((int(p[1]), int(p[2])))
    out = {}
    for c, v in iv.items():
        v.sort(); s = np.array([a for a,_ in v]); e = np.array([b for _,b in v])
        e = np.maximum.accumulate(e); out[c] = (s, e)
    return out
def inbed(B, ch, pos):
    r = np.zeros(len(ch), bool)
    for c in np.unique(ch):
        if c not in B: continue
        m = ch == c; s, e = B[c]
        i = np.searchsorted(s, pos[m], side="right") - 1
        ok = i >= 0; rr = np.zeros(m.sum(), bool); rr[ok] = pos[m][ok] < e[i[ok]]
        r[m] = rr
    return r
CH = os.path.join(ROOT, "chains_full")
BEDS = {}
for t in ("hs37d5","grch38"):
    BEDS[t] = dict(segdup=bed(f"{PACK}/{t}/strata/segdups.bed"), lowmap=bed(f"{PACK}/{t}/strata/lowmappability.bed"),
                   defer=bed(f"{CH}/chm13v2-{t}.defer_target.bed"))
def lookup(sorted_h, vals, q, default):
    i = np.searchsorted(sorted_h, q); i[i == len(sorted_h)] = 0
    hit = sorted_h[i] == q if len(sorted_h) else np.zeros(len(q), bool)
    out = np.full(len(q), default, dtype=np.int16); out[hit] = vals[i[hit]]
    return out
def main(S):
    D = {}
    for r in REFS:
        d = load(S, r); o = np.argsort(d["h"], kind="stable"); D[r] = (d["h"][o], d["mq"][o].astype(np.int16))
    rows = []
    for src in ("chm13","cn1"):
        for tgt in ("hs37d5","grch38"):
            L = load(S, f"{src}_to_{tgt}")
            hL = L["h"]
            mq = {r: lookup(D[r][0], D[r][1], hL, -1) for r in REFS}     # -1 = unmapped or non-nuclear in that direct BAM
            conf_t = D[tgt][0][D[tgt][1] >= 25]
            in_t = mq[tgt] >= 25
            only_l = ~in_t
            n_only_direct = len(conf_t) - in_t.sum()
            others = [r for r in REFS if r != src]
            amb_all3 = np.all([mq[r] < 25 for r in others], axis=0)
            zero_all3 = np.all([mq[r] <= 0 for r in others], axis=0)
            src_conf = mq[src] >= 25
            seg = inbed(BEDS[tgt]["segdup"], L["ch"], L["p5"]); low = inbed(BEDS[tgt]["lowmap"], L["ch"], L["p5"]); dfr = inbed(BEDS[tgt]["defer"], L["ch"], L["p5"])
            key = L["ch"].astype(np.uint64) << np.uint64(40) | L["p5"].astype(np.uint64) << np.uint64(1) | L["st"].astype(np.uint64)
            o = only_l
            # conf in src direct but not in lifted (lost by lifting), and those also not conf in target
            conf_s = D[src][0][D[src][1] >= 25]
            lost_src = np.setdiff1d(conf_s, hL, assume_unique=True)
            rows.append(dict(sample=S, lift=f"{src}_to_{tgt}", conf_lifted=len(hL), conf_direct_target=len(conf_t), net=len(hL)-len(conf_t),
                only_lifted=int(o.sum()), only_direct=int(n_only_direct),
                lifted_src_conf=int(src_conf.sum()), lifted_src_notconf_took_target=int((~src_conf).sum()),
                only_lifted_src_conf=int((o & src_conf).sum()),
                only_lifted_target_mapq0=int((o & (mq[tgt] == 0)).sum()), only_lifted_target_mapq1_24=int((o & (mq[tgt] > 0) & (mq[tgt] < 25)).sum()),
                only_lifted_target_unmapped_or_nonnuclear=int((o & (mq[tgt] < 0)).sum()),
                only_lifted_amb_all3_others=int((o & amb_all3).sum()), only_lifted_mapq0_or_absent_all3_others=int((o & zero_all3).sum()),
                only_lifted_segdup=int((o & seg).sum()), only_lifted_lowmap=int((o & low).sum()), only_lifted_segdup_or_lowmap=int((o & (seg | low)).sum()),
                only_lifted_in_defer_bed=int((o & dfr).sum()),
                only_lifted_amb_all3_and_segdup=int((o & amb_all3 & seg).sum()),
                only_lifted_unique_5p=int(len(np.unique(key[o]))), conf_lifted_unique_5p=int(len(np.unique(key))),
                all_lifted_segdup=int(seg.sum()), src_conf_not_in_lifted=int(len(lost_src))))
            # per-chromosome 1-Mb window counts of only-lifted reads (for locus list), CN1 only kept small
            w = pd.DataFrame(dict(ch=L["ch"][o], mb=L["p5"][o] // 1_000_000, amb=amb_all3[o], seg=seg[o]))
            g = w.groupby(["ch","mb"]).agg(reads=("amb","size"), amb_all3=("amb","sum"), segdup=("seg","sum")).reset_index()
            g.insert(0, "lift", f"{src}_to_{tgt}"); g.insert(0, "sample", S)
            g.to_csv(f"{HERE}/lift/{S}.{src}_to_{tgt}.windows.tsv", sep="\t", index=False)
    pd.DataFrame(rows).to_csv(f"{HERE}/lift/{S}.summary.tsv", sep="\t", index=False)
    print(S, flush=True)
if __name__ == "__main__":
    os.makedirs(HERE + "/lift", exist_ok=True); main(sys.argv[1])
