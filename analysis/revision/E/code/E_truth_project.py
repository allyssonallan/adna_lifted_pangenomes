#!/usr/bin/env python3
"""Project the true CN1 interval of every simulated read to a GRC target under three truth definitions.
  ind      : independent local alignment. CN1 is cut into 2-kb tiles every 1 kb (E_make_tiles.py) and each tile is
             aligned to the target with minimap2 -x asm5 -c --secondary=no (E_tiles_align.sh). A read is assigned to
             the tile in which it is most central (>= ~440 bp of flank on each side); its start and end are projected
             through that tile's CIGAR. Defined only if the tile's primary alignment has MAPQ >= 20 and both read ends
             fall in aligned (M) columns. No chain, no chaining across tiles, no netting: independent of both chains.
  self     : the self-built chain used for the lift (cn1-<target>.selfbuilt.chain): both read ends in ungapped
             blocks of the same chain.
  official : the published CRGD v1.0 chain (cn1-grch38.official.chain; GRCh38 only; CN1 chr15 not covered).
Both ends must land on the same target contig and the projected span must be within 20 bp of the read span.
Output: <out>.npz with, per read index: ctg code, start0, end, defined flag; plus contig names.
Usage: E_truth_project.py <truth.tsv.gz> <target: hs37d5|grch38> <def: ind|self|official> <out.npz>"""
import sys, gzip, numpy as np, pandas as pd, re
TR, TG, DEF, OUT = sys.argv[1:5]
E = "/home/test1/adna_clinical/revision_tracks/E"; C = "/home/test1/adna_clinical/leviosam2_experiments/chains_full"
t = pd.read_csv(TR, sep="\t", usecols=["read", "contig", "start0", "end"])
n = len(t); S = t.start0.to_numpy(np.int64); Ee = t.end.to_numpy(np.int64); CT = t.contig.to_numpy()
oc = np.full(n, -1, np.int32); o0 = np.full(n, -1, np.int64); o1 = np.full(n, -1, np.int64)
names = []; nid = {}
def cid(x):
    if x not in nid: nid[x] = len(names); names.append(x)
    return nid[x]
if DEF in ("self", "official"):
    chain = f"{C}/cn1-{TG}.selfbuilt.chain" if DEF == "self" else f"{C}/cn1-grch38.official.chain"
    blocks = {}   # src contig -> list of (sstart, len, qstart, qname, qsize, qstrand, chain_no)
    k = -1
    for l in open(chain):
        p = l.split()
        if not p: continue
        if p[0] == "chain":
            k += 1; sc, ss = p[2], int(p[5]); qn, qsz, qst, qs = p[7], int(p[8]), p[9], int(p[10]); continue
        L = int(p[0]); blocks.setdefault(sc, []).append((ss, L, qs, qn, qsz, qst, k)); ss += L; qs += L
        if len(p) == 3: ss += int(p[1]); qs += int(p[2])
    nover = 0
    for sc in np.unique(CT):
        if sc not in blocks: continue
        b = sorted(blocks[sc]); bs = np.array([x[0] for x in b]); bl = np.array([x[1] for x in b])
        nover += int((bs[1:] < (bs + bl)[:-1]).sum())
        m = np.where(CT == sc)[0]
        def look(x):
            i = np.searchsorted(bs, x, "right") - 1; ok = (i >= 0) & (x < bs[np.maximum(i, 0)] + bl[np.maximum(i, 0)])
            return i, ok
        i0, ok0 = look(S[m]); i1, ok1 = look(Ee[m] - 1)
        for j, r in enumerate(m):
            if not (ok0[j] and ok1[j]): continue
            A = b[i0[j]]; B = b[i1[j]]
            if A[6] != B[6]: continue
            def pr(Bk, x):
                q = Bk[2] + (x - Bk[0]); return q if Bk[5] == "+" else Bk[4] - 1 - q
            a = pr(A, S[r]); z = pr(B, Ee[r] - 1); lo, hi = min(a, z), max(a, z) + 1
            if abs((hi - lo) - (Ee[r] - S[r])) > 20: continue
            oc[r] = cid(A[3]); o0[r] = lo; o1[r] = hi
    print("overlapping source blocks in chain:", nover, flush=True)
else:
    tiles = {}
    with gzip.open(f"{E}/truth/tiles_{TG}.paf.gz", "rt") as f:
        for l in f:
            p = l.rstrip("\n").split("\t")
            if int(p[11]) < 20: continue
            tp = [x for x in p[12:] if x.startswith("tp:A:")]
            if tp and tp[0] != "tp:A:P": continue
            cg = [x for x in p[12:] if x.startswith("cg:Z:")][0][5:]
            tiles[p[0]] = (p[5], int(p[2]), int(p[3]), p[4], int(p[7]), int(p[8]), cg)
    print("tiles with MAPQ>=20 primary:", len(tiles), flush=True)
    cache = {}
    def blocks_of(key):
        if key in cache: return cache[key]
        tn, qs, qe, st, ts, te, cg = tiles[key]
        bl = []; t_ = ts; q_ = qs if st == "+" else qe   # for '-': q_ is one past the current (descending) query base
        for L, op in re.findall(r"(\d+)([MIDNX=])", cg):
            L = int(L)
            if op in "M=X":
                if st == "+": bl.append((q_, t_, L, 1)); q_ += L
                else: bl.append((q_ - L, t_ + L - 1, L, -1)); q_ -= L
                t_ += L
            elif op == "I": q_ = q_ + L if st == "+" else q_ - L
            elif op in "DN": t_ += L
        bl.sort(); arr = (np.array([x[0] for x in bl]), bl, tn)
        if len(cache) > 200000: cache.clear()
        cache[key] = arr; return arr
    def tpos(arr, x):
        qs_, bl, tn = arr; i = np.searchsorted(qs_, x, "right") - 1
        if i < 0: return None
        q0, t0, L, sg = bl[i]
        if x >= q0 + L: return None
        return t0 + sg * (x - q0)
    for r in range(n):
        c = (S[r] + Ee[r]) // 2; T0 = max(0, int(round((c - 1000) / 1000.0)) * 1000)
        key = f"{CT[r]}:{T0}"
        if key not in tiles: continue
        arr = blocks_of(key)
        a = tpos(arr, S[r] - T0); z = tpos(arr, Ee[r] - 1 - T0)
        if a is None or z is None: continue
        lo, hi = min(a, z), max(a, z) + 1
        if abs((hi - lo) - (Ee[r] - S[r])) > 20: continue
        oc[r] = cid(arr[2]); o0[r] = lo; o1[r] = hi
import os
np.savez(OUT + ".partial.npz", ctg=oc, start0=o0, end=o1, names=np.array(names, dtype=object))
os.replace(OUT + ".partial.npz", OUT)
print(TR, TG, DEF, "defined", int((oc >= 0).sum()), "of", n, flush=True)
