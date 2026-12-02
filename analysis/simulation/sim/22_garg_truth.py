#!/usr/bin/env python3
"""Truth table + final FASTQs for the gargammel S1 reads.

fragSim puts the origin in the fragment name (<contig>:<strand>:<start0>:<end>:<length>, haplotype coordinates,
0-based half-open - verified against the FASTA). The read that reaches the mapper is the AdapterRemoval-trimmed ART
read, so its true interval is recomputed: a = offset of the trimmed read inside the untrimmed ART read (exact string
search), l = trimmed length, L = fragment length; the read covers fragment positions [a, min(a+l, L)); for '-'
fragments that interval is counted from the fragment end. The haplotype interval is then mapped to hs37d5 with the
bcftools-consensus chain (exome windows: window offset added first).
Reads are renamed <tag>_<index>; the truth columns match the project simulator's (03_adna_sim.py), plus
frag_length, trim5 (bases trimmed at the read's 5' end), adapter_remnant (read bases beyond the fragment end),
flag_adapter_remnant, flag_trimmed_3p.
Usage: 22_garg_truth.py <chain_dir> <profile> <genome_dir> <sample> <hs37d5.fai> <branches: none,damaged> <out_prefix> <tag>
"""
import sys, os, gzip, glob, subprocess
import numpy as np
D, PROF, GD, S, FAI, BR, OUT, TAG = sys.argv[1:9]
def read_chain(path):
    rs, hs, sz = [], [], []; r = h = 0
    for l in open(path):
        p = l.split()
        if not p: continue
        if p[0] == "chain": r, h = int(p[5]), int(p[10]); continue
        n = int(p[0]); rs.append(r); hs.append(h); sz.append(n); r += n; h += n
        if len(p) == 3: r += int(p[1]); h += int(p[2])
    return np.array(rs, np.int64), np.array(hs, np.int64), np.array(sz, np.int64)
chains = {}
def chain_of(hc):                      # hc = '<contig>_h<hap>'
    if hc not in chains:
        c, hap = hc.rsplit("_h", 1); f = f"{GD}/{S}.chr{c}.h{hap}.chain"
        chains[hc] = read_chain(f) if os.path.exists(f) else (np.array([0], np.int64), np.array([0], np.int64), np.array([10**10], np.int64))
    return chains[hc]
def hap2ref(hc, x, isstart):
    rs, hs, sz = chain_of(hc)
    i = np.searchsorted(hs, x, "right") - 1
    d = x - hs[i]
    return rs[i] + np.minimum(d, sz[i] - (0 if isstart else 1)), d >= sz[i]

jobs = sorted(set(int(os.path.basename(f).split(".j")[1].split(".")[0]) for f in glob.glob(f"{D}/{PROF}.j*.frag.fa")))
frag = {}       # id -> (set, hapcontig, strand, hstart, hend, n_ct, n_ga)
for j in jobs:
    P = f"{D}/{PROF}.j{j}"
    names = {}
    for pre, fn in (("g", "gw"), ("e", "ex")):
        for n, l in enumerate(open(f"{P}.{fn}.names"), 1):
            names[f"{pre}{j}x{n}"] = l.rstrip("\n")
    with open(f"{P}.frag.fa") as fa, open(f"{P}.deam.fa") as fd:
        while True:
            h = fa.readline()
            if not h: break
            s = fa.readline().rstrip(); hd = fd.readline(); sd = fd.readline().rstrip()
            fid = h[1:].rstrip(); assert hd[1:].split()[0] == fid, (h, hd)
            nct = nga = 0
            if s != sd:
                for x, y in zip(s, sd):
                    if x != y:
                        if x == "C" and y == "T": nct += 1
                        elif x == "G" and y == "A": nga += 1
            ctg, st, a, b, L = names[fid].rsplit(":", 4); a = int(a); b = int(b)
            if fid[0] == "e":
                ctg, w = ctg.rsplit(".w", 1); a += int(w); b += int(w)
            frag[fid] = ("gw" if fid[0] == "g" else "exome", ctg, st, a, b, nct, nga)
print(PROF, "fragments", len(frag), flush=True)
for B in BR.split(","):
    rows = []; idx = 0
    out = subprocess.Popen(f"bgzip -@4 -c > {OUT}.{B}.fq.gz", shell=True, stdin=subprocess.PIPE)
    n_art = n_notfound = 0
    for j in jobs:
        P = f"{D}/{PROF}.j{j}.{B}"
        art = {}
        with open(f"{P}.art.fq") as f:
            while True:
                h = f.readline()
                if not h: break
                art[h[1:].split()[0]] = f.readline().rstrip(); f.readline(); f.readline(); n_art += 1
        with gzip.open(f"{P}.ar.truncated.gz", "rt") as f:
            while True:
                h = f.readline()
                if not h: break
                s = f.readline().rstrip(); f.readline(); q = f.readline().rstrip()
                rn = h[1:].split()[0]; fid = rn.rsplit("-", 1)[0]
                a = art[rn].find(s)
                if a < 0: n_notfound += 1; a = 0
                st_, ctg, strand, hs_, he_, nct, nga = frag[fid]
                L = he_ - hs_; l = len(s); cov = min(a + l, L) - a
                if cov <= 0: continue
                x0, x1 = (hs_ + a, hs_ + a + cov) if strand == "+" else (he_ - a - cov, he_ - a)
                rows.append((st_, ctg, x0, x1, strand, l, nct if B == "damaged" else 0, nga if B == "damaged" else 0, L, a, a + l - L if a + l > L else 0, 1 if a + l < L else 0))
                out.stdin.write(f"@{TAG}_{idx:08d}\n{s}\n+\n{q}\n".encode()); idx += 1
    out.stdin.close(); assert out.wait() == 0
    # map haplotype intervals to hs37d5
    ctgs = np.array([r[1] for r in rows]); x0 = np.array([r[2] for r in rows], np.int64); x1 = np.array([r[3] for r in rows], np.int64)
    r0 = np.empty(len(rows), np.int64); r1 = np.empty(len(rows), np.int64); ins = np.zeros(len(rows), bool)
    for hc in np.unique(ctgs):
        k = ctgs == hc
        r0[k], ins[k] = hap2ref(hc, x0[k], True); r1[k], _ = hap2ref(hc, x1[k] - 1, False)
    r1 += 1
    with gzip.open(f"{OUT}.{B}.truth.tsv.gz", "wt", compresslevel=4) as f:
        f.write("read\tset\thap\tcontig\tstart0\tend\tstrand\tlength\tin_insertion\tn_ct\tn_ga\tn_seqerr\tfrag_length\ttrim5\tadapter_remnant\tflag_adapter_remnant\tflag_trimmed_3p\n")
        for i, r in enumerate(rows):
            c, hap = r[1].rsplit("_h", 1)
            f.write(f"{TAG}_{i:08d}\t{r[0]}\t{hap}\t{c}\t{r0[i]}\t{r1[i]}\t{r[4]}\t{r[5]}\t{int(ins[i])}\t{r[6]}\t{r[7]}\t-1\t{r[8]}\t{r[9]}\t{r[10]}\t{int(r[10] > 0)}\t{r[11]}\n")
    print(PROF, B, "ART reads", n_art, "after AdapterRemoval", len(rows), "trimmed read not found in ART read", n_notfound, flush=True)
