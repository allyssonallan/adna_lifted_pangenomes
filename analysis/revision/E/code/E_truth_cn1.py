#!/usr/bin/env python3
"""Truth table + final FASTQ for CN1-origin gargammel reads (adapted from analysis/simulation/sim/22_garg_truth.py).
fragSim names: <contig>:<strand>:<start0>:<end>:<length> in CN1 coordinates (0-based half-open); exome windows are
named <contig>.w<window_start0>, so the window offset is added. The true interval of the trimmed read is recomputed
exactly as in 22_garg_truth.py (offset of the trimmed read inside the untrimmed ART read). No haplotype chain: the
source genome IS the CN1 reference used for mapping, so the truth is in CN1 coordinates directly.
Usage: E_truth_cn1.py <chain_dir> <profile> <out_prefix> <tag>"""
import sys, os, gzip, glob, subprocess
D, PROF, OUT, TAG = sys.argv[1:5]
jobs = sorted(set(int(os.path.basename(f).split(".j")[1].split(".")[0]) for f in glob.glob(f"{D}/{PROF}.j*.frag.fa")))
frag = {}
for j in jobs:
    P = f"{D}/{PROF}.j{j}"; names = {}
    for pre, fn in (("g", "gw"), ("e", "ex")):
        for n, l in enumerate(open(f"{P}.{fn}.names"), 1): names[f"{pre}{j}x{n}"] = l.rstrip("\n")
    with open(f"{P}.frag.fa") as fa, open(f"{P}.deam.fa") as fd:
        while True:
            h = fa.readline()
            if not h: break
            s = fa.readline().rstrip(); hd = fd.readline(); sd = fd.readline().rstrip()
            fid = h[1:].rstrip(); assert hd[1:].split()[0] == fid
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
B = "damaged"; idx = 0; n_art = n_nf = 0
out = subprocess.Popen(f"bgzip -@4 -c > {OUT}.fq.gz", shell=True, stdin=subprocess.PIPE)
tf = gzip.open(f"{OUT}.truth.tsv.gz", "wt", compresslevel=4)
tf.write("read\tset\tcontig\tstart0\tend\tstrand\tlength\tn_ct\tn_ga\tfrag_length\ttrim5\tadapter_remnant\tflag_trimmed_3p\n")
for j in jobs:
    P = f"{D}/{PROF}.j{j}.{B}"; art = {}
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
            if a < 0: n_nf += 1; a = 0
            st_, ctg, strand, hs_, he_, nct, nga = frag[fid]
            L = he_ - hs_; l = len(s); cov = min(a + l, L) - a
            if cov <= 0: continue
            x0, x1 = (hs_ + a, hs_ + a + cov) if strand == "+" else (he_ - a - cov, he_ - a)
            rem = a + l - L if a + l > L else 0
            tf.write(f"{TAG}_{idx:08d}\t{st_}\t{ctg}\t{x0}\t{x1}\t{strand}\t{l}\t{nct}\t{nga}\t{L}\t{a}\t{rem}\t{1 if a + l < L else 0}\n")
            out.stdin.write(f"@{TAG}_{idx:08d}\n{s}\n+\n{q}\n".encode()); idx += 1
out.stdin.close(); assert out.wait() == 0; tf.close()
print(PROF, "ART reads", n_art, "after AdapterRemoval", idx, "not found", n_nf, flush=True)
