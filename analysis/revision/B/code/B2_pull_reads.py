#!/usr/bin/env python3
"""B2 step 1 for one primary library: reads with MAPQ>=25 in all four original references (hs37d5, grch38, chm13,
cn1; from the extract.py arrays of the full-run BAMs) are pulled from the library's trimmed FASTQ
(full/trim/<S>.trim.fq.gz, the exact input of the full-run mapping) for mapping to YAO and HG002. Because the
six-reference shared set is a subset of this set and bwa aln/samse treat reads independently, this is exact.
Read names are matched by the same 64-bit BLAKE2b hash as extract.py.
Usage: B2_pull_reads.py <arr_dir> <sample> <trim.fq.gz> <out.fq.gz>"""
import sys, os, hashlib, subprocess, numpy as np
A, S, FQ, OUT = sys.argv[1:5]
E = "/home/test1/.claude-science/conda/envs/leviosam/bin"
def conf(arm):
    hs = []
    for g in range(6):
        z = np.load(f"{A}/{S}.{arm}.{g}.npz"); hs.append(z["h"][z["mq"] >= 25])
    return np.unique(np.concatenate(hs))
sh = conf("hs37d5")
for r in ("grch38", "chm13", "cn1"): sh = np.intersect1d(sh, conf(r), assume_unique=True)
b2 = hashlib.blake2b
src = subprocess.Popen([f"{E}/pigz", "-dc", "-p", "4", FQ], stdout=subprocess.PIPE, bufsize=1 << 24)
dst = subprocess.Popen(f"{E}/pigz -p 8 > {OUT}.tmp", shell=True, stdin=subprocess.PIPE, bufsize=1 << 24)
inp = src.stdout; n = kept = 0
while True:
    recs = []
    for _ in range(1_000_000):
        h = inp.readline()
        if not h: break
        recs.append((h, inp.readline(), inp.readline(), inp.readline()))
    if not recs: break
    hv = np.fromiter((int.from_bytes(b2(r[0][1:].split()[0], digest_size=8).digest(), "little") for r in recs), dtype=np.uint64, count=len(recs))
    i = np.searchsorted(sh, hv); i[i >= len(sh)] = 0
    m = sh[i] == hv
    dst.stdin.write(b"".join(b"".join(recs[j]) for j in np.flatnonzero(m)))
    n += len(recs); kept += int(m.sum())
dst.stdin.close(); dst.wait(); src.wait()
assert src.returncode == 0 and dst.returncode == 0
assert kept == len(sh), (kept, len(sh))
os.replace(OUT + ".tmp", OUT)
open(OUT + ".done", "w").write(f"{S}\ttrimmed_reads={n}\tshared4={len(sh)}\tpulled={kept}\n")
print(S, n, len(sh), kept, flush=True)
