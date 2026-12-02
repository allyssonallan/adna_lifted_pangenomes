#!/usr/bin/env python3
"""Inputs for gargammel fragSim from the personalised diploid genome.
 1. <out>.diploid.fa : every hs37d5 contig except NC_007605, twice (suffix _h1 / _h2); contigs with donor variants come
    from the bcftools-consensus haplotypes, the others (MT, GL*, hs37d5 decoy) are copied unchanged.
 2. <out>.exome_windows.fa : CDS +/- PAD bp windows (merged) cut from each haplotype, for the capture-like read set.
    Window name = <contig>_h<hap>.w<0-based start on the haplotype>.
Usage: 20_make_diploid_fasta.py <genome_dir> <sample> <hs37d5.fa> <cds.bed> <out_prefix> [pad=100]
"""
import sys, os, subprocess
import numpy as np
GD, S, REF, CDS, OUT = sys.argv[1:6]; PAD = int(sys.argv[6]) if len(sys.argv) > 6 else 100
def read_chain(path):
    rs, hs, sz = [], [], []; r = h = 0
    for l in open(path):
        p = l.split()
        if not p: continue
        if p[0] == "chain": r, h = int(p[5]), int(p[10]); continue
        n = int(p[0]); rs.append(r); hs.append(h); sz.append(n); r += n; h += n
        if len(p) == 3: r += int(p[1]); h += int(p[2])
    return np.array(rs), np.array(hs), np.array(sz)
def ref2hap(rs, hs, sz, x):
    i = np.clip(np.searchsorted(rs, x, "right") - 1, 0, len(rs) - 1)
    return hs[i] + np.minimum(x - rs[i], sz[i])
cds = {}
for l in open(CDS):
    p = l.split("\t"); cds.setdefault(p[0], []).append((int(p[1]), int(p[2])))
fai = [(l.split()[0], int(l.split()[1])) for l in open(REF + ".fai") if l.split()[0] != "NC_007605"]
fo = open(OUT + ".diploid.fa", "w"); fw = open(OUT + ".exome_windows.fa", "w"); nwin = 0; wbp = 0
for hap in (1, 2):
    for c, n in fai:
        fa = f"{GD}/{S}.chr{c}.h{hap}.fa"
        if os.path.exists(fa):
            raw = open(fa).read(); rs, hs, sz = read_chain(f"{GD}/{S}.chr{c}.h{hap}.chain")
        else:
            raw = subprocess.run(["samtools", "faidx", REF, c], capture_output=True, text=True).stdout
            rs = hs = np.array([0]); sz = np.array([n])
        seq = raw[raw.index("\n") + 1:].replace("\n", "").upper()
        fo.write(f">{c}_h{hap}\n")
        for i in range(0, len(seq), 60): fo.write(seq[i:i + 60] + "\n")
        if c in cds:
            iv = np.array(sorted(cds[c]))
            a = np.maximum(ref2hap(rs, hs, sz, iv[:, 0]) - PAD, 0); b = np.minimum(ref2hap(rs, hs, sz, iv[:, 1] - 1) + 1 + PAD, len(seq))
            ms, me = a[0], b[0]; merged = []
            for x, y in zip(a[1:], b[1:]):
                if x <= me: me = max(me, y)
                else: merged.append((ms, me)); ms, me = x, y
            merged.append((ms, me))
            for x, y in merged:
                fw.write(f">{c}_h{hap}.w{x}\n{seq[x:y]}\n"); nwin += 1; wbp += y - x
    print("haplotype", hap, "written", flush=True)
fo.close(); fw.close()
subprocess.run(["samtools", "faidx", OUT + ".diploid.fa"], check=True); subprocess.run(["samtools", "faidx", OUT + ".exome_windows.fa"], check=True)
print("windows", nwin, "bp", wbp)
