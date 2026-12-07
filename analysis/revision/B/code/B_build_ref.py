#!/usr/bin/env python3
"""Build a B2 reference FASTA as the project's CN1/CHM13 references were built: chr1-22, chrX, chrY named chr*,
chrM replaced by rCRS (taken from the project's chm13v2.0_maskedY_rCRS.fa, NC_012920.1), other sequences dropped,
optional hard-masking of chrY intervals (PARs) given as BED. 60-column lines.
Usage: B_build_ref.py <in.fa.gz> <out.fa> <map: src=dst,src=dst,...> [mask.bed]"""
import sys, gzip, pysam
src, out, mp = sys.argv[1], sys.argv[2], sys.argv[3]
mask = sys.argv[4] if len(sys.argv) > 4 else None
M = dict(x.split("=") for x in mp.split(","))
RCRS = "/home/test1/adna_clinical/leviosam2_experiments/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa"
iv = {}
if mask:
    for l in open(mask):
        c, s, e = l.split()[:3]; iv.setdefault(c, []).append((int(s), int(e)))
seqs = {}
name = None; buf = []
with gzip.open(src, "rt") as f:
    for l in f:
        if l.startswith(">"):
            if name in M: seqs[M[name]] = "".join(buf)
            name = l[1:].split()[0]; buf = []
        else:
            if name in M: buf.append(l.strip())
    if name in M: seqs[M[name]] = "".join(buf)
seqs["chrM"] = pysam.FastaFile(RCRS).fetch("chrM")
order = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
missing = [c for c in order if c not in seqs]
assert not missing, missing
with open(out, "w") as o:
    for c in order:
        s = seqs[c]
        if c in iv:
            s = list(s)
            for a, b in iv[c]:
                s[a:b] = "N" * (b - a)
            s = "".join(s)
        o.write(f">{c}\n")
        for i in range(0, len(s), 60): o.write(s[i:i+60] + "\n")
        print(c, len(s), sum(1 for ch in s if ch in "Nn"), file=sys.stderr)
