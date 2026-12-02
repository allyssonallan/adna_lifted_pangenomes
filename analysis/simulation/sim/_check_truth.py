#!/usr/bin/env python3
"""Sanity check of a truth table: compare the first N reads with hs37d5 at their true interval.
Usage: _check_truth.py <reads.fq.gz> <truth.tsv.gz> <hs37d5.fa> [N=3000]"""
import sys, gzip, subprocess, collections
fq, tr, ref = sys.argv[1:4]; N = int(sys.argv[4]) if len(sys.argv) > 4 else 3000
comp = str.maketrans("ACGTN", "TGCAN")
reads = {}
with gzip.open(fq, "rt") as f:
    for i, l in enumerate(f):
        if i % 4 == 0: name = l[1:].strip()
        elif i % 4 == 1: reads[name] = l.strip()
        if len(reads) > N: break
t = gzip.open(tr, "rt"); hdr = t.readline().rstrip("\n").split("\t")
regs, meta = [], []
for l in t:
    d = dict(zip(hdr, l.rstrip("\n").split("\t")))
    if d["read"] not in reads: break
    regs.append(f"{d['contig']}:{int(d['start0'])+1}-{d['end']}"); meta.append(d)
    if len(regs) >= N: break
open("/dev/shm/_regs.txt", "w").write("\n".join(regs) + "\n")
out = subprocess.run(["samtools", "faidx", ref, "-r", "/dev/shm/_regs.txt"], capture_output=True, text=True).stdout.split(">")[1:]
dist = collections.Counter(); lenmis = 0; by = collections.defaultdict(list)
for rec, d in zip(out, meta):
    s = "".join(rec.split("\n")[1:]).upper(); r = reads[d["read"]]
    if d["strand"] == "-": r = r.translate(comp)[::-1]
    if len(s) != len(r):
        lenmis += 1; continue
    mm = sum(a != b for a, b in zip(s, r)); dist[min(mm, 6)] += 1; by[d["set"]].append(mm / len(r))
print("reads checked", len(meta), "| length differs from true interval (indel in donor/ART or adapter remnant):", lenmis)
print("mismatches vs hs37d5 at the true interval (capped at 6):", sorted(dist.items()))
for k, v in by.items(): print(" set", k, "n", len(v), "mean mismatch rate", round(sum(v) / len(v), 5))
