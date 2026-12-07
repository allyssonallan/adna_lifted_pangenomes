#!/usr/bin/env python3
"""Primary placement of every simulated read in one BAM: contig, POS (0-based first aligned base), MAPQ; -1 = unmapped/absent.
Usage: E_bam_extract.py <bam> <n_reads> <out.npz>"""
import sys, numpy as np, pysam
B, N, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3]
ctg = np.full(N, -1, np.int32); pos = np.full(N, -1, np.int64); mq = np.full(N, -1, np.int16)
with pysam.AlignmentFile(B, threads=4) as f:
    refs = list(f.references)
    for r in f.fetch(until_eof=True):
        if r.flag & 0x900: continue
        i = int(r.query_name.rsplit("_", 1)[1])
        if r.is_unmapped: continue
        ctg[i] = r.reference_id; pos[i] = r.reference_start; mq[i] = r.mapping_quality
import os
np.savez(OUT + ".partial.npz", ctg=ctg, pos=pos, mq=mq, names=np.array(refs, dtype=object))
os.replace(OUT + ".partial.npz", OUT)
print(B, "mapped", int((ctg >= 0).sum()), "of", N)
