#!/usr/bin/env python3
"""Hashed read names (64-bit BLAKE2b, as review_checks/code/extract.py) of a levioSAM2 committed BAM:
h_all = every committed read; h_conf = committed, primary, mapped, MAPQ>=25, on chr1-22/X/Y (with or without 'chr').
Usage: C08b_hash_committed.py <committed.bam> <out.npz> [threads]"""
import sys, hashlib, array, numpy as np, pysam
bam, out = sys.argv[1], sys.argv[2]; th = int(sys.argv[3]) if len(sys.argv) > 3 else 4
NUC = set([str(i) for i in range(1, 23)] + ["X", "Y"])
A = array.array("Q"); Cf = array.array("Q"); b2 = hashlib.blake2b
with pysam.AlignmentFile(bam, threads=th) as f:
    nuc = [r.replace("chr", "") in NUC for r in f.references]
    for r in f.fetch(until_eof=True):
        fl = r.flag
        if fl & 0x900: continue
        h = int.from_bytes(b2(r.query_name.encode(), digest_size=8).digest(), "little")
        A.append(h)
        if not (fl & 4) and r.mapping_quality >= 25 and nuc[r.reference_id]: Cf.append(h)
np.savez(out + ".tmp.npz", h_all=np.unique(np.frombuffer(A, np.uint64)), h_conf=np.unique(np.frombuffer(Cf, np.uint64)))
import os; os.replace(out + ".tmp.npz", out); print(bam, len(A), len(Cf))
