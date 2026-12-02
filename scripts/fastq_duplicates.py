#!/usr/bin/env python3
"""Duplicate check across all FASTQs in a tree: Jaccard overlap of read-sequence fingerprints
(first 20,000 reads and 20,000 reads from read 1,000,000). Pairs with overlap >= 0.05 are reported;
>= 0.5 in both windows = duplicate. Usage: fastq_duplicates.py <root> <out.tsv> [workers]"""
import concurrent.futures as cf
import glob
import gzip
import itertools
import os
import sys

import pandas as pd


def fp(path):
    a, b, n = set(), set(), 0
    with gzip.open(path, "rt") as f:
        for i, rec in enumerate(itertools.zip_longest(*[f] * 4)):
            if rec[1] is None:
                break
            s = rec[1].strip()
            if i < 20000:
                a.add(s)
            elif 1000000 <= i < 1020000:
                b.add(s)
            elif i >= 1020000:
                break
            n = i + 1
    return path, a, b, n


root, out = sys.argv[1], sys.argv[2]
w = int(sys.argv[3]) if len(sys.argv) > 3 else 48
paths = sorted(glob.glob(f"{root}/**/*.fastq.gz", recursive=True))
res = {}
with cf.ProcessPoolExecutor(w) as ex:
    for p, a, b, n in ex.map(fp, paths):
        res[p] = (a, b, n)
rows = []
ps = list(res)
for i in range(len(ps)):
    for j in range(i + 1, len(ps)):
        a1, b1, _ = res[ps[i]]; a2, b2, _ = res[ps[j]]
        j1 = len(a1 & a2) / max(1, len(a1 | a2))
        j2 = (len(b1 & b2) / max(1, len(b1 | b2))) if (b1 and b2) else None
        if j1 >= 0.05 or (j2 or 0) >= 0.05:
            rows.append({"file_a": os.path.relpath(ps[i], root), "file_b": os.path.relpath(ps[j], root),
                         "jaccard_first20k": round(j1, 4), "jaccard_at_1M": None if j2 is None else round(j2, 4),
                         "duplicate": j1 >= 0.5 and (j2 is None or j2 >= 0.5)})
df = pd.DataFrame(rows, columns=["file_a", "file_b", "jaccard_first20k", "jaccard_at_1M", "duplicate"])
df.to_csv(out, sep="\t", index=False)
print(f"{len(paths)} files scanned; {len(df)} pairs with overlap >= 0.05; duplicates: {int(df.duplicate.sum()) if len(df) else 0}")
print(df.to_string())
