#!/usr/bin/env python
"""Validation: depth derived from CIGAR blocks (cov_one.py) vs `samtools depth` (default: deletions not counted) and mosdepth
on a deduplicated BAM. Usage: cov_validate_depth.py <dedup.bam>"""
import sys, os, subprocess, io, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cov_lib import cigar_blocks
bam = sys.argv[1]
df = pd.read_csv(io.StringIO(subprocess.run(f"samtools view {bam} | cut -f3,4,6", shell=True, capture_output=True, text=True).stdout),
                 sep='\t', header=None, names=['c', 'pos', 'cig'], dtype={'c': str})
mine = {}
for c, p, cg in df.itertuples(index=False):
    for o, l in cigar_blocks(cg):
        for x in range(p - 1 + o, p - 1 + o + l): mine[(c, x + 1)] = mine.get((c, x + 1), 0) + 1
sd = pd.read_csv(io.StringIO(subprocess.run(f"samtools depth -Q 0 -q 0 {bam}", shell=True, capture_output=True, text=True).stdout),
                 sep='\t', header=None, names=['c', 'pos', 'd'], dtype={'c': str})
sd = sd[sd.d > 0]
st = {(c, p): d for c, p, d in sd.itertuples(index=False)}
print(os.path.basename(bam), 'reads', len(df), 'covered positions mine', len(mine), 'samtools depth', len(st),
      'aligned bases mine', sum(mine.values()), 'samtools', int(sd.d.sum()), 'identical', mine == st)
