#!/usr/bin/env python
"""Pooled depth across libraries for one arm: per-base depth = sum of the per-library deduplicated depths
(blocks saved by cov_one.py); the same region statistics are then computed on the pooled depth.
Usage: cov_pool.py <arm> <primary24|exome23>"""
import sys, os, json, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cov_common import *
from cov_lib import *
arm, grp = sys.argv[1:3]
build = ARMS[arm][1]
libs = [l for l in libraries() if not l.startswith('Brazil') and (grp == 'primary24' or l != 'Enoque65')]
assert TEST or len(libs) == {'primary24': 24, 'exome23': 23}[grp]
res = Res(build, read_beds=False); acc = Accum(res); t0 = time.time()
z = [loadz_direct(f'{W}/scratch/blocks/{l}.{arm}.npz') for l in libs]
for c in res.contigs:
    L = res.clen[c]; d = np.zeros(L + 1, dtype=np.int32); any_ = False
    for x in z:
        if c + '|s' in x.files:
            bs = x[c + '|s'].astype(np.int64); be = bs + x[c + '|l']
            depth_from_blocks(L, bs, be, acc=d); any_ = True
    if not any_: acc.contig[c] = dict(bp_ge1x=0, bp_ge3x=0, bp_ge10x=0, aligned_bases=0, max_depth=0); continue
    np.cumsum(d, out=d); acc.add_contig(c, d[:L])
acc.finalize()
out = f'{W}/scratch/per_bam/POOLED_{grp}.{arm}.npz' if not TEST else f'{W}/scratch/test/per_bam/POOLED_{grp}.{arm}.npz'
os.makedirs(os.path.dirname(out), exist_ok=True)
acc.save(out, libs_json=json.dumps(libs))
print(arm, grp, 'done', round(time.time() - t0), 's', flush=True)
