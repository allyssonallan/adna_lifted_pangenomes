#!/usr/bin/env python3
"""Task 2: restrict the per-genotype QC tables of the six variant arms (var_12_call_arms.py output) to transversion
SNVs (ref/alt single bases, not A<->G or C<->T). All other columns unchanged; the QC pass flag is the original one.
Usage: G10_tv_filter.py <src_ws> <dst_ws> <arm>"""
import sys, gzip, os
src, dst, arm = sys.argv[1:4]
TS = {('A','G'),('G','A'),('C','T'),('T','C')}
os.makedirs(f'{dst}/vc/{arm}', exist_ok=True)
n = k = 0
with gzip.open(f'{src}/vc/{arm}/{arm}.genotypes.filtered.tsv.gz', 'rt') as f, gzip.open(f'{dst}/vc/{arm}/{arm}.genotypes.filtered.tsv.gz', 'wt', compresslevel=3) as o:
    h = f.readline(); o.write(h); c = h.rstrip('\n').split('\t'); ir, ia = c.index('ref'), c.index('alt')
    for l in f:
        p = l.split('\t', max(ir, ia) + 1); r, a = p[ir], p[ia]; n += 1
        if len(r) == 1 and len(a) == 1 and (r, a) not in TS and r in 'ACGT' and a in 'ACGT':
            o.write(l); k += 1
os.symlink(f'{src}/vc/{arm}/{arm}.median_depth.tsv', f'{dst}/vc/{arm}/{arm}.median_depth.tsv') if not os.path.exists(f'{dst}/vc/{arm}/{arm}.median_depth.tsv') else None
print(arm, 'genotype rows', n, 'transversion rows kept', k)
