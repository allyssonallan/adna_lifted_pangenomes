#!/usr/bin/env python3
"""Step 1. Site tables of the eight call sets (4 direct/native + 4 lifted), 24 primary libraries.
A site is a chrom:pos:ref:alt record with >=1 QC-passing genotype (column pass==1, the per-genotype QC of
12_call_variants.py / var_12_call_arms.py). Tier high = passes in >=2 primary libraries (the paper's definition).
Writes work/sites/<set>.sites.tsv.gz (aggregate counts only) and work/sites/<set>.carriers.tsv.gz
(site -> libraries with a passing genotype; needed to pick the reads to trace; WORK FILE ONLY, never a deliverable)."""
import sys, os
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from F_lib import *

OUT = f'{WORK}/sites'; os.makedirs(OUT, exist_ok=True)


def one(name):
    parts = []
    for ch in pd.read_csv(GT[name], sep='\t', usecols=['chrom', 'pos', 'ref', 'alt', 'sample', 'gt', 'pass'],
                          dtype={'chrom': str, 'ref': str, 'alt': str, 'sample': str, 'gt': str}, chunksize=2_000_000):
        parts.append(ch[(ch['pass'] == 1) & ch['sample'].isin(PRIMARY)])
    g = pd.concat(parts)
    g['key'] = key(g)
    g['het'] = g['gt'].isin(['0/1', '1/0']).astype(int)
    s = g.groupby('key', sort=False).agg(chrom=('chrom', 'first'), pos=('pos', 'first'), ref=('ref', 'first'),
                                         alt=('alt', 'first'), npass=('het', 'size'), nhet=('het', 'sum')).reset_index()
    s['tier'] = (s.npass >= 2).map({True: 'high', False: 'single'})
    s.to_csv(f'{OUT}/{name}.sites.tsv.gz', sep='\t', index=False)
    g.groupby('key')['sample'].apply(lambda x: ','.join(sorted(x))).rename('libs').reset_index() \
        .to_csv(f'{OUT}/{name}.carriers.tsv.gz', sep='\t', index=False)
    return name, len(s), int((s.tier == 'high').sum())


if __name__ == '__main__':
    with ProcessPoolExecutor(8) as ex:
        for name, n, h in ex.map(one, list(GT)):
            print(f'{name}\tsites_ge1={n}\thigh={h}', flush=True)
