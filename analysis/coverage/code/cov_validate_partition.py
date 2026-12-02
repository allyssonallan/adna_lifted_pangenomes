#!/usr/bin/env python
"""Check: CDS = (CDS in alldifficult) + (CDS in notdifficult) + (CDS outside both GIAB union strata).
The two union strata do not overlap and do not cover chrM or the masked part of chrY, so the third term is not zero."""
import sys, os, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cov_common import *
s = pd.read_csv(f'{W}/out/cov_strata.tsv', sep='\t')
t = s.pivot_table(index=['library', 'arm', 'coord_build'], columns='region', values='bp_ge1x').reset_index()
t['resid'] = t['cds'] - t['cds_x_alldifficult'] - t['cds_x_notdifficult']
ok = n = worst = 0
for b in ['hs37d5', 'grch38', 'chm13']:
    m = json.load(open(f'{RES}/{b}/meta.json')); masks = np.load(f'{RES}/{b}/combo_masks.npy'); bp = np.load(f'{RES}/{b}/combo_bp.npy')
    bit = lambda x: ((masks >> m['bits'].index(x)) & 1).astype(bool)
    sel = bit('cds') & ~bit('alldifficult') & ~bit('notdifficult'); seln = sel & bit('nonN')
    print(b, 'CDS bp outside both strata by contig class:', dict(zip(CLASSES, bp[:, sel].sum(1).tolist())), '| bp in both strata:', int(bp[:, bit('alldifficult') & bit('notdifficult')].sum()))
    for _, r in t[t.coord_build == b].iterrows():
        if r.library.startswith('POOLED'): continue
        z = np.load(f'{W}/scratch/per_bam/{r.library}.{r.arm}.npz'); ix = z['H_idx']; v = z['H_val']
        cov = int(v[seln[ix[:, 1]] & (ix[:, 2] >= 1)].sum()); n += 1; ok += cov == int(r.resid); worst = max(worst, int(r.resid))
print('library x arm checked', n, '| residual == CDS bases >=1x outside both strata:', ok, '| largest residual bp', worst)
