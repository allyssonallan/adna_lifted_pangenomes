#!/usr/bin/env python3
"""Step 4. Paralogue presence from assembly alignment.

For every private site, the 201-bp window centred on the site (site +-100 bp) is cut from the calling reference and
aligned to each of the four assemblies (minimap2 2.28, -c -x sr -N 1000 -p 0.3 --secondary=yes). A copy is an alignment
covering >= 80% of the window at >= 95% identity (matching bases / alignment block length, PAF columns 10/11);
overlapping alignments on the same strand within 100 bp are one copy. Copy counts are also kept at >= 90% identity
(sensitivity). The copy loci are kept (work/copies_loci.tsv.gz) to recognise reads that move to a second copy.

Paralogue class of a private site on reference R (copies c_R on R, c_O on the other three; first rule that applies):
  copy_missing_in_calling_ref   c_R < max(c_O): another assembly carries an extra copy that R lacks or has
                                collapsed (the CFH/CFHR1 and KRT14/KRT16P6 pattern on CHM13)
  sequence_absent_elsewhere     c_O = 0 on >= 1 other assembly (the window has no >=95% copy there)
  extra_copy_in_calling_ref     c_R > max(c_O) >= 1
  multicopy_all                 c_R = max(c_O) >= 2 (duplicated in every assembly)
  single_copy_all               every assembly 1 copy
  unresolved                    c_R = 0 (window contains masked/N sequence or does not realign to itself)"""
import sys, os, io
import pandas as pd, numpy as np, pysam
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from F_lib import *

OUT = f'{WORK}/copies'; os.makedirs(OUT, exist_ok=True)
HALF = 100


def windows(P):
    with open(f'{OUT}/windows.fa', 'w') as fo:
        for R, g in P.groupby('calling_reference'):
            f = pysam.FastaFile(FA[R]); L = dict(zip(f.references, f.lengths))
            for sid, c, p in zip(g.site_id, g.chrom, g.pos):
                s0, s1 = max(0, p - 1 - HALF), min(L[c], p + HALF)
                fo.write(f'>{sid}\n{f.fetch(c, s0, s1).upper()}\n')


def run_mm(T):
    paf = f'{OUT}/windows.{T}.paf'
    if not os.path.exists(paf + '.done'):
        sh(f'minimap2 -t 48 -c -x sr -N 1000 -p 0.3 --secondary=yes {FA[T]} {OUT}/windows.fa > {paf} 2> {OUT}/mm.{T}.log && touch {paf}.done')
    return paf


def parse(paf, T):
    cols = ['q', 'qlen', 'qs', 'qe', 'strand', 't', 'tlen', 'ts', 'te', 'match', 'blk', 'mapq']
    d = pd.read_csv(paf, sep='\t', header=None, usecols=range(12), names=cols, dtype={'q': str, 't': str})
    d['ident'] = d.match / d.blk; d['cov'] = (d.qe - d.qs) / d.qlen
    d = d[d['cov'] >= 0.8].copy(); d['assembly'] = T
    return d


def collapse(d):
    """merge overlapping hits (same window, contig, strand, within 100 bp) into loci"""
    d = d.sort_values(['q', 't', 'strand', 'ts'])
    out = []
    for (q, t, s), g in d.groupby(['q', 't', 'strand'], sort=False):
        cur = None
        for r in g.itertuples():
            if cur and r.ts <= cur[1] + 100:
                cur = [cur[0], max(cur[1], r.te), max(cur[2], r.ident)]
            else:
                if cur: out.append((q, t, s) + tuple(cur))
                cur = [r.ts, r.te, r.ident]
        out.append((q, t, s) + tuple(cur))
    return pd.DataFrame(out, columns=['site_id', 'contig', 'strand', 'start', 'end', 'ident'])


def classify(cR, cO):
    if cR == 0:
        return 'unresolved'
    if cR < max(cO):
        return 'copy_missing_in_calling_ref'
    if min(cO) == 0:
        return 'sequence_absent_elsewhere'
    if cR > max(cO):
        return 'extra_copy_in_calling_ref'
    if cR >= 2:
        return 'multicopy_all'
    return 'single_copy_all'


if __name__ == '__main__':
    P = pd.read_csv(f'{WORK}/private_sites.tsv.gz', sep='\t', dtype={'chrom': str})
    P['site_id'] = P.calling_reference + '|' + P.key
    if not os.path.exists(f'{OUT}/windows.fa'):
        windows(P)
    loci = []
    for T in REFS:
        d = parse(run_mm(T), T)
        for thr in (0.95, 0.90):
            L = collapse(d[d.ident >= thr]); L['assembly'] = T; L['min_identity'] = thr
            loci.append(L)
        print(T, 'done', flush=True)
    L = pd.concat(loci, ignore_index=True)
    L.to_csv(f'{OUT}/copies_loci.tsv.gz', sep='\t', index=False)
    n = L.groupby(['site_id', 'min_identity', 'assembly']).size().unstack(fill_value=0).reindex(columns=REFS, fill_value=0)
    res = P[['site_id', 'calling_reference']].copy()
    for thr, tag in ((0.95, ''), (0.90, '_id90')):
        m = n.xs(thr, level='min_identity').reindex(res.site_id).fillna(0).astype(int)
        for T in REFS:
            res[f'copies_{T}{tag}'] = m[T].values
        res[f'paralogue_class{tag}'] = [classify(r[f'copies_{R}{tag}'], [r[f'copies_{O}{tag}'] for O in REFS if O != R])
                                        for R, (_, r) in zip(res.calling_reference, res.iterrows())]
    res.to_csv(f'{OUT}/copies.tsv.gz', sep='\t', index=False)
    print(res.groupby(['calling_reference', 'paralogue_class']).size().to_string())
