#!/usr/bin/env python
"""Collect the per-BAM results (scratch/per_bam/*.npz) into tidy tables:
  out/cov_genome.tsv, out/cov_contigs.tsv, out/cov_strata.tsv, out/cov_cmrg_genes.tsv, out/cov_genes_by_build.tsv.gz
All breadth/depth statistics are computed on non-N reference bases."""
import sys, os, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cov_common import *
from cov_lib import Res
OUT = f'{W}/out' if not TEST else f'{W}/scratch/test/out'; os.makedirs(OUT, exist_ok=True)
libs = libraries(); POOLS = {'POOLED_primary24': [l for l in libs if not l.startswith('Brazil')],
                             'POOLED_exome23': [l for l in libs if l.startswith('Lindo')]}
units = libs + list(POOLS)
res = {b: Res(b, read_beds=False) for b in BUILDS}
SCOPES = {'genome_all_contigs': [0, 1, 2, 3, 4], 'primary_chr1-22_X_Y': [0, 1, 2], 'autosomes': [0], 'chrX': [1], 'chrY': [2],
          'chrM': [3], 'other_contigs': [4]}
def metrics(h, S, Q):
    D = np.arange(len(h), dtype=float); h = h.astype(float)
    n = int(h.sum()); o = dict(bp_ge1x=int(n - h[0]), bp_ge3x=int(h[3:].sum()), bp_ge10x=int(h[10:].sum()), aligned_bases_bp=int(round(float(S))))
    for k in (1, 3, 10): o[f'pct_ge{k}x'] = 100 * o[f'bp_ge{k}x'] / n if n else np.nan
    mean = S / n if n else np.nan; o['mean_depth_x'] = mean
    if n and S > 0:
        o['depth_cv'] = float(np.sqrt(max(Q / n - mean * mean, 0)) / mean)
        hs = h * D; cs = np.cumsum(hs); tot = cs[-1]
        o['depth_gini'] = float(1 - 2 * (h * (cs - hs / 2)).sum() / (n * tot))       # Lorenz curve from the histogram
        o['evenness_E'] = float((h * np.minimum(D, mean)).sum() / (n * mean))        # Mokry 2010 / Oexle 2016
    else:
        o['depth_cv'] = o['depth_gini'] = o['evenness_E'] = np.nan
    return o
def unit_info(u):
    if u in POOLS: return dict(library=u, library_group='pooled', analysis_set='pooled_' + u.split('_')[1])
    return dict(library=u, library_group=lib_group(u), analysis_set='sensitivity' if u.startswith('Brazil') else 'primary')
G, S_, C, K, GB = [], [], [], [], []
rd = {}        # (lib, arm) -> dict of read counts, for pooling
for u in units:
    for arm, (suffix, build, kind, src) in ARMS.items():
        r = res[build]; z = np.load(f'{W}/scratch/test/per_bam/{u}.{arm}.npz' if TEST and u in POOLS else f'{W}/scratch/per_bam/{u}.{arm}.npz')
        nC = len(r.masks); dmax = int(z['dmax']) if 'dmax' in z.files else 512; maxd = int(z['maxdepth'])
        H = np.zeros((len(CLASSES), nC, dmax), dtype=np.int64)
        ix = z['H_idx']; H[ix[:, 0], ix[:, 1], ix[:, 2]] = z['H_val']; sd = z['sumd']; sq = z['sumsq']
        if maxd >= dmax - 1: print('WARNING depth histogram clipped', u, arm, maxd, dmax, flush=True)
        assert (H.sum(2) == r.combo_bp).all()
        base = dict(unit_info(u), arm=arm, arm_kind=kind, coord_build=build, source_ref=src)
        bit = lambda name: ((r.masks >> r.bits.index(name)) & 1).astype(bool)
        nonN = bit('nonN')
        ctg = json.loads(str(z['contig_json']))
        if u in POOLS:
            reads = {}; rc = {}; pre = 0
            for l in POOLS[u]:
                a, b_, p_ = rd[(l, arm)]
                for k, v in a.items(): reads[k] = reads.get(k, 0) + v
                for k, v in b_.items(): rc[k] = rc.get(k, 0) + v
                pre += p_
        else:
            reads = json.loads(str(z['reads_json'])); rc = json.loads(str(z['readcount_json']))
            pre = int(json.loads(str(z['markdup_json']))['READ']); rd[(u, arm)] = (reads, rc, pre)
            assert sum(reads.values()) == int(z['n_dedup'])
        rcl = np.zeros(len(CLASSES), dtype=np.int64); acl = np.zeros(len(CLASSES), dtype=np.int64)
        for c in r.contigs:
            k = contig_class(c); rcl[k] += reads.get(c, 0); acl[k] += ctg.get(c, {}).get('aligned_bases', 0)
            C.append(dict(base, contig=c, contig_class=CLASSES[k], contig_bp=r.clen[c], contig_nonN_bp=r.nonN[c],
                          reads_dedup=reads.get(c, 0), **{x: ctg.get(c, {}).get(x, 0) for x in ('aligned_bases', 'bp_ge1x', 'bp_ge3x', 'bp_ge10x', 'max_depth')}))
        for sc, cl in SCOPES.items():
            h = H[cl][:, nonN].sum((0, 1)); m = metrics(h, sd[cl][:, nonN].sum(), sq[cl][:, nonN].sum())
            nrd = int(rcl[cl].sum())
            G.append(dict(base, scope=sc, reads_mapq25_before_dedup=pre if sc == 'genome_all_contigs' else np.nan, reads_dedup=nrd,
                          duplicate_fraction=1 - nrd / pre if sc == 'genome_all_contigs' and pre else np.nan,
                          ref_bp=int(H[cl].sum()), ref_nonN_bp=int(h.sum()), aligned_bases_incl_N_positions_bp=int(acl[cl].sum()),
                          **m, max_depth=maxd if sc == 'genome_all_contigs' else np.nan, depth_hist_clipped=maxd >= dmax - 1))
        cds = bit('cds')
        for s in r.bits[1:]:
            grp = 'strata' if os.path.exists(f'{PACK}/{build}/strata/{s}.bed') else 'extra'
            sel = bit(s)
            rows = [(grp, s, sel)]
            if grp == 'strata' and s != 'cds' and os.path.exists(f'{PACK}/{build}/strata_cds/cds_x_{s}.bed'):
                rows.append(('strata_cds', 'cds_x_' + s, sel & cds))
            for g_, name, sl in rows:
                bed_bp = int(r.combo_bp[:, sl].sum()); sl2 = sl & nonN
                h = H[:, sl2].sum((0, 1)); m = metrics(h, sd[:, sl2].sum(), sq[:, sl2].sum())
                S_.append(dict(base, region_set=g_, region=name, bed_bp=bed_bp, nonN_bp=int(h.sum()),
                               reads_overlapping=rc.get(f'{g_}|{name}', 0 if bed_bp == 0 or g_ != 'extra' or name == 'cmrg_gene_spans' else np.nan), **m))
        # genes
        g = z['gene']; bp = r.gene_bp
        gb = pd.DataFrame(dict(library=u, arm=arm, coord_build=build, gene=r.genes, cds_bp=bp, bp_ge1x=g[:, 0], bp_ge3x=g[:, 1],
                               bp_ge10x=g[:, 2], aligned_bases_bp=g[:, 3]))
        GB.append(gb)
        cm = r.cmrg; cg = z['cmrg']; gi = {n: i for i, n in enumerate(r.genes)}
        for j, row in cm.iterrows():
            K.append(dict(base, gene=row['name'], feature='gene_span', feature_bp=int(row.e - row.s), bp_ge1x=int(cg[j, 0]),
                          bp_ge3x=int(cg[j, 1]), bp_ge10x=int(cg[j, 2]), aligned_bases_bp=int(cg[j, 3])))
            i = gi.get(row['name'])
            if i is not None:
                K.append(dict(base, gene=row['name'], feature='cds', feature_bp=int(bp[i]), bp_ge1x=int(g[i, 0]), bp_ge3x=int(g[i, 1]),
                              bp_ge10x=int(g[i, 2]), aligned_bases_bp=int(g[i, 3])))
    print(u, flush=True)
FF = '%.10g'
def ints(df, cols):
    for c in cols: df[c] = df[c].round().astype('Int64')
    return df
G = ints(pd.DataFrame(G), ['reads_mapq25_before_dedup', 'max_depth']); G.to_csv(f'{OUT}/cov_genome.tsv', sep='\t', index=False, float_format=FF)
pd.DataFrame(C).to_csv(f'{OUT}/cov_contigs.tsv', sep='\t', index=False)
S_ = ints(pd.DataFrame(S_), ['reads_overlapping']); S_.to_csv(f'{OUT}/cov_strata.tsv', sep='\t', index=False, float_format=FF)
K = pd.DataFrame(K)
for k in (1, 3, 10): K[f'pct_ge{k}x'] = 100 * K[f'bp_ge{k}x'] / K.feature_bp
K['mean_depth_x'] = K.aligned_bases_bp / K.feature_bp
K.to_csv(f'{OUT}/cov_cmrg_genes.tsv', sep='\t', index=False, float_format=FF)
GB = pd.concat(GB, ignore_index=True)
GB['pct_ge1x'] = 100 * GB.bp_ge1x / GB.cds_bp; GB['mean_depth_x'] = GB.aligned_bases_bp / GB.cds_bp
GB.to_csv(f'{OUT}/cov_genes_by_build.tsv.gz', sep='\t', index=False, float_format=FF)
print('rows', len(G), len(S_), len(K), len(GB), 'max depth', G.max_depth.max())
