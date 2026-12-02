#!/usr/bin/env python
"""Paired statistics and ranked gain/loss tables from the tidy coverage tables.
  out/cov_paired_stats.tsv        per comparison x region x metric x library group
  out/cov_gene_gain_loss.tsv.gz   per comparison x gene (CDS): pooled-24 values, per-library gain/loss counts, Wilcoxon, BH
  out/cov_gene_gain_loss_per_library.tsv.gz  per library x comparison x gene rows with a non-zero difference
  out/cov_top_gains_losses.tsv    ranked genes / CMRG genes / strata with the largest gains and losses
"""
import sys, os, numpy as np, pandas as pd
from scipy.stats import wilcoxon
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cov_common import *
OUT = f'{W}/out' if not TEST else f'{W}/scratch/test/out'; NBOOT = 10000; SEED = 20261201
libs = libraries(); prim = [l for l in libs if not l.startswith('Brazil')]; exo = [l for l in prim if l != 'Enoque65']
GROUPS = {'primary24': prim, 'exome23': exo, 'shotgun_Enoque65': ['Enoque65'], 'sensitivity_Brazil2': ['Brazil2'],
          'sensitivity_Brazil12': ['Brazil12']}
GROUPS = {k: [l for l in v if l in libs] for k, v in GROUPS.items()}; GROUPS = {k: v for k, v in GROUPS.items() if v}
# (test arm, reference arm, coordinate mode)
SAME = [('chm13_to_hs37d5', 'hs37d5'), ('cn1_to_hs37d5', 'hs37d5'), ('chm13_to_grch38', 'grch38'), ('cn1_to_grch38', 'grch38'),
        ('cn1_to_hs37d5', 'chm13_to_hs37d5'), ('cn1_to_grch38', 'chm13_to_grch38')]
CROSS = [('grch38', 'hs37d5'), ('chm13', 'hs37d5'), ('cn1', 'hs37d5'), ('chm13', 'grch38'), ('cn1', 'grch38'), ('cn1', 'chm13')]
METRICS = ['reads', 'aligned_bases_bp', 'bp_ge1x', 'bp_ge3x', 'bp_ge10x', 'pct_ge1x', 'pct_ge3x', 'pct_ge10x', 'mean_depth_x',
           'depth_cv', 'depth_gini', 'evenness_E']
_idx = {}
def boot_ci(d):
    n = len(d)
    if n < 2: return np.nan, np.nan
    if n not in _idx: _idx[n] = np.random.default_rng(SEED).integers(0, n, (NBOOT, n))
    m = np.median(d[_idx[n]], axis=1)
    return tuple(np.percentile(m, [2.5, 97.5]))
def wil(d):
    d = d[np.isfinite(d)]
    if len(d) < 2 or not np.any(d != 0): return np.nan
    return float(wilcoxon(d, zero_method='wilcox', alternative='two-sided').pvalue)
def paired(t, r):
    """t, r: arrays (same libraries). Returns the statistics dict."""
    ok = np.isfinite(t) & np.isfinite(r); t = t[ok]; r = r[ok]; d = t - r; n = len(d)
    if n == 0: return None
    lo, hi = boot_ci(d)
    rel = np.where(r != 0, 100 * d / np.where(r != 0, r, 1), np.nan); relf = rel[np.isfinite(rel)]
    rlo, rhi = boot_ci(relf) if len(relf) == n else (np.nan, np.nan)
    return dict(n_libraries=n, median_test=np.median(t), median_ref=np.median(r), median_diff=np.median(d), diff_ci95_low=lo,
                diff_ci95_high=hi, mean_diff=d.mean(), median_rel_diff_pct=np.median(relf) if len(relf) else np.nan,
                rel_ci95_low=rlo, rel_ci95_high=rhi, wilcoxon_p=wil(d), n_gain=int((d > 0).sum()), n_loss=int((d < 0).sum()),
                n_tie=int((d == 0).sum()))
def bh(p):
    p = np.asarray(p, float); q = np.full(len(p), np.nan); ok = np.isfinite(p); x = p[ok]
    if len(x):
        o = np.argsort(x); r = x[o] * len(x) / np.arange(1, len(x) + 1); r = np.minimum.accumulate(r[::-1])[::-1]
        y = np.empty(len(x)); y[o] = np.minimum(r, 1); q[ok] = y
    return q
# ---------------- region-level metrics in long form
g = pd.read_csv(f'{OUT}/cov_genome.tsv', sep='\t'); s = pd.read_csv(f'{OUT}/cov_strata.tsv', sep='\t')
g = g.assign(region_set='genome', region=g.scope, reads=g.reads_dedup); s = s.assign(reads=s.reads_overlapping)
M = pd.concat([g[['library', 'arm', 'region_set', 'region'] + METRICS], s[['library', 'arm', 'region_set', 'region'] + METRICS]])
M = M[M.library.isin(libs)]
# gene-name-matched CDS sums for cross-build comparisons
gb = pd.read_csv(f'{OUT}/cov_genes_by_build.tsv.gz', sep='\t')
gb['gene'] = gb.gene.astype(str)
direct = gb[gb.arm.isin(BUILDS)]
cdsbp = {b: direct[(direct.arm == b) & (direct.library == libs[0])].set_index('gene').cds_bp for b in BUILDS}
def matched(a, b, strict):
    common = cdsbp[a].index.intersection(cdsbp[b].index)
    if strict:
        x = cdsbp[a][common]; y = cdsbp[b][common]; common = common[(abs(x - y) / np.maximum(x, y) <= 0.01).values]
    return common
rows = []
def add(test, ref, mode, rs, region, metric, T, Rf, extra=None):
    for gname, gl in GROUPS.items():
        t = T.reindex(gl).values.astype(float); r = Rf.reindex(gl).values.astype(float)
        st = paired(t, r)
        if st is None: continue
        rows.append(dict(test_arm=test, ref_arm=ref, coordinate_mode=mode, region_set=rs, region=region, metric=metric,
                         library_group=gname, **st, **(extra or {})))
Mi = M.set_index(['arm', 'region_set', 'region', 'library']).sort_index()
for (test, ref), mode in [(c, 'same_coordinates') for c in SAME] + [(c, 'cross_build_same_region_name') for c in CROSS]:
    regs = sorted(set(Mi.loc[test].index.droplevel(2)) & set(Mi.loc[ref].index.droplevel(2)))
    for rs, region in regs:
        A = Mi.loc[(test, rs, region)]; B = Mi.loc[(ref, rs, region)]
        for m in METRICS:
            if m == 'reads' and A[m].isna().all(): continue
            add(test, ref, mode, rs, region, m, A[m], B[m])
for test, ref in CROSS:
    for strict in (False, True):
        common = matched(test, ref, strict)
        tot = {}
        for arm in (test, ref):
            x = direct[(direct.arm == arm) & direct.gene.isin(common)].groupby('library')[['cds_bp', 'bp_ge1x', 'bp_ge3x', 'bp_ge10x', 'aligned_bases_bp']].sum()
            for k in (1, 3, 10): x[f'pct_ge{k}x'] = 100 * x[f'bp_ge{k}x'] / x.cds_bp
            x['mean_depth_x'] = x.aligned_bases_bp / x.cds_bp; tot[arm] = x
        name = 'cds_genes_matched_by_name' + ('_cdslen_within1pct' if strict else '')
        for m in ['aligned_bases_bp', 'bp_ge1x', 'bp_ge3x', 'bp_ge10x', 'pct_ge1x', 'pct_ge3x', 'pct_ge10x', 'mean_depth_x']:
            add(test, ref, 'cross_build_gene_matched', 'gene_matched_cds', name, m, tot[test][m], tot[ref][m],
                dict(n_genes_matched=len(common), matched_cds_bp_test=int(cdsbp[test][common].sum()), matched_cds_bp_ref=int(cdsbp[ref][common].sum())))
P = pd.DataFrame(rows)
P['wilcoxon_p_bh'] = np.nan
for _, ix in P.groupby(['test_arm', 'ref_arm', 'library_group', 'coordinate_mode']).indices.items():
    P.loc[P.index[ix], 'wilcoxon_p_bh'] = bh(P.wilcoxon_p.values[ix])
P.to_csv(f'{OUT}/cov_paired_stats.tsv', sep='\t', index=False, float_format='%.10g')
print('paired stats rows', len(P), flush=True)
# ---------------- gene-level gain / loss (CDS, by gene name)
wide = {}
for arm in ARMS:
    x = gb[gb.arm == arm]
    wide[arm] = {c: x.pivot(index='gene', columns='library', values=c) for c in ('bp_ge1x', 'bp_ge3x', 'bp_ge10x', 'aligned_bases_bp')}
    wide[arm]['cds_bp'] = x[x.library == libs[0]].set_index('gene').cds_bp
GG = []; PL = []
for (test, ref), mode in [(c, 'same_coordinates') for c in SAME] + [(c, 'cross_build_gene_name') for c in CROSS]:
    A, B = wide[test], wide[ref]; genes = A['cds_bp'].index.intersection(B['cds_bp'].index)
    ca = A['cds_bp'][genes].values; cb = B['cds_bp'][genes].values
    o = pd.DataFrame(dict(test_arm=test, ref_arm=ref, coordinate_mode=mode, gene=genes, cds_bp_test=ca, cds_bp_ref=cb,
                          cds_len_within1pct=abs(ca - cb) / np.maximum(ca, cb) <= 0.01))
    for c in ('bp_ge1x', 'bp_ge3x', 'bp_ge10x', 'aligned_bases_bp'):
        o[f'pooled24_{c}_test'] = A[c].loc[genes, 'POOLED_primary24'].values; o[f'pooled24_{c}_ref'] = B[c].loc[genes, 'POOLED_primary24'].values
        o[f'pooled24_diff_{c}'] = o[f'pooled24_{c}_test'] - o[f'pooled24_{c}_ref']
    o['pooled24_pct_ge1x_test'] = 100 * o.pooled24_bp_ge1x_test / ca; o['pooled24_pct_ge1x_ref'] = 100 * o.pooled24_bp_ge1x_ref / cb
    o['pooled24_diff_pct_ge1x'] = o.pooled24_pct_ge1x_test - o.pooled24_pct_ge1x_ref
    o['pooled24_mean_depth_x_test'] = o.pooled24_aligned_bases_bp_test / ca; o['pooled24_mean_depth_x_ref'] = o.pooled24_aligned_bases_bp_ref / cb
    o['pooled24_diff_mean_depth_x'] = o.pooled24_mean_depth_x_test - o.pooled24_mean_depth_x_ref
    # per-library (24 primary) paired differences on breadth fraction (%) and mean depth
    fa = 100 * A['bp_ge1x'].loc[genes, prim].values / ca[:, None]; fb = 100 * B['bp_ge1x'].loc[genes, prim].values / cb[:, None]
    da = A['aligned_bases_bp'].loc[genes, prim].values / ca[:, None]; db = B['aligned_bases_bp'].loc[genes, prim].values / cb[:, None]
    d1 = fa - fb; d2 = da - db
    o['n_lib_gain_pct_ge1x'] = (d1 > 1e-9).sum(1); o['n_lib_loss_pct_ge1x'] = (d1 < -1e-9).sum(1); o['median_lib_diff_pct_ge1x'] = np.median(d1, 1)
    o['n_lib_gain_mean_depth'] = (d2 > 1e-12).sum(1); o['n_lib_loss_mean_depth'] = (d2 < -1e-12).sum(1); o['median_lib_diff_mean_depth_x'] = np.median(d2, 1)
    d1[abs(d1) <= 1e-9] = 0; d2[abs(d2) <= 1e-12] = 0
    o['wilcoxon_p_pct_ge1x'] = [wil(x) for x in d1]; o['wilcoxon_p_mean_depth'] = [wil(x) for x in d2]
    o['bh_q_pct_ge1x'] = bh(o.wilcoxon_p_pct_ge1x.values); o['bh_q_mean_depth'] = bh(o.wilcoxon_p_mean_depth.values)
    GG.append(o)
    # per-library long table (all 26 libraries), rows with a non-zero difference only
    for l in libs:
        x = pd.DataFrame(dict(library=l, test_arm=test, ref_arm=ref, coordinate_mode=mode, gene=genes, cds_bp_test=ca, cds_bp_ref=cb,
                              bp_ge1x_test=A['bp_ge1x'].loc[genes, l].values, bp_ge1x_ref=B['bp_ge1x'].loc[genes, l].values,
                              aligned_bases_bp_test=A['aligned_bases_bp'].loc[genes, l].values, aligned_bases_bp_ref=B['aligned_bases_bp'].loc[genes, l].values))
        x['diff_pct_ge1x'] = 100 * x.bp_ge1x_test / ca - 100 * x.bp_ge1x_ref / cb
        x['diff_mean_depth_x'] = x.aligned_bases_bp_test / ca - x.aligned_bases_bp_ref / cb
        PL.append(x[(abs(x.diff_pct_ge1x) > 1e-9) | (abs(x.diff_mean_depth_x) > 1e-12)])
    print('genes', test, ref, len(o), flush=True)
GG = pd.concat(GG, ignore_index=True); GG.to_csv(f'{OUT}/cov_gene_gain_loss.tsv.gz', sep='\t', index=False, float_format='%.10g')
PL = pd.concat(PL, ignore_index=True); PL.to_csv(f'{OUT}/cov_gene_gain_loss_per_library.tsv.gz', sep='\t', index=False, float_format='%.10g')
print('gene rows', len(GG), 'per-library rows', len(PL), flush=True)
# ---------------- ranked gains and losses
FAM = {('chm13_to_hs37d5', 'hs37d5'): 'i_CHM13lifted_vs_directGRC', ('chm13_to_grch38', 'grch38'): 'i_CHM13lifted_vs_directGRC',
       ('cn1_to_hs37d5', 'hs37d5'): 'ii_CN1lifted_vs_directGRC', ('cn1_to_grch38', 'grch38'): 'ii_CN1lifted_vs_directGRC',
       ('cn1', 'chm13'): 'iii_CN1_vs_CHM13', ('cn1_to_hs37d5', 'chm13_to_hs37d5'): 'iii_CN1_vs_CHM13',
       ('cn1_to_grch38', 'chm13_to_grch38'): 'iii_CN1_vs_CHM13'}
NTOP = 20; T = []
cmrg = pd.read_csv(f'{OUT}/cov_cmrg_genes.tsv', sep='\t')
cm_names = set(cmrg.gene.astype(str))
def top(df, col, fam, test, ref, ftype, metric, namecol, keep):
    for direction, asc in (('gain', False), ('loss', True)):
        x = df[df[col] > 0] if direction == 'gain' else df[df[col] < 0]
        x = x.sort_values(col, ascending=asc).head(NTOP)
        for rk, (_, r) in enumerate(x.iterrows(), 1):
            T.append(dict(comparison_family=fam, test_arm=test, ref_arm=ref, feature_type=ftype, metric=metric, direction=direction,
                          rank=rk, feature=r[namecol], ranking_value=r[col], **{k: r[k] for k in keep}))
for (test, ref), fam in FAM.items():
    x = GG[(GG.test_arm == test) & (GG.ref_arm == ref)]
    if test == 'cn1' and ref == 'chm13': x = x[x.cds_len_within1pct]      # annotation-length artefacts excluded
    keepg = ['cds_bp_test', 'cds_bp_ref', 'pooled24_bp_ge1x_test', 'pooled24_bp_ge1x_ref', 'pooled24_mean_depth_x_test', 'pooled24_mean_depth_x_ref',
             'n_lib_gain_pct_ge1x', 'n_lib_loss_pct_ge1x', 'n_lib_gain_mean_depth', 'n_lib_loss_mean_depth', 'wilcoxon_p_pct_ge1x', 'bh_q_pct_ge1x',
             'wilcoxon_p_mean_depth', 'bh_q_mean_depth']
    for ftype, xx in (('gene_cds', x), ('cmrg_gene_cds', x[x.gene.isin(cm_names)])):
        top(xx, 'pooled24_diff_pct_ge1x', fam, test, ref, ftype, 'breadth: pooled-24 CDS % covered >=1x (percentage points)', 'gene', keepg)
        top(xx, 'pooled24_diff_bp_ge1x', fam, test, ref, ftype, 'breadth: pooled-24 CDS bp covered >=1x (bp)', 'gene', keepg)
        top(xx, 'pooled24_diff_mean_depth_x', fam, test, ref, ftype, 'depth: pooled-24 mean CDS depth (x)', 'gene', keepg)
    y = P[(P.test_arm == test) & (P.ref_arm == ref) & (P.library_group == 'primary24') & P.region_set.isin(['strata', 'strata_cds', 'extra'])]
    keeps = ['n_libraries', 'median_test', 'median_ref', 'median_diff', 'diff_ci95_low', 'diff_ci95_high', 'median_rel_diff_pct', 'wilcoxon_p',
             'wilcoxon_p_bh', 'n_gain', 'n_loss']
    for metric, lab in (('bp_ge1x', 'breadth: median paired difference in bp covered >=1x (bp), 24 primary libraries'),
                        ('aligned_bases_bp', 'depth: median paired difference in aligned bases (bp), 24 primary libraries')):
        for rs in ('strata', 'strata_cds'):
            yy = y[(y.metric == metric) & (y.region_set.isin([rs, 'extra'] if rs == 'strata' else [rs]))]
            top(yy, 'median_diff', fam, test, ref, 'stratum' if rs == 'strata' else 'cds_x_stratum', lab, 'region', keeps)
            top(yy, 'median_rel_diff_pct', fam, test, ref, 'stratum' if rs == 'strata' else 'cds_x_stratum', lab.replace('(bp)', '(% of reference arm)'), 'region', keeps)
T = pd.DataFrame(T); T.to_csv(f'{OUT}/cov_top_gains_losses.tsv', sep='\t', index=False, float_format='%.10g')
print('top rows', len(T))
