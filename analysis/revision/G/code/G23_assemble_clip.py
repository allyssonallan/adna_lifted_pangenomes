#!/usr/bin/env python3
"""Assemble clip_sensitivity.tsv (+ per-library detail clip_sensitivity_divergence_per_library.tsv).
Long format: section, scope, comparison, metric, statistic, baseline_clip_bp, value_baseline, value_clip10.
Divergence: T03 metric (relative change in mean per-read non-deamination mismatches / indels, % of baseline ref),
paper BAMs (Enoque65 -l 32), clip 0 vs 10 bp each end; cohort medians and number of libraries whose 1-Mb block
bootstrap 95% CI lies wholly below / above 0. Optional: Enoque65 -l 1024 rows; clip-10 variant comparison (baseline 3 bp)."""
import os, glob, pandas as pd, numpy as np
G = '/home/test1/adna_clinical/revision_tracks/G'; O = f'{G}/tables'
fs = sorted(glob.glob(f'{G}/work/clipdiv_old/*.tsv'))
D = pd.concat([pd.read_csv(f, sep='\t') for f in fs]); nlib = D['sample'].nunique()
P = D[D.metric != 'deam_mm_per_read_level'].copy(); P['comparison'] = P.reference + ' vs ' + P.baseline
# per-library detail
W = P.pivot_table(index=['sample', 'set', 'comparison', 'metric'], columns='clip_bp_each_end',
                  values=['base_mean', 'rel', 'rel_lo_block', 'rel_hi_block'], aggfunc='first')
W.columns = [f'{a}_clip{b}' for a, b in W.columns]; W = W.reset_index()
W.to_csv(f'{O}/clip_sensitivity_divergence_per_library.tsv', sep='\t', index=False, float_format='%.6g')
rows = []
def add(sec, scope, comp, met, stat, base_bp, vb, v10): rows.append(dict(section=sec, scope=scope, comparison=comp, metric=met, statistic=stat, baseline_clip_bp=base_bp, value_baseline=vb, value_clip10=v10))
for (st, comp, met), g in P.groupby(['set', 'comparison', 'metric'], sort=False):
    c0 = g[g.clip_bp_each_end == 0]; c10 = g[g.clip_bp_each_end == 10]
    sc = f'{st}; {nlib} libraries; paper BAMs'
    sec = 'divergence_T03_metric'
    add(sec, sc, comp, met, 'median_base_mean_per_read', 0, c0.base_mean.median(), c10.base_mean.median())
    add(sec, sc, comp, met, 'median_rel_change_pct', 0, c0.rel.median(), c10.rel.median())
    add(sec, sc, comp, met, 'min_rel_change_pct', 0, c0.rel.min(), c10.rel.min())
    add(sec, sc, comp, met, 'max_rel_change_pct', 0, c0.rel.max(), c10.rel.max())
    add(sec, sc, comp, met, 'n_libraries_rel_lt_0', 0, int((c0.rel < 0).sum()), int((c10.rel < 0).sum()))
    add(sec, sc, comp, met, 'n_libraries_blockCI_below_0', 0, int((c0.rel_hi_block < 0).sum()), int((c10.rel_hi_block < 0).sum()))
    add(sec, sc, comp, met, 'n_libraries_blockCI_above_0', 0, int((c0.rel_lo_block > 0).sum()), int((c10.rel_lo_block > 0).sum()))
    m = c0.set_index('sample').rel.align(c10.set_index('sample').rel, join='inner')
    add(sec, sc, comp, met, 'spearman_rho_clip0_vs_clip10_across_libraries', 0, pd.Series(m[0]).corr(pd.Series(m[1]), method='spearman'), np.nan)
Dm = D[D.metric == 'deam_mm_per_read_level']
for (st, ref), g in Dm.groupby(['set', 'reference'], sort=False):
    add('damage_type_mismatches_per_read', f'{st}; {nlib} libraries; paper BAMs', ref, 'deam_mm_per_read_level', 'median_per_read', 0,
        g[g.clip_bp_each_end == 0].base_mean.median(), g[g.clip_bp_each_end == 10].base_mean.median())
# Enoque65 -l 1024 (new mapping) if available
f = f'{G}/work/clipdiv_Enoque65_l1024.tsv'
if os.path.exists(f):
    E = pd.read_csv(f, sep='\t'); E = E[E.metric != 'deam_mm_per_read_level']; E['comparison'] = E.reference + ' vs ' + E.baseline
    for (st, comp, met), g in E.groupby(['set', 'comparison', 'metric'], sort=False):
        c0 = g[g.clip_bp_each_end == 0].iloc[0]; c10 = g[g.clip_bp_each_end == 10].iloc[0]
        for s in ('rel', 'rel_lo_block', 'rel_hi_block', 'base_mean', 'n'):
            add('divergence_T03_metric_Enoque65_bwa_l1024', f'{st}; Enoque65 re-mapped -l 1024', comp, met, s, 0, c0[s], c10[s])
# clip-10 variant comparison vs the paper 3-bp calls (hs37d5 arms)
V3 = f'{G}/work/var_all/out'; V10 = f'{G}/work/clip10/out'
if os.path.exists(f'{V10}/hs37d5.arm_pairwise.tsv'):
    for lab, fn, keys, mets in (
        ('variants_site_summary', 'var_arm_site_summary_by_contig_scope.tsv', ['arm'], ['n_sites', 'pct_known_1kg', 'pct_excess_het_of_sites_ge5_libraries', 'pct_in_segdups', 'pct_in_cds']),
        ('variants_private_sites', 'var_private_sites_by_contig_class.tsv', ['comparison', 'site_set'], ['n_sites', 'pct_known_1kg', 'pct_excess_het_of_sites_ge5_libraries', 'pct_in_segdups'])):
        a = pd.read_csv(f'{V3}/{fn}', sep='\t'); b = pd.read_csv(f'{V10}/{fn}', sep='\t')
        flt = (lambda x: x[(x.build == 'hs37d5') & (x.contig_scope == 'primary_chromosomes_1-22_X_Y')]) if 'contig_scope' in a else (lambda x: x[(x.build == 'hs37d5') & (x.contig_class == 'primary_chromosome')])
        a, b = flt(a), flt(b); M = a.merge(b, on=keys, suffixes=('_3', '_10'))
        for x in M.to_dict('records'):
            for m in mets:
                add(lab, 'hs37d5; high tier; primary24; chr1-22,X,Y', ': '.join(str(x[k]) for k in keys), m, 'value', 3, x[f'{m}_3'], x[f'{m}_10'])
    a = pd.read_csv(f'{V3}/hs37d5.arm_pairwise.tsv', sep='\t'); b = pd.read_csv(f'{V10}/hs37d5.arm_pairwise.tsv', sep='\t')
    k = ['library_set', 'tier', 'arm_a', 'arm_b', 'metric']; M = a.merge(b, on=k, suffixes=('_3', '_10'))
    M = M[(M.library_set == 'primary24') & (M.tier == 'high') & (M.arm_a != 'three_way')]
    for x in M.itertuples():
        add('variants_arm_pairwise', 'hs37d5; high tier; primary24; all contigs', f'{x.arm_a} vs {x.arm_b}', x.metric, 'value', 3, x.value_3, x.value_10)
    a = pd.read_csv(f'{V3}/var_library_paired_stats_primary_chromosomes.tsv', sep='\t'); b = pd.read_csv(f'{V10}/var_library_paired_stats_primary_chromosomes.tsv', sep='\t')
    k = ['build', 'metric', 'arm_test', 'arm_reference']; M = a.merge(b, on=k, suffixes=('_3', '_10')); M = M[M.build == 'hs37d5']
    for x in M.to_dict('records'):
        for m in ('median_paired_difference_test_minus_reference', 'ci95_low', 'ci95_high', 'n_libraries_test_gt_reference', 'n_libraries_test_lt_reference'):
            add('variants_per_library_paired', f'hs37d5; per library (n=24): {x["metric"]}', f'{x["arm_test"]} - {x["arm_reference"]}', x['metric'], m, 3, x[f'{m}_3'], x[f'{m}_10'])
R = pd.DataFrame(rows); R.to_csv(f'{O}/clip_sensitivity.tsv', sep='\t', index=False, float_format='%.6g')
print(nlib, 'libraries;', len(R), 'rows;', 'variants' if os.path.exists(f'{V10}/hs37d5.arm_pairwise.tsv') else 'no variants yet')
s = R[(R.section == 'divergence_T03_metric') & R.statistic.isin(['median_rel_change_pct', 'n_libraries_blockCI_below_0'])]
print(s[['scope', 'comparison', 'metric', 'statistic', 'value_baseline', 'value_clip10']].to_string(index=False))
