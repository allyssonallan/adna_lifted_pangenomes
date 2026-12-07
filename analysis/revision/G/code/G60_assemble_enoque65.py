#!/usr/bin/env python3
"""Build updated T01, T02, T03, T04, T23 (same columns/row order as adna_lifted_pangenomes/wb) with the re-mapped
Enoque65 (bwa aln -l 1024), applying the derive-script transformations, and G_diff_enoque65.tsv (old vs new).
Checks that every non-Enoque65 row is unchanged (T01-T03, T23)."""
import pandas as pd, numpy as np
G = '/home/test1/adna_clinical/revision_tracks/G'; WB = '/home/test1/adna_clinical/adna_lifted_pangenomes/wb'; O = f'{G}/tables'; S = 'Enoque65'
rd = lambda p: pd.read_csv(p, sep='\t')
new = {
 'T01_libraries_QC': rd(f'{G}/work/qc_new/adna_qc_summary.tsv').replace({'qc_flags': {r'3p-only_damage\(orientation\)': '3p-only_damage(cause_not_established)'}}, regex=True),
 'T02_yield_by_arm': rd(f'{G}/work/full_new/pooled_yield.tsv'),
 'T04_cohort_summary': (lambda d: d[~d.metric.str.match(r'(othermm|indels)_') & ~d.metric.isin(['CtoT_5p_pos1', 'GtoA_3p_pos1'])])(rd(f'{G}/work/full_new/summary_cohort.tsv')),
 'T23_newseq_per_library': rd(f'{G}/work/full_new/pooled_newseq.tsv')}
t3 = rd(f'{WB}/T03_divergence_paired.tsv'); e3 = rd(f'{G}/work/review_new/div/{S}.tsv')[t3.columns].round(6)  # T03 source table is printed at 6 decimals
new['T03_divergence_paired'] = pd.concat([e3, t3[t3['sample'] != S]]).set_index(['sample']).loc[t3['sample'].unique()].reset_index()[t3.columns]
KEYS = {'T01_libraries_QC': ['sample'], 'T02_yield_by_arm': ['sample', 'set', 'arm'], 'T03_divergence_paired': ['sample', 'set', 'reference', 'baseline', 'metric'],
        'T04_cohort_summary': ['metric'], 'T23_newseq_per_library': ['sample', 'set', 'reference', 'region_set']}
diff = []
for t in ['T01_libraries_QC', 'T02_yield_by_arm', 'T03_divergence_paired', 'T04_cohort_summary', 'T23_newseq_per_library']:
    old = rd(f'{WB}/{t}.tsv'); n = new[t].reset_index(drop=True)
    assert list(n.columns) == list(old.columns), (t, list(n.columns), list(old.columns))
    assert len(n) == len(old), (t, len(n), len(old))
    k = KEYS[t]; n.to_csv(f'{O}/G_{t}.tsv', sep='\t', index=False)
    M = old.merge(n, on=k, how='outer', suffixes=('_old', '_new'), indicator=True); assert (M._merge == 'both').all(), t
    if 'sample' in k:
        oth = M[M['sample'] != S]
        for c in [c for c in old.columns if c not in k]:
            a, b = oth[c + '_old'], oth[c + '_new']
            bad = ~((a == b) | (a.isna() & b.isna()) | (pd.api.types.is_numeric_dtype(a) and np.isclose(a.astype(float), b.astype(float), rtol=1e-6, atol=0, equal_nan=True)))
            assert not bad.any(), (t, c, oth[bad][k + [c + '_old', c + '_new']].head())
        M = M[M['sample'] == S]
    for r in M.itertuples(index=False):
        r = r._asdict()
        for c in [c for c in old.columns if c not in k]:
            a, b = r[c + '_old'], r[c + '_new']
            num = isinstance(a, (int, float, np.number)) and isinstance(b, (int, float, np.number))
            same = (bool(np.isclose(a, b, rtol=1e-6, atol=1e-6)) or (np.isnan(a) and np.isnan(b))) if num else (str(a) == str(b))
            diff.append(dict(table=t, key=' | '.join(str(r[x]) for x in k), metric=c, old=a, new=b,
                             abs_diff=(b - a) if num else np.nan, rel_diff_pct=(100 * (b - a) / abs(a) if num and a not in (0,) and not np.isnan(a) else np.nan),
                             changed=not same))
# cohort divergence summary used in the manuscript (logic of analysis/review_checks/code/summarize_div.py), old vs new
def dsum(d):
    d = d[d.metric == 'other_mm']
    return d.groupby(['set', 'reference', 'baseline']).apply(lambda x: pd.Series(dict(libs=len(x), median=x.rel.median(), min=x.rel.min(), max=x.rel.max(),
        neg=(x.rel < 0).sum(), block_lt0=(x.rel_hi_block < 0).sum(), block_gt0=(x.rel_lo_block > 0).sum())), include_groups=False).round(2)
so, sn = dsum(t3), dsum(new['T03_divergence_paired'])
sn.to_csv(f'{O}/G_div_summary_24_new.tsv', sep='\t')
for idx in so.index:
    for c in so.columns:
        a, b = float(so.loc[idx, c]), float(sn.loc[idx, c])
        diff.append(dict(table='div_summary_24 (cohort, other_mm; from T03)', key=' | '.join(idx), metric=c, old=a, new=b, abs_diff=b - a,
                         rel_diff_pct=100 * (b - a) / abs(a) if a else np.nan, changed=not np.isclose(a, b)))
D = pd.DataFrame(diff); D.to_csv(f'{O}/G_diff_enoque65.tsv', sep='\t', index=False, float_format='%.6g')
print(D.groupby('table').changed.agg(['size', 'sum']))
show = D[D.table.isin(['T01_libraries_QC', 'T02_yield_by_arm', 'T04_cohort_summary'])]
print(show[show.changed].to_string(index=False))
t3d = D[(D.table == 'T03_divergence_paired') & D.key.str.contains('dedup_5p_hs37d5') & D.metric.isin(['rel', 'rel_lo_block', 'rel_hi_block'])]
print(t3d.to_string(index=False))
