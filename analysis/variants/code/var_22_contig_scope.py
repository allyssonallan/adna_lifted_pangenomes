#!/usr/bin/env python3
"""Contig-scope sensitivity for Part B: the direct arms call variants on the hs37d5 decoy / unplaced contigs, where no
1000 Genomes site can exist; the lifted arms carry few reads there. This script splits (a) the arm-private high-tier
sites and (b) every arm's high-tier set into primary chromosomes (1-22, X, Y) and other contigs, and repeats the paired
per-library statistics on primary chromosomes only.
Usage: var_22_contig_scope.py <Bdir> <outdir>
Writes var_private_sites_by_contig_class.tsv, var_arm_site_summary_by_contig_scope.tsv,
       var_library_paired_stats_primary_chromosomes.tsv
"""
import sys, os
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import var_lib as V
B, outd = sys.argv[1], sys.argv[2]
out, rows, prow = [], [], []
for b in ('hs37d5', 'grch38'):
    main = set([str(i) for i in range(1, 23)] + ['X', 'Y']) if b == 'hs37d5' else set([f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY'])
    sa = pd.read_csv(f'{B}/{b}.sites_annotated.tsv.gz', sep='\t', low_memory=False, dtype={'chrom': str})
    sa['primary'] = sa.chrom.isin(main)
    F = pd.read_csv(f'{B}/{b}.private_site_fate.sites.tsv.gz', sep='\t', low_memory=False)
    F = F[(F.library_set == 'primary24') & (F.tier == 'high') & F.comparison.isin(['direct_vs_from_chm13', 'direct_vs_from_cn1'])].copy()
    F['chrom'] = F.key.str.split(':').str[0]
    F['contig_class'] = np.where(F.chrom.isin(main), 'primary_chromosome', np.where(F.chrom == 'hs37d5', 'hs37d5_decoy_contig',
                         np.where(F.chrom.isin(['MT', 'chrM']), 'mitochondrion', np.where(F.chrom.str.contains('EBV|NC_007605'), 'EBV', 'unplaced_or_unlocalized_contig'))))
    for (cmp_, ss), g in F.groupby(['comparison', 'site_set']):
        s = sa[sa.arm == g.arm.iloc[0]].set_index('key').loc[g.key].copy(); s['contig_class'] = g.contig_class.values
        for cc, h in s.groupby('contig_class'):
            snv = h[h.snv == 1]; tv = (snv.ts == 0).sum(); ge5 = h[h.npass_primary24 >= 5]
            out.append(dict(build=b, comparison=cmp_, site_set={'private_a': 'removed_by_lift (direct only)', 'private_b': 'added_by_lift (lifted only)'}[ss],
                            contig_class=cc, n_sites=len(h), pct_of_site_set=round(100 * len(h) / len(s), 2), pct_known_1kg=round(100 * h.known_1kg.mean(), 2),
                            ts_tv_ratio=round(snv.ts.sum() / tv, 3) if tv else np.nan, n_sites_ge5_passing_libraries=len(ge5),
                            pct_excess_het_of_sites_ge5_libraries=round(100 * ge5.exhet_primary24.mean(), 2) if len(ge5) else np.nan,
                            pct_all_het=round(100 * (h.nhet_primary24 == h.npass_primary24).mean(), 2),
                            pct_in_segdups=round(100 * h.stratum_segdups.mean(), 2), pct_in_cds=round(100 * h.stratum_cds.mean(), 2)))
    L = {}
    for a in V.ARMS[b]:
        s = sa[(sa.arm == a) & (sa.tier_primary24 == 'high')]
        for lab, h in (('all_contigs', s), ('primary_chromosomes_1-22_X_Y', s[s.primary]), ('other_contigs (decoy, unplaced, MT, EBV)', s[~s.primary])):
            snv = h[h.snv == 1]; tv = (snv.ts == 0).sum(); ge5 = h[h.npass_primary24 >= 5]
            rows.append(dict(build=b, arm=a, library_set='primary24', tier='high', contig_scope=lab, n_sites=len(h), pct_known_1kg=round(100 * h.known_1kg.mean(), 3),
                             ts_tv_ratio=round(snv.ts.sum() / tv, 4) if tv else np.nan,
                             pct_excess_het_of_sites_ge5_libraries=round(100 * ge5.exhet_primary24.mean(), 3) if len(ge5) else np.nan,
                             pct_in_segdups=round(100 * h.stratum_segdups.mean(), 3), pct_in_cds=round(100 * h.stratum_cds.mean(), 3)))
        g = V.load_gt(f'{V.WS}/vc/{a}/{a}.genotypes.filtered.tsv.gz')
        g = g[(g['pass'] == 1) & g['sample'].isin(V.PRIMARY) & g.chrom.isin(main)]
        hk = set(s.key[s.primary]); kn = set(s.key[s.primary & (s.known_1kg == 1)])
        g = g[g.key.isin(hk)]
        L[a] = pd.DataFrame({'n': g.groupby('sample', observed=True).size(), 'k': g[g.key.isin(kn)].groupby('sample', observed=True).size()}).reindex(V.PRIMARY).fillna(0)
        L[a]['pct'] = 100 * L[a].k / L[a].n
    d = V.ARMS[b][0]
    for t in V.ARMS[b][1:]:
        for m, lab in (('n', 'n_passing_at_high_tier_sites_primary_chromosomes'), ('pct', 'pct_passing_known_1kg_high_tier_primary_chromosomes')):
            st = V.hl_ci((L[t][m] - L[d][m]).values)
            prow.append(dict(build=b, library_subset='primary24', metric=lab, arm_reference=d, arm_test=t, n_libraries=st['n'],
                             median_reference=float(L[d][m].median()), median_test=float(L[t][m].median()),
                             median_paired_difference_test_minus_reference=st['median'], hodges_lehmann_difference=st['hl'], ci95_low=st['lo'], ci95_high=st['hi'],
                             wilcoxon_signed_rank_p=st['p'], n_libraries_test_gt_reference=int((L[t][m] > L[d][m]).sum()),
                             n_libraries_test_lt_reference=int((L[t][m] < L[d][m]).sum())))
pd.DataFrame(out).to_csv(f'{outd}/var_private_sites_by_contig_class.tsv', sep='\t', index=False)
pd.DataFrame(rows).to_csv(f'{outd}/var_arm_site_summary_by_contig_scope.tsv', sep='\t', index=False)
pd.DataFrame(prow).to_csv(f'{outd}/var_library_paired_stats_primary_chromosomes.tsv', sep='\t', index=False)
print('contig scope done')
