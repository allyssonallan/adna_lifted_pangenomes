#!/usr/bin/env python3
"""Assemble the transversion-only variant tables (same columns as T14-T17) and a side-by-side key-number table
(all variants, as published = reproduced in work/var_all, vs transversion SNVs only). Aggregate tables only."""
import pandas as pd, numpy as np
G = '/home/test1/adna_clinical/revision_tracks/G'; T = f'{G}/work/tv/out'; A = f'{G}/work/var_all/out'; O = f'{G}/tables'
r = lambda p: pd.read_csv(p, sep='\t')
r(f'{T}/var_arm_site_summary_by_contig_scope.tsv').to_csv(f'{O}/G_tv_T14_var_arm_summary.tsv', sep='\t', index=False)
pd.concat([r(f'{T}/hs37d5.arm_pairwise.tsv'), r(f'{T}/grch38.arm_pairwise.tsv')]).to_csv(f'{O}/G_tv_T15_var_arm_pairwise.tsv', sep='\t', index=False)
r(f'{T}/var_library_paired_stats_primary_chromosomes.tsv').to_csv(f'{O}/G_tv_T16_var_lift_paired.tsv', sep='\t', index=False)
r(f'{T}/var_private_sites_by_contig_class.tsv').to_csv(f'{O}/G_tv_T17_var_private_sites.tsv', sep='\t', index=False)
pd.concat([r(f'{T}/hs37d5.arm_site_summary.tsv'), r(f'{T}/grch38.arm_site_summary.tsv')]).to_csv(f'{O}/G_tv_var_arm_site_summary_long.tsv', sep='\t', index=False)
rows = []
for lab, D in (('all_variants', A), ('transversion_SNVs', T)):
    s = r(f'{D}/var_arm_site_summary_by_contig_scope.tsv'); s = s[s.contig_scope == 'primary_chromosomes_1-22_X_Y']
    for x in s.itertuples():
        for m in ('n_sites', 'pct_known_1kg', 'pct_excess_het_of_sites_ge5_libraries', 'pct_in_segdups', 'pct_in_cds'):
            rows.append(dict(variant_set=lab, build=x.build, comparison=x.arm, scope='high tier, primary24, chr1-22,X,Y', metric=m, value=getattr(x, m)))
    for b in ('hs37d5', 'grch38'):
        p = r(f'{D}/{b}.arm_pairwise.tsv'); p = p[(p.library_set == 'primary24') & (p.tier == 'high') & (p.arm_a != 'three_way')]
        for x in p.itertuples():
            if x.metric in ('n_sites_a', 'n_sites_b', 'n_shared', 'n_private_a', 'n_private_b', 'jaccard', 'pct_of_a_shared', 'pct_genotype_concordance',
                            'n_discordant_het_in_a_hom_in_b', 'n_discordant_hom_in_a_het_in_b'):
                rows.append(dict(variant_set=lab, build=b, comparison=f'{x.arm_a} vs {x.arm_b}', scope='high tier, primary24, all contigs', metric=x.metric, value=x.value))
    pc = r(f'{D}/var_private_sites_by_contig_class.tsv'); pc = pc[pc.contig_class == 'primary_chromosome']
    for x in pc.itertuples():
        for m in ('n_sites', 'pct_known_1kg', 'pct_excess_het_of_sites_ge5_libraries', 'pct_in_segdups'):
            rows.append(dict(variant_set=lab, build=x.build, comparison=f'{x.comparison}: {x.site_set}', scope='high tier, primary24, chr1-22,X,Y', metric=m, value=getattr(x, m)))
    ps = r(f'{D}/var_library_paired_stats_primary_chromosomes.tsv')
    for x in ps.itertuples():
        for m in ('median_paired_difference_test_minus_reference', 'ci95_low', 'ci95_high', 'n_libraries_test_gt_reference', 'n_libraries_test_lt_reference'):
            rows.append(dict(variant_set=lab, build=x.build, comparison=f'{x.arm_test} - {x.arm_reference}', scope=f'per library (n=24): {x.metric}', metric=m, value=getattr(x, m)))
K = pd.DataFrame(rows)
W = K.pivot_table(index=['build', 'comparison', 'scope', 'metric'], columns='variant_set', values='value', aggfunc='first').reset_index()
W = W[['build', 'comparison', 'scope', 'metric', 'all_variants', 'transversion_SNVs']]
W.to_csv(f'{O}/G_tv_vs_all_key_comparisons.tsv', sep='\t', index=False)
print(W[W.metric.isin(['n_sites', 'pct_known_1kg', 'pct_genotype_concordance', 'jaccard'])].to_string(index=False))
