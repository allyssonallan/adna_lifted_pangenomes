#!/usr/bin/env python3
"""Assemble the deliverable tables of the Variants track from the per-step outputs (B/, C/, D/, trace/).
Usage: var_90_assemble.py <outdir>
All tables are aggregate; none carries a library identifier next to a genotype. Per-library tables hold technical
metrics only (counts, rates, coverage).
"""
import sys, os, shutil
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import var_lib as V
WS = V.WS; out = sys.argv[1]; os.makedirs(out, exist_ok=True)
cat = lambda pat: pd.concat([pd.read_csv(f'{WS}/{pat.format(b=b)}', sep='\t') for b in ('hs37d5', 'grch38')], ignore_index=True)

site = cat('B/{b}.arm_site_summary.tsv'); site.to_csv(f'{out}/var_arm_site_summary.tsv', sep='\t', index=False)
pw = cat('B/{b}.arm_pairwise.tsv'); pw.to_csv(f'{out}/var_arm_pairwise.tsv', sep='\t', index=False)
pp = cat('B/{b}.private_site_proxies.tsv'); pp.to_csv(f'{out}/var_private_site_proxies.tsv', sep='\t', index=False)
fate = cat('B/{b}.private_site_fate.tsv'); fate.to_csv(f'{out}/var_private_site_fate.tsv', sep='\t', index=False)
lib = cat('B/{b}.library_arm_metrics.tsv'); lib.to_csv(f'{out}/var_library_arm_metrics.tsv', sep='\t', index=False)
ps = cat('B/{b}.library_paired_stats.tsv'); ps.to_csv(f'{out}/var_library_paired_stats.tsv', sep='\t', index=False)
tr = cat('trace/{b}.private_site_read_trace.tsv')
tr['site_set'] = tr.site_set.map({'private_a': 'removed_by_lift (direct only)', 'private_b': 'added_by_lift (lifted only)'})
tr.to_csv(f'{out}/var_private_site_read_trace.tsv', sep='\t', index=False)
t2 = cat('trace/{b}.removed_site_reads_on_T2T.tsv'); t2.to_csv(f'{out}/var_removed_site_reads_on_T2T.tsv', sep='\t', index=False)
mv = cat('trace/{b}.moved_read_locations.tsv')
mv['site_set'] = mv.site_set.map({'private_a': 'removed_by_lift (direct only)', 'private_b': 'added_by_lift (lifted only)'})
mv.to_csv(f'{out}/var_moved_read_locations.tsv', sep='\t', index=False)
for f in ('var_chm13_vs_hs37d5_classes.tsv', 'var_chm13_vs_hs37d5_sites.tsv.gz'):
    shutil.copy(f'{WS}/C/{f}', f'{out}/{f}')
for f in ('var_clinvar_by_arm.tsv', 'var_clinvar_carrier_sites_by_arm.tsv', 'var_clinvar_panel_coverage_by_library.tsv',
          'var_clinvar_panel_coverage_paired_stats.tsv', 'var_prior_site_read_origin.tsv'):
    shutil.copy(f'{WS}/D/{f}', f'{out}/{f}')
shutil.copy(f'{WS}/panel/prior_sites_in_defer_target.tsv', f'{out}/var_prior_sites_in_defer_target.tsv')
for b in ('hs37d5', 'grch38'):
    for a in V.ARMS[b]:
        for e in ('', '.tbi'):
            shutil.copy(f'{WS}/B/sites_{a}.vcf.gz{e}', f'{out}/var_sites_{a}.vcf.gz{e}')

# ------------------------------------------------------------------ prior findings with rule-based verdicts
pf = pd.read_csv(f'{WS}/D/var_prior_findings.tsv', sep='\t')
def verdict(g):
    """g: rows of one site x library set. Returns {arm: verdict} comparing each arm with direct mapping to the same
    coordinate system (CHM13-native is compared with direct hs37d5)."""
    r = g.set_index('arm'); v = {}
    def cmp(test, ref):
        t, d = r.loc[test], r.loc[ref]
        same_reads = (t.pooled_reads_a == d.pooled_reads_a) and (t.pooled_reads_b == d.pooled_reads_b)
        if same_reads and t.n_QC_passing_carriers_a_to_b == d.n_QC_passing_carriers_a_to_b:
            return 'unchanged (identical read counts and QC-passing carriers)'
        if d.n_QC_passing_carriers_a_to_b == 0 and t.n_QC_passing_carriers_a_to_b > 0:
            return f'call appears ({int(t.n_QC_passing_carriers_a_to_b)} QC-passing carriers, {int(t.n_QC_passing_het)} het; pooled allele-b fraction {d.pooled_fraction_b:.3f} -> {t.pooled_fraction_b:.3f})'
        if d.n_QC_passing_carriers_a_to_b > 0 and t.n_QC_passing_carriers_a_to_b == 0:
            return 'call disappears'
        return (f'evidence changes, carriers {int(d.n_QC_passing_carriers_a_to_b)} -> {int(t.n_QC_passing_carriers_a_to_b)}; '
                f'pooled reads a/b {int(d.pooled_reads_a)}/{int(d.pooled_reads_b)} -> {int(t.pooled_reads_a)}/{int(t.pooled_reads_b)}; '
                f'libraries with depth>=3: {int(d.n_libraries_dp3)} -> {int(t.n_libraries_dp3)}')
    for s in ('hs37d5', 'grch38'):
        v[f'{s}_direct'] = 'reference arm'
        for l in ('from_chm13', 'from_cn1'):
            v[f'{s}_{l}'] = cmp(f'{s}_{l}', f'{s}_direct')
    v['chm13_native'] = cmp('chm13_native', 'hs37d5_direct')
    return v
vs = []
for (sid, ls), g in pf.groupby(['site_id', 'library_set'], sort=False):
    v = verdict(g)
    for a in g.arm:
        vs.append((sid, ls, a, v[a]))
pf = pf.merge(pd.DataFrame(vs, columns=['site_id', 'library_set', 'arm', 'change_vs_direct_mapping']), on=['site_id', 'library_set', 'arm'])
pf['compared_with'] = np.where(pf.arm.str.endswith('_direct'), '', np.where(pf.arm == 'chm13_native', 'hs37d5_direct', pf.coordinate_system + '_direct'))
pf.to_csv(f'{out}/var_prior_findings.tsv', sep='\t', index=False)


# ------------------------------------------------------------------ one summary table per question (long format)
Q1 = 'Does aligning to T2T and lifting to GRC change small-variant calls on the GRC reference compared with direct GRC mapping?'
Q2 = 'What do the CHM13 variant calls and annotations tell us against what was found before, and what about ClinVar?'
rows = []
def add(q, system, contrast, metric, value, lo=np.nan, hi=np.nan, p=np.nan, n=np.nan, unit='sites', src=''):
    rows.append({'question': q, 'coordinate_system': system, 'contrast_or_arm': contrast, 'metric': metric, 'value': value,
                 'ci95_low': lo, 'ci95_high': hi, 'p_value': p, 'n_units': n, 'unit': unit, 'source_table': src})
g = lambda df, **k: df[np.logical_and.reduce([df[c] == v for c, v in k.items()])]
for b in ('hs37d5', 'grch38'):
    d = f'{b}_direct'
    for l in ('from_chm13', 'from_cn1'):
        t = f'{b}_{l}'; con = f'{t} vs {d}'; cmp_ = f'direct_vs_{l}'
        x = g(pw, build=b, library_set='primary24', tier='high', arm_a=d, arm_b=t).set_index('metric').value
        for m, lab in (('n_sites_a', 'high_tier_sites_direct'), ('n_sites_b', 'high_tier_sites_lifted'), ('n_shared', 'high_tier_sites_shared'),
                       ('n_private_a', 'high_tier_sites_removed_by_lift (direct only)'), ('n_private_b', 'high_tier_sites_added_by_lift (lifted only)'),
                       ('pct_of_a_shared', 'pct_of_direct_high_tier_sites_shared'), ('jaccard', 'jaccard_index')):
            add(Q1, b, con, lab, x[m], src='var_arm_pairwise.tsv')
        add(Q1, b, con, 'pct_genotype_concordance_at_shared_sites', x['pct_genotype_concordance'], n=x['n_genotypes_passing_in_both_at_shared_sites'], unit='genotypes passing QC in both arms', src='var_arm_pairwise.tsv')
        y = g(pp, build=b, library_set='primary24', tier='high', comparison=cmp_)
        for ss, lab in (('shared_metrics_from_a', 'shared'), ('private_a', 'removed_by_lift'), ('private_b', 'added_by_lift')):
            z = y[y.site_set == ss].set_index('metric').value
            for m in ('pct_known_1kg', 'ts_tv_ratio', 'pct_damage_type_CtoT_GtoA_of_snv', 'pct_excess_het_of_sites_ge5_libraries', 'pct_all_het_of_sites_ge2_libraries',
                      'pct_in_stratum_segdups', 'pct_in_stratum_lowmappability', 'pct_in_stratum_alldifficult', 'pct_in_stratum_cds', 'pct_in_cmrg_genes'):
                add(Q1, b, con, f'{m} [{lab} sites]', z[m], n=z['n_sites'], src='var_private_site_proxies.tsv')
        for a, lab in ((d, 'direct'), (t, 'lifted')):
            z = g(site, build=b, library_set='primary24', tier='high', arm=a).set_index('metric').value
            for m in ('pct_known_1kg', 'ts_tv_ratio', 'pct_excess_het_of_sites_ge5_libraries', 'pct_in_stratum_segdups'):
                add(Q1, b, con, f'{m} [all high-tier sites, {lab} arm]', z[m], n=z['n_sites'], src='var_arm_site_summary.tsv')
        r = g(tr, build=b, comparison=cmp_)
        for _, q in r.iterrows():
            add(Q1, b, con, f'pct_of_sites_by_read_fate_in_other_arm [{q.site_set}; {q.dominant_fate}]', q.pct_of_private_sites, n=q.n_sites, src='var_private_site_read_trace.tsv')
        add(Q1, b, con, 'n_added_sites_whose_reads_come_from_a_removed_site (moved calls)',
            int(r[r.site_set.str.startswith('added')].n_sites_moved_reads_on_private_site_of_other_arm.sum()), src='var_private_site_read_trace.tsv')
        add(Q1, b, con, 'n_removed_sites_whose_reads_go_to_an_added_site (moved calls)',
            int(r[r.site_set.str.startswith('removed')].n_sites_moved_reads_on_private_site_of_other_arm.sum()), src='var_private_site_read_trace.tsv')
        z = g(t2, build=b, comparison=cmp_)
        for st_, v in z.groupby('t2t_state').pct_of_reads_in_comparison.sum().items():
            add(Q1, b, con, f'pct_of_reads_behind_removed_sites_by_state_on_T2T [{st_}]', round(v, 2), n=int(z.n_reads.sum()), unit='reads', src='var_removed_site_reads_on_T2T.tsv')
        s_ = g(ps, build=b, library_subset='primary24', arm_reference=d, arm_test=t)
        for _, q in s_.iterrows():
            add(Q1, b, con, f'paired_median_difference_lifted_minus_direct [{q.metric}]', q.median_paired_difference_test_minus_reference,
                q.ci95_low, q.ci95_high, q.wilcoxon_signed_rank_p, q.n_libraries, 'libraries (paired; CI = Hodges-Lehmann/Walsh, p = Wilcoxon signed-rank)', 'var_library_paired_stats.tsv')
pd.DataFrame(rows).to_csv(f'{out}/var_summary_Q_lift_vs_direct.tsv', sep='\t', index=False)

rows = []
cl = pd.read_csv(f'{out}/var_chm13_vs_hs37d5_classes.tsv', sep='\t')
c1 = cl[(cl.library_set == 'primary24') & (cl.subclass == 'ALL') & (cl.direction != 'lift')]
for (dr, k), z in c1.groupby(['direction', 'class'], sort=False):
    z = z.set_index('metric').value
    for m in ('n_sites', 'pct_of_direction_total', 'pct_known_1kg', 'ts_tv_ratio', 'pct_excess_het_of_sites_ge5_libraries', 'pct_in_segdups_own_assembly',
              'pct_in_cds_own_assembly', 'n_impact_HIGH', 'n_impact_MODERATE', 'n_impact_LOW', 'n_impact_MODIFIER', 'n_clinvar_P_LP', 'n_clinvar_conflicting',
              'n_clinvar_VUS', 'n_clinvar_B_LB'):
        add(Q2, 'CHM13 vs hs37d5', dr, f'{m} [class {k}]', z[m], n=z['n_sites'], src='var_chm13_vs_hs37d5_classes.tsv')
cv = pd.read_csv(f'{out}/var_clinvar_by_arm.tsv', sep='\t')
for a, z in cv[cv.library_set == 'primary24'].groupby('arm', sort=False):
    z = z.set_index('metric').value
    for m in ('n_panel_positions_with_coordinates', 'n_panel_positions_covered_dp3_in_ge1_library', 'pct_panel_positions_covered_dp3_in_ge1_library',
              'median_panel_positions_dp3_per_library', 'n_variants_with_nonref_genotype_preQC', 'n_variants_with_QC_passing_carrier',
              'n_QC_passing_carrier_genotypes', 'n_variants_high_tier_ge2_carriers', 'pct_damage_type_of_variants_with_QC_passing_carrier'):
        add(Q2, 'ClinVar 2-star P/LP panel', a, m, z[m], src='var_clinvar_by_arm.tsv')
cps = pd.read_csv(f'{out}/var_clinvar_panel_coverage_paired_stats.tsv', sep='\t')
for _, q in cps.iterrows():
    add(Q2, 'ClinVar 2-star P/LP panel', f'{q.arm_test} vs {q.arm_reference}', f'paired_median_difference [{q.metric}]', q.median_paired_difference_test_minus_reference,
        q.ci95_low, q.ci95_high, q.wilcoxon_signed_rank_p, q.n_libraries, 'libraries (paired)', 'var_clinvar_panel_coverage_paired_stats.tsv')
for _, q in pf[(pf.library_set == 'primary24')].iterrows():
    add(Q2, 'earlier findings', q.arm, f'{q.site_id}: QC-passing carriers (het/hom); pooled reads a/b; libraries depth>=3; change vs direct',
        f'{int(q.n_QC_passing_carriers_a_to_b)} ({int(q.n_QC_passing_het)}/{int(q.n_QC_passing_hom)}); {int(q.pooled_reads_a)}/{int(q.pooled_reads_b)}; {int(q.n_libraries_dp3)}; {q.change_vs_direct_mapping}',
        unit='aggregate over 24 primary libraries', src='var_prior_findings.tsv')
pd.DataFrame(rows).to_csv(f'{out}/var_summary_Q_chm13_vs_before_and_clinvar.tsv', sep='\t', index=False)
print('summaries written')
print('assembled', sorted(os.listdir(out)))
