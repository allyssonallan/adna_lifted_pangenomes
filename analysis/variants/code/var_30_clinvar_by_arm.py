#!/usr/bin/env python3
"""Part D: ClinVar 2-star P/LP panel and earlier project findings, per arm. AGGREGATE output only (no library names
next to a genotype at a clinically relevant site; per-library values are restricted to technical coverage counts).

Usage: var_30_clinvar_by_arm.py <outdir>
Inputs: panel/tracked_sites.tsv (panel variants + prior findings on hs37d5 / GRCh38 / CHM13 coordinates),
        panel/pileup_<arm>.tsv.gz (var_25_site_pileup.py: reads per base and library at every tracked position),
        genotype QC tables of the six arms and of the existing CHM13 call set.
"""
import sys, os, collections
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import var_lib as V

out = sys.argv[1]; os.makedirs(out, exist_ok=True)
WS, R = V.WS, V.R
ARMS = {'hs37d5_direct': 'hs37d5', 'hs37d5_from_chm13': 'hs37d5', 'hs37d5_from_cn1': 'hs37d5',
        'grch38_direct': 'grch38', 'grch38_from_chm13': 'grch38', 'grch38_from_cn1': 'grch38', 'chm13_native': 'chm13'}
if os.environ.get('VAR_ARMS'):                      # testing hook: restrict to some arms
    ARMS = {a: b for a, b in ARMS.items() if a in os.environ['VAR_ARMS'].split(',')}
GT = {a: f'{WS}/vc/{a}/{a}.genotypes.filtered.tsv.gz' for a in ARMS}
GT['chm13_native'] = f'{R}/full/vc/chm13/chm13.genotypes.filtered.tsv.gz'
T = pd.read_csv(f'{WS}/panel/tracked_sites.tsv', sep='\t', dtype=str)
pan = pd.read_csv(f'{WS}/panel/panel_crossbuild.tsv', sep='\t', dtype=str).set_index('clinvar_id')
LSETS = {'primary24': V.PRIMARY, 'all26': V.LIBS}

arm_rows, site_rows, prior_rows, lib_rows = [], [], [], []
for arm, build in ARMS.items():
    t = T.dropna(subset=[f'{build}_pos']).copy()
    t['chrom'] = t[f'{build}_chrom']; t['pos'] = t[f'{build}_pos'].astype(float).astype(int)
    t['a'] = t[f'{build}_a']; t['b'] = t[f'{build}_b']
    t['key'] = t.chrom + ':' + t.pos.astype(str) + ':' + t.a + ':' + t.b
    t['ck'] = t.chrom + ':' + t.pos.astype(str)
    pl = pd.read_csv(f'{WS}/panel/pileup_{arm}.tsv.gz', sep='\t', dtype={'chrom': str})
    pl['n'] = pl.count_fwd + pl.count_rev; pl['ck'] = pl.chrom + ':' + pl.pos.astype(str)
    g = V.load_gt(GT[arm]); g = g[g.key.isin(set(t.key))]
    for ls, libs in LSETS.items():
        p = pl[pl.library.isin(libs)]
        dp = p.groupby(['ck', 'library'], observed=True).n.sum()                       # depth per position x library
        cov1 = dp.groupby('ck').size(); cov3 = dp[dp >= 3].groupby('ck').size()
        per_lib3 = dp[dp >= 3].groupby('library', observed=True).size()
        base = p.groupby(['ck', 'base']).n.sum()
        gp = g[g['sample'].isin(libs)]
        npre = gp.groupby('key').size(); npass = gp[gp['pass'] == 1].groupby('key').size()
        nhet = gp[(gp['pass'] == 1) & (gp.het == 1)].groupby('key').size()
        t2 = t.assign(n_libs_dp1=t.ck.map(cov1).fillna(0).astype(int), n_libs_dp3=t.ck.map(cov3).fillna(0).astype(int),
                      reads_a=[int(base.get((c, x), 0)) for c, x in zip(t.ck, t.a)], reads_b=[int(base.get((c, x), 0)) for c, x in zip(t.ck, t.b)],
                      n_nonref_genotypes_preQC=t.key.map(npre).fillna(0).astype(int), n_carriers_QC=t.key.map(npass).fillna(0).astype(int),
                      n_het_QC=t.key.map(nhet).fillna(0).astype(int))
        t2['n_hom_QC'] = t2.n_carriers_QC - t2.n_het_QC
        P = t2[t2.category == 'clinvar_panel']
        pos = P.drop_duplicates('ck')
        fr = gp[(gp['pass'] == 0) & gp.key.isin(set(P.key))].fail_reasons.astype(str)
        frc = collections.Counter(r for v in fr for r in v.split(','))
        pre = P[P.n_nonref_genotypes_preQC > 0]; car = P[P.n_carriers_QC > 0]
        dmg = lambda d: round(100 * ((d.a + d.b).isin(['CT', 'GA'])).mean(), 2) if len(d) else np.nan
        d = {'n_panel_variants_total': int((T.category == 'clinvar_panel').sum()), 'n_panel_variants_with_coordinates': len(P),
             'n_panel_positions_with_coordinates': len(pos),
             'n_panel_positions_covered_dp1_in_ge1_library': int((pos.n_libs_dp1 >= 1).sum()),
             'n_panel_positions_covered_dp3_in_ge1_library': int((pos.n_libs_dp3 >= 1).sum()),
             'n_panel_positions_covered_dp3_in_ge2_libraries': int((pos.n_libs_dp3 >= 2).sum()),
             'pct_panel_positions_covered_dp3_in_ge1_library': round(100 * (pos.n_libs_dp3 >= 1).mean(), 3),
             'n_library_x_position_pairs_dp3': int(pos.n_libs_dp3.sum()),
             'median_panel_positions_dp3_per_library': float(per_lib3.reindex(libs).fillna(0).median()),
             'n_variants_with_nonref_genotype_preQC': len(pre), 'n_nonref_genotypes_preQC': int(pre.n_nonref_genotypes_preQC.sum()),
             'pct_damage_type_of_variants_preQC': dmg(pre),
             'n_variants_with_QC_passing_carrier': len(car), 'n_QC_passing_carrier_genotypes': int(car.n_carriers_QC.sum()),
             'n_QC_passing_het': int(car.n_het_QC.sum()), 'n_QC_passing_hom': int(car.n_hom_QC.sum()),
             'n_variants_high_tier_ge2_carriers': int((car.n_carriers_QC >= 2).sum()),
             'pct_damage_type_of_variants_with_QC_passing_carrier': dmg(car),
             **{f'n_failing_genotypes_reason_{k}': v for k, v in sorted(frc.items())}}
        for m, v in d.items():
            arm_rows.append({'arm': arm, 'coordinate_system': build, 'library_set': ls, 'metric': m, 'value': v})
        for r in car.itertuples():
            site_rows.append({'arm': arm, 'library_set': ls, 'site_id': r.site_id, 'gene': r.label, 'allele_change_on_arm': f'{r.a}>{r.b}',
                              'damage_type': int((r.a + r.b) in ('CT', 'GA')), 'n_libraries_dp3': r.n_libs_dp3, 'n_QC_passing_carriers': r.n_carriers_QC,
                              'n_het': r.n_het_QC, 'n_hom': r.n_hom_QC, 'n_nonref_genotypes_preQC': r.n_nonref_genotypes_preQC,
                              'pooled_reads_ref_allele': r.reads_a, 'pooled_reads_PLP_allele': r.reads_b})
        if ls == 'all26':
            for lib in libs:
                lib_rows.append({'arm': arm, 'library': lib, 'library_set': 'primary' if lib in V.PRIMARY else 'sensitivity_Brazil',
                                 'n_panel_positions_dp3': int(per_lib3.get(lib, 0)),
                                 'n_panel_positions_dp1': int(dp.groupby('library', observed=True).size().get(lib, 0))})
        # prior findings / paralogue sites / HLA-DQA1
        Q = t2[t2.category != 'clinvar_panel']
        for r in Q.itertuples():
            d6 = dp[dp.index.get_level_values(0) == r.ck]; d6 = d6[d6 >= 6]
            # crude read-fraction genotype classes among libraries with depth >= 6 (aggregate counts)
            cls = collections.Counter()
            for (ck, lib), n in d6.items():
                pb = p[(p.ck == ck) & (p.library == lib)]
                fb = pb[pb.base == r.b].n.sum() / n
                cls['hom_a' if fb <= 0.15 else 'hom_b' if fb >= 0.85 else 'het'] += 1
            tot = r.reads_a + r.reads_b
            prior_rows.append({'site_id': r.site_id, 'category': r.category, 'label': r.label, 'arm': arm, 'coordinate_system': build,
                               'library_set': ls, 'position_on_arm': r.ck, 'allele_a': r.a, 'allele_b': r.b,
                               'reference_base_is': 'a' if (build != 'chm13' or r.chm13_refbase == r.a) else 'b',
                               'n_libraries_dp1': r.n_libs_dp1, 'n_libraries_dp3': r.n_libs_dp3, 'pooled_reads_a': r.reads_a, 'pooled_reads_b': r.reads_b,
                               'pooled_fraction_b': round(r.reads_b / tot, 4) if tot else np.nan,
                               'n_libraries_dp6': len(d6), 'dp6_readfraction_classes_homA_het_homB': f"{cls['hom_a']}/{cls['het']}/{cls['hom_b']}",
                               'n_nonref_genotypes_preQC_a_to_b': r.n_nonref_genotypes_preQC, 'n_QC_passing_carriers_a_to_b': r.n_carriers_QC,
                               'n_QC_passing_het': r.n_het_QC, 'n_QC_passing_hom': r.n_hom_QC,
                               'all_het_signature': int(r.n_carriers_QC >= 2 and r.n_het_QC == r.n_carriers_QC),
                               'excess_het_flag_ge5_ge80pct': int(r.n_carriers_QC >= 5 and r.n_het_QC / max(1, r.n_carriers_QC) >= 0.8)})
pd.DataFrame(arm_rows).to_csv(f'{out}/var_clinvar_by_arm.tsv', sep='\t', index=False)
S = pd.DataFrame(site_rows)
S = S.join(pan[['panel_clnsig', 'panel_clnrevstat', 'mc', 'cv37_clnsig']], on=S.site_id.str.replace('clinvar_', ''))
S.to_csv(f'{out}/var_clinvar_carrier_sites_by_arm.tsv', sep='\t', index=False)
pd.DataFrame(prior_rows).to_csv(f'{out}/var_prior_findings.tsv', sep='\t', index=False)
L = pd.DataFrame(lib_rows); L.to_csv(f'{out}/var_clinvar_panel_coverage_by_library.tsv', sep='\t', index=False)
ps = []
for sysn, ref in (('hs37d5', 'hs37d5_direct'), ('grch38', 'grch38_direct')):
    if ref not in ARMS:
        continue
    for test in [a for a, b in ARMS.items() if b == sysn and a != ref] + (['chm13_native'] if sysn == 'hs37d5' else []):
        for m in ('n_panel_positions_dp3', 'n_panel_positions_dp1'):
            W = L[L.library_set == 'primary'].pivot(index='library', columns='arm', values=m)
            st = V.hl_ci((W[test] - W[ref]).values.astype(float))
            ps.append({'metric': m, 'arm_reference': ref, 'arm_test': test, 'n_libraries': st['n'], 'median_reference': float(W[ref].median()),
                       'median_test': float(W[test].median()), 'median_paired_difference_test_minus_reference': st['median'],
                       'hodges_lehmann_difference': st['hl'], 'ci95_low': st['lo'], 'ci95_high': st['hi'], 'wilcoxon_signed_rank_p': st['p'],
                       'n_libraries_test_gt_reference': int((W[test] > W[ref]).sum()), 'n_libraries_test_lt_reference': int((W[test] < W[ref]).sum())})
pd.DataFrame(ps).to_csv(f'{out}/var_clinvar_panel_coverage_paired_stats.tsv', sep='\t', index=False)
print('part D done', len(S), 'carrier site rows')
