#!/usr/bin/env python
"""Follow-up part 1: headline coverage comparisons under three duplicate rules.
  markdup   samtools markdup -r (5' coordinate + strand)                 [values from out/cov_genome.tsv / out/cov_strata.tsv]
  nodedup   no duplicate removal                                          [scratch/sens/*.npz]
  fragdedup fragment-level rule (start+end+strand where the end is known) [scratch/sens/*.npz]
Outputs: out/cov_dedup_sensitivity_values.tsv (library x arm x region x rule), out/cov_dedup_sensitivity.tsv (paired statistics, long),
out/cov_dedup_sensitivity_summary.tsv (the three rules side by side with robustness verdicts), out/cov_dedup_readlen.tsv."""
import sys, os, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cov_common import *
from cov_lib import Res
from cov_statfun import paired
OUT = f'{W}/out'
libs = libraries(); prim = [l for l in libs if not l.startswith('Brazil')]; exo = [l for l in prim if l != 'Enoque65']
GROUPS = {'primary24': prim, 'exome23': exo, 'shotgun_Enoque65': ['Enoque65'], 'sensitivity_Brazil2': ['Brazil2'], 'sensitivity_Brazil12': ['Brazil12']}
REG = ['primary_chr1-22_X_Y', 'chrY', 'cds', 'notdifficult', 'lowmappability', 'segdups', 'cds_x_lowmappability', 'cds_x_segdups', 'MHC', 'chrX_PAR', 'cmrg_gene_spans']
res = {b: Res(b, read_beds=False) for b in BUILDS}
def sel(r, name):
    bit = lambda n: ((r.masks >> r.bits.index(n)) & 1).astype(bool)
    if name.startswith('cds_x_'):
        s = name[6:]
        return (bit('cds') & bit(s) & bit('nonN')) if s in r.bits else None
    return (bit(name) & bit('nonN')) if name in r.bits else None
V = []; RL = []
for lib in libs:
    for arm, (suffix, build, kind, src) in ARMS.items():
        r = res[build]; z = np.load(f'{W}/scratch/sens/{lib}.{arm}.npz'); nonN = ((r.masks >> 0) & 1).astype(bool)
        st = dict(l.strip().split(': ') for l in open(f'{W}/scratch/dedup/{lib}.{arm}.markdup_stats.txt') if ': ' in l)
        RL.append(dict(library=lib, arm=arm, reads_mapq25_primary=int(z['reads_nodedup'].sum()), reads_kept_markdup=int(st['WRITTEN']), reads_distinct_5prime_strand=int(z['reads_u5'].sum()),
                       check_distinct_5prime_equals_markdup=int(z['reads_u5'].sum()) == int(st['WRITTEN']), check_filtered_equals_markdup_READ=int(z['reads_nodedup'].sum()) == int(st['READ']),
                       reads_kept_fragdedup=int(z['reads_fragdedup'].sum()), full_length_read_lengths=','.join(map(str, z['full_lengths'].tolist())) or 'none (all reads are collapsed pairs)',
                       reads_full_length=int(z['n_full']), pct_reads_full_length=100 * int(z['n_full']) / max(1, int(z['reads_nodedup'].sum())), reads_full_length_kept_fragdedup=int(z['n_full_kept']),
                       max_read_length=int(np.flatnonzero(z['qlen_hist']).max()), max_depth_nodedup=int(z['maxd_nodedup']), max_depth_fragdedup=int(z['maxd_fragdedup'])))
        for rule in ('nodedup', 'fragdedup'):
            t = z[rule]; rd = z['reads_' + rule]
            for name in REG:
                if name == 'primary_chr1-22_X_Y': x = t[[0, 1, 2]][:, nonN].sum((0, 1)); nb = int(r.combo_bp[[0, 1, 2]][:, nonN].sum()); nr = int(rd[[0, 1, 2]].sum())
                elif name == 'chrY': x = t[[2]][:, nonN].sum((0, 1)); nb = int(r.combo_bp[[2]][:, nonN].sum()); nr = int(rd[2])
                else:
                    s = sel(r, name)
                    if s is None: continue
                    x = t[:, s].sum((0, 1)); nb = int(r.combo_bp[:, s].sum()); nr = np.nan
                V.append(dict(library=lib, arm=arm, coord_build=build, dedup_rule=rule, region=name, region_nonN_bp=nb, reads=nr, bp_ge1x=int(x[0]), bp_ge3x=int(x[1]), bp_ge10x=int(x[2]), aligned_bases_bp=int(x[3])))
g = pd.read_csv(f'{OUT}/cov_genome.tsv', sep='\t'); s = pd.read_csv(f'{OUT}/cov_strata.tsv', sep='\t')
g = g[g.library.isin(libs) & g.scope.isin(['primary_chr1-22_X_Y', 'chrY'])].rename(columns={'scope': 'region', 'ref_nonN_bp': 'region_nonN_bp', 'reads_dedup': 'reads'})
s = s[s.library.isin(libs) & s.region.isin(REG)].rename(columns={'nonN_bp': 'region_nonN_bp'}); s['reads'] = np.nan
cols = ['library', 'arm', 'coord_build', 'region', 'region_nonN_bp', 'reads', 'bp_ge1x', 'bp_ge3x', 'bp_ge10x', 'aligned_bases_bp']
m = pd.concat([g[cols], s[cols]]); m.insert(3, 'dedup_rule', 'markdup')
V = pd.concat([m, pd.DataFrame(V)], ignore_index=True)
V['pct_ge1x'] = 100 * V.bp_ge1x / V.region_nonN_bp; V['mean_depth_x'] = V.aligned_bases_bp / V.region_nonN_bp
V['reads'] = V.reads.round().astype('Int64')
V.to_csv(f'{OUT}/cov_dedup_sensitivity_values.tsv', sep='\t', index=False, float_format='%.10g')
RL = pd.DataFrame(RL); RL.to_csv(f'{OUT}/cov_dedup_readlen.tsv', sep='\t', index=False, float_format='%.6g')
print('values rows', len(V), '| u5 == markdup WRITTEN in', int(RL.check_distinct_5prime_equals_markdup.sum()), 'of', len(RL), '| filtered == markdup READ in', int(RL.check_filtered_equals_markdup_READ.sum()), flush=True)
# consistency: the nodedup region sizes must equal the markdup ones
chk = V.pivot_table(index=['library', 'arm', 'region'], columns='dedup_rule', values='region_nonN_bp'); assert (chk.nunique(axis=1) == 1).all()
COMP = [('chm13_to_hs37d5', 'hs37d5', 'lifted_vs_direct_same_coordinates'), ('cn1_to_hs37d5', 'hs37d5', 'lifted_vs_direct_same_coordinates'),
        ('chm13_to_grch38', 'grch38', 'lifted_vs_direct_same_coordinates'), ('cn1_to_grch38', 'grch38', 'lifted_vs_direct_same_coordinates'),
        ('grch38', 'hs37d5', 'direct_vs_hs37d5_absolute'), ('chm13', 'hs37d5', 'direct_vs_hs37d5_absolute'), ('cn1', 'hs37d5', 'direct_vs_hs37d5_absolute'),
        ('cn1_to_hs37d5', 'chm13_to_hs37d5', 'cn1_vs_chm13_lifted_same_coordinates'), ('cn1_to_grch38', 'chm13_to_grch38', 'cn1_vs_chm13_lifted_same_coordinates'),
        ('cn1', 'chm13', 'cn1_vs_chm13_direct_absolute')]
Vi = V.set_index(['dedup_rule', 'arm', 'region', 'library']).sort_index(); rows = []
for test, ref, fam in COMP:
    for rule in ('markdup', 'nodedup', 'fragdedup'):
        for region in REG:
            if (rule, test, region) not in Vi.index.droplevel(3) or (rule, ref, region) not in Vi.index.droplevel(3): continue
            A = Vi.loc[(rule, test, region)]; B = Vi.loc[(rule, ref, region)]
            for metric in ('bp_ge1x', 'aligned_bases_bp'):
                for gname, gl in GROUPS.items():
                    stt = paired(A[metric].reindex(gl).values.astype(float), B[metric].reindex(gl).values.astype(float))
                    if stt: rows.append(dict(comparison_family=fam, test_arm=test, ref_arm=ref, region=region, metric=metric, library_group=gname, dedup_rule=rule, **stt))
S = pd.DataFrame(rows); S.to_csv(f'{OUT}/cov_dedup_sensitivity.tsv', sep='\t', index=False, float_format='%.10g')
# ---- side-by-side summary with robustness verdicts
key = ['comparison_family', 'test_arm', 'ref_arm', 'region', 'metric', 'library_group']
W_ = S.pivot_table(index=key, columns='dedup_rule', values=['median_rel_diff_pct', 'rel_ci95_low', 'rel_ci95_high', 'wilcoxon_p', 'n_gain', 'n_loss', 'n_libraries', 'median_diff'], aggfunc='first')
out = []
for k, r in W_.iterrows():
    d = dict(zip(key, k)); n = int(r[('n_libraries', 'markdup')])
    e = {}
    for rule in ('markdup', 'nodedup', 'fragdedup'):
        for c in ('median_rel_diff_pct', 'rel_ci95_low', 'rel_ci95_high', 'wilcoxon_p', 'n_gain', 'n_loss', 'median_diff'): d[f'{c}_{rule}'] = r[(c, rule)]
        e[rule] = r[('median_rel_diff_pct', rule)]
    d['n_libraries'] = n
    v = np.array([e['markdup'], e['nodedup'], e['fragdedup']], float)
    sg = np.sign(np.where(np.abs(v) < 1e-9, 0, v)); d['sign_same_all_rules'] = bool(len(set(sg)) == 1)
    if n > 1:
        p = np.array([r[('wilcoxon_p', x)] for x in ('markdup', 'nodedup', 'fragdedup')], float); sig = np.where(np.isfinite(p), p < 0.05, False)
        d['significant_p05_markdup'], d['significant_p05_nodedup'], d['significant_p05_fragdedup'] = map(bool, sig); d['significance_same_all_rules'] = bool(len(set(sig)) == 1)
    else:
        d['significant_p05_markdup'] = d['significant_p05_nodedup'] = d['significant_p05_fragdedup'] = d['significance_same_all_rules'] = np.nan
    a = np.abs(v); d['size_ratio_max_over_min'] = float(a.max() / a.min()) if a.min() > 0 else (1.0 if a.max() == 0 else np.inf)
    d['max_abs_shift_vs_markdup_pct_points'] = float(np.nanmax(np.abs(v[1:] - v[0])))
    size_ok = (d['size_ratio_max_over_min'] <= 2) or (d['max_abs_shift_vs_markdup_pct_points'] <= 0.05)
    if n > 1:
        if d['sign_same_all_rules'] and d['significance_same_all_rules'] and size_ok: verdict = 'robust: same sign, same significance, size within 2-fold or 0.05 percentage points'
        elif d['sign_same_all_rules'] and d['significance_same_all_rules']: verdict = 'sign and significance robust; size depends on the duplicate rule'
        elif d['sign_same_all_rules']: verdict = 'sign robust; significance depends on the duplicate rule'
        elif not any(sig): verdict = 'not significant under any rule (sign of the median varies)'
        else: verdict = 'NOT robust: sign changes with the duplicate rule'
    else:
        verdict = ('single library: same sign under all rules' if d['sign_same_all_rules'] else 'single library: sign changes with the duplicate rule') + ('' if size_ok else '; size depends on the rule')
    d['verdict'] = verdict; out.append(d)
SS = pd.DataFrame(out); SS.to_csv(f'{OUT}/cov_dedup_sensitivity_summary.tsv', sep='\t', index=False, float_format='%.6g')
print('stats rows', len(S), 'summary rows', len(SS)); print(SS[SS.library_group == 'primary24'].verdict.value_counts().to_string())
