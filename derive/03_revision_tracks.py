#!/usr/bin/env python
"""Referee revision (December 2026): numbers, workbook sheets and supplementary figures from the revision tracks.

Inputs are the aggregate tables in analysis/revision/<track>/tables (copied from the analysis machine; see
analysis/revision/README.md). Runs after derive/01_derive_tables_and_numbers.py: it adds N keys to
numbers/N_all.json, appends sheets to wb/ (numbered after the existing ones; key tab_<name>) and copies the track
plots into fig/ as Supplementary Figs 13-17.
"""
import json, math, os, shutil
import pandas as pd

N = json.load(open('numbers/N_all.json'))
A = 'analysis/revision/'
def rd(p, **k): return pd.read_csv(A + p, sep='\t', **k)
def pct(x, d=2, sign=True): return (f"{x:+.{d}f}" if sign else f"{x:.{d}f}").replace('-', '−')   # as in derive/01
def num(x):                                                       # half away from zero (812.5 -> 813)
    v = int(math.floor(abs(x) + 0.5)) * (1 if x >= 0 else -1); return f"{v:,}".replace("-", "\u2212")

idx = pd.read_csv('wb/_index.tsv', sep='\t')
def add(name, df, desc, src):
    n = len(idx) + 1; sheet = f"T{n:02d}_{name}"; assert len(sheet) <= 31, sheet
    df.to_csv(f'wb/{sheet}.tsv', sep='\t', index=False); idx.loc[len(idx)] = [sheet, desc, src, len(df), df.shape[1]]
    N['tab_' + name] = n

# %% numbers and sheets per track
# %% track B: ancient non-American control and six references (analysis/revision/B)
it = rd('B/tables/anc_interaction_test.tsv'); six = rd('B/tables/anc_divergence_six_refs.tsv'); four = rd('B/tables/anc_divergence_by_population.tsv')
grp = {'Europe+Africa': 'eurafr', 'Europe': 'eur', 'Africa': 'afr', 'East Asia': 'eas'}
pair = {('cn1+yao', 'chm13+hg002'): 'ea', ('cn1', 'chm13'): 'cn1chm13', ('yao', 'chm13'): 'yaochm13', ('cn1', 'hg002'): 'cn1hg002',
        ('yao', 'hg002'): 'yaohg002', ('yao', 'cn1'): 'yaocn1', ('hg002', 'chm13'): 'hg002chm13'}
for (r, b), pk in pair.items():
    for m, mk in (('other_mm', 'mm'), ('indels', 'ind')):
        d = it[(it.metric == m) & (it.reference == r) & (it.baseline == b)]
        a = d.iloc[0]; k = f'anc_{pk}_{mk}'
        N[f'{k}_amr'] = pct(a.americas_median); N[f'{k}_amr_ci'] = f"{pct(a.americas_ci_low)} to {pct(a.americas_ci_high)}"
        for _, x in d.iterrows():
            g = grp[x.comparison_group]
            N[f'{k}_{g}'] = pct(x.group_median); N[f'{k}_{g}_ci'] = f"{pct(x.group_ci_low)} to {pct(x.group_ci_high)}"
            N[f'{k}_amr_minus_{g}'] = pct(x.americas_minus_group); N[f'{k}_amr_minus_{g}_ci'] = f"{pct(x.diff_ci_low)} to {pct(x.diff_ci_high)}"
N['anc_n_amr'] = int(it.americas_n.iloc[0])
g6 = six[six.level == 'group'].set_index(['group', 'reference', 'baseline', 'metric'])
for gname, gk in (('Americas_exome', 'amrex'), ('Americas_shotgun', 'amrsg'), ('Europe', 'eur'), ('Africa', 'afr'), ('East Asia', 'eas')):
    x = g6.loc[(gname, 'cn1+yao', 'chm13+hg002', 'other_mm')]
    N[f'anc_n_{gk}'] = int(x.n_libraries); N[f'anc_ea_mm_{gk}'] = pct(x.rel_pct); N[f'anc_ea_mm_{gk}_ci'] = f"{pct(x.ci_low)} to {pct(x.ci_high)}"
    N[f'anc_ea_mm_{gk}_nbelow'] = int(x.libs_ci_below0); N[f'anc_ea_mm_{gk}_nabove'] = int(x.libs_ci_above0)
L = six[(six.level == 'library') & (six.reference == 'cn1+yao') & (six.baseline == 'chm13+hg002') & (six.metric == 'other_mm')]
amr = L[L.group.str.startswith('Americas')]
N['anc_ea_mm_amr_nbelow'] = int((amr.ci_high < 0).sum()); N['anc_ea_mm_amr_nabove'] = int((amr.ci_low > 0).sum())
N['anc_ea_mm_eurafr_nabove'] = int((L[L.group.isin(['Europe', 'Africa'])].ci_low > 0).sum())
for s, k in (('Enoque65', 'enq'), ('AMR_Anzick1', 'anzick'), ('AFR_Mota', 'mota'), ('AFR_NAII', 'naii')):
    N[f'anc_ea_mm_{k}'] = pct(L[L['sample'] == s].rel_pct.iloc[0])
b1 = L[~L.group.str.startswith('Americas_exome') & (L['sample'] != 'Enoque65')]
N['anc_b1_reads_min'] = f"{b1.median_reads.min() / 1e6:.2f}"; N['anc_b1_reads_max'] = f"{b1.median_reads.max() / 1e6:.1f}"
N['anc_b1_n'] = len(b1)
g4 = four[four.level == 'group'].set_index(['group', 'reference', 'baseline', 'metric'])
for gname, gk in (('Americas_exome', 'amrex'), ('Americas_shotgun', 'amrsg'), ('Europe', 'eur'), ('Africa', 'afr'), ('East Asia', 'eas')):
    for (r, b), pk in ((('cn1', 'chm13'), 'cn1chm13'), (('chm13', 'hs37d5'), 'chm13hs37d5'), (('cn1', 'hs37d5'), 'cn1hs37d5')):
        N[f'anc4_{pk}_{gk}'] = pct(g4.loc[(gname, r, b, 'other_mm')].rel_pct)
ab = six[(six.level == 'library_absolute') & (six.metric == 'other_mm')].groupby(['group', 'reference']).abs_mean.median()
for gname, gk in (('Americas_exome', 'amrex'), ('Europe', 'eur'), ('East Asia', 'eas'), ('Africa', 'afr')):
    for r in ('hs37d5', 'chm13', 'cn1', 'yao', 'hg002'):
        N[f'anc_abs_{gk}_{r}'] = f"{ab.loc[(gname, r)]:.4f}"
add('anc_libraries', rd('B/tables/B_manifest.tsv'), 'Ancient control libraries: accessions, site, period, library type and UDG status as deposited, read counts; metadata only.', 'analysis/revision/B/tables/B_manifest.tsv')
add('anc_divergence_six_refs', six, "Ancient control: non-damage mismatch and indel rate per read on reads with MAPQ>=25 on six references (hs37d5, GRCh38, CHM13, CN1, T2T-YAO, HG002), deduplicated on the hs37d5 5' end; per library (1-Mb block bootstrap) and per group (bootstrap over libraries).", 'analysis/revision/B/tables/anc_divergence_six_refs.tsv')
add('anc_divergence_four_refs', four, 'As the six-reference sheet, for the four original references on reads shared by those four.', 'analysis/revision/B/tables/anc_divergence_by_population.tsv')
add('anc_interaction_test', it, 'Pre-specified interaction test: East Asian (CN1+YAO) versus non-East-Asian (CHM13+HG002) T2T contrast, and each pairwise contrast, American libraries against each comparison group.', 'analysis/revision/B/tables/anc_interaction_test.tsv')

# %% Referee revision (Dec 2026): tracks C (lift controls; Supplementary Note 12, Fig. 14) and E (CN1 chain validation,
# CN1-derived deferral regions, HLA-DQA1 at reference level; Supplementary Note 13, Fig. 15). Aggregate tables only.
# Expects in scope: rd(p) -> DataFrame of 'analysis/revision/' + p (tab-separated; .gz handled by pandas),
# pct(x, d=2, sign=True), num(x), add(name, df, desc, src), N. Simulated profile names: 'user' = exome-like (Lindo300).
import os
def _fi(x): return num(int(x))                                                   # 4,133 / −153,316
def _fs(x): return ('+' if x >= 0.5 else '') + num(x)                             # +2,635 / −78 / 0
def _p(x, d=1): return pct(x, d, sign=False)

# ---------- C: simulated controls (same gargammel S1 reads as T10; hs37d5 = GRCh37)
_lc = rd('C/tables/lift_controls.tsv')
def _lcr(arm, st, lp='Lindo300', dl='user'):
    r = _lc[(_lc.length_profile == lp) & (_lc.damage_level == dl) & (_lc.arm == arm) & (_lc.stratum == st)]
    assert len(r) == 1, (arm, st, lp, dl, len(r)); return r.iloc[0]
for _st, _k in [('notdifficult', 'nd'), ('alldifficult', 'ad'), ('segdups', 'sd'), ('contig_primary_1_22_X', 'chr')]:
    for _a in ('chm13', 'cn1'):
        r = _lcr(f'{_a}_to_hs37d5', _st)
        # the net change decomposes exactly into newly confident, lost and moved reads; must match T10 / gain_* keys
        assert r.gained_correct_net == r.new_conf_correct - r.lost_conf_correct - r.both_conf_now_incorrect_was_correct + r.both_conf_now_correct_was_incorrect
        assert r.gained_incorrect_net == r.new_conf_incorrect - r.lost_conf_incorrect + r.both_conf_now_incorrect_was_correct - r.both_conf_now_correct_was_incorrect
        N[f'gainx_{_k}_{_a}_newc'] = _fi(r.new_conf_correct); N[f'gainx_{_k}_{_a}_newi'] = _fi(r.new_conf_incorrect)
        N[f'gainx_{_k}_{_a}_prec'] = _p(100 * r.precision_new_conf)
        N[f'gainx_{_k}_{_a}_moved'] = _fi(r.both_conf_now_incorrect_was_correct)   # confident in both routes, correct -> wrong
        N[f'gainx_{_k}_{_a}_lostc'] = _fi(r.lost_conf_correct)
for _k in ('nd', 'ad', 'chr'):   # cross-check with the T10-based keys already in N
    for _a in ('chm13', 'cn1'):
        if f'gain_{_k}_{_a}_c' in N:
            assert N[f'gain_{_k}_{_a}_c'] == _fi(_lcr(f'{_a}_to_hs37d5', {'nd': 'notdifficult', 'ad': 'alldifficult', 'chr': 'contig_primary_1_22_X'}[_k]).gained_correct_net), _k
for _st, _k in [('notdifficult', 'nd'), ('alldifficult', 'ad'), ('segdups', 'sd')]:      # ranges over the 3 read sets
    for _a in ('chm13', 'cn1'):
        v = 100 * _lc[(_lc.arm == f'{_a}_to_hs37d5') & (_lc.stratum == _st)].precision_new_conf
        N[f'gainx_{_k}_{_a}_prec_min'] = _p(v.min()); N[f'gainx_{_k}_{_a}_prec_max'] = _p(v.max())
_chr = _lc[_lc.stratum == 'contig_primary_1_22_X']
for _a in ('grch38', 'chm13', 'cn1'):
    g = _chr[_chr.arm == f'{_a}_to_hs37d5']
    N[f'ctl_{_a}_netc_min'] = _fi(g.gained_correct_net.min()); N[f'ctl_{_a}_netc_max'] = _fi(g.gained_correct_net.max())
    N[f'ctl_{_a}_neti_min'] = _fi(g.gained_incorrect_net.min()); N[f'ctl_{_a}_neti_max'] = _fi(g.gained_incorrect_net.max())
_g38 = _lcr('grch38_to_hs37d5', 'contig_primary_1_22_X').gained_correct_net
N['ctl_fold_chm13'] = f"{_lcr('chm13_to_hs37d5', 'contig_primary_1_22_X').gained_correct_net / _g38:.0f}"
N['ctl_fold_cn1'] = f"{_lcr('cn1_to_hs37d5', 'contig_primary_1_22_X').gained_correct_net / _g38:.0f}"
g = _lc[_lc.arm.isin(['chm13_to_hs37d5', 'cn1_to_hs37d5']) & (_lc.stratum == 'contig_hs37d5_decoy')]
N['ctl_decoy_lost_min'] = _fi(-g.gained_correct_net.max()); N['ctl_decoy_lost_max'] = _fi(-g.gained_correct_net.min())
for _lab, _pat in [('union', r'^union_mapq_(chm13|cn1)$'), ('ups', r'^upstream_rules_mq30_as100_hd5_bwaaln_src_bwamem_realign_(chm13|cn1)$'),
                   ('upsnoas', r'^upstream_rules_mq30_hd5_noAS_bwaaln_src_bwamem_realign_(chm13|cn1)$'), ('bwamem', r'^direct_hs37d5_bwamem$'),
                   ('wrap', r'^(chm13|cn1)_to_hs37d5$'), ('direct', r'^direct_hs37d5$')]:
    g = _chr[_chr.arm.str.match(_pat)]; assert len(g), _lab
    N[f'{_lab}_netc_min'] = _fi(g.gained_correct_net.min()); N[f'{_lab}_netc_max'] = _fi(g.gained_correct_net.max())
    N[f'{_lab}_neti_min'] = _fi(g.gained_incorrect_net.min()); N[f'{_lab}_neti_max'] = _fi(g.gained_incorrect_net.max())
    N[f'{_lab}_prec_min'] = _p(100 * g.precision_new_conf.min()); N[f'{_lab}_prec_max'] = _p(100 * g.precision_new_conf.max())
    N[f'{_lab}_err_min'] = _p(g.err_rate_pct.min(), 3); N[f'{_lab}_err_max'] = _p(g.err_rate_pct.max(), 3)
_eq = rd('C/tables/lift_equivalence_checks.tsv')
N['recon_ncomb'] = str(len(_eq)); N['recon_ndiff'] = _fi(_eq[['diff_aligned', 'diff_contig_or_pos', 'diff_mapq', 'diff_confident_correct']].values.sum())

# ---------- C: real libraries (24), pooled
_rl = rd('C/tables/lift_controls_real_libraries.tsv').set_index('lift')
for _l, _k in [('grch38_to_hs37d5', 'g38to37'), ('hs37d5_to_grch38', 'g37to38'), ('cn1_to_hs37d5', 'cn1to37'), ('cn1_to_grch38', 'cn1to38'),
               ('chm13_to_hs37d5', 'c13to37'), ('chm13_to_grch38', 'c13to38')]:
    x = _rl.loc[_l]
    N[f'real_{_k}_netpct'] = pct(x.net_pct_of_direct, 3); N[f'real_{_k}_ngt0'] = str(int(x.libs_net_gt0))
    N[f'real_{_k}_netsym'] = _fs(x.net_sym); N[f'real_{_k}_nsymgt0'] = str(int(x.libs_netsym_gt0))

# ---------- C: commit-rule grid and damage-excluding edit distance, chromosomes 1-22 and X
_sw = rd('C/tables/lift_threshold_sweep.tsv.gz', usecols=['length_profile', 'damage_level', 'source', 'nm_type', 'commit_min_mapq', 'commit_max_ed', 'stratum',
                                                       'gained_correct_net', 'gained_incorrect_net', 'err_rate_pct', 'precision_new_conf'])
_swc = _sw[(_sw.nm_type == 'NM') & (_sw.stratum == 'contig_primary_1_22_X')]
def _sv(lp, src, mq, ed):
    r = _swc[(_swc.length_profile == lp) & (_swc.source == src) & (_swc.commit_min_mapq == mq) & (_swc.commit_max_ed == ed)]; assert len(r) == 1; return r.iloc[0]
N['sweep_n_mapq'] = str(_swc.commit_min_mapq.nunique()); N['sweep_n_ed'] = str(_swc.commit_max_ed.nunique())
N['sweep_n_grid'] = str(_swc[['commit_min_mapq', 'commit_max_ed']].drop_duplicates().shape[0])
N['sweep_ed_min'] = str(int(_swc.commit_max_ed.min())); N['sweep_ed_max'] = str(int(_swc.commit_max_ed.max()))
_t2t = _swc[_swc.source.isin(['chm13', 'cn1'])]
assert (_t2t.gained_incorrect_net > 0).all()                         # every setting adds misplacements
assert (_t2t[_t2t.commit_min_mapq >= 25].gained_correct_net > 0).all()  # MAPQ >= 25: always a net gain of correct placements
N['sweep_mq20_c13_user_netc'] = _fi(_sv('Lindo300', 'chm13', 20, 5).gained_correct_net)
for _a in ('chm13', 'cn1'):
    for _mq, _ed in [(25, 5), (30, 5), (25, 2)]:
        x = _sv('Lindo300', _a, _mq, _ed); _k = f'sweep_{_a}_mq{_mq}_ed{_ed}'
        N[_k + '_c'] = _fi(x.gained_correct_net); N[_k + '_i'] = _fi(x.gained_incorrect_net); N[_k + '_err'] = _p(x.err_rate_pct, 3)
    N[f'sweep_{_a}_ed2_cost'] = _fi(_sv('Lindo300', _a, 25, 5).gained_correct_net - _sv('Lindo300', _a, 25, 2).gained_correct_net)
_de = rd('C/tables/lift_damage_edit_distance.tsv'); _de = _de[_de.stratum == 'contig_primary_1_22_X'].copy()
_de['nm'] = _de.arm.str.extract(r'hd5_(.*)$')[0]; _de['src'] = _de.arm.str.split('_to_').str[0]
_ix = ['length_profile', 'damage_level', 'src']
_b = _de[_de.nm == 'NM'].set_index(_ix); _o = _de[_de.nm != 'NM'].set_index(_ix)
N['dmgnm_max_abs_dc'] = _fi((_o.gained_correct_net - _b.gained_correct_net.reindex(_o.index)).abs().max())
N['dmgnm_max_di'] = _fs((_o.gained_incorrect_net - _b.gained_incorrect_net.reindex(_o.index)).max())
N['dmgnm_cn1_user_inc_NM'] = _fi(_b.loc[('Lindo300', 'user', 'cn1')].gained_incorrect_net)
N['dmgnm_cn1_user_inc_excl'] = _fi(_o[_o.nm == 'NM_excl_all_CT_GA'].loc[('Lindo300', 'user', 'cn1')].gained_incorrect_net)

# ---------- E: reads simulated from CN1 (truth 'ind': 2-kb CN1 tiles aligned to the target, independent of any chain)
_ep = rd('E/tables/cn1_chain_validation_paired.tsv'); _er = rd('E/tables/cn1_chain_validation.tsv')
def _epr(prof, coord, arm, st, td='ind'):
    r = _ep[(_ep.profile == prof) & (_ep.coord == coord) & (_ep.arm == arm) & (_ep.stratum == st) & (_ep.truth_def == td)]; assert len(r) == 1, (prof, arm, st); return r.iloc[0]
def _err(prof, coord, arm, st, td='ind'):
    r = _er[(_er.profile == prof) & (_er.coord == coord) & (_er.arm == arm) & (_er.stratum == st) & (_er.truth_def == td)]; assert len(r) == 1, (prof, arm, st); return r.iloc[0]
_ntot = {p: _err(p, 'cn1', 'native_cn1', 'all', 'source').n_reads for p in ('user', 'untreated')}
N['esim_nreads_user'] = _fi(_ntot['user']); N['esim_nreads_untr'] = _fi(_ntot['untreated'])
for _prof, _pk in (('user', 'u'), ('untreated', 't')):
    for _arm, _ak in (('cn1_to_hs37d5', 'lift'), ('cn1d_to_hs37d5', 'liftd')):
        for _st, _sk in (('notdifficult', 'nd'), ('alldifficult', 'ad'), ('segdups', 'sd'), ('all', 'all')):
            r = _epr(_prof, 'hs37d5', _arm, _st); _k = f'esim_{_pk}_{_ak}_{_sk}'
            N[_k + '_gc'] = _fi(r.gained_correct); N[_k + '_gi'] = _fi(r.gained_incorrect)
            N[_k + '_pctwrong'] = _p(100 * r.gained_incorrect / (r.gained_correct + r.gained_incorrect), 2)
            N[_k + '_dc'] = _fs(r.d_correct); N[_k + '_di'] = _fs(r.d_incorrect)
    for _arm in ('direct_hs37d5', 'cn1_to_hs37d5', 'cn1d_to_hs37d5'):
        for _st, _sk in (('all', 'all'), ('segdups', 'sd'), ('alldifficult', 'ad'), ('notdifficult', 'nd')):
            x = _err(_prof, 'hs37d5', _arm, _st)
            N[f'esim_{_pk}_{_arm}_{_sk}_err'] = _p(x.error_rate_pct, 3); N[f'esim_{_pk}_{_arm}_{_sk}_sens'] = _p(x.sensitivity_pct, 2)
    for _arm in ('direct_grch38', 'cn1_to_grch38', 'cn1off_to_grch38'):
        x = _err(_prof, 'grch38', _arm, 'all'); N[f'esim_{_pk}_{_arm}_sens'] = _p(x.sensitivity_pct, 2); N[f'esim_{_pk}_{_arm}_err'] = _p(x.error_rate_pct, 3)
    r = _epr(_prof, 'grch38', 'cn1_to_grch38', 'all'); N[f'esim_{_pk}_lift38_dc'] = _fs(r.d_correct); N[f'esim_{_pk}_lift38_di'] = _fs(r.d_incorrect)
    for _arm, _ak in (('cn1_to_grch38', 'self'), ('cn1off_to_grch38', 'off')):      # reads the published chain can place
        r = _epr(_prof, 'grch38', _arm, 'truth_official_defined')
        N[f'echain_{_pk}_{_ak}_gc'] = _fi(r.gained_correct); N[f'echain_{_pk}_{_ak}_gi'] = _fi(r.gained_incorrect)
        N[f'echain_{_pk}_{_ak}_dc'] = _fs(r.d_correct); N[f'echain_{_pk}_{_ak}_di'] = _fs(r.d_incorrect)
    r = _epr(_prof, 'grch38', 'cn1off_to_grch38', 'cn1_absent_from_grch38_official(commit_source)')
    N[f'echain_{_pk}_off_gap_pct'] = _p(100 * r.n_reads / _ntot[_prof]); N[f'echain_{_pk}_off_gap_lostc'] = _fi(r.lost_correct)
    r = _epr(_prof, 'grch38', 'cn1_to_grch38', 'cn1_absent_from_grch38(commit_source)')
    N[f'echain_{_pk}_self_gap_pct'] = _p(100 * r.n_reads / _ntot[_prof])

# ---------- E: deferral regions (chr1-22,X,Y) and HLA-DQA1 at reference level
_db = rd('E/tables/cn1_defer_bed_comparison.tsv'); _db = _db[_db.contigs == 'chr1-22,X,Y']
def _dbr(prefix): r = _db[_db.comparison.str.startswith(prefix)]; assert len(r) == 1, prefix; return r.iloc[0]
for _c, _k in (('CHM13->hs37d5 recipe', '37'), ('CHM13->GRCh38 recipe', '38')):
    r = _dbr(_c); N[f'defer_shipped_{_k}_mb'] = _p(r.B_bp / 1e6); N[f'defer_rebuilt_{_k}_mb'] = _p(r.A_bp / 1e6)
    N[f'defer_rebuilt_{_k}_in_shipped'] = _p(100 * r.frac_A_in_B, 0)
for _c, _k in (('CN1->hs37d5 (self-built', '37'), ('CN1->GRCh38 (self-built', '38')):
    r = _dbr(_c); N[f'defer_cn1_{_k}_mb'] = _p(r.A_bp / 1e6); N[f'defer_cn1_{_k}_in_current'] = _p(100 * r.frac_A_in_B, 0)
_ms = rd('E/tables/dqa1/dqa1_msa_summary.tsv').set_index('assembly')
N['dqa1_cds_diff_chm13'] = str(int(_ms.loc['chm13', 'cds_msa_differences_vs_grch38'])); N['dqa1_aa_diff_chm13'] = str(int(_ms.loc['chm13', 'protein_msa_differences_vs_grch38']))
assert int(_ms.loc['cn1', 'cds_msa_differences_vs_grch38']) == 0 and int(_ms.loc['hs37d5', 'cds_msa_differences_vs_grch38']) == 0
_ns = rd('E/tables/dqa1/dqa1_nine_sites.tsv'); assert (_ns.cn1_base == _ns.hs37d5_base).all()
N['dqa1_sites_chm13_differs'] = str(int((_ns.chm13_base != _ns.hs37d5_base).sum()))
_ov = rd('E/tables/dqa1_defer_bed_overlap.tsv'); _cur = _ov[(_ov.target == 'grch38') & _ov.defer_bed.str.startswith('current')]
x = _cur[_cur['query'] == 'DQA1 CDS (MANE)'].iloc[0]; N['dqa1_defer_cds_cov'] = str(int(x.covered_bp)); N['dqa1_defer_cds_len'] = str(int(x.query_bp))
assert int(_cur[_cur['query'] == 'nine sites'].covered_bp.iloc[0]) == 9

# ---------- E: real libraries with CN1-derived deferral regions / published chain (24 libraries, pooled)
_pp = 'analysis/revision/E/tables/cn1_real_lift_decomposition_pooled.tsv'
if os.path.exists(_pp):
    # one row per (arm, compared_with): the original arm appears once per re-run arm, restricted to the same libraries
    # keys: ereal_<rerun>_<col> for the re-run arm, ereal_<rerun>_orig_<col> for the original arm on the same libraries
    for _r in rd('E/tables/cn1_real_lift_decomposition_pooled.tsv').itertuples(index=False):
        _k = 'ereal_' + _r.compared_with.replace('_to_', 'to') + ('_orig' if _r.arm.endswith('(original)') else '')
        for _c in ('net', 'net_sym'):
            if pd.notna(getattr(_r, _c)): N[f'{_k}_{_c}'] = _fs(getattr(_r, _c))
        for _c in ('libraries_net_gt0', 'libraries_netsym_gt0', 'n_libraries'):
            if pd.notna(getattr(_r, _c)): N[f'{_k}_{_c}'] = str(int(getattr(_r, _c)))
        for _c in ('pct_only_lifted_amb_all3',):
            if pd.notna(getattr(_r, _c)): N[f'{_k}_{_c}'] = _p(getattr(_r, _c), 1)
        if not _r.arm.endswith('(original)'):
            if _r.orig_only_lifted > 0: N[f'{_k}_nowdef_pct'] = _p(100 * _r.orig_only_lifted_now_deferred / _r.orig_only_lifted, 1)
            N[f'{_k}_unlift_pct'] = _p(100 * _r.committed_unliftable_unmapped / _r.committed, 1)

# ---------- workbook sheets (T41 = track B)
_swb = _sw[_sw.stratum.isin(['all', 'contig_primary_1_22_X', 'notdifficult', 'alldifficult', 'segdups', 'MHC'])]
add('lift_controls_sim', pd.concat([_lc, _eq.assign(kind='equivalence_check')], ignore_index=True),
    'Lift controls on simulated reads of known origin (S1 reads; exome-like and no damage with Lindo300 lengths, untreated with Enoque65 lengths; GRCh37 truth; MAPQ>=25): T2T lifts, GRC-to-GRC control lifts, rebuilt commit rule, union of two direct alignments, unmodified levioSAM2 preset, BWA-MEM; net change, newly confident, lost and moved reads, precision of newly confident reads, error rate; plus read-for-read equivalence of the rebuilt rule (kind = equivalence_check). damage_level "user" = exome-like.', 'analysis/revision/C/tables/lift_controls.tsv; lift_equivalence_checks.tsv')
add('lift_controls_real', _rl.reset_index(), 'Lift controls on the 24 real libraries, pooled: confident reads only after lifting or only after direct mapping, net and after removing reads no other reference places confidently, for the four T2T lifts and the two GRC-to-GRC lifts.', 'analysis/revision/C/tables/lift_controls_real_libraries.tsv')
add('lift_rule_sweep', pd.concat([_swb, _de.drop(columns=['nm', 'src'])], ignore_index=True),
    'Commit-rule grid (minimum MAPQ 20-37 x maximum edit distance 2-10; nm_type NM) and edit distances that ignore C->T/G->A (terminal 3 or 5 bases, or anywhere) on the simulated reads; selected strata. damage_level "user" = exome-like.', 'analysis/revision/C/tables/lift_threshold_sweep.tsv.gz (strata subset); lift_damage_edit_distance.tsv')
add('cn1_chain_validation', pd.concat([_er.assign(table='by_arm'), _ep.assign(table='paired_vs_direct')], ignore_index=True),
    'Reads simulated from CN1 v1.0.1 (exome-like = profile user, Lindo300; untreated, Enoque65): confident placements, error rate and sensitivity per arm and stratum (table = by_arm), and lifted-minus-direct gains (table = paired_vs_direct), against a chain-independent truth (ind: 2-kb CN1 tiles aligned to the target), the self-built chain (self) or the published v1.0 chain (official). Arms: cn1 = self-built chain with the distributed deferral regions; cn1d = CN1-derived deferral regions; cn1off = published v1.0 chain (chromosome 15 chain removed); cn1offd = published chain with CN1-derived deferral regions; native_cn1 = the reads mapped to CN1 itself, scored against their simulated origin (truth_def source).', 'analysis/revision/E/tables/cn1_chain_validation*.tsv')
add('cn1_defer_regions', rd('E/tables/cn1_defer_bed_comparison.tsv'), 'Deferral regions: recipe check (CHM13 regions rebuilt with the published recipe vs the distributed files) and CN1-derived vs distributed regions; sizes and overlap in bp.', 'analysis/revision/E/tables/cn1_defer_bed_comparison.tsv')
add('hla_dqa1_reference', pd.concat([rd('E/tables/dqa1/dqa1_region_identity.tsv').assign(table='region_identity'), _ms.reset_index().assign(table='msa_summary'), _ns.assign(table='nine_sites_reference_bases'),
                                          _ov.assign(table='deferral_coverage').replace({'rebuilt CHM13 (this track)': 'CHM13 regions rebuilt with the published recipe'})], ignore_index=True),
    'HLA-DQA1 at reference level only: CDS, exon and protein differences of each assembly against GRCh38 (table = msa_summary: differences counted in the sequence alignment, the values quoted in the text; table = region_identity: cds_diff, exon_diff and protein_aa_diff are position-by-position counts without alignment, which for CHM13 count every position after its 3-bp deletion), reference base at the nine sites of Lindo et al. 2016 Table 4, and coverage of the gene by the deferral regions. No reads typed, no individual genotyped.', 'analysis/revision/E/tables/dqa1/; dqa1_defer_bed_overlap.tsv')
if os.path.exists(_pp):
    add('cn1_real_lift_defer', pd.concat([rd('E/tables/cn1_real_lift_decomposition_pooled.tsv').assign(table='pooled_decomposition'),
                                              rd('E/tables/cn1_real_route_validation.tsv').assign(table='route_validation')], ignore_index=True),
        '24 real libraries: CN1 lifts with CN1-derived deferral regions (cn1d) and with the published v1.0 chain (cn1off) against the original CN1 lifts, pooled read-level decomposition; route validation (re-run lift reproduces the original confident set read for read in two libraries).', 'analysis/revision/E/tables/cn1_real_lift_decomposition_pooled.tsv; cn1_real_route_validation.tsv')

# %% tracks D, F, G: reference bias, paralogue screen, robustness and effective n (analysis/revision/D, F, G)
# Paste after the track B block of derive/03_revision_tracks.py. Uses N, rd, pct, num, add from that script.
# Aggregate tables only: no identity/kinship table, no site-level paralogue screen, no library_to_individual table.
def ci(lo, hi, d=2, sign=True): return f"{pct(lo, d, sign)} to {pct(hi, d, sign)}"
def pp(x, d=3): return pct(100 * x, d)                       # difference of fractions, in percentage points
P24 = 'POOLED_primary24'

# --- exome damage (T01): 3' G>A above 5' C>T
t01 = pd.read_csv('tables/existing/adna_qc__adna_qc_summary.tsv', sep='\t'); ex = t01[t01['sample'].str.startswith('Lindo')]
assert len(ex) == 23, len(ex)
N['ex_ga3_gt_ct5_n'] = int((ex.GtoA_3p_pos1 > ex.CtoT_5p_pos1).sum())

# --- D: reference bias at 1240K transversions
sq = rd('D/tables/D_sites_liftover_qc.tsv').set_index(['target', 'site_class', 'item']).n
N['rb_sites_common'] = num(sq[('all_four_systems', 'transversion', 'n_placed')])
rb = rd('D/tables/refbias_by_route.tsv'); rb = rb[rb.library == P24].set_index(['route', 'site_class', 'metric'])
r = rb.loc[('hs37d5_direct', 'all', 'alt37_fraction')]
N['rb_sites_covered'] = num(r.n_sites_with_reads); N['rb_reads_37'] = num(r.n_reads)
N['rb_alt_37direct'] = f"{r.estimate:.4f}"; N['rb_alt_37direct_ci'] = ci(r.ci_lo, r.ci_hi, 4, False)
for route, k in (('hs37d5_from_chm13', 'chm13lift'), ('hs37d5_from_cn1', 'cn1lift'), ('grch38_direct', '38direct'), ('chm13_direct', 'chm13direct'), ('cn1_direct', 'cn1direct')):
    N[f'rb_alt_{k}'] = f"{rb.loc[(route, 'all', 'alt37_fraction')].estimate:.4f}"
r = rb.loc[('hs37d5_direct', 'all', 'het_split_alt_fraction')]
N['rb_het_37direct'] = f"{r.estimate:.4f}"; N['rb_het_37direct_ci'] = ci(r.ci_lo, r.ci_hi, 4, False)
rdf = rd('D/tables/refbias_route_differences.tsv')
rdp = rdf[rdf.library == P24].set_index(['route_a', 'route_b', 'site_class', 'metric'])
for a, b, k in (('hs37d5_from_chm13', 'hs37d5_direct', 'chm13_37'), ('hs37d5_from_cn1', 'hs37d5_direct', 'cn1_37'),
                ('grch38_from_chm13', 'grch38_direct', 'chm13_38'), ('grch38_from_cn1', 'grch38_direct', 'cn1_38')):
    x = rdp.loc[(a, b, 'all', 'alt37_fraction')]; N[f'rb_{k}_diff_pp'] = pp(x.diff_a_minus_b); N[f'rb_{k}_diff_ci'] = ci(100 * x.ci_lo, 100 * x.ci_hi, 3)
    lib = rdf[(rdf.library_group == 'primary24') & (rdf.library != P24) & (rdf.route_a == a) & (rdf.route_b == b) & (rdf.site_class == 'all') & (rdf.metric == 'alt37_fraction')]
    assert len(lib) == 24, len(lib); N[f'rb_{k}_libs_up'] = int((lib.diff_a_minus_b > 0).sum())
for a, cls, k in (('chm13_direct', 'chm13_alt', 'chm13dir_chm13alt'), ('hs37d5_from_chm13', 'chm13_alt', 'chm13_37_chm13alt'),
                  ('cn1_direct', 'cn1_alt', 'cn1dir_cn1alt'), ('hs37d5_from_cn1', 'cn1_alt', 'cn1_37_cn1alt')):
    N[f'rb_{k}_pp'] = pp(rdp.loc[(a, 'hs37d5_direct', cls, 'alt37_fraction')].diff_a_minus_b, 2)
inh = [rdp.loc[(l, 'hs37d5_direct', c, 'alt37_fraction')].diff_a_minus_b / rdp.loc[(d_, 'hs37d5_direct', c, 'alt37_fraction')].diff_a_minus_b
       for l, d_, c in (('hs37d5_from_chm13', 'chm13_direct', 'chm13_alt'), ('hs37d5_from_cn1', 'cn1_direct', 'cn1_alt'))]
assert abs(inh[0] - inh[1]) < 0.02, inh; N['rb_inherit_pct'] = f"{100 * inh[0]:.0f}"
for a, k in (('hs37d5_from_chm13', 'chm13'), ('hs37d5_from_cn1', 'cn1')):
    x = rdp.loc[(a, 'hs37d5_direct', 'all', 'het_split_alt_fraction')]
    N[f'rb_het_{k}_37_diff_pp'] = pp(x.diff_a_minus_b); N[f'rb_het_{k}_37_diff_ci'] = ci(100 * x.ci_lo, 100 * x.ci_hi, 3)

# --- D: pseudo-haploid concordance
ph = rd('D/tables/D_pseudohaploid_concordance.tsv'); php = ph[(ph.library == P24) & (ph.site_class == 'all')].set_index(['route_a', 'route_b'])
x = php.loc[('hs37d5_direct', 'hs37d5_from_chm13')]; N['ph_pairs_n'] = num(x.n_sites_called_in_both)
for a, b, k in (('hs37d5_direct', 'hs37d5_from_chm13', 'chm13_37'), ('hs37d5_direct', 'hs37d5_from_cn1', 'cn1_37'),
                ('grch38_direct', 'grch38_from_chm13', 'chm13_38'), ('grch38_direct', 'grch38_from_cn1', 'cn1_38')):
    x = php.loc[(a, b)]; N[f'ph_{k}_excess'] = pct(x.excess_discordance_over_within_route, 5); N[f'ph_{k}_excess_ci'] = ci(x.excess_lo, x.excess_hi, 5)
    if k.endswith('_37'): N[f'ph_{k}_conc'] = f"{x.concordance_a_vs_b:.5f}"

# --- D: heterozygosity (pooled rows only in the workbook)
hz = rd('D/tables/D_heterozygosity_by_route.tsv'); hz10 = hz[hz.min_depth_all_routes == 10]
x = hz10[(hz10.library == P24) & (hz10.route == 'hs37d5_direct')].iloc[0]
N['het_pairs_n'] = num(x.n_sites); N['het_37direct'] = f"{x.het_call_fraction:.4f}"; N['het_37direct_ci'] = ci(x.hc_ci_lo, x.hc_ci_hi, 4, False)
N['het_libs_ge1000'] = int(((hz10.library_group == 'primary24') & (hz10.library != P24) & (hz10.route == 'hs37d5_direct') & (hz10.n_sites >= 1000)).sum())
dif = hz10[(hz10.library == P24) & hz10.route.str.contains('_minus_') & hz10.route.str.contains('_from_')]
assert dif.het_call_fraction.abs().max() < 0.0001; N['het_max_diff'] = '0.0001'

# --- D: genotype discordances of lifting (T15 asymmetry)
dp = rd('D/tables/D_t15_discordance_profile.tsv').set_index(['pair', 'class', 'metric']).value
PR = {'chm13': 'hs37d5_direct__vs__hs37d5_from_chm13', 'cn1': 'hs37d5_direct__vs__hs37d5_from_cn1'}
st = rd('D/tables/D_t15_strata.tsv').set_index(['pair', 'class']).pct_segdup_or_lowmap
rf = rd('D/tables/D_t15_read_fate.tsv'); lo = rd('D/tables/D_t15_lost_read_origin.tsv')
for k, p_ in PR.items():
    N[f't15_het_to_hom_{k}'] = int(dp[(p_, 'het_to_hom', 'n_genotypes')]); N[f't15_hom_to_het_{k}'] = int(dp[(p_, 'hom_to_het', 'n_genotypes')])
    N[f't15_h2h_t2talt_{k}'] = f"{dp[(p_, 'het_to_hom', 'pct_T2T_carries_alt')]:.1f}"; N[f't15_conchet_t2talt_{k}'] = f"{dp[(p_, 'conc_het', 'pct_T2T_carries_alt')]:.1f}"
    N[f't15_h2h_ref_le1_{k}'] = f"{dp[(p_, 'het_to_hom', 'pct_direct_ref_reads_le1')]:.0f}"
    f_ = rf[(rf.pair == p_) & (rf['class'] == 'het_to_hom') & (rf.allele_GRCh37 == 'ref')].sum(numeric_only=True)
    N[f't15_h2h_reflost_{k}'] = f"{100 * (f_.lost_total - f_.lost_dedup_other_representative) / f_.reads_in_direct:.0f}"
    l_ = lo[(lo.pair == p_) & (lo.kind == 'lost') & (lo['class'] == 'het_to_hom') & (lo.allele_GRCh37 == 'ref')].groupby('location_on_T2T').n_reads.sum()
    N[f't15_lost_absent_{k}'] = f"{100 * l_.get('not_in_T2T_calling_bam', 0) / l_.sum():.0f}"
    N[f't15_lost_otherlocus_{k}'] = f"{100 * (l_.get('other_chrom', 0) + l_.get('other_locus_same_chrom', 0)) / l_.sum():.0f}"
    N[f't15_h2h_segmap_{k}'] = f"{st[(p_, 'het_to_hom')]:.1f}"; N[f't15_hom2het_segmap_{k}'] = f"{st[(p_, 'hom_to_het')]:.1f}"
cs = [st[(p_, c)] for p_ in PR.values() for c in ('conc_het', 'conc_hom')]
N['t15_conc_segmap_min'] = f"{min(cs):.1f}"; N['t15_conc_segmap_max'] = f"{max(cs):.1f}"

# --- F: genome-wide screen of calls private to one reference
pv = rd('F/tables/paralogue_verdict_by_reference.tsv').set_index('calling_reference'); tot = pv.sum()
N['para_private_total'] = num(tot.total_private); N['para_refallele_n'] = num(tot.reference_allele_difference)
N['para_refallele_pct'] = f"{100 * tot.reference_allele_difference / tot.total_private:.1f}"
for ref, k in (('T2T-CHM13', 'chm13'), ('T2T-CN1', 'cn1')):
    N[f'para_refallele_{k}_pct'] = f"{100 * pv.loc[ref, 'reference_allele_difference'] / pv.loc[ref, 'total_private']:.1f}"
nonref = tot.total_private - tot.reference_allele_difference; N['para_nonref_n'] = num(nonref)
for col, k in (('paralogue_artefact', 'artefact'), ('absent_sequence_artefact', 'absent'), ('not_paralogue', 'notpara')):
    N[f'para_{k}_n'] = num(tot[col]); N[f'para_{k}_pct'] = f"{100 * tot[col] / nonref:.1f}"
N['para_notmoved_n'] = num(tot.paralogue_reads_not_moved); N['para_moved_nopara_n'] = num(tot.moved_no_paralogue_detected)
for ref, k in (('GRCh37', 'grch37'), ('GRCh38', 'grch38'), ('T2T-CHM13', 'chm13'), ('T2T-CN1', 'cn1')):
    N[f'para_art_{k}'] = num(pv.loc[ref, 'paralogue_artefact'])
pvc = rd('F/tables/paralogue_verdict_by_reference_primary_chromosomes.tsv').set_index('calling_reference')
N['para_art_grch37_chr'] = num(pvc.loc['GRCh37', 'paralogue_artefact']); N['para_art_grch38_chr'] = num(pvc.loc['GRCh38', 'paralogue_artefact'])
sv = rd('F/tables/paralogue_artefact_lift_survival.tsv').set_index('lift')   # aggregated from the site-level screen (counts only)
for lift, k in (('chm13_to_grch37', 'chm13_37'), ('chm13_to_grch38', 'chm13_38'), ('cn1_to_grch37', 'cn1_37'), ('cn1_to_grch38', 'cn1_38')):
    N[f'para_surv_{k}_n'] = int(sv.loc[lift, 'n_survives']); N[f'para_surv_{k}_pct'] = f"{sv.loc[lift, 'pct_survives_of_imaged']:.0f}"

# --- G: transversions only, 10-bp clip, effective number of independent libraries
tv = rd('G/tables/G_tv_vs_all_key_comparisons.tsv'); tv = tv[tv.build == 'hs37d5'].set_index(['comparison', 'scope', 'metric']).transversion_SNVs; CH = 'high tier, primary24, chr1-22,X,Y'
for arm in ('cn1', 'chm13'):
    c = f'direct_vs_from_{arm}: added_by_lift (lifted only)'
    N[f'tv_{arm}_add_n'] = num(tv[(c, CH, 'n_sites')]); N[f'tv_{arm}_add_known'] = f"{tv[(c, CH, 'pct_known_1kg')]:.1f}"
N['tv_cn1_conc'] = f"{tv[('hs37d5_direct vs hs37d5_from_cn1', 'high tier, primary24, all contigs', 'pct_genotype_concordance')]:.2f}"
cl = rd('G/tables/clip_sensitivity.tsv')
dv = cl[(cl.section == 'divergence_T03_metric') & cl.scope.str.startswith('dedup_5p_hs37d5') & (cl.metric == 'other_mm')].set_index(['comparison', 'statistic'])
b_ = dv.loc[('cn1 vs hs37d5', 'median_base_mean_per_read')]; N['clip10_other_mm_removed_pct'] = f"{100 * (1 - b_.value_clip10 / b_.value_baseline):.0f}"
for c, k in (('cn1 vs hs37d5', 'cn1_37'), ('chm13 vs hs37d5', 'chm13_37'), ('cn1 vs chm13', 'cn1_chm13')):
    N[f'clip10_div_{k}'] = pct(dv.loc[(c, 'median_rel_change_pct')].value_clip10)
vp = cl[(cl.section == 'variants_private_sites') & (cl.scope == 'hs37d5; high tier; primary24; chr1-22,X,Y')].set_index(['comparison', 'metric']).value_clip10
N['clip10_cn1_add_n'] = num(float(vp[('direct_vs_from_cn1: added_by_lift (lifted only)', 'n_sites')]))
N['clip10_cn1_add_known'] = f"{float(vp[('direct_vs_from_cn1: added_by_lift (lifted only)', 'pct_known_1kg')]):.1f}"
va = cl[(cl.section == 'variants_arm_pairwise') & (cl.scope == 'hs37d5; high tier; primary24; all contigs')].set_index(['comparison', 'metric']).value_clip10
N['clip10_cn1_conc'] = f"{float(va[('hs37d5_direct vs hs37d5_from_cn1', 'pct_genotype_concordance')]):.2f}"
en = rd('G/tables/G_effective_n_sensitivity.tsv')
assert not en.set_description.str.contains(r'Lindo\d|Enoque', regex=True).any()
ev = en.set_index(['section', 'library_set', 'comparison', 'metric', 'statistic']).value
for s_, k in (('distinct21', 'effn_n21'), ('independent18', 'effn_n18')):
    N[k] = int(ev[('divergence_T03', s_, 'cn1 vs hs37d5', 'other_mm', 'n_libraries')])
VP = 'variant_per_library_paired'; NP = 'n_passing_at_high_tier_sites_primary_chromosomes'; KN = 'pct_passing_known_1kg_high_tier_primary_chromosomes'
for s_, k in (('distinct21', 'effn21'), ('independent18', 'effn18')):
    N[f'{k}_div_cn1_37'] = pct(ev[('divergence_T03', s_, 'cn1 vs hs37d5', 'other_mm', 'median_rel_change_pct')])
    N[f'{k}_div_cn1_chm13'] = pct(ev[('divergence_T03', s_, 'cn1 vs chm13', 'other_mm', 'median_rel_change_pct')])
    N[f'{k}_cn1_npass'] = _fs(ev[(VP, s_, 'hs37d5_from_cn1 - hs37d5_direct', NP, 'median_paired_difference')])
    N[f'{k}_cn1_known'] = pct(ev[(VP, s_, 'hs37d5_from_cn1 - hs37d5_direct', KN, 'median_paired_difference')])
N['effn18_chm13_known'] = pct(ev[(VP, 'independent18', 'hs37d5_from_chm13 - hs37d5_direct', KN, 'median_paired_difference')])
N['effn18_chm13_known_ci'] = ci(ev[(VP, 'independent18', 'hs37d5_from_chm13 - hs37d5_direct', KN, 'ci95_low')], ev[(VP, 'independent18', 'hs37d5_from_chm13 - hs37d5_direct', KN, 'ci95_high')])

# --- workbook sheets (aggregate only)
add('refbias_by_route', rd('D/tables/refbias_by_route.tsv'),
    'Reference bias at autosomal 1240K transversions placed in all four coordinate systems: GRCh37-alternate read fraction, split-read heterozygous-site alternate fraction and reference-match fraction per route and site class; pooled over 24 libraries and per library (rates over sites); 5-Mb block-bootstrap 95% CIs.', 'analysis/revision/D/tables/refbias_by_route.tsv')
add('refbias_route_diffs', rdf, 'Paired differences in the reference-bias metrics between routes (lifted minus direct, direct T2T minus direct GRCh37, lifted minus its T2T source), pooled and per library, with 5-Mb block-bootstrap 95% CIs.', 'analysis/revision/D/tables/refbias_route_differences.tsv')
add('pseudohaploid_conc', ph, 'Pseudo-haploid (random-read) concordance between routes at 1240K transversions, concordance of two independent draws within each route, and the excess discordance due to the route; pooled and per library; block-bootstrap 95% CIs.', 'analysis/revision/D/tables/D_pseudohaploid_concordance.tsv')
add('heterozygosity', hz[hz.library == P24], 'Heterozygous-call fraction and two-read mismatch rate at 1240K transversions with at least 10 or 20 reads in all eight routes, pooled over the 24 libraries, and differences between routes; block-bootstrap 95% CIs. Pooled rows only.', 'analysis/revision/D/tables/D_heterozygosity_by_route.tsv')
add('t15_discordance', pd.concat([rd('D/tables/D_t15_discordance_profile.tsv').assign(table='profile'), rd('D/tables/D_t15_strata.tsv').assign(table='strata'),
                                  rf.assign(table='read_fate'), lo.assign(table='lost_read_origin')], ignore_index=True),
    'Genotypes that differ between direct and lifted calls (heterozygous to homozygous, homozygous to heterozygous) and concordant controls: base carried by the T2T assembly, depth and allele read counts, GIAB strata, fate of the reads of each allele through the lift and location on the T2T assembly of the reads the lift removes. Aggregate counts over 24 libraries.', 'analysis/revision/D/tables/D_t15_*.tsv')
add('paralogue_verdicts', pd.concat([rd('F/tables/paralogue_verdict_by_reference.tsv').assign(scope='all contigs'), pvc.reset_index().assign(scope='chr1-22,X,Y')], ignore_index=True),
    'High-tier sites called on one reference and on none of the other three, by calling reference and screen verdict (reference-allele difference, paralogue artefact, absent-sequence artefact, paralogue with reads not moved, reads moved without a detected copy, not paralogue, unresolved).', 'analysis/revision/F/tables/paralogue_verdict_by_reference*.tsv')
add('paralogue_lift_survival', pd.concat([rd('F/tables/paralogue_summary_by_reference_class_lift.tsv').assign(table='by_class'), sv.reset_index().assign(table='artefacts')], ignore_index=True),
    'Reference-private sites and paralogue artefacts by calling reference, paralogue class and lift: surviving as high-tier calls, single-library calls, lost, or without an image in the target build.', 'analysis/revision/F/tables/paralogue_summary_by_reference_class_lift.tsv; paralogue_artefact_lift_survival.tsv')
add('paralogue_CFH_KRT14', rd('F/tables/paralogue_validation_CFH_KRT14.tsv'), 'The CFH and KRT14 paralogue artefacts as classified by the genome-wide screen (gene and GRCh37 position, copy numbers, read trace, verdict, survival after each lift).', 'analysis/revision/F/tables/paralogue_validation_CFH_KRT14.tsv')
add('tv_only', rd('G/tables/G_tv_vs_all_key_comparisons.tsv'), 'Variant comparisons on all variants and on biallelic transversion SNVs only (same tiers and filters), both builds.', 'analysis/revision/G/tables/G_tv_vs_all_key_comparisons.tsv')
add('clip_sensitivity', cl, 'Read-end sensitivity: divergence (24 libraries; no clipping against 10 bp clipped from each read end) and GRCh37 variant calls (3 bp against 10 bp clipped).', 'analysis/revision/G/tables/clip_sensitivity.tsv')
add('effective_n', en, 'Cohort statistics repeated on the 21 libraries that represent distinct individuals and on the 18 libraries without shared DNA molecules; no library names.', 'analysis/revision/G/tables/G_effective_n_sensitivity.tsv')


# Supplementary Figs 13-17 are drawn from the track tables by R/04_revision_figures.R (R/revision/suppfigNN.R).
N['NSUPPFIG'] = 17

# %% write
idx.to_csv('wb/_index.tsv', sep='\t', index=False)
N['NTAB'] = len(idx)
json.dump(N, open('numbers/N_all.json', 'w'), ensure_ascii=False, indent=0)
print('revision numbers written; sheets:', len(idx))
