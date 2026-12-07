#!/usr/bin/env python3
"""Step 8: aggregate reference bias, pseudo-haploid concordance and heterozygosity per route (from work/pile).

Site set ("common"): 1240K autosomal transversions placed in all four coordinate systems (flank mapping, step 3).
Site classes (state of the sequence each reference carries; GRCh37 alleles):
  all; t2t_same (CHM13 and CN1 both carry the GRCh37 reference allele); chm13_alt (CHM13 carries the GRCh37 alternate
  allele); cn1_alt (CN1 carries it).
Block bootstrap: 5-Mb GRCh37 blocks, 1000 replicates (seed 20261204), percentile 95% intervals; the same block weights are
applied to every route so route differences are paired.
Metrics:
  alt37_fraction        reads with the GRCh37 alternate allele / reads with either allele, pooled over sites
  het_split_alt_fraction  at sites ascertained heterozygous on one read-name parity half (>= 2 reads of each allele),
                        alternate fraction among the other half's reads (both directions summed). 0.5 = no bias.
  refmatch_fraction     reads matching the base of the reference the reads were aligned to (GRCh37/GRCh38 for direct
                        GRC routes, the T2T assembly for T2T-direct and lifted routes)
Outputs (aggregate only): refbias_by_route.tsv, refbias_route_differences.tsv, D_pseudohaploid_concordance.tsv,
  D_heterozygosity_by_route.tsv, D_lift_status_allele_balance.tsv
"""
import os, sys, itertools
import numpy as np, pandas as pd
D = '/home/test1/adna_clinical/revision_tracks/D'
ROUTES = ['hs37d5_direct', 'hs37d5_from_chm13', 'hs37d5_from_cn1', 'grch38_direct', 'grch38_from_chm13', 'grch38_from_cn1',
          'chm13_direct', 'cn1_direct']
SRC = {'hs37d5_direct': 'hs37d5', 'grch38_direct': 'grch38', 'chm13_direct': 'chm13', 'cn1_direct': 'cn1',
       'hs37d5_from_chm13': 'chm13', 'hs37d5_from_cn1': 'cn1', 'grch38_from_chm13': 'chm13', 'grch38_from_cn1': 'cn1'}
SENS = ['Brazil12', 'Brazil2']
LIBS = sorted(os.listdir('/home/test1/adna_clinical/leviosam2_experiments/full/bams'))
PRIMARY = [l for l in LIBS if l not in SENS]
NB = 1000
rng = np.random.default_rng(20261204)

S = pd.read_csv(f'{D}/work/sites_all.tsv.gz', sep='\t', dtype={'chrom': str},
                usecols=['sid', 'chrom', 'pos', 'tv', 'grch38_pos', 'chm13_pos', 'cn1_pos', 'grch38_state', 'chm13_state', 'cn1_state'])
S = S[(S.tv == 1) & S[['grch38_pos', 'chm13_pos', 'cn1_pos']].notna().all(axis=1)].copy()
S['block'] = S.chrom.astype(int) * 1000 + S.pos // 5_000_000
blocks = np.sort(S.block.unique()); bidx = {b: i for i, b in enumerate(blocks)}
S['bi'] = S.block.map(bidx)
NBLK = len(blocks)
WTS = rng.multinomial(NBLK, np.full(NBLK, 1 / NBLK), size=NB).astype(np.float64)   # (NB, NBLK)
S = S.set_index('sid')
CLS = {'all': np.ones(len(S), bool),
       't2t_same': ((S.chm13_state == 'same') & (S.cn1_state == 'same')).values,
       'chm13_alt': (S.chm13_state == 'flip').values, 'cn1_alt': (S.cn1_state == 'flip').values}
# base of the aligned-to reference relative to GRCh37 alleles: 0 = reference carries ref37, 1 = carries alt37
REFBASE = {'hs37d5': np.zeros(len(S), int), 'grch38': (S.grch38_state == 'flip').values.astype(int),
           'chm13': (S.chm13_state == 'flip').values.astype(int), 'cn1': (S.cn1_state == 'flip').values.astype(int)}
sid_pos = pd.Series(np.arange(len(S)), index=S.index)


def load(route, lib):
    z = np.load(f'{D}/work/pile/{route}/{lib}.npz')
    keep = np.isin(z['sid'], S.index.values)
    ix = sid_pos.loc[z['sid'][keep]].values
    n = len(S)
    C = np.zeros((n, 2, 2, 2), np.int32); C[ix] = z['cnt'][keep]
    d1 = np.full(n, -1, np.int8); d2 = np.full(n, -1, np.int8)
    d1[ix] = z['d1'][keep]; d2[ix] = z['d2'][keep]
    return C, d1, d2


def blocksum(x):
    return np.bincount(S.bi.values, weights=x, minlength=NBLK)


def ratio_ci(num_b, den_b):
    est = num_b.sum() / den_b.sum() if den_b.sum() > 0 else np.nan
    bs = (WTS @ num_b) / np.where(WTS @ den_b > 0, WTS @ den_b, np.nan)
    return est, np.nanpercentile(bs, 2.5), np.nanpercentile(bs, 97.5), bs


DAT = {}
for lib in LIBS:
    for r in ROUTES:
        DAT[(lib, r)] = load(r, lib)
print('loaded', flush=True)

rb, rd, conc, het, lsab = [], [], [], [], []
units = [(l, [l]) for l in LIBS] + [('POOLED_primary24', PRIMARY)]
for unit, libs in units:
    group = 'sensitivity_Brazil' if unit in SENS else 'primary24'
    BS = {}
    for r in ROUTES:
        for cname, cm in CLS.items():
            nref = sum(DAT[(l, r)][0][:, 0].sum(axis=(1, 2)) for l in libs) * cm
            nalt = sum(DAT[(l, r)][0][:, 1].sum(axis=(1, 2)) for l in libs) * cm
            num, den = blocksum(nalt.astype(float)), blocksum((nref + nalt).astype(float))
            e, lo, hi, bs = ratio_ci(num, den)
            BS[(r, cname, 'alt37_fraction')] = bs
            base = {'library': unit, 'library_group': group, 'route': r, 'coordinates': r.split('_')[0],
                    'aligned_to': SRC[r], 'site_class': cname}
            rb.append({**base, 'metric': 'alt37_fraction', 'estimate': e, 'ci_lo': lo, 'ci_hi': hi,
                       'n_sites_with_reads': int(((nref + nalt) > 0).sum()), 'n_reads': int((nref + nalt).sum())})
            # reads matching the aligned-to reference base
            rbase = REFBASE[SRC[r]]
            match = np.where(rbase == 0, nref, nalt)
            e, lo, hi, bs = ratio_ci(blocksum(match.astype(float)), den)
            BS[(r, cname, 'refmatch_fraction')] = bs
            rb.append({**base, 'metric': 'refmatch_fraction', 'estimate': e, 'ci_lo': lo, 'ci_hi': hi,
                       'n_sites_with_reads': int(((nref + nalt) > 0).sum()), 'n_reads': int((nref + nalt).sum())})
            # split-parity heterozygous-site alternate fraction
            num = np.zeros(len(S)); den2 = np.zeros(len(S)); nsites = 0
            for l in libs:
                C = DAT[(l, r)][0].sum(axis=3)            # allele x parity
                for a_par, m_par in ((0, 1), (1, 0)):
                    asc = (C[:, 0, a_par] >= 2) & (C[:, 1, a_par] >= 2) & cm
                    num += np.where(asc, C[:, 1, m_par], 0); den2 += np.where(asc, C[:, 0, m_par] + C[:, 1, m_par], 0)
                    nsites += int((asc & ((C[:, 0, m_par] + C[:, 1, m_par]) > 0)).sum())
            e, lo, hi, bs = ratio_ci(blocksum(num), blocksum(den2))
            BS[(r, cname, 'het_split_alt_fraction')] = bs
            rb.append({**base, 'metric': 'het_split_alt_fraction', 'estimate': e, 'ci_lo': lo, 'ci_hi': hi,
                       'n_sites_with_reads': nsites, 'n_reads': int(den2.sum())})
            # committed vs deferred allele balance in lifted routes
            if '_from_' in r:
                totr = (sum(DAT[(l, r)][0].sum(axis=(1, 2, 3)) for l in libs) * cm).sum()
                for st, stn in ((0, 'committed_LO_L'), (1, 'deferred_realigned')):
                    nr = sum(DAT[(l, r)][0][:, 0, :, st].sum(axis=1) for l in libs) * cm
                    na = sum(DAT[(l, r)][0][:, 1, :, st].sum(axis=1) for l in libs) * cm
                    e, lo, hi, _ = ratio_ci(blocksum(na.astype(float)), blocksum((nr + na).astype(float)))
                    lsab.append({**base, 'lift_status': stn, 'n_reads': int((nr + na).sum()),
                                 'pct_of_route_reads': 100 * (nr + na).sum() / max(1, totr),
                                 'alt37_fraction': e, 'ci_lo': lo, 'ci_hi': hi})
    # paired differences lifted - direct (same coordinates), and T2T direct - GRCh37 direct
    for a, b in (('hs37d5_from_chm13', 'hs37d5_direct'), ('hs37d5_from_cn1', 'hs37d5_direct'),
                 ('grch38_from_chm13', 'grch38_direct'), ('grch38_from_cn1', 'grch38_direct'),
                 ('chm13_direct', 'hs37d5_direct'), ('cn1_direct', 'hs37d5_direct'), ('grch38_direct', 'hs37d5_direct'),
                 ('hs37d5_from_chm13', 'chm13_direct'), ('hs37d5_from_cn1', 'cn1_direct')):
        for cname in CLS:
            for met in ('alt37_fraction', 'het_split_alt_fraction'):
                ea = [x for x in rb if x['library'] == unit and x['route'] == a and x['site_class'] == cname and x['metric'] == met][0]['estimate']
                eb = [x for x in rb if x['library'] == unit and x['route'] == b and x['site_class'] == cname and x['metric'] == met][0]['estimate']
                d = BS[(a, cname, met)] - BS[(b, cname, met)]
                rd.append({'library': unit, 'library_group': group, 'route_a': a, 'route_b': b, 'site_class': cname, 'metric': met,
                           'diff_a_minus_b': ea - eb, 'ci_lo': np.nanpercentile(d, 2.5), 'ci_hi': np.nanpercentile(d, 97.5)})
    # pseudo-haploid concordance
    for a, b in (('hs37d5_direct', 'hs37d5_from_chm13'), ('hs37d5_direct', 'hs37d5_from_cn1'),
                 ('grch38_direct', 'grch38_from_chm13'), ('grch38_direct', 'grch38_from_cn1'),
                 ('chm13_direct', 'hs37d5_from_chm13'), ('cn1_direct', 'hs37d5_from_cn1'),
                 ('hs37d5_direct', 'chm13_direct'), ('hs37d5_direct', 'cn1_direct'), ('hs37d5_direct', 'grch38_direct')):
        for cname, cm in (('all', CLS['all']), ('chm13_alt', CLS['chm13_alt']), ('t2t_same', CLS['t2t_same'])):
            nb_ = np.zeros(len(S)); cb = np.zeros(len(S)); cwa = np.zeros(len(S)); cwb = np.zeros(len(S))
            aa = np.zeros(len(S)); ab = np.zeros(len(S))
            for l in libs:
                _, a1, a2 = DAT[(l, a)]; _, b1, b2 = DAT[(l, b)]
                ok = (a1 >= 0) & (a1 <= 1) & (b1 >= 0) & (b1 <= 1) & (a2 <= 1) & (b2 <= 1) & cm
                nb_ += ok; cb += ok & (a1 == b1); cwa += ok & (a1 == a2); cwb += ok & (b1 == b2)
                aa += ok & (a1 == 1); ab += ok & (b1 == 1)
            n_ = blocksum(nb_)
            row = {'library': unit, 'library_group': group, 'route_a': a, 'route_b': b, 'site_class': cname, 'n_sites_called_in_both': int(nb_.sum())}
            for nm, x in (('concordance_a_vs_b', cb), ('within_a_draw1_vs_draw2', cwa), ('within_b_draw1_vs_draw2', cwb),
                          ('alt37_call_rate_a', aa), ('alt37_call_rate_b', ab)):
                e, lo, hi, bs = ratio_ci(blocksum(x.astype(float)), n_)
                row[nm] = e; row[nm + '_lo'] = lo; row[nm + '_hi'] = hi
                if nm == 'concordance_a_vs_b': bsc = bs
                if nm == 'within_a_draw1_vs_draw2': bwa = bs
                if nm == 'within_b_draw1_vs_draw2': bwb = bs
            ex = (1 - bsc) - ((1 - bwa) + (1 - bwb)) / 2
            row['excess_discordance_over_within_route'] = (1 - row['concordance_a_vs_b']) - ((1 - row['within_a_draw1_vs_draw2']) + (1 - row['within_b_draw1_vs_draw2'])) / 2
            row['excess_lo'] = np.nanpercentile(ex, 2.5); row['excess_hi'] = np.nanpercentile(ex, 97.5)
            conc.append(row)
    # heterozygosity: sites with >= MIND reads (ref+alt) in all 8 routes of the library(ies)
    for mind in (10, 20):
        HB = {}
        for r in ROUTES:
            hn = np.zeros(len(S)); hd = np.zeros(len(S)); cn = np.zeros(len(S)); ns = np.zeros(len(S))
            for l in libs:
                tot = {rr: DAT[(l, rr)][0].sum(axis=(2, 3)) for rr in ROUTES}
                okc = np.all([(t.sum(axis=1) >= mind) for t in tot.values()], axis=0)
                c = tot[r]; n = c.sum(axis=1); ra = c[:, 0] * c[:, 1]
                hn += np.where(okc, 2.0 * ra / np.maximum(n * (n - 1), 1), 0); hd += okc
                mn = np.minimum(c[:, 0], c[:, 1])
                cn += okc & (mn >= 2) & (mn / np.maximum(n, 1) >= 0.2)
            e, lo, hi, bs = ratio_ci(blocksum(hn), blocksum(hd))
            e2, lo2, hi2, bs2 = ratio_ci(blocksum(cn.astype(float)), blocksum(hd))
            HB[r] = (bs, bs2)
            het.append({'library': unit, 'library_group': group, 'route': r, 'min_depth_all_routes': mind, 'n_sites': int(hd.sum()),
                        'two_read_mismatch_rate': e, 'tr_ci_lo': lo, 'tr_ci_hi': hi,
                        'het_call_fraction': e2, 'hc_ci_lo': lo2, 'hc_ci_hi': hi2})
        for a, b in (('hs37d5_from_chm13', 'hs37d5_direct'), ('hs37d5_from_cn1', 'hs37d5_direct'),
                     ('grch38_from_chm13', 'grch38_direct'), ('grch38_from_cn1', 'grch38_direct'),
                     ('chm13_direct', 'hs37d5_direct'), ('cn1_direct', 'hs37d5_direct')):
            ea = [x for x in het if x['library'] == unit and x['route'] == a and x['min_depth_all_routes'] == mind][0]
            eb = [x for x in het if x['library'] == unit and x['route'] == b and x['min_depth_all_routes'] == mind][0]
            d1 = HB[a][1] - HB[b][1]
            het.append({'library': unit, 'library_group': group, 'route': f'{a}_minus_{b}', 'min_depth_all_routes': mind,
                        'n_sites': ea['n_sites'], 'het_call_fraction': ea['het_call_fraction'] - eb['het_call_fraction'],
                        'hc_ci_lo': np.nanpercentile(d1, 2.5), 'hc_ci_hi': np.nanpercentile(d1, 97.5),
                        'two_read_mismatch_rate': ea['two_read_mismatch_rate'] - eb['two_read_mismatch_rate'],
                        'tr_ci_lo': np.nanpercentile(HB[a][0] - HB[b][0], 2.5), 'tr_ci_hi': np.nanpercentile(HB[a][0] - HB[b][0], 97.5)})
    print(unit, flush=True)

pd.DataFrame(rb).to_csv(f'{D}/refbias_by_route.tsv', sep='\t', index=False, float_format='%.6g')
pd.DataFrame(rd).to_csv(f'{D}/refbias_route_differences.tsv', sep='\t', index=False, float_format='%.6g')
pd.DataFrame(conc).to_csv(f'{D}/D_pseudohaploid_concordance.tsv', sep='\t', index=False, float_format='%.6g')
pd.DataFrame(het).to_csv(f'{D}/D_heterozygosity_by_route.tsv', sep='\t', index=False, float_format='%.6g')
pd.DataFrame(lsab).to_csv(f'{D}/D_lift_status_allele_balance.tsv', sep='\t', index=False, float_format='%.6g')
with open(f'{D}/work/bootstrap_info.txt', 'w') as f:
    f.write(f'n_common_tv_sites\t{len(S)}\nn_blocks_5Mb\t{NBLK}\nreplicates\t{NB}\n')
