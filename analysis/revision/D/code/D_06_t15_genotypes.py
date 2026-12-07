#!/usr/bin/env python3
"""Step 6: rebuild the T15 genotype comparison (var_20_compare_arms.py logic, workspace copy) and describe the
discordant genotypes: depth, allele counts, variant type and the base carried by the T2T source reference.

Pairs: hs37d5_direct vs hs37d5_from_chm13 / hs37d5_from_cn1; grch38_direct vs grch38_from_chm13 / grch38_from_cn1.
Library set primary24; tier high (QC-passing genotype in >= 2 primary libraries in the arm); genotypes passing QC in
both arms at shared sites. Classes: het_to_hom (0/1 direct, 1/1 lifted), hom_to_het, conc_het, conc_hom.

Outputs: work/t15_gt_<pair>.tsv.gz (per genotype; library identifiers; stays in work/)
         D_t15_discordance_profile.tsv (aggregate)
"""
import os, sys, gzip
import numpy as np, pandas as pd, pysam
D = '/home/test1/adna_clinical/revision_tracks/D'
sys.path.insert(0, f'{D}/scripts')
import D_chainlift_copy as CL
W = '/home/test1/adna_clinical/revision_tracks/_inputs/ws/133e26f5-3897-4f0d-ac1e-f6a90fe5fed1/vc'
R = '/home/test1/adna_clinical/leviosam2_experiments'
FA = {'chm13': f'{R}/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa', 'cn1': f'{R}/refs/cn1/CN1v1.0.1_maskedY_rCRS.fa'}
SENS = {'Brazil12', 'Brazil2'}
COMP = str.maketrans('ACGT', 'TGCA')
TS = {frozenset('AG'), frozenset('CT')}
cols = ['chrom', 'pos', 'ref', 'alt', 'sample', 'gt', 'dp', 'ref_reads', 'alt_reads', 'alt_fwd', 'alt_rev', 'pass', 'af']


def load(arm):
    g = pd.read_csv(f'{W}/{arm}/{arm}.genotypes.filtered.tsv.gz', sep='\t', usecols=cols, dtype={'chrom': str})
    g = g[~g['sample'].isin(SENS)]
    g['key'] = g.chrom + ':' + g.pos.astype(str) + ':' + g.ref + ':' + g.alt
    return g


G = {}
rows = []
for build, direct in (('hs37d5', 'hs37d5_direct'), ('grch38', 'grch38_direct')):
    if direct not in G:
        G[direct] = load(direct)
    for src in ('chm13', 'cn1'):
        lifted = f'{build}_from_{src}'
        G[lifted] = load(lifted)
        P = {}
        for a in (direct, lifted):
            p = G[a][G[a]['pass'] == 1]
            np_ = p.groupby('key').size()
            P[a] = (p, set(np_[np_ >= 2].index))
        shared = P[direct][1] & P[lifted][1]
        pa = P[direct][0][P[direct][0].key.isin(shared)].set_index(['key', 'sample'])
        pb = P[lifted][0][P[lifted][0].key.isin(shared)].set_index(['key', 'sample'])
        j = pa.join(pb, how='inner', lsuffix='_d', rsuffix='_l')
        hd, hl = j.gt_d.isin(['0/1', '1/0']), j.gt_l.isin(['0/1', '1/0'])
        j['cls'] = np.select([hd & ~hl, ~hd & hl, hd & hl], ['het_to_hom', 'hom_to_het', 'conc_het'], 'conc_hom')
        j.loc[(j.gt_d != j.gt_l) & ~(hd ^ hl), 'cls'] = 'other_discordant'
        j = j.reset_index()
        j['chrom'] = j.chrom_d; j['pos'] = j.pos_d; j['ref'] = j.ref_d; j['alt'] = j.alt_d
        snv = (j.ref.str.len() == 1) & (j.alt.str.len() == 1)
        j['vtype'] = np.where(~snv, 'indel', np.where([frozenset((r, a)) in TS for r, a in zip(j.ref, j.alt)],
                              np.where(((j.ref == 'C') & (j.alt == 'T')) | ((j.ref == 'G') & (j.alt == 'A')), 'CtoT_GtoA', 'other_transition'),
                              'transversion'))
        # base carried by the T2T source reference at the homologous position (project chain, inverse direction)
        bed = f'{D}/work/chainblocks/{src}_{build}.by_target.bed'
        h = CL.lift(j[['chrom', 'pos']].drop_duplicates().reset_index(drop=True), bed)
        u0 = j[['chrom', 'pos']].drop_duplicates().reset_index(drop=True)
        nh = h.groupby('idx').size()
        hu = h[h.idx.isin(nh[nh == 1].index)].set_index('idx')
        fa = pysam.FastaFile(FA[src])
        st = {}
        keyref = j.drop_duplicates(['chrom', 'pos']).set_index(['chrom', 'pos'])[['ref', 'alt']]
        for i, (c, p) in u0.iterrows():
            if i not in hu.index:
                st[(c, p)] = 'no_image' if nh.get(i, 0) == 0 else 'multiple_images'; continue
            r, a = keyref.loc[(c, p)]
            if len(r) != 1 or len(a) != 1:
                st[(c, p)] = 'indel_not_assessed'; continue
            oc, op, sg = hu.at[i, 'o_chrom'], int(hu.at[i, 'o_pos']), hu.at[i, 'sign']
            b = fa.fetch(oc, op - 1, op).upper()
            if sg == -1:
                b = b.translate(COMP)
            st[(c, p)] = 'T2T_carries_ref' if b == r else 'T2T_carries_alt' if b == a else 'T2T_third_base'
        j['t2t_state'] = [st[(c, p)] for c, p in zip(j.chrom, j.pos)]
        pair = f'{direct}__vs__{lifted}'
        j.to_csv(f'{D}/work/t15_gt_{pair}.tsv.gz', sep='\t', index=False)
        for cls, s in j.groupby('cls'):
            base = {'pair': pair, 'class': cls}
            rows.append({**base, 'metric': 'n_genotypes', 'value': len(s)})
            rows.append({**base, 'metric': 'n_sites', 'value': s.key.nunique()})
            rows.append({**base, 'metric': 'n_libraries', 'value': s['sample'].nunique()})
            for v in ('transversion', 'CtoT_GtoA', 'other_transition', 'indel'):
                rows.append({**base, 'metric': f'pct_{v}', 'value': round(100 * (s.vtype == v).mean(), 2)})
            for v in ('T2T_carries_ref', 'T2T_carries_alt', 'T2T_third_base', 'no_image', 'multiple_images', 'indel_not_assessed'):
                rows.append({**base, 'metric': f'pct_{v}', 'value': round(100 * (s.t2t_state == v).mean(), 2)})
            for arm, sfx in (('direct', '_d'), ('lifted', '_l')):
                for m in ('dp', 'ref_reads', 'alt_reads'):
                    rows.append({**base, 'metric': f'median_{m}_{arm}', 'value': float(s[m + sfx].median())})
                    rows.append({**base, 'metric': f'mean_{m}_{arm}', 'value': round(float(s[m + sfx].mean()), 3)})
                rows.append({**base, 'metric': f'mean_alt_fraction_{arm}', 'value': round(float(s['af' + sfx].mean()), 4)})
            rows.append({**base, 'metric': 'mean_delta_ref_reads_lifted_minus_direct', 'value': round(float((s.ref_reads_l - s.ref_reads_d).mean()), 3)})
            rows.append({**base, 'metric': 'mean_delta_alt_reads_lifted_minus_direct', 'value': round(float((s.alt_reads_l - s.alt_reads_d).mean()), 3)})
            rows.append({**base, 'metric': 'pct_ref_reads_lower_in_lifted', 'value': round(100 * (s.ref_reads_l < s.ref_reads_d).mean(), 2)})
            rows.append({**base, 'metric': 'pct_ref_reads_equal_in_lifted', 'value': round(100 * (s.ref_reads_l == s.ref_reads_d).mean(), 2)})
            rows.append({**base, 'metric': 'pct_alt_reads_higher_in_lifted', 'value': round(100 * (s.alt_reads_l > s.alt_reads_d).mean(), 2)})
            rows.append({**base, 'metric': 'pct_alt_reads_lower_in_lifted', 'value': round(100 * (s.alt_reads_l < s.alt_reads_d).mean(), 2)})
            rows.append({**base, 'metric': 'pct_identical_counts', 'value': round(100 * ((s.ref_reads_l == s.ref_reads_d) & (s.alt_reads_l == s.alt_reads_d)).mean(), 2)})
            for lo, hi in ((0, 5), (5, 10), (10, 20), (20, 10 ** 6)):
                rows.append({**base, 'metric': f'pct_dp_direct_{lo}_{hi if hi < 10**6 else "inf"}',
                             'value': round(100 * ((s.dp_d >= lo) & (s.dp_d < hi)).mean(), 2)})
            rows.append({**base, 'metric': 'pct_direct_ref_reads_le1', 'value': round(100 * (s.ref_reads_d <= 1).mean(), 2)})
        print(pair, j.cls.value_counts().to_dict(), flush=True)
pd.DataFrame(rows).to_csv(f'{D}/D_t15_discordance_profile.tsv', sep='\t', index=False)
