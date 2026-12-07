#!/usr/bin/env python3
"""Step 3: parse the flank alignments into per-coordinate-system site lists, validate them against the project
chains, and write the site tables used by the pileup.

A site is placed on target T when the primary alignment of its 121-bp flank has MAPQ >= 30, >= 100 aligned query
bases, the centre base aligned (M) to an autosome of the same number, and the target base at the image is one of the
two 1240K alleles. The target base defines the site state: same (T carries the GRCh37 reference allele) or flip
(T carries the GRCh37 alternate allele). Positions hit by more than one site are dropped.

Validation: T2T image positions are lifted back with the project chains (levioSAM2 chains, chains_full/) and the
result is compared with the GRCh37 position (and, through the GRCh38 chains, with the flank-mapped GRCh38 position).

Outputs (work/):
  sites_all.tsv.gz              sid, GRCh37 site and, per target, chrom/pos/strand/state (NA when not placed)
  sites_<route-coords>.tsv      chrom pos sid b_ref b_alt   (alleles on the forward strand of that coordinate system)
  D_sites_liftover_qc.tsv       (written to outputs) placement counts and fractions lost, chain agreement
"""
import os, re, gzip, collections, subprocess, io, sys
import numpy as np, pandas as pd, pysam
D = '/home/test1/adna_clinical/revision_tracks/D'
sys.path.insert(0, f'{D}/scripts')
import D_chainlift_copy as CL
R = '/home/test1/adna_clinical/leviosam2_experiments'
FA = {'hs37d5': f'{R}/refs/hs37d5/hs37d5.fa',
      'grch38': f'{R}/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna',
      'chm13': f'{R}/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa',
      'cn1': f'{R}/refs/cn1/CN1v1.0.1_maskedY_rCRS.fa'}
CHAINS = {('chm13', 'hs37d5'): f'{R}/chains_full/chm13v2-hs37d5.chain',
          ('cn1', 'hs37d5'): f'{R}/chains_full/cn1-hs37d5.selfbuilt.chain',
          ('chm13', 'grch38'): f'{R}/chains_full/chm13v2-grch38.chain',
          ('cn1', 'grch38'): f'{R}/chains_full/cn1-grch38.selfbuilt.chain'}
COMP = str.maketrans('ACGT', 'TGCA')
FL = 60
S = pd.read_csv(f'{D}/work/sites37.tsv.gz', sep='\t', dtype={'chrom': str})
S = S.set_index('sid', drop=False)
qc = []


def parse(t):
    fa = pysam.FastaFile(FA[t])
    rec = {}
    cnt = collections.Counter()
    sam = pysam.AlignmentFile(f'{D}/work/flanks.{t}.sam', 'r', check_sq=False)
    for r in sam:
        if r.is_secondary or r.is_supplementary:
            continue
        sid = int(r.query_name)
        if r.is_unmapped:
            cnt['unmapped'] += 1; continue
        if r.mapping_quality < 30:
            cnt['mapq_lt30'] += 1; continue
        if r.query_alignment_length < 100:
            cnt['aligned_lt100'] += 1; continue
        tp = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if qp == FL:
                tp = rp; break
        if tp is None:
            cnt['centre_not_aligned'] += 1; continue
        c37 = S.at[sid, 'chrom']
        if r.reference_name.replace('chr', '') != c37:
            cnt['other_chromosome'] += 1; continue
        b = fa.fetch(r.reference_name, tp, tp + 1).upper()
        ref, alt = S.at[sid, 'ref37'], S.at[sid, 'alt37']
        if r.is_reverse:
            ref, alt = ref.translate(COMP), alt.translate(COMP)
        st = 'same' if b == ref else 'flip' if b == alt else 'third'
        if st == 'third':
            cnt['third_allele'] += 1; continue
        rec[sid] = (r.reference_name, tp + 1, '-' if r.is_reverse else '+', st, ref, alt)
    df = pd.DataFrame.from_dict(rec, orient='index', columns=[f'{t}_chrom', f'{t}_pos', f'{t}_strand', f'{t}_state',
                                                            f'{t}_bref', f'{t}_balt'])
    dup = df.duplicated([f'{t}_chrom', f'{t}_pos'], keep=False)
    cnt['duplicate_image'] = int(dup.sum())
    df = df[~dup]
    cnt['placed'] = len(df)
    return df, cnt


A = S.copy()
for t in ('grch38', 'chm13', 'cn1'):
    df, cnt = parse(t)
    A = A.join(df)
    for k, v in cnt.items():
        qc.append({'target': t, 'site_class': 'all_autosomal', 'item': k, 'n': v})
    for tvn, sub in (('transversion', A[A.tv == 1]), ('all_autosomal', A)):
        n = len(sub); p = sub[f'{t}_pos'].notna().sum()
        qc.append({'target': t, 'site_class': tvn, 'item': 'n_input', 'n': n})
        qc.append({'target': t, 'site_class': tvn, 'item': 'n_placed', 'n': int(p)})
        qc.append({'target': t, 'site_class': tvn, 'item': 'pct_lost', 'n': round(100 * (1 - p / n), 3)})
        qc.append({'target': t, 'site_class': tvn, 'item': 'n_flip_target_carries_alt37',
                   'n': int((sub[f'{t}_state'] == 'flip').sum())})

# ---------------------------------------------------------------- chain validation
os.makedirs(f'{D}/work/chainblocks', exist_ok=True)
for (src, tgt), ch in CHAINS.items():
    pre = f'{D}/work/chainblocks/{src}_{tgt}'
    if not os.path.exists(pre + '.by_source.bed'):
        CL.build(ch, pre)
    m = A[f'{src}_pos'].notna()
    q = pd.DataFrame({'chrom': A.loc[m, f'{src}_chrom'].values, 'pos': A.loc[m, f'{src}_pos'].astype(int).values})
    h = CL.lift(q, pre + '.by_source.bed')
    nh = h.groupby('idx').size()
    u = h[h.idx.isin(nh[nh == 1].index)].set_index('idx')
    exp_c = (A.loc[m, 'chrom'] if tgt == 'hs37d5' else A.loc[m, 'grch38_chrom']).values
    exp_p = (A.loc[m, 'pos'] if tgt == 'hs37d5' else A.loc[m, 'grch38_pos']).values
    oc = u.o_chrom.reindex(range(len(q))).values; op = u.o_pos.reindex(range(len(q))).values
    has_exp = pd.notna(exp_p)
    agree = (oc == exp_c) & (op == exp_p)
    lifted = pd.notna(op)
    base = {'target': f'chain_{src}_to_{tgt}', 'site_class': 'all_autosomal'}
    qc += [{**base, 'item': 'n_T2T_images_tested', 'n': int(m.sum())},
           {**base, 'item': 'n_no_chain_block', 'n': int((nh.reindex(range(len(q))).fillna(0) == 0).sum())},
           {**base, 'item': 'n_multiple_blocks', 'n': int((nh > 1).sum())},
           {**base, 'item': 'n_lifted_with_expected_position', 'n': int((lifted & has_exp).sum())},
           {**base, 'item': 'n_agree_with_flank_position', 'n': int((agree & has_exp).sum())},
           {**base, 'item': 'pct_agree', 'n': round(100 * (agree & has_exp).sum() / max(1, (lifted & has_exp).sum()), 4)}]
    A.loc[m, f'chainok_{src}_{tgt}'] = np.where(lifted & has_exp, agree.astype(int), np.nan)

A.to_csv(f'{D}/work/sites_all.tsv.gz', sep='\t', index=False)
# per coordinate system site files: GRCh37 positions with GRCh37 alleles; others with target-strand alleles
cs = {'hs37d5': A.assign(c=A.chrom, p=A.pos, br=A.ref37, ba=A.alt37)}
for t in ('grch38', 'chm13', 'cn1'):
    m = A[f'{t}_pos'].notna()
    cs[t] = A[m].assign(c=A.loc[m, f'{t}_chrom'], p=A.loc[m, f'{t}_pos'].astype(int), br=A.loc[m, f'{t}_bref'],
                        ba=A.loc[m, f'{t}_balt'])
for t, d in cs.items():
    d[['c', 'p', 'sid', 'br', 'ba']].sort_values(['c', 'p']).to_csv(f'{D}/work/sites_{t}.tsv', sep='\t', index=False, header=False)
allfour = A[['grch38_pos', 'chm13_pos', 'cn1_pos']].notna().all(axis=1)
for tvn, sub in (('transversion', A[A.tv == 1]), ('all_autosomal', A)):
    a4 = sub[['grch38_pos', 'chm13_pos', 'cn1_pos']].notna().all(axis=1)
    qc.append({'target': 'all_four_systems', 'site_class': tvn, 'item': 'n_placed', 'n': int(a4.sum())})
    qc.append({'target': 'all_four_systems', 'site_class': tvn, 'item': 'pct_lost', 'n': round(100 * (1 - a4.mean()), 3)})
pd.DataFrame(qc).to_csv(f'{D}/D_sites_liftover_qc.tsv', sep='\t', index=False)
print(pd.DataFrame(qc).to_string())
