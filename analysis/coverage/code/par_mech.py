#!/usr/bin/env python
"""Part 2: quantify the candidate mechanisms of the chrX PAR / chrY lift-over losses.
Inputs: out/cov_par_chrY_read_fate.tsv, out/cov_par_chrY_chain_content.tsv, scratch/par/win/*.tsv, out/cov_sex_metrics_by_arm.tsv.
Output: out/cov_par_chrY_mechanisms.tsv (long): read-based rows (reads lost / gained per mechanism, pooled over library sets) and test rows."""
import sys, os, glob, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from par_common import *
OUT = f'{W}/out'
T = pd.read_csv(f'{OUT}/cov_par_chrY_read_fate.tsv', sep='\t'); sexm = pd.read_csv(f'{OUT}/cov_sex_metrics_by_arm.tsv', sep='\t')
sex = sexm[sexm.arm == 'cn1'].set_index('library').sex_call_project_rule.to_dict()
def mech(r):
    reg = r.region; out = r.leviosam2_outcome
    if r.status == 'kept': return 'kept'
    if r.status == 'gained':
        d = r.direct_status
        if d.startswith(reg + '|'): return 'gained: lifted record confident; direct record in the same region with MAPQ < 25'
        if d == 'unmapped': return 'gained: lifted record confident; read unmapped in the direct mapping'
        return 'gained: lifted record confident; direct mapping places the read elsewhere'
    scat, _, smq = r.source_status.partition('|'); hom = (scat == reg) or (reg.startswith('chrY') and scat.startswith('chrY'))
    if out == 'LO_tag_UM':
        if hom and smq == 'mapq>=25': return 'lost 1a: unliftable (LO:Z:UM, unmapped in final); source confident in the homologous T2T region; no chain block'
        if hom: return 'lost 1b: unliftable (LO:Z:UM); source in the homologous T2T region with MAPQ < 25; not deferred because unliftable'
        if scat == 'chrX_nonPAR' or scat.startswith('chrX_PAR'): return 'lost 1c: unliftable (LO:Z:UM); T2T places the read on chrX (' + scat + ')'
        return 'lost 1d: unliftable (LO:Z:UM); T2T places the read on ' + scat.replace('autosome', 'an autosome').replace('other_contig', 'another contig') + (' with MAPQ >= 25' if smq == 'mapq>=25' else ' with MAPQ < 25')
    if out == 'committed_lifted':
        f = r.final_status.partition('|')[0]
        return 'lost 2: lifted and committed to another region (' + f + ')'
    if out == 'deferred_direct_record': return 'lost 3: deferred, direct record used (' + r.final_status + ')'
    if out == 'unliftable_absent_from_final_bam': return 'lost 4: absent from the final BAM'
    return 'lost 5: other (' + out + '; final ' + r.final_status + ')'
T['mechanism'] = T.apply(mech, axis=1)
T['sex'] = T.library.map(sex)
sets = {'primary24': T.analysis_set == 'primary', 'primary_male': (T.analysis_set == 'primary') & (T.sex == 'M'), 'primary_female': (T.analysis_set == 'primary') & (T.sex == 'F'),
        'primary_ambiguous_sex': (T.analysis_set == 'primary') & (T.sex == 'ambiguous'), 'shotgun_Enoque65': T.library == 'Enoque65',
        'sensitivity_Brazil2': T.library == 'Brazil2', 'sensitivity_Brazil12': T.library == 'Brazil12'}
rows = []
for sname, m in sets.items():
    x = T[m]; nlib = x.library.nunique()
    for (ta, ra, reg), y in x.groupby(['test_arm', 'ref_arm', 'region']):
        k = y[y.status == 'kept'].n_reads.sum(); l = y[y.status == 'lost'].n_reads.sum(); g = y[y.status == 'gained'].n_reads.sum()
        kd = y[y.status == 'kept'].n_distinct_5prime.sum(); ld = y[y.status == 'lost'].n_distinct_5prime.sum(); gd = y[y.status == 'gained'].n_distinct_5prime.sum()
        base = dict(record='read_fate', library_set=sname, n_libraries=nlib, test_arm=ta, ref_arm=ra, region=reg)
        rows.append(dict(base, mechanism='TOTAL: reads confident in the direct arm', n_reads=int(k + l), n_distinct_5prime=int(kd + ld), pct_of_direct_confident=100.0, pct_of_lost_or_gained=np.nan))
        rows.append(dict(base, mechanism='TOTAL: reads confident in the lifted arm', n_reads=int(k + g), n_distinct_5prime=int(kd + gd), pct_of_direct_confident=100 * (k + g) / (k + l) if k + l else np.nan, pct_of_lost_or_gained=np.nan))
        for st, tot in (('lost', l), ('gained', g)):
            rows.append(dict(base, mechanism=f'TOTAL: {st}', n_reads=int(tot), n_distinct_5prime=int(ld if st == 'lost' else gd), pct_of_direct_confident=100 * tot / (k + l) if k + l else np.nan, pct_of_lost_or_gained=100.0 if tot else np.nan))
            z = y[y.status == st].groupby('mechanism')[['n_reads', 'n_distinct_5prime']].sum().sort_values('n_reads', ascending=False)
            for mname, q in z.iterrows():
                rows.append(dict(base, mechanism=mname, n_reads=int(q.n_reads), n_distinct_5prime=int(q.n_distinct_5prime), pct_of_direct_confident=100 * q.n_reads / (k + l) if k + l else np.nan,
                                 pct_of_lost_or_gained=100 * q.n_reads / tot if tot else np.nan))
M = pd.DataFrame(rows)
# ---------------- test rows
C = pd.read_csv(f'{OUT}/cov_par_chrY_chain_content.tsv', sep='\t'); tests = []
def tr(mid, test, comparison, region, value, unit, denom=np.nan, note=''):
    tests.append(dict(record='mechanism_test', mechanism_id=mid, test=test, test_arm=comparison, region=region, value=value, unit=unit, denominator=denom,
                      pct=100 * value / denom if denom and np.isfinite(denom) and denom else np.nan, note=note))
for ch in ['chm13_to_hs37d5', 'chm13_to_grch38', 'cn1_to_hs37d5', 'cn1_to_grch38']:
    c = C[C.chain == ch]; blk = c[c.record == 'chain_blocks']; size = c[(c.record == 'region_size') & (c.side == 'source')].set_index('source_category')
    for sc in ('chrX_PAR1', 'chrX_PAR2', 'chrY_PAR1', 'chrY_PAR2'):
        b = blk[blk.source_category == sc].set_index('target_category').bp; d = float(size.loc[sc, 'bp'])
        for tc in ('chrX_PAR1', 'chrX_PAR2', 'chrX_nonPAR', 'chrY_PAR1', 'chrY_PAR2', 'chrY_other', 'other_contigs'):
            if tc in b.index and (b[tc] > 0 or tc.replace('chrY', 'chrX') == sc or tc == sc):
                tr('1_chain_content', f'bp of source {sc} inside chain blocks that map to target {tc}', ch, sc, float(b[tc]), 'bp', d,
                   'source chrY PARs are hard-masked (no read can map there)' if sc.startswith('chrY') else '')
        tr('1_chain_content', f'bp of source {sc} without any chain block', ch, sc, d - float(b['any']), 'bp', d)
        cs = c[(c.record == 'commit_source_bed') & (c.source_category == sc)].bp
        if len(cs): tr('3_bed_coverage', f'bp of source {sc} inside the commit-source (source-unliftable) BED', ch, sc, float(cs.iloc[0]), 'bp', d)
    tsize = c[(c.record == 'region_size') & (c.side == 'target')].set_index('target_category')
    for tc in tsize.index:
        ds = c[(c.record == 'defer_target_bed') & (c.target_category == tc)].bp
        if len(ds): tr('3_bed_coverage', f'bp of target {tc} inside the defer-target BED (reads there take the direct record)', ch, tc, float(ds.iloc[0]), 'bp', float(tsize.loc[tc, 'bp']))
        tr('1_chain_content', f'non-N bp of target {tc} (N-masked bp = size - non-N)', ch, tc, float(tsize.loc[tc, 'nonN_bp']), 'bp', float(tsize.loc[tc, 'bp']))
    for cat in ('chrY_all',):
        cs = c[(c.record == 'commit_source_bed') & (c.source_category == cat)].bp
        L = int([l.split('\t')[1] for l in open(f"{PACK}/{'chm13' if ch.startswith('chm13') else 'cn1'}/genome.txt") if l.startswith('chrY\t')][0])
        tr('3_bed_coverage', 'bp of source chrY (whole contig, incl. masked PARs) inside the commit-source BED', ch, 'chrY', float(cs.iloc[0]), 'bp', float(L))
# masking test: T2T read / MAPQ profiles (24 primary libraries pooled)
w = []
for f in glob.glob(f'{W}/scratch/par/win/*.tsv'):
    lib, ref = os.path.basename(f)[:-4].split('.')
    if lib.startswith('Brazil'): continue
    d = pd.read_csv(f, sep='\t', header=None, names=['c', 'w', 'n', 'z', 'q']); d['ref'] = ref; w.append(d)
w = pd.concat(w).groupby(['ref', 'c', 'w'])[['n', 'z', 'q']].sum().reset_index()
def win(ref, c, a, b, lab):
    x = w[(w.ref == ref) & (w.c == c) & (w.w >= a) & (w.w < b)]
    tr('2_T2T_PAR_masking', f'{lab}: primary reads with MAPQ 0 (denominator: all primary mapped reads starting in the windows)', ref, f'{c}:{a}-{b}', float(x.z.sum()), 'reads', float(x.n.sum()), '24 primary libraries pooled, 10-kb windows')
    tr('2_T2T_PAR_masking', f'{lab}: primary reads with MAPQ >= 25', ref, f'{c}:{a}-{b}', float(x.q.sum()), 'reads', float(x.n.sum()), '24 primary libraries pooled, 10-kb windows')
win('cn1', 'chrY', 0, 2400000, 'CN1 chrY masked PAR1 (derived mask chrY:0-2,404,321)')
win('cn1', 'chrY', 2400000, 2700000, 'CN1 chrY, 300 kb beyond the PAR1 mask boundary')
win('chm13', 'chrY', 2450000, 2750000, 'CHM13 chrY, 300 kb beyond the PAR1 mask boundary (chrY:2,458,320)')
win('cn1', 'chrX', 0, 2640000, 'CN1 chrX PAR1 (chain-derived extent 0-2,641,278)')
win('chm13', 'chrX', 0, 2390000, 'CHM13 chrX PAR1 (0-2,394,410)')
for a in range(0, 2600000, 200000): win('cn1', 'chrX', a, a + 200000, 'CN1 chrX PAR1, 200-kb bin')
for a in range(0, 2400000, 200000): win('chm13', 'chrX', a, a + 200000, 'CHM13 chrX PAR1, 200-kb bin')
# MAPQ after lift: reads confident in the direct arm whose lifted record is in the same region with MAPQ < 25, and the reverse
for (ta, ra), y in T[T.analysis_set == 'primary'].groupby(['test_arm', 'ref_arm']):
    for reg in sorted(y.region.unique()):
        z = y[y.region == reg]; nd = z[z.status.isin(['kept', 'lost'])].n_reads.sum()
        low = z[(z.status == 'lost') & z.final_status.str.startswith(reg + '|') & ~z.final_status.str.endswith('mapq>=25')].n_reads.sum()
        up = z[(z.status == 'gained') & z.direct_status.str.startswith(reg + '|')].n_reads.sum()
        tr('4_MAPQ_after_lift', 'reads confident in the direct arm whose lifted record is in the same region with MAPQ < 25', ta, reg, float(low), 'reads', float(nd), '24 primary libraries pooled')
        tr('4_MAPQ_after_lift', 'reads with MAPQ < 25 in the direct arm that are confident in the same region after lift (committed with the T2T MAPQ)', ta, reg, float(up), 'reads', float(nd), '24 primary libraries pooled')
        de = z[(z.status == 'kept') & (z.leviosam2_outcome == 'deferred_direct_record')].n_reads.sum(); co = z[(z.status == 'kept') & (z.leviosam2_outcome == 'committed_lifted')].n_reads.sum()
        tr('3_bed_coverage', 'kept reads that were deferred (direct record used)', ta, reg, float(de), 'reads', float(nd), '24 primary libraries pooled')
        tr('3_bed_coverage', 'kept reads that were lifted and committed', ta, reg, float(co), 'reads', float(nd), '24 primary libraries pooled')
A = pd.concat([M, pd.DataFrame(tests)], ignore_index=True)
A.to_csv(f'{OUT}/cov_par_chrY_mechanisms.tsv', sep='\t', index=False, float_format='%.8g')
print('mechanism rows', len(M), 'test rows', len(tests))
