#!/usr/bin/env python
"""Part 2: fate of the reads that direct GRC mapping places confidently (primary, MAPQ >= 25) in chrX PAR1/PAR2 or on chrY and that the
lifted arm does not place there (and the reverse), traced by read name through the T2T source BAM and the lifted BAM.
Input: scratch/par/lookup/<lib>.<arm>.tsv (record of every name of scratch/par/names/<lib>.txt in each of the 8 BAMs; written by sens_lib.py).
Reads are counted before duplicate removal; n_distinct_5prime gives the number of distinct (contig, 5' coordinate, strand) among them.
Outputs: out/cov_par_chrY_read_fate.tsv (library x comparison x status x region x fate), scratch/par/fate_<lib>.parquet-like npz for the fix test."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from par_common import *
from sens_lib import cig_info
COLS = ['name', 'flag', 'rname', 'pos', 'mapq', 'cigar', 'qlen', 'NM', 'X0', 'X1', 'XT', 'LO']
CN1_XPAR = {'PAR1': (0, 2641278), 'PAR2': (157024725, 157363745)}      # CN1 chrX coordinates aligned by the CN1 chains to the GRC chrX PAR boundaries (par_chain.py)
COMPS = [('chm13_to_hs37d5', 'hs37d5', 'chm13', 'chm13v2-hs37d5'), ('cn1_to_hs37d5', 'hs37d5', 'cn1', 'cn1-hs37d5.selfbuilt'),
         ('chm13_to_grch38', 'grch38', 'chm13', 'chm13v2-grch38'), ('cn1_to_grch38', 'grch38', 'cn1', 'cn1-grch38.selfbuilt')]
ROI = ['chrX_PAR1', 'chrX_PAR2', 'chrY_PAR1', 'chrY_PAR2', 'chrY_XTR', 'chrY_ampliconic', 'chrY_other']
def load(lib, arm):
    d = pd.read_csv(f'{W}/scratch/par/lookup/{lib}.{arm}.tsv', sep='\t', header=None, names=COLS, dtype={'name': str, 'rname': str, 'cigar': str, 'XT': str, 'LO': str}, na_filter=True, keep_default_na=False, na_values=[''])
    assert not d.name.duplicated().any(), (lib, arm)
    return d.set_index('name')
def category(build, d):
    """region category of each record (by leftmost aligned position)."""
    xp = CN1_XPAR if build == 'cn1' else xpar(build); yc = ycats(build)
    rn = d.rname.values.astype(str); p = d.pos.values.astype(np.int64) - 1; un = ((d.flag.values.astype(np.int64) & 4) > 0) | (rn == '*')
    isx = rn == XN[build]; isy = rn == YN[build]
    auto = np.array([x.replace('chr', '').isdigit() for x in rn]); mt = np.isin(rn, ['MT', 'chrM'])
    out = np.where(auto, 'autosome', np.where(mt, 'chrM', 'other_contig')).astype(object)
    out[isx] = 'chrX_nonPAR'
    for k, (a, b) in xp.items(): out[isx & (p >= a) & (p < b)] = 'chrX_' + k
    out[isy] = 'chrY_other'
    for k in ('ampliconic', 'XTR', 'PAR2', 'PAR1'):
        for a, b in yc.get(k, []): out[isy & (p >= a) & (p < b)] = 'chrY_' + k
    out[un] = 'unmapped'
    return out
def mqclass(d):
    m = d.mapq.values.astype(np.int64); un = (d.flag.values.astype(np.int64) & 4) > 0
    return np.where(un, '', np.where(m >= 25, '|mapq>=25', np.where(m == 0, '|mapq0', '|mapq1-24'))).astype(object)
def five(d):
    """(contig, unclipped 5' coordinate, strand) key string-free: returns arrays."""
    inf = {c: cig_info(c) for c in pd.unique(d.cigar.dropna())}
    lead = d.cigar.map(lambda c: inf[c][0] if c in inf else 0).values.astype(np.int64); trail = d.cigar.map(lambda c: inf[c][1] if c in inf else 0).values.astype(np.int64)
    span = d.cigar.map(lambda c: inf[c][2] if c in inf else 0).values.astype(np.int64)
    rev = (d.flag.values.astype(np.int64) & 16) > 0; p = d.pos.values.astype(np.int64) - 1
    return np.where(rev, p + span + trail, p - lead), rev
bedc = {}
def in_bed(chain, rn, pos):
    if chain not in bedc:
        b = pd.read_csv(f'{R}/chains_full/{chain}.commit_source.bed', sep='\t', header=None, usecols=[0, 1, 2], dtype={0: str})
        bedc[chain] = {c: (x[1].values, x[2].values) for c, x in b.groupby(0)}
    out = np.zeros(len(rn), dtype=bool)
    for c in np.unique(rn):
        if c in bedc[chain]:
            s, e = bedc[chain][c]; m = rn == c; i = np.searchsorted(s, pos[m], 'right') - 1
            out[m] = (i >= 0) & (pos[m] < e[np.clip(i, 0, len(e) - 1)])
    return out
rows = []
for lib in libraries():
    names = pd.Index([l.rstrip('\n') for l in open(f'{W}/scratch/par/names/{lib}.txt')])
    L = {}
    for arm in ARMS:
        d = load(lib, arm); pres = names.isin(d.index); d = d.reindex(names); d['present'] = pres
        d['flag'] = d.flag.fillna(4).astype(np.int64); d['pos'] = d.pos.fillna(0).astype(np.int64); d['mapq'] = d.mapq.fillna(0).astype(np.int64); d['rname'] = d.rname.fillna('*')
        L[arm] = d
    for arm in ('hs37d5', 'grch38', 'chm13', 'cn1'): assert L[arm].present.all(), (lib, arm, int((~L[arm].present).sum()))
    cat = {a: category(ARMS[a][1], L[a]) for a in ARMS}; mq = {a: mqclass(L[a]) for a in ARMS}
    conf = {a: ((L[a].flag.values & 4) == 0) & (L[a].mapq.values >= 25) & L[a].present.values for a in ARMS}
    for lifted, direct, src, chain in COMPS:
        D, F, S = L[direct], L[lifted], L[src]
        dcat = cat[direct]; lcat = np.where(F.present.values, cat[lifted], 'absent_from_final_bam').astype(object)
        din = conf[direct] & np.isin(dcat, ROI); lin = conf[lifted] & np.isin(lcat, ROI)
        same = din & lin & (dcat == lcat)
        status = np.where(same, 'kept', np.where(din, 'lost', np.where(lin, 'gained', 'not_in_region_in_this_pair'))).astype(object)
        # a read that moves between two region categories is 'lost' from the direct one; its gain in the other is recorded as a second row
        moved = din & lin & (dcat != lcat)
        lo = F.LO.fillna('').values.astype(str); lotag = np.array(['LO_tag_' + x for x in lo], dtype=object)
        samerec = F.present.values & (F.rname.values == D.rname.values) & (F.pos.values == D.pos.values) & ((F.flag.values & 16) == (D.flag.values & 16)) & (F.mapq.values == D.mapq.values) & (F.cigar.fillna('').values == D.cigar.fillna('').values)
        outcome = np.where(~F.present.values, 'unliftable_absent_from_final_bam',
                  np.where(np.char.startswith(lo, 'L'), 'committed_lifted',
                  np.where(lo != '', lotag, np.where(samerec, 'deferred_direct_record', 'no_LO_tag_record_differs_from_direct')))).astype(object)
        sstat = (cat[src] + mq[src]).astype(object)
        incs = in_bed(chain, S.rname.values.astype(str), S.pos.values - 1) & ((S.flag.values & 4) == 0)
        fstat = np.where(F.present.values, (lcat + mq[lifted]), 'absent_from_final_bam').astype(object)
        dstat = (dcat + mq[direct]).astype(object)
        f5d, rvd = five(D); f5l, rvl = five(F)
        base = pd.DataFrame(dict(status=status, region=np.where(np.isin(status, ['kept', 'lost']), dcat, lcat), source_status=sstat, source_in_commit_source_bed=incs, leviosam2_outcome=outcome,
                                 final_status=fstat, direct_status=dstat, k5=np.where(np.isin(status, ['kept', 'lost']), D.rname.values + ':' + f5d.astype(str) + ':' + rvd.astype(str), F.rname.values + ':' + f5l.astype(str) + ':' + rvl.astype(str))))
        extra = base[moved].copy(); extra['status'] = 'gained'; extra['region'] = lcat[moved]; extra['k5'] = (F.rname.values + ':' + f5l.astype(str) + ':' + rvl.astype(str))[moved]
        allr = pd.concat([base[base.status != 'not_in_region_in_this_pair'], extra])
        allr.loc[allr.status == 'kept', ['source_status', 'final_status', 'direct_status']] = allr.loc[allr.status == 'kept', ['source_status', 'final_status', 'direct_status']]
        g = allr.groupby(['status', 'region', 'source_status', 'source_in_commit_source_bed', 'leviosam2_outcome', 'final_status', 'direct_status']).agg(n_reads=('k5', 'size'), n_distinct_5prime=('k5', 'nunique')).reset_index()
        g.insert(0, 'ref_arm', direct); g.insert(0, 'test_arm', lifted); g.insert(0, 'library', lib); rows.append(g)
        # per-read table for the fix test
        keep = (din | lin)
        pd.DataFrame(dict(name=names[keep], status=status[keep], dcat=dcat[keep], lcat=lcat[keep], din=din[keep], lin=lin[keep], outcome=outcome[keep], sstat=sstat[keep], incs=incs[keep],
                          d_rname=D.rname.values[keep], d_pos=D.pos.values[keep], d_flag=D.flag.values[keep], d_cigar=D.cigar.fillna('*').values[keep],
                          f_rname=F.rname.values[keep], f_pos=F.pos.values[keep], f_flag=F.flag.values[keep], f_cigar=F.cigar.fillna('*').values[keep],
                          s_rname=S.rname.values[keep], s_pos=S.pos.values[keep], s_mapq=S.mapq.values[keep], s_flag=S.flag.values[keep])).to_csv(f'{W}/scratch/par/reads_{lib}.{lifted}.tsv.gz', sep='\t', index=False)
    print(lib, len(names), flush=True)
T = pd.concat(rows, ignore_index=True)
T.insert(1, 'analysis_set', np.where(T.library.str.startswith('Brazil'), 'sensitivity', 'primary'))
T.to_csv(f'{W}/out/cov_par_chrY_read_fate.tsv', sep='\t', index=False)
print('fate rows', len(T), 'reads', int(T.n_reads.sum()))
