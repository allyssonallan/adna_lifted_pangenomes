#!/usr/bin/env python
"""Part 2, mechanisms 1 and 3: what the lift-over chains and the levioSAM2 commit/defer BEDs contain for chrX PAR and chrY.
Outputs out/cov_par_chrY_chain_content.tsv (long): chain x source category x target category -> bp in chain blocks;
plus rows for the defer-target and commit-source BEDs and for the N-masked bp of every category."""
import sys, os, numpy as np, pandas as pd, pysam
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from par_common import *
CH = {'chm13_to_hs37d5': ('chm13v2-hs37d5', 'chm13', 'hs37d5'), 'chm13_to_grch38': ('chm13v2-grch38', 'chm13', 'grch38'),
      'cn1_to_hs37d5': ('cn1-hs37d5.selfbuilt', 'cn1', 'hs37d5'), 'cn1_to_grch38': ('cn1-grch38.selfbuilt', 'cn1', 'grch38'),
      'cn1_to_grch38_official_chain_NOT_USED': ('cn1-grch38.official', 'cn1', 'grch38')}
def read_chain(path):
    """blocks: source contig, source start, target contig, target start (forward strand), size, strand (+1/-1)."""
    rows = []
    with open(path) as f:
        for l in f:
            p = l.split()
            if not p: continue
            if p[0] == 'chain':
                sc, ssz, sst, s0 = p[2], int(p[3]), p[4], int(p[5]); tc, tsz, tst, t0 = p[7], int(p[8]), p[9], int(p[10])
                assert sst == '+'; s = s0; t = t0
            else:
                sz = int(p[0])
                if tst == '+': rows.append((sc, s, tc, t, sz, 1))
                else: rows.append((sc, s, tc, tsz - (t + sz), sz, -1))
                s += sz; t += sz
                if len(p) == 3: s += int(p[1]); t += int(p[2])
    return pd.DataFrame(rows, columns=['sc', 's', 'tc', 't', 'n', 'strand'])
def cats(build, xp):
    """ordered list of (name, contig, [(start, end), ...]) for chrX and chrY of a build."""
    L = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(f'{PACK}/{build}/genome.txt')}
    o = [('chrX_PAR1', XN[build], [xp['PAR1']]), ('chrX_PAR2', XN[build], [xp['PAR2']])]
    for k, v in ycats(build).items(): o.append(('chrY_' + k, YN[build], v))
    return o, L
def nonN(fa, contig, ivs): return sum(sum(1 for ch in fa.fetch(contig, s, e) if ch not in 'Nn') for s, e in ivs)
def ov(s, e, a, b): return np.clip(np.minimum(e, b) - np.maximum(s, a), 0, None)
rows = []
for arm, (cname, src, tgt) in CH.items():
    ch = read_chain(f'{R}/chains_full/{cname}.chain')
    txp = xpar(tgt)
    if src == 'cn1':
        # CN1 chrX PAR boundaries are not annotated: take the CN1 chrX coordinates that this chain aligns to the target chrX PAR boundaries
        x = ch[(ch.sc == 'chrX') & (ch.tc == XN[tgt]) & (ch.strand == 1)]
        def src_of(tpos):
            y = x[(x.t <= tpos) & (x.t + x.n > tpos)]
            if len(y): return int(y.s.iloc[0] + tpos - y.t.iloc[0])
            y = x.iloc[(x.t - tpos).abs().argsort()[:1]]; return int(y.s.iloc[0])
        Lx = int([l.split('\t')[1] for l in open(f'{PACK}/cn1/genome.txt') if l.startswith('chrX\t')][0])
        sxp = {'PAR1': (0, src_of(txp['PAR1'][1] - 1) + 1), 'PAR2': (src_of(txp['PAR2'][0]), Lx)}
    else:
        sxp = xpar(src)
    sc_, sL = cats(src, sxp); tc_, tL = cats(tgt, txp)
    fs = pysam.FastaFile(REFS[src]); ft = pysam.FastaFile(REFS[tgt])
    for side, cc, fa, L in (('source', sc_, fs, sL), ('target', tc_, ft, tL)):
        for name, contig, ivs in cc:
            rows.append(dict(chain=arm, chain_file=cname, record='region_size', side=side, source_category=name if side == 'source' else '', target_category=name if side == 'target' else '',
                             bp=sum(e - s for s, e in ivs), nonN_bp=nonN(fa, contig, ivs), note='; '.join(f'{contig}:{s}-{e}' for s, e in ivs)[:300]))
    # chain blocks: source category x target category
    scat = sc_ + [('chrX_nonPAR', XN[src], None), ('chrY_other', YN[src], None)]
    for sname, scontig, sivs in scat:
        b = ch[ch.sc == scontig]
        if sivs is None:      # complement on the contig
            listed = [iv for n, c, v in sc_ if c == scontig for iv in v]
        tot_by_t = {}
        def add(bs, be, bt, bn, bstr, btc, sign):
            # clipped source sub-blocks [bs,be) of blocks with target start bt, size bn
            for tname, tcontig, tivs in tc_:
                m = btc == tcontig
                for c, d in tivs:
                    off0 = bs[m] - b_s[m]; off1 = be[m] - b_s[m]
                    ts = np.where(bstr[m] == 1, bt[m] + off0, bt[m] + bn[m] - off1); te = np.where(bstr[m] == 1, bt[m] + off1, bt[m] + bn[m] - off0)
                    tot_by_t[tname] = tot_by_t.get(tname, 0) + sign * int(ov(ts, te, c, d)[be[m] > bs[m]].sum())
            for tcontig, lab in ((XN[tgt], 'chrX_all'), (YN[tgt], 'chrY_all')):
                m = (btc == tcontig) & (be > bs); tot_by_t[lab] = tot_by_t.get(lab, 0) + sign * int((be - bs)[m].sum())
            m = (~np.isin(btc, [XN[tgt], YN[tgt]])) & (be > bs); tot_by_t['other_contigs'] = tot_by_t.get('other_contigs', 0) + sign * int((be - bs)[m].sum())
            tot_by_t['any'] = tot_by_t.get('any', 0) + sign * int((be - bs)[be > bs].sum())
        b_s = b.s.values; b_e = b_s + b.n.values; bt = b.t.values; bn = b.n.values; bstr = b.strand.values; btc = b.tc.values
        if sivs is not None:
            for a_, b_ in sivs: add(np.maximum(b_s, a_), np.minimum(b_e, b_), bt, bn, bstr, btc, 1)
        else:
            add(b_s, b_e, bt, bn, bstr, btc, 1)
            for a_, b_ in listed: add(np.maximum(b_s, a_), np.minimum(b_e, b_), bt, bn, bstr, btc, -1)
        tot_by_t['chrX_nonPAR'] = tot_by_t.pop('chrX_all') - tot_by_t.get('chrX_PAR1', 0) - tot_by_t.get('chrX_PAR2', 0)
        tot_by_t['chrY_other'] = tot_by_t.pop('chrY_all') - sum(v for k, v in tot_by_t.items() if k.startswith('chrY_') and k != 'chrY_all')
        for tname, v in tot_by_t.items():
            rows.append(dict(chain=arm, chain_file=cname, record='chain_blocks', side='', source_category=sname, target_category=tname, bp=v, nonN_bp=np.nan,
                             note='bp of the source category inside chain blocks that map to the target category' + (' (CN1 chrX PAR boundaries derived from this chain)' if src == 'cn1' and 'PAR' in sname and 'chrX' in sname else '')))
    # commit-source (source-unliftable) and defer-target BEDs
    for kind, side, cc in (('commit_source', 'source', sc_), ('defer_target', 'target', tc_)):
        bd = pd.read_csv(f'{R}/chains_full/{cname}.{kind}.bed', sep='\t', header=None, usecols=[0, 1, 2], dtype={0: str})
        for name, contig, ivs in cc:
            x = bd[bd[0] == contig]; v = sum(int(ov(x[1].values, x[2].values, a_, b_).sum()) for a_, b_ in ivs)
            rows.append(dict(chain=arm, chain_file=cname, record=f'{kind}_bed', side=side, source_category=name if side == 'source' else '', target_category=name if side == 'target' else '',
                             bp=v, nonN_bp=np.nan, note=f'bp of the category inside {cname}.{kind}.bed'))
        for contig, lab in (((XN[src], 'chrX_all'), (YN[src], 'chrY_all')) if side == 'source' else ((XN[tgt], 'chrX_all'), (YN[tgt], 'chrY_all'))):
            x = bd[bd[0] == contig]
            rows.append(dict(chain=arm, chain_file=cname, record=f'{kind}_bed', side=side, source_category=lab if side == 'source' else '', target_category=lab if side == 'target' else '',
                             bp=int((x[2] - x[1]).sum()), nonN_bp=np.nan, note=f'bp of the whole contig inside {cname}.{kind}.bed'))
    print(arm, 'blocks', len(ch), 'source chrX PAR', sxp, flush=True)
os.makedirs(f'{W}/out', exist_ok=True)
pd.DataFrame(rows).to_csv(f'{W}/out/cov_par_chrY_chain_content.tsv', sep='\t', index=False)
