#!/usr/bin/env python
"""Part 2: test of two fixes for the chrX PAR / chrY lift-over losses, without re-mapping.
  fix1  wrapper rule: reads that levioSAM2 cannot lift (LO:Z:UM) are treated as deferred, i.e. take their direct-mapping record
        (evaluated for all four lifts, all libraries, in chrX PAR and chrY);
  fix2  PAR-aware chain: the chain is patched with minimap2 blocks for the T2T chrX PAR1 stretches that had no chain block, and the reads
        aligned to the T2T chrX PAR1 are re-lifted with levioSAM2 and the same wrapper rules (CHM13->GRCh38 and CN1->hs37d5; par_fix_lift.sh).
Coverage is computed from the read records (primary, MAPQ >= 25, one read per distinct contig + unclipped 5' coordinate + strand; the longest alignment is kept).
Outputs: out/cov_par_fix_test.tsv (library x comparison x region x read set), out/cov_par_fix_test_summary.tsv (paired statistics vs direct)."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from par_common import *
from cov_lib import cigar_blocks
from sens_lib import cig_info
from cov_statfun import paired
OUT = f'{W}/out'; F = f'{W}/scratch/fix/lift'
COMPS = [('chm13_to_hs37d5', 'hs37d5', 'chm13'), ('cn1_to_hs37d5', 'hs37d5', 'cn1'), ('chm13_to_grch38', 'grch38', 'chm13'), ('cn1_to_grch38', 'grch38', 'cn1')]
FIX2 = ['chm13_to_grch38', 'cn1_to_hs37d5']
def regions(build):
    L = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(f'{PACK}/{build}/genome.txt')}
    xp = bed(f'{PACK}/{build}/strata/chrX_PAR.bed'); yc = ycats(build); o = {}
    o['chrX_PAR'] = [(XN[build], s, e) for _, s, e in xp]
    o['chrX_PAR1'] = [(XN[build], s, e) for _, s, e in xp if s < 10_000_000]; o['chrX_PAR2'] = [(XN[build], s, e) for _, s, e in xp if s >= 10_000_000]
    o['chrY'] = [(YN[build], 0, L[YN[build]])]
    for k in ('XTR', 'ampliconic'): o['chrY_' + k] = [(YN[build], s, e) for s, e in yc.get(k, [])]
    return o, L
cache = {}
def cov(build, rname, pos, flag, cigar):
    """dedup (contig, unclipped 5', strand) and return reads, per-region bp >=1x and aligned bases, chrY read count."""
    reg, L = regions(build); res = {}
    rname = np.asarray(rname, dtype=object); pos = np.asarray(pos, dtype=np.int64) - 1; flag = np.asarray(flag, dtype=np.int64); cigar = np.asarray(cigar, dtype=object)
    for c in pd.unique(cigar):
        if c not in cache: cache[c] = (cig_info(c), cigar_blocks(c))
    lead = np.array([cache[c][0][0] for c in cigar], dtype=np.int64); trail = np.array([cache[c][0][1] for c in cigar], dtype=np.int64); span = np.array([cache[c][0][2] for c in cigar], dtype=np.int64)
    rev = (flag & 16) > 0; five = np.where(rev, pos + span + trail, pos - lead)
    o = np.argsort(-span, kind='stable')      # among duplicates keep the longest alignment (samtools markdup keeps the highest base-quality sum, usually the longest read)
    rname, pos, flag, cigar, span, rev, five = rname[o], pos[o], flag[o], cigar[o], span[o], rev[o], five[o]
    key = pd.Series(rname).astype(str).values + ':' + five.astype(str) + ':' + rev.astype(str)
    _, first = np.unique(key, return_index=True); first.sort()
    depth = {XN[build]: np.zeros(L[XN[build]] + 1, dtype=np.int32), YN[build]: np.zeros(L[YN[build]] + 1, dtype=np.int32)}
    for i in first:
        d = depth.get(rname[i])
        if d is None: continue
        for o, l in cache[cigar[i]][1]:
            d[pos[i] + o] += 1; d[pos[i] + o + l] -= 1
    for c in depth: depth[c] = np.cumsum(depth[c])
    for name, ivs in reg.items():
        b1 = 0; al = 0
        for c, s, e in ivs:
            x = depth[c][s:e]; b1 += int((x > 0).sum()); al += int(x.sum())
        res[name] = (b1, al)
    ny = int((pd.Series(rname[first]).astype(str).values == YN[build]).sum())
    return len(first), res, ny
rows = []; chk = []
for lib in libraries():
    for lifted, direct, src in COMPS:
        r = pd.read_csv(f'{W}/scratch/par/reads_{lib}.{lifted}.tsv.gz', sep='\t', dtype={'d_rname': str, 'f_rname': str, 's_rname': str, 'name': str, 'd_cigar': str, 'f_cigar': str})
        b = ARMS[lifted][1]
        D = r[r.din]; Lf = r[r.lin]; um = r[(r.outcome == 'LO_tag_UM') & r.din]
        sets = {'direct': (D.d_rname, D.d_pos, D.d_flag, D.d_cigar), 'lifted_original': (Lf.f_rname, Lf.f_pos, Lf.f_flag, Lf.f_cigar),
                'fix1_unliftable_reads_take_direct_record': (pd.concat([Lf.f_rname, um.d_rname]), pd.concat([Lf.f_pos, um.d_pos]), pd.concat([Lf.f_flag, um.d_flag]), pd.concat([Lf.f_cigar, um.d_cigar]))}
        if lifted in FIX2 and os.path.exists(f'{F}/{lib}.{lifted}.patched.committed.tsv'):
            def rd(v):
                c = pd.read_csv(f'{F}/{lib}.{lifted}.{v}.committed.tsv', sep='\t', header=None, names=['name', 'flag', 'rname', 'pos', 'mapq', 'cigar', 'LO'], dtype={'name': str, 'rname': str, 'cigar': str, 'LO': str})
                dn = set(l.strip() for l in open(f'{F}/{lib}.{lifted}.{v}.deferred.names')); return c, dn
            co, dno = rd('orig'); cp, dnp = rd('patched')
            S = set(cp.name) | dnp
            # the re-lift with the original chain must reproduce the records of the original lifted BAM
            m = r[r.name.isin(set(co.name))].merge(co, on='name'); lo = m[m.LO == 'L']
            chk.append(dict(library=lib, test_arm=lifted, reads_compared=len(lo), relift_original_chain_identical_to_final_bam=int(((lo.rname == lo.f_rname) & (lo.pos == lo.f_pos)).sum()),
                            reads_in_T2T_chrX_PAR1_subset=len(S), unliftable_original_chain=int((co.LO == 'UM').sum()), unliftable_patched_chain=int((cp.LO == 'UM').sum())))
            cc = cp[((cp.flag & 4) == 0) & (cp.mapq >= 25)]
            keep = Lf[~Lf.name.isin(S)]; dd = r[r.name.isin(dnp) & r.din]
            sets['fix2_PAR_patched_chain'] = (pd.concat([keep.f_rname, cc.rname, dd.d_rname]), pd.concat([keep.f_pos, cc.pos, dd.d_pos]), pd.concat([keep.f_flag, cc.flag, dd.d_flag]), pd.concat([keep.f_cigar, cc.cigar, dd.d_cigar]))
        for sname, (rn, po, fl, cg) in sets.items():
            n, res, ny = cov(b, rn.values, po.values, fl.values, cg.values)
            for reg, (b1, al) in res.items():
                rows.append(dict(library=lib, analysis_set='sensitivity' if lib.startswith('Brazil') else 'primary', test_arm=lifted, ref_arm=direct, region=reg, read_set=sname,
                                 reads_confident_in_PAR_or_chrY=len(rn), reads_distinct_5prime=n, reads_chrY_distinct_5prime=ny, bp_ge1x=b1, aligned_bases_bp=al))
    print(lib, flush=True)
T = pd.DataFrame(rows); T.to_csv(f'{OUT}/cov_par_fix_test.tsv', sep='\t', index=False)
pd.DataFrame(chk).to_csv(f'{OUT}/cov_par_fix_relift_check.tsv', sep='\t', index=False)
# paired statistics vs the direct arm
libs = libraries(); prim = [l for l in libs if not l.startswith('Brazil')]
G = {'primary24': prim, 'exome23': [l for l in prim if l != 'Enoque65'], 'shotgun_Enoque65': ['Enoque65'], 'sensitivity_Brazil2': ['Brazil2'], 'sensitivity_Brazil12': ['Brazil12']}
S = []
for (ta, ra, reg), x in T.groupby(['test_arm', 'ref_arm', 'region']):
    for metric in ('bp_ge1x', 'aligned_bases_bp'):
        p = x.pivot(index='library', columns='read_set', values=metric)
        for rs in [c for c in p.columns if c != 'direct']:
            for gname, gl in G.items():
                gl = [l for l in gl if l in p.index and np.isfinite(p.loc[l, rs])]
                if not gl: continue
                st = paired(p.loc[gl, rs].values.astype(float), p.loc[gl, 'direct'].values.astype(float))
                if st: S.append(dict(test_arm=ta, ref_arm=ra, region=reg, metric=metric, read_set=rs, library_group=gname, **st))
S = pd.DataFrame(S); S.to_csv(f'{OUT}/cov_par_fix_test_summary.tsv', sep='\t', index=False, float_format='%.8g')
print('rows', len(T), 'summary', len(S))
