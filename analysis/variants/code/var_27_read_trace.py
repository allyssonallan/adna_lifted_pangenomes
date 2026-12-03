#!/usr/bin/env python3
"""Where do the reads behind arm-private high-tier sites sit in the other arm?  (remove / add / move)

For every high-tier site (24 primary libraries) present in the direct arm but not in a lifted arm ("removed by
T2T-first mapping") or the reverse ("added"), the reads covering the site in the libraries with the call are taken from
the calling BAM of the arm that has the site and looked up BY NAME in the full, unfiltered BAM of the other arm
(R/full/bams/<LIB>/<LIB>.<arm>.bam; all reads, no MAPQ filter, no duplicate removal).
Fate of a read in the other arm:
  same_position_mapq_ge25   aligned over the same position with MAPQ>=25 (the read is there; the call differs for
                            another reason: duplicate choice, depth window, allele balance)
  same_position_mapq_lt25   same position but MAPQ<25 (excluded from calling there)
  elsewhere_mapq_ge25       confidently aligned somewhere else (the read MOVED)
  elsewhere_mapq_lt25       aligned somewhere else with MAPQ<25
  unmapped                  unmapped in the other arm
  absent                    not in the other arm's BAM at all (levioSAM2 could not lift it: T2T-only sequence)
Usage: var_27_read_trace.py <build> <Bdir> <outdir> <concurrent scans> [reuse]   (reuse = reload the read table of a previous run, redo the T2T lookup and summaries)
"""
import sys, os, gzip, subprocess, collections, re
import pandas as pd, numpy as np, pysam
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
R = __import__("os").environ.get("LEVIOSAM2_ADNA_ROOT", ".")
WS = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
build, B, out, J = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
os.makedirs(out, exist_ok=True)
SUF = {'hs37d5_direct': 'hs37d5', 'hs37d5_from_chm13': 'chm13_to_hs37d5-final', 'hs37d5_from_cn1': 'cn1_to_hs37d5-final',
       'grch38_direct': 'grch38', 'grch38_from_chm13': 'chm13_to_grch38-final', 'grch38_from_cn1': 'cn1_to_grch38-final'}
LIBS = sorted(os.listdir(f'{R}/full/bams')); PRIMARY = [l for l in LIBS if not l.startswith('Brazil')]

F = pd.read_csv(f'{B}/{build}.private_site_fate.sites.tsv.gz', sep='\t', dtype={'key': str})
F = F[(F.library_set == 'primary24') & (F.tier == 'high') & F.comparison.isin(['direct_vs_from_chm13', 'direct_vs_from_cn1'])]
F[['chrom', 'pos', 'ref', 'alt']] = F.key.str.split(':', expand=True); F['pos'] = F.pos.astype(int)
arms = sorted(set(F.arm) | set(F.other_arm))
car = {}
for a in arms:
    g = pd.read_csv(f'{WS}/vc/{a}/{a}.genotypes.filtered.tsv.gz', sep='\t', usecols=['chrom', 'pos', 'ref', 'alt', 'sample', 'pass'], dtype={'chrom': str})
    g = g[(g['pass'] == 1) & g['sample'].isin(PRIMARY)]
    g['key'] = g.chrom + ':' + g.pos.astype(str) + ':' + g.ref + ':' + g.alt
    car[a] = g[g.key.isin(set(F.key[F.arm == a]))].groupby('key')['sample'].apply(list).to_dict()

reuse = f'{out}/{build}.reads_workspace_only.tsv.gz'
if len(sys.argv) > 5 and sys.argv[5] == 'reuse' and os.path.exists(reuse):   # steps A/B already done: reload the read-level table
    M = pd.read_csv(reuse, sep='\t', dtype={'chrom': str, 'o_chrom': str, 'supports': str}, keep_default_na=False, na_values=[''])
    M['supports'] = M.supports.fillna('NA')
    scans = {k: 1 for k in M.groupby(['other_arm', 'library']).groups}
else:
    # ---- A. reads covering each private site in the libraries with the call (calling BAM of the arm that has the site)
    todo = collections.defaultdict(list)                       # (arm, lib) -> [(key, chrom, pos, ref, alt, other_arm, comparison, site_set)]
    for r in F.itertuples():
        for lib in car[r.arm].get(r.key, []):
            todo[(r.arm, lib)].append((r.key, r.chrom, r.pos, r.ref, r.alt, r.other_arm, r.comparison, r.site_set))
    def collect(item):
        (arm, lib), sites = item
        bam = pysam.AlignmentFile(f'{WS}/vc/{arm}/bams/{lib}.bam'); rows = []
        for key, c, p, ref, alt, oth, cmp_, ss in sites:
            snv = len(ref) == 1 and len(alt) == 1
            for rd in bam.fetch(c, p - 1, p):
                sup = 'NA'
                if snv:
                    sup = 'other'
                    for qp, rp in rd.get_aligned_pairs(matches_only=True):
                        if rp == p - 1:
                            b = rd.query_sequence[qp]; sup = 'alt' if b == alt else 'ref' if b == ref else 'other'; break
                rows.append((cmp_, ss, arm, oth, key, c, p, lib, rd.query_name, sup))
        return rows
    with ThreadPoolExecutor(J) as ex:
        A = [x for rows in ex.map(collect, todo.items()) for x in rows]
    A = pd.DataFrame(A, columns=['comparison', 'site_set', 'arm', 'other_arm', 'key', 'chrom', 'pos', 'library', 'read', 'supports'])

    # ---- B. look the reads up by name in the full BAM of the other arm
    scans = {k: g.read.unique() for k, g in A.groupby(['other_arm', 'library'])}
    def scan(item):
        (oth, lib), names = item
        nf = f'{out}/names.{oth}.{lib}.txt'
        open(nf, 'w').write('\n'.join(names) + '\n')
        r = subprocess.run(['bash', '-o', 'pipefail', '-c', f"samtools view -@3 -F 0x900 -N {nf} {R}/full/bams/{lib}/{lib}.{SUF[oth]}.bam | cut -f1-6"],
                           capture_output=True, text=True, check=True).stdout
        os.remove(nf); rows = []
        for l in r.splitlines():
            n, fl, c, p, mq, cg = l.split('\t')
            end = int(p) + sum(int(x) for x, o in re.findall(r'(\d+)([MIDNSHP=X])', cg) if o in 'MDN=X') - 1 if cg != '*' else int(p)
            rows.append((oth, lib, n, int(fl), c, int(p), end, int(mq)))
        return rows
    with ThreadPoolExecutor(J) as ex:
        Bq = [x for rows in ex.map(scan, scans.items()) for x in rows]
    Bq = pd.DataFrame(Bq, columns=['other_arm', 'library', 'read', 'o_flag', 'o_chrom', 'o_start', 'o_end', 'o_mapq']).drop_duplicates(['other_arm', 'library', 'read'])
    M = A.merge(Bq, on=['other_arm', 'library', 'read'], how='left')
    same = (M.o_chrom == M.chrom) & (M.o_start <= M.pos) & (M.o_end >= M.pos)
    unm = (M.o_flag.fillna(0).astype(int) & 4) > 0
    M['fate'] = np.where(M.o_flag.isna(), 'absent', np.where(unm, 'unmapped',
                  np.where(same & (M.o_mapq >= 25), 'same_position_mapq_ge25', np.where(same, 'same_position_mapq_lt25',
                  np.where(M.o_mapq >= 25, 'elsewhere_mapq_ge25', 'elsewhere_mapq_lt25')))))

# where the other arm put reads that left the position (contig class of the other-arm alignment)
main = set([str(i) for i in range(1, 23)] + ['X', 'Y'] + [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY'])
def where(r):
    if r.fate not in ('elsewhere_mapq_ge25', 'elsewhere_mapq_lt25'):
        return ''
    if r.o_chrom == 'hs37d5': return 'hs37d5_decoy_contig'
    if r.o_chrom not in main: return 'unplaced_or_other_contig'
    if r.o_chrom != r.chrom: return 'other_chromosome'
    return 'same_chromosome_within_1Mb' if abs(r.o_start - r.pos) <= 1_000_000 else 'same_chromosome_beyond_1Mb'
M['other_arm_location'] = [where(r) for r in M.itertuples()]

# ---- B2. for sites present only in the DIRECT arm: where are these reads on the T2T reference itself?
T2T = {'from_chm13': ('chm13', f'{WS}/packdir/pack/chm13/strata/absent_from_{build}.bed'),
       'from_cn1': ('cn1', f'{WS}/packdir/pack/cn1/strata/absent_from_{build}.bed')}
Ad = M[(M.site_set == 'private_a') & M.supports.isin(['alt', 'NA'])]
scans2 = {(oth, lib): g.read.unique() for (oth, lib), g in Ad.groupby(['other_arm', 'library'])}
def scan2(item):
    (oth, lib), names = item
    t2t = T2T[oth.split('_', 1)[1]][0]
    nf = f'{out}/names2.{oth}.{lib}.txt'
    open(nf, 'w').write('\n'.join(names) + '\n')
    r = subprocess.run(['bash', '-o', 'pipefail', '-c', f"samtools view -@3 -F 0x900 -N {nf} {R}/full/bams/{lib}/{lib}.{t2t}.bam | cut -f1-5"],
                       capture_output=True, text=True, check=True).stdout
    os.remove(nf)
    return [(oth, lib) + tuple(l.split('\t')) for l in r.splitlines()]
with ThreadPoolExecutor(J) as ex:
    T2 = [x for rows in ex.map(scan2, scans2.items()) for x in rows]
T2 = pd.DataFrame(T2, columns=['other_arm', 'library', 'read', 't_flag', 't_chrom', 't_pos', 't_mapq']).drop_duplicates(['other_arm', 'library', 'read'])
T2[['t_flag', 't_pos', 't_mapq']] = T2[['t_flag', 't_pos', 't_mapq']].astype(int)
T2['t_absent_from_GRC'] = 0
for oth, g in T2.groupby('other_arm'):
    bed = T2T[oth.split('_', 1)[1]][1]
    q = g[(g.t_flag & 4) == 0]
    tmp = f'{out}/t2.{oth}.bed'
    q.assign(s=q.t_pos - 1, i=q.index)[['t_chrom', 's', 't_pos', 'i']].to_csv(tmp, sep='\t', header=False, index=False)
    hit = subprocess.run(f'bedtools intersect -u -a {tmp} -b {bed} | cut -f4', shell=True, capture_output=True, text=True, check=True).stdout.split()
    T2.loc[[int(x) for x in hit], 't_absent_from_GRC'] = 1; os.remove(tmp)
ab = np.where(T2.t_absent_from_GRC == 1, 'in_sequence_absent_from_GRC', 'in_sequence_with_GRC_counterpart')
T2['t2t_state'] = np.where((T2.t_flag & 4) > 0, 'unmapped_on_T2T',
                   np.char.add(np.where(T2.t_mapq < 25, 'T2T_mapq_lt25_', 'T2T_mapq_ge25_'), ab))
Ad = Ad.merge(T2[['other_arm', 'library', 'read', 't2t_state']], on=['other_arm', 'library', 'read'], how='left')
Ad['t2t_state'] = Ad.t2t_state.fillna('not_in_T2T_bam')
t2s = Ad.groupby(['comparison', 'fate', 't2t_state']).size().rename('n_reads').reset_index()
t2s['pct_of_reads_in_comparison'] = (100 * t2s.n_reads / t2s.groupby('comparison').n_reads.transform('sum')).round(2)
t2s.insert(0, 'build', build)
t2s.to_csv(f'{out}/{build}.removed_site_reads_on_T2T.tsv', sep='\t', index=False)
loc = M[M.supports.isin(['alt', 'NA']) & (M.other_arm_location != '')].groupby(['comparison', 'site_set', 'fate', 'other_arm_location']).size().rename('n_reads').reset_index()
loc['pct_within_site_set'] = (100 * loc.n_reads / loc.groupby(['comparison', 'site_set']).n_reads.transform('sum')).round(2)
loc.insert(0, 'build', build)
loc.to_csv(f'{out}/{build}.moved_read_locations.tsv', sep='\t', index=False)
M.to_csv(f'{out}/{build}.reads_workspace_only.tsv.gz', sep='\t', index=False)   # read level, NOT a deliverable

# ---- C. site level: fate of the alt-supporting reads (SNVs) / all covering reads (indels)
E = M[M.supports.isin(['alt', 'NA'])]
cnt = E.groupby(['comparison', 'site_set', 'arm', 'other_arm', 'key', 'fate']).size().unstack(fill_value=0)
fates = ['same_position_mapq_ge25', 'same_position_mapq_lt25', 'elsewhere_mapq_ge25', 'elsewhere_mapq_lt25', 'unmapped', 'absent']
for f in fates:
    if f not in cnt: cnt[f] = 0
cnt = cnt[fates]; cnt['n_reads'] = cnt.sum(axis=1)
cnt['dominant_fate'] = cnt[fates].idxmax(axis=1)
cnt['dominant_fraction'] = (cnt[fates].max(axis=1) / cnt.n_reads).round(3)
cnt = cnt.reset_index()
# destination of moved reads: does it land on / come from a private site of the other arm?
priv = {(r.comparison, r.arm): None for r in F.itertuples()}
for k in priv:
    s = F[(F.comparison == k[0]) & (F.arm == k[1])]
    priv[k] = {c: np.sort(g.pos.values) for c, g in s.groupby('chrom')}
mv = E[E.fate == 'elsewhere_mapq_ge25']
def hits(r):
    v = priv.get((r.comparison, r.other_arm), {}).get(r.o_chrom)
    if v is None: return False
    i = np.searchsorted(v, r.o_start); return bool(i < len(v) and v[i] <= r.o_end)
mv = mv.assign(on_private_site_of_other_arm=[hits(r) for r in mv.itertuples()])
dest = mv.groupby(['comparison', 'site_set', 'key']).on_private_site_of_other_arm.max()
cnt['moved_reads_overlap_private_site_of_other_arm'] = [bool(dest.get((c, s, k), False)) for c, s, k in zip(cnt.comparison, cnt.site_set, cnt.key)]
ann = F.drop_duplicates(['comparison', 'site_set', 'key']).set_index(['comparison', 'site_set', 'key'])
cols = [c for c in ('status_in_other_arm', 'known_1kg', 'stratum_segdups', 'stratum_lowmap_or_segdup', 'stratum_alldifficult', 'stratum_cds') if c in ann]
cnt = cnt.join(ann[cols], on=['comparison', 'site_set', 'key'])
cnt.insert(0, 'build', build)
cnt.to_csv(f'{out}/{build}.private_site_read_trace.sites.tsv.gz', sep='\t', index=False)       # no library identifiers
agg = cnt.groupby(['build', 'comparison', 'site_set', 'arm', 'other_arm', 'dominant_fate']).agg(
    n_sites=('key', 'size'), n_reads_traced=('n_reads', 'sum'), pct_known_1kg=('known_1kg', lambda x: round(100 * x.mean(), 2)),
    pct_in_segdups=('stratum_segdups', lambda x: round(100 * x.mean(), 2)), pct_in_alldifficult=('stratum_alldifficult', lambda x: round(100 * x.mean(), 2)),
    pct_in_cds=('stratum_cds', lambda x: round(100 * x.mean(), 2)),
    n_sites_moved_reads_on_private_site_of_other_arm=('moved_reads_overlap_private_site_of_other_arm', 'sum')).reset_index()
tot = agg.groupby(['comparison', 'site_set']).n_sites.transform('sum'); agg['pct_of_private_sites'] = (100 * agg.n_sites / tot).round(2)
nsite = F.groupby(['comparison', 'site_set']).key.nunique()
agg['n_private_sites_total'] = [int(nsite.get((c, s), 0)) for c, s in zip(agg.comparison, agg.site_set)]
agg.to_csv(f'{out}/{build}.private_site_read_trace.tsv', sep='\t', index=False)
print(build, 'read trace done: sites', len(cnt), 'reads', len(E), 'scans', len(scans))
