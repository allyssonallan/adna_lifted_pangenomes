
"""Shared helpers for the Variants track comparison scripts (var_20..var_40)."""
import pandas as pd, numpy as np, os, subprocess, io, gzip
R = __import__("os").environ.get("LEVIOSAM2_ADNA_ROOT", ".")
BIN = __import__("os").path.join(__import__("os").environ.get("CONDA_ENVS_DIR", __import__("os").path.expanduser("~/miniforge3/envs")), "leviosam", "bin")
os.environ['PATH'] = BIN + ':' + os.environ['PATH']
WS = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
PACK = f'{WS}/packdir/pack'
LIBS = sorted(os.listdir(f'{R}/full/bams'))
SENS = ['Brazil12', 'Brazil2']                    # sensitivity arm (10% subsample of GRCh37-ordered exports)
PRIMARY = [l for l in LIBS if l not in SENS]      # 23 Lindo exomes + Enoque65
ARMS = {'hs37d5': ['hs37d5_direct', 'hs37d5_from_chm13', 'hs37d5_from_cn1'],
        'grch38': ['grch38_direct', 'grch38_from_chm13', 'grch38_from_cn1']}
FA = {'hs37d5': f'{R}/refs/hs37d5/hs37d5.fa',
      'grch38': f'{R}/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna',
      'chm13': f'{R}/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa'}


def sh(cmd):
    return subprocess.run(['bash', '-o', 'pipefail', '-c', cmd], capture_output=True, text=True, check=True).stdout


def load_gt(path):
    """Per-genotype QC table written by 12_call_variants.py / var_12_call_arms.py (non-reference genotypes only)."""
    df = pd.read_csv(path, sep='\t', usecols=['chrom', 'pos', 'ref', 'alt', 'sample', 'gt', 'dp', 'ref_reads', 'alt_reads',
                                               'alt_fwd', 'alt_rev', 'pass', 'fail_reasons'],
                     dtype={'chrom': str, 'ref': str, 'alt': str, 'sample': 'category', 'gt': 'category',
                            'fail_reasons': 'category', 'pass': 'int8', 'dp': 'int32', 'ref_reads': 'int32',
                            'alt_reads': 'int32', 'alt_fwd': 'int32', 'alt_rev': 'int32', 'pos': 'int64'})
    df['key'] = df.chrom + ':' + df.pos.astype(str) + ':' + df.ref + ':' + df.alt
    df['het'] = df['gt'].isin(['0/1', '1/0']).astype('int8')
    return df


def site_table(g, libs):
    """One row per site with >=1 QC-passing genotype among `libs`: npass, nhet, EXHET flag (>=5 passing, >=80% het:
    the 12_call_variants.py excess-heterozygosity flag), tier (high = passes in >=2 libraries)."""
    p = g[(g['pass'] == 1) & g['sample'].isin(libs)]
    s = p.groupby('key', sort=False).agg(chrom=('chrom', 'first'), pos=('pos', 'first'), ref=('ref', 'first'),
                                         alt=('alt', 'first'), npass=('het', 'size'), nhet=('het', 'sum')).reset_index()
    s['exhet'] = ((s.npass >= 5) & (s.nhet / s.npass >= 0.8)).astype(int)
    s['tier'] = np.where(s.npass >= 2, 'high', 'single')
    s['snv'] = ((s.ref.str.len() == 1) & (s.alt.str.len() == 1)).astype(int)
    ra = s.ref + s.alt
    s['ts'] = (s.snv.eq(1) & ra.isin(['AG', 'GA', 'CT', 'TC'])).astype(int)
    s['damage'] = (s.snv.eq(1) & ra.isin(['CT', 'GA'])).astype(int)
    return s


def proxies(s, strata_cols=()):
    """Truth-free quality proxies for a set of sites (s must carry known_1kg and the stratum 0/1 columns)."""
    n = len(s); snv = s[s.snv == 1]; ind = s[s.snv == 0]
    tv = int((snv.ts == 0).sum())
    ge5 = s[s.npass >= 5]; ge2 = s[s.npass >= 2]
    pct = lambda a, b: round(100 * a / b, 3) if b else np.nan
    d = {'n_sites': n, 'n_snv': len(snv), 'n_indel': len(ind),
         'n_known_1kg': int(s.known_1kg.sum()), 'pct_known_1kg': pct(s.known_1kg.sum(), n),
         'pct_known_1kg_snv': pct(snv.known_1kg.sum(), len(snv)), 'pct_known_1kg_indel': pct(ind.known_1kg.sum(), len(ind)),
         'ts_tv_ratio': round(snv.ts.sum() / tv, 4) if tv else np.nan,
         'pct_damage_type_CtoT_GtoA_of_snv': pct(snv.damage.sum(), len(snv)),
         'n_sites_ge5_passing_libraries': len(ge5), 'n_excess_het': int(ge5.exhet.sum()),
         'pct_excess_het_of_sites_ge5_libraries': pct(ge5.exhet.sum(), len(ge5)),
         'pct_all_het_of_sites_ge2_libraries': pct((ge2.nhet == ge2.npass).sum(), len(ge2)),
         'pct_het_of_passing_genotypes': pct(s.nhet.sum(), s.npass.sum()),
         'median_passing_libraries_per_site': float(s.npass.median()) if n else np.nan}
    for c in strata_cols:
        d[f'pct_in_{c}'] = pct(s[c].sum(), n)
    return d


def intersect_flags(sites, beds):
    """sites: DataFrame with chrom,pos (1-based); beds: {name: path}. Adds a 0/1 column per BED (bedtools intersect -c)."""
    tmp = f'{WS}/tmp_sites_{os.getpid()}.bed'
    q = pd.DataFrame({'c': sites.chrom.values, 's': sites.pos.values - 1, 'e': sites.pos.values, 'i': np.arange(len(sites))})
    q.to_csv(tmp, sep='\t', header=False, index=False)
    out = {}
    for name, bed in beds.items():
        r = sh(f"bedtools intersect -a {tmp} -b {bed} -c")
        h = pd.read_csv(io.StringIO(r), sep='\t', header=None, dtype={0: str})
        out[name] = (h.set_index(3)[4] > 0).astype(int).reindex(np.arange(len(sites))).values
    os.remove(tmp)
    for k, v in out.items():
        sites[k] = v
    return sites


def hl_ci(d, conf=0.95):
    """Paired differences d -> median, Hodges-Lehmann estimate, distribution-free CI (Walsh averages), Wilcoxon p."""
    from scipy import stats
    d = np.asarray(d, float); d = d[~np.isnan(d)]; n = len(d)
    if n == 0:
        return dict(n=0, median=np.nan, hl=np.nan, lo=np.nan, hi=np.nan, p=np.nan)
    w = np.sort([(d[i] + d[j]) / 2 for i in range(n) for j in range(i, n)])
    m = n * (n + 1) // 2
    # exact-ish CI from the signed-rank null distribution (normal approximation for the rank cut-off)
    z = stats.norm.ppf(1 - (1 - conf) / 2)
    k = int(np.floor(m / 2 - z * np.sqrt(n * (n + 1) * (2 * n + 1) / 24)))
    k = max(k, 0)
    lo, hi = w[k], w[m - 1 - k]
    try:
        p = stats.wilcoxon(d).pvalue if np.any(d != 0) else 1.0
    except ValueError:
        p = np.nan
    return dict(n=n, median=float(np.median(d)), hl=float(np.median(w)), lo=float(lo), hi=float(hi), p=float(p))


def fetch_seqs(fa, chroms, starts, ends):
    """1-based inclusive regions -> upper-case sequences (samtools faidx batch)."""
    tmp = f'{WS}/tmp_reg_{os.getpid()}.txt'
    with open(tmp, 'w') as f:
        for c, s, e in zip(chroms, starts, ends):
            f.write(f'{c}:{int(s)}-{int(e)}\n')
    out = sh(f'samtools faidx {fa} -r {tmp}'); os.remove(tmp)
    seqs, cur = [], None
    for l in out.splitlines():
        if l.startswith('>'):
            if cur is not None:
                seqs.append(''.join(cur))
            cur = []
        else:
            cur.append(l.strip().upper())
    if cur is not None:
        seqs.append(''.join(cur))
    assert len(seqs) == len(chroms), (len(seqs), len(chroms))
    return seqs


_COMP = str.maketrans('ACGTN', 'TGCAN')
def revcomp(s):
    return s.translate(_COMP)[::-1]


def cross_assembly_state(sites, hits, src_fa, oth_fa, flank=20):
    """For sites (chrom,pos,ref,alt on the source assembly) and their chain hits (var_chainlift.lift), decide what
    the other assembly carries at the homologous position.
      n_hits                : number of chain blocks covering the position (0 = not liftable, >1 = multiple images)
      o_chrom,o_pos,sign    : image of POS (unique hits only)
      state                 : same_ref | other_has_alt (reference-allele flip) | other_third_allele | ambiguous_indel |
                              not_liftable | multiple_images
      o_ref,o_alt           : the same variant written on the other assembly's forward strand (SNVs; indels on + blocks)
    SNVs: exact base comparison (strand-aware). Indels: the source REF/ALT haplotypes extended by `flank` bp are
    compared with the other assembly's sequence starting at the image of POS (+ strand blocks only)."""
    s = sites.reset_index(drop=True).copy()
    n = hits.groupby('idx').size()
    s['n_hits'] = n.reindex(s.index).fillna(0).astype(int).values
    u = hits[hits.idx.isin(n[n == 1].index)].set_index('idx')
    s['o_chrom'] = u.o_chrom.reindex(s.index); s['o_pos'] = u.o_pos.reindex(s.index); s['sign'] = u.sign.reindex(s.index)
    s['state'] = np.where(s.n_hits == 0, 'not_liftable', np.where(s.n_hits > 1, 'multiple_images', ''))
    s['o_ref'] = None; s['o_alt'] = None
    snv = (s.ref.str.len() == 1) & (s.alt.str.len() == 1)
    m = (s.n_hits == 1) & snv
    if m.any():
        b = fetch_seqs(oth_fa, s.o_chrom[m], s.o_pos[m], s.o_pos[m])
        r = [x if sg == 1 else revcomp(x) for x, sg in zip(s.ref[m], s.sign[m])]
        a = [x if sg == 1 else revcomp(x) for x, sg in zip(s.alt[m], s.sign[m])]
        s.loc[m, 'state'] = ['same_ref' if bb == rr else 'other_has_alt' if bb == aa else 'other_third_allele' for bb, rr, aa in zip(b, r, a)]
        s.loc[m, 'o_ref'] = b; s.loc[m, 'o_alt'] = a
    mi = (s.n_hits == 1) & ~snv
    s.loc[mi & (s.sign == -1), 'state'] = 'ambiguous_indel'
    mi = mi & (s.sign == 1)
    if mi.any():
        L = (s.ref[mi].str.len() + flank).values
        sf = fetch_seqs(src_fa, s.chrom[mi], s.pos[mi], s.pos[mi] + L - 1)                 # source REF + flank
        of = fetch_seqs(oth_fa, s.o_chrom[mi], s.o_pos[mi], s.o_pos[mi] + L - 1)
        st, oref, oalt = [], [], []
        for r, a, src, oth in zip(s.ref[mi], s.alt[mi], sf, of):
            ref_hap = src; alt_hap = a + src[len(r):]
            k = min(len(ref_hap), len(alt_hap), len(oth))
            er, ea = oth[:k] == ref_hap[:k], oth[:k] == alt_hap[:k]
            st.append('same_ref' if er and not ea else 'other_has_alt' if ea and not er else 'ambiguous_indel')
            oref.append(r if er and not ea else None); oalt.append(a if er and not ea else None)
        s.loc[mi, 'state'] = st; s.loc[mi, 'o_ref'] = oref; s.loc[mi, 'o_alt'] = oalt
    return s
