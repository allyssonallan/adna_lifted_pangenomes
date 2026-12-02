#!/usr/bin/env python
"""Per-build resources for the coverage track (run once per build).
  * per-base 'combo' id arrays: every base gets the id of its combination of region memberships
    (bit 0 = non-N reference base; one bit per BED in pack/<build>/strata/; extra bits: union of CMRG gene spans,
     and on hs37d5 the ClinVar 2-star P/LP gene spans and sites)
  * per-gene merged CDS intervals (pack cds_named.bed; for CN1 the gene symbol is re-read from the CN1 GFF `gene=`
    attribute because 86,672 of 196,139 CN1 rows in the pack carry the mRNA id instead of the gene symbol)
  * CMRG gene spans
Usage: cov_resources.py <build>
"""
import sys, os, json, gzip, glob, numpy as np, pandas as pd, pysam
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cov_common import *
b = sys.argv[1]
out = f'{RES}/{b}'; os.makedirs(f'{out}/combo', exist_ok=True)
gen = [l.split('\t') for l in open(f'{PACK}/{b}/genome.txt').read().strip().split('\n')]
contigs = [g[0] for g in gen]; clen = {g[0]: int(g[1]) for g in gen}
def rbed(p, names=False):
    d = pd.read_csv(p, sep='\t', header=None, usecols=[0, 1, 2, 3] if names else [0, 1, 2], dtype={0: str}, comment='#')
    d.columns = ['c', 's', 'e', 'name'][:d.shape[1]]
    return d
strata = sorted(os.path.basename(p)[:-4] for p in glob.glob(f'{PACK}/{b}/strata/*.bed'))
beds = {s: f'{PACK}/{b}/strata/{s}.bed' for s in strata}
extra = {'cmrg_gene_spans': f'{PACK}/{b}/cmrg_genes.bed'}
if b == 'hs37d5':
    extra['clinvar_plp2star_gene_spans'] = f'{PACK}/{b}/clinvar_plp2star_gene_spans.bed'
    extra['clinvar_plp2star_sites'] = f'{PACK}/{b}/clinvar_plp2star_sites.bed'
bits = ['nonN'] + strata + list(extra)
assert len(bits) <= 32
beds.update(extra)
tabs = {}
for s in bits[1:]:
    d = rbed(beds[s]); assert d.c.isin(contigs).all(), s
    tabs[s] = {c: (g.s.values, g.e.values) for c, g in d.groupby('c')}
fa = pysam.FastaFile(REFS[b])
combo_of = {}            # bitmask -> combo id
cls_bp = {}              # (class, combo id) -> bp
nonN = {}
for c in contigs:
    L = clen[c]
    seq = np.frombuffer(fa.fetch(c).encode('ascii'), dtype=np.uint8); assert len(seq) == L
    arr = ((seq != 78) & (seq != 110)).astype(np.uint32)
    nonN[c] = int(arr.sum()); del seq
    for i, s in enumerate(bits[1:], start=1):
        if c not in tabs[s]: continue
        st, en = tabs[s][c]
        d = np.bincount(st, minlength=L + 1)[:L + 1] - np.bincount(en, minlength=L + 1)[:L + 1]
        m = np.cumsum(d[:L]) > 0
        arr[m] |= np.uint32(1 << i)
    u, inv = np.unique(arr, return_inverse=True)
    ids = np.empty(len(u), dtype=np.int64)
    for k, v in enumerate(u):
        ids[k] = combo_of.setdefault(int(v), len(combo_of))
    assert len(combo_of) < 65536
    cid = ids[inv].astype(np.uint16)
    np.save(f'{out}/combo/{c}.npy', cid)
    cnt = np.bincount(cid, minlength=len(combo_of))
    k = contig_class(c)
    for j in np.nonzero(cnt)[0]:
        cls_bp[(k, int(j))] = cls_bp.get((k, int(j)), 0) + int(cnt[j])
    print(b, c, L, nonN[c], len(combo_of), flush=True)
masks = np.zeros(len(combo_of), dtype=np.uint32)
for v, k in combo_of.items(): masks[k] = v
bp = np.zeros((len(CLASSES), len(masks)), dtype=np.int64)
for (k, j), v in cls_bp.items(): bp[k, j] = v
np.save(f'{out}/combo_masks.npy', masks); np.save(f'{out}/combo_bp.npy', bp)
json.dump({'bits': bits, 'contigs': contigs, 'clen': clen, 'nonN': nonN, 'strata': strata, 'extra': list(extra)},
          open(f'{out}/meta.json', 'w'))
# ---- genes: merged CDS per gene name
if b == 'cn1':
    rows = []
    with gzip.open(f'{R}/refs/cn1/CN1v1.0.1_combine.GRCh38.gff.gz', 'rt') as f:
        for l in f:
            if l[0] == '#': continue
            p = l.rstrip('\n').split('\t', 8)
            if p[2] != 'CDS': continue
            a = dict(x.split('=', 1) for x in p[8].split(';') if '=' in x)
            rows.append((p[0], int(p[3]) - 1, int(p[4]), a.get('gene', a.get('Parent'))))
    cds = pd.DataFrame(rows, columns=['c', 's', 'e', 'name'])
    cds = cds[cds.c.isin(contigs)]
    pk = rbed(f'{PACK}/{b}/cds_named.bed', True)
    # same intervals as the pack file (only the names are repaired)
    assert len(cds) == len(pk) and set(map(tuple, cds[['c', 's', 'e']].values)) == set(map(tuple, pk[['c', 's', 'e']].values))
    cds.sort_values(['c', 's', 'e']).to_csv(f'{out}/cds_named.repaired.bed', sep='\t', header=False, index=False)
else:
    cds = rbed(f'{PACK}/{b}/cds_named.bed', True)
cds = cds.sort_values(['name', 'c', 's', 'e']).reset_index(drop=True)
grp = (cds.name != cds.name.shift()) | (cds.c != cds.c.shift()) | (cds.s > cds.e.groupby([cds.name, cds.c]).cummax().shift().fillna(-1))
cds['blk'] = grp.cumsum()
mg = cds.groupby('blk').agg(name=('name', 'first'), c=('c', 'first'), s=('s', 'min'), e=('e', 'max')).reset_index(drop=True)
mg.to_csv(f'{out}/gene_cds_merged.tsv', sep='\t', index=False)
cm = rbed(f'{PACK}/{b}/cmrg_genes.bed', True)
cm.to_csv(f'{out}/cmrg_spans.tsv', sep='\t', index=False)
print(b, 'genes', mg.name.nunique(), 'cds bp', int((mg.e - mg.s).sum()), 'cmrg', len(cm), 'cmrg with cds', int(cm.name.isin(mg.name).sum()))
# ---- validation against the pack manifest
man = pd.read_csv(f'{PACK}/MANIFEST.tsv', sep='\t'); man = man[man.build == b]
tot = bp.sum(0); ok = True
for i, s in enumerate(bits[1:], start=1):
    v = int(tot[(masks >> i) & 1 == 1].sum())
    m = man[(man.name == s) & (man.group.isin(['strata', '.']))]
    exp = int(m.bp.iloc[0]) if len(m) and s not in extra else None
    if exp is not None and exp != v: ok = False; print('MISMATCH', b, s, v, exp)
ci = bits.index('cds')
for _, r in man[man.group == 'strata_cds'].iterrows():
    s = r['name'].replace('cds_x_', ''); i = bits.index(s)
    v = int(tot[((masks >> i) & 1 == 1) & ((masks >> ci) & 1 == 1)].sum())
    if v != int(r.bp): ok = False; print('MISMATCH strata_cds', b, s, v, int(r.bp))
print(b, 'manifest validation', 'OK' if ok else 'FAILED', 'ncombos', len(masks), flush=True)
