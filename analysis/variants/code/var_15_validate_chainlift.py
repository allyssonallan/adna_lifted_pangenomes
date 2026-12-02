#!/usr/bin/env python3
"""Validation of the chain-block lift (var_chainlift.py) against CrossMap on the 194,934 CHM13 pass sites.
Needs the CrossMap output of var_40_chm13_vs_hs37d5.py (C/chm13_pass_sites.on_hs37d5.crossmap.vcf, --chromid s).
Usage: var_15_validate_chainlift.py <Cdir> <out.tsv>
"""
import sys, os, gzip
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import var_lib as V, var_chainlift as CL
Cd, out = sys.argv[1], sys.argv[2]
rows = [l.split('\t')[:5] for l in gzip.open(f'{V.R}/full/vc/chm13/chm13.pass_sites.vcf.gz', 'rt') if l[0] != '#']
d = pd.DataFrame(rows, columns=['chrom', 'pos', 'id', 'ref', 'alt']); d['pos'] = d.pos.astype(int)
h = CL.lift(d, f'{V.WS}/chainblocks/chm13_hs37d5.by_source.bed'); n = h.groupby('idx').size()
mine = {i: (c, int(p)) for i, c, p in zip(h.idx, h.o_chrom, h.o_pos)}; sg = dict(zip(h.idx, h.sign))
cmf = f'{Cd}/chm13_pass_sites.on_hs37d5.crossmap.vcf'
cm = [l.split('\t')[:5] for l in open(cmf) if l[0] != '#']
unm = {}
for l in open(cmf + '.unmap'):
    if l[0] != '#':
        q = l.rstrip('\n').split('\t'); unm[(q[0], int(q[1]), q[3], q[4])] = q[-1]
j = agree = unm_hit = unm_nohit = 0; bad = []
for i, (c, p, r, a) in enumerate(zip(d.chrom, d.pos, d.ref, d.alt)):       # CrossMap keeps the input order
    k = (c, p, r, a)
    if k in unm:
        if unm[k] == 'Fail(Unmap)':
            unm_hit += i in mine; unm_nohit += i not in mine
        continue
    cc, pp = cm[j][0], int(cm[j][1]); j += 1
    if mine.get(i) == (cc, pp):
        agree += 1
    else:
        bad.append((len(r) == 1 and len(a) == 1, sg.get(i), mine[i][1] - pp if i in mine else None, len(r)))
b = pd.DataFrame(bad, columns=['snv', 'sign', 'offset', 'len_ref'])
val = [('n_sites', len(d)), ('crossmap_lifted', len(cm)), ('positions_agree', agree), ('positions_disagree', len(b)),
       ('crossmap_unmap', sum(v == 'Fail(Unmap)' for v in unm.values())), ('crossmap_unmap_without_block_image', unm_nohit),
       ('crossmap_unmap_with_block_image', unm_hit), ('crossmap_ref_eq_alt', sum(v == 'Fail(REF==ALT)' for v in unm.values())),
       ('sites_with_block_image', int(n.size)), ('sites_with_multiple_images', int((n > 1).sum())),
       ('disagreements_that_are_indels_on_minus_strand_blocks', int(((~b.snv) & (b.sign == -1)).sum())),
       ('disagreements_that_are_SNVs', int(b.snv.sum())), ('disagreements_where_offset_equals_REF_length', int((b.offset == b.len_ref).sum()))]
pd.DataFrame(val, columns=['check', 'value']).to_csv(out, sep='\t', index=False)
print(dict(val))
