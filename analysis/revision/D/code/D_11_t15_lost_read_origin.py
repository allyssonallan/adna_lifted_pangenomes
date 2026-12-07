#!/usr/bin/env python3
"""Step 11: where do the reads go that the lift removes at het_to_hom genotypes (and where do gained reads come from)?

hs37d5 pairs only. For each het_to_hom genotype (SNVs) the reads present in the direct calling BAM but absent from the
lifted calling BAM ('lost'), and for each hom_to_het genotype the reads present only in the lifted calling BAM
('gained'), are looked up by name in the T2T-direct calling BAM of the source assembly (full/vc/<chm13|cn1>/bams/,
MAPQ >= 25, deduplicated). Classes: at_T2T_image (within 150 bp of the chain image of the site), other_locus_same_chrom,
other_chrom, not_in_T2T_calling_bam (MAPQ < 25, duplicate-removed or unmapped on T2T).
Also adds GIAB segdup / low-mappability flags of the genotype tables (variant track) per class.
Output: D_t15_lost_read_origin.tsv (aggregate counts), D_t15_strata.tsv
"""
import sys, os, collections
from multiprocessing import Pool
import numpy as np, pandas as pd, pysam
sys.path.insert(0, '/home/test1/adna_clinical/revision_tracks/D/scripts')
import D_chainlift_copy as CL
D = '/home/test1/adna_clinical/revision_tracks/D'
W = '/home/test1/adna_clinical/revision_tracks/_inputs/ws/133e26f5-3897-4f0d-ac1e-f6a90fe5fed1/vc'
F = '/home/test1/adna_clinical/leviosam2_experiments/full/vc'


def names_at(bam, chrom, pos0):
    out = {}
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper='nofilter', min_base_quality=0, max_depth=100000):
        for pr in col.pileups:
            if pr.is_del or pr.is_refskip or pr.query_position is None:
                continue
            r = pr.alignment
            if r.flag & 0xF04 or r.mapping_quality < 25 or r.query_qualities[pr.query_position] < 30:
                continue
            out[r.query_name] = r.query_sequence[pr.query_position]
    return out


def work(a):
    pair, src, lib, items = a
    direct, lifted = pair.split('__vs__')
    cd = pysam.AlignmentFile(f'{W}/{direct}/bams/{lib}.bam'); cl = pysam.AlignmentFile(f'{W}/{lifted}/bams/{lib}.bam')
    want = {}
    for key, cls, chrom, pos, ref, alt, ic, ip in items:
        Dn = names_at(cd, chrom, pos - 1); Ln = names_at(cl, chrom, pos - 1)
        if cls == 'het_to_hom':
            for n in set(Dn) - set(Ln):
                b = Dn[n]; want[n] = (cls, 'ref' if b == ref else 'alt' if b == alt else 'other', ic, ip, 'lost')
        else:
            for n in set(Ln) - set(Dn):
                b = Ln[n]; want[n] = (cls, 'ref' if b == ref else 'alt' if b == alt else 'other', ic, ip, 'gained')
    found = {}
    if want:
        t = pysam.AlignmentFile(f'{F}/{src}/bams/{lib}.bam')
        for r in t.fetch(until_eof=True):
            if r.query_name in want:
                found[r.query_name] = (r.reference_name, r.reference_start, r.reference_end)
    c = collections.Counter()
    for n, (cls, al, ic, ip, kind) in want.items():
        f = found.get(n)
        if f is None:
            o = 'not_in_T2T_calling_bam'
        elif isinstance(ic, str) and f[0] == ic and f[1] - 150 <= ip <= f[2] + 150:
            o = 'at_T2T_image'
        elif isinstance(ic, str) and f[0] == ic:
            o = 'other_locus_same_chrom'
        elif not isinstance(ic, str):
            o = 'site_without_unique_image'
        else:
            o = 'other_chrom'
        c[(pair, kind, cls, al, o)] += 1
    return c


if __name__ == '__main__':
    npr = int(sys.argv[1])
    tot = collections.Counter(); strata = []
    for src in ('chm13', 'cn1'):
        pair = f'hs37d5_direct__vs__hs37d5_from_{src}'
        g = pd.read_csv(f'{D}/work/t15_gt_{pair}.tsv.gz', sep='\t', dtype={'chrom': str}, low_memory=False)
        # strata flags from the genotype tables of the direct arm
        gt = pd.read_csv(f'{W}/hs37d5_direct/hs37d5_direct.genotypes.filtered.tsv.gz', sep='\t', dtype={'chrom': str},
                         usecols=['chrom', 'pos', 'ref', 'alt', 'segdup', 'lowmap']).drop_duplicates(['chrom', 'pos', 'ref', 'alt'])
        gt['key'] = gt.chrom + ':' + gt.pos.astype(str) + ':' + gt.ref + ':' + gt.alt
        g = g.merge(gt[['key', 'segdup', 'lowmap']], on='key', how='left')
        for cls, s in g.groupby('cls'):
            strata.append({'pair': pair, 'class': cls, 'n_genotypes': len(s), 'pct_segdup': round(100 * s.segdup.mean(), 2),
                           'pct_lowmap': round(100 * s.lowmap.mean(), 2),
                           'pct_segdup_or_lowmap': round(100 * ((s.segdup == 1) | (s.lowmap == 1)).mean(), 2)})
        s = g[g.cls.isin(['het_to_hom', 'hom_to_het']) & (g.vtype != 'indel')].reset_index(drop=True)
        h = CL.lift(s[['chrom', 'pos']], f'{D}/work/chainblocks/{src}_hs37d5.by_target.bed')
        nh = h.groupby('idx').size(); hu = h[h.idx.isin(nh[nh == 1].index)].set_index('idx')
        s['ic'] = hu.o_chrom.reindex(s.index).values; s['ip'] = hu.o_pos.reindex(s.index).values
        jobs = [(pair, src, lib, list(zip(x.key, x.cls, x.chrom, x.pos, x.ref, x.alt, x.ic, x.ip))) for lib, x in s.groupby('sample')]
        with Pool(npr) as p:
            for c in p.imap_unordered(work, jobs):
                tot.update(c)
        print(pair, flush=True)
    pd.DataFrame([dict(zip(['pair', 'kind', 'class', 'allele_GRCh37', 'location_on_T2T'], k), n_reads=v) for k, v in sorted(tot.items())]
                 ).to_csv(f'{D}/D_t15_lost_read_origin.tsv', sep='\t', index=False)
    pd.DataFrame(strata).to_csv(f'{D}/D_t15_strata.tsv', sep='\t', index=False)
    print('D11_CLEAN_END')
