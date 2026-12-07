#!/usr/bin/env python3
"""Step 7: read fate at the T15 genotypes (SNVs), direct vs lifted, by allele.

For each (site, library) genotype of the classes het_to_hom and hom_to_het and a random sample of conc_het and conc_hom
(seed 7, up to 3000 each per pair), reads covering the site with base quality >= 30 are taken from the calling BAM of
each arm (MAPQ >= 25, deduplicated, 3-bp clipped) and looked up by name:
  lost   = in the direct calling BAM, not in the lifted calling BAM at the site. Fate from the full lifted BAM at the
           site: dedup_other_representative (record at the site with MAPQ >= 25: still in the duplicate set),
           mapq_below_25 (record at the site, MAPQ < 25), not_at_site (moved elsewhere, unmapped or dropped)
  gained = in the lifted calling BAM, not in the direct calling BAM; same classes from the full direct BAM.
  kept   = in both calling BAMs (allele compared).
For lifted records the levioSAM2 status is recorded (LO:Z:L = committed lift, absent = deferred/re-aligned).
Output: work/t15_readfate_<pair>.tsv.gz (per genotype x allele x fate counts; stays in work/)
"""
import sys, os
from multiprocessing import Pool
import numpy as np, pandas as pd, pysam
D = '/home/test1/adna_clinical/revision_tracks/D'
W = '/home/test1/adna_clinical/revision_tracks/_inputs/ws/133e26f5-3897-4f0d-ac1e-f6a90fe5fed1/vc'
B = '/home/test1/adna_clinical/leviosam2_experiments/full/bams'
FULL = {'hs37d5_direct': 'hs37d5', 'grch38_direct': 'grch38', 'hs37d5_from_chm13': 'chm13_to_hs37d5-final',
        'hs37d5_from_cn1': 'cn1_to_hs37d5-final', 'grch38_from_chm13': 'chm13_to_grch38-final', 'grch38_from_cn1': 'cn1_to_grch38-final'}


def reads_at(bam, chrom, pos0, minmq):
    out = {}
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper='nofilter', ignore_overlaps=False,
                          ignore_orphans=False, min_base_quality=0, max_depth=100000):
        for pr in col.pileups:
            r = pr.alignment
            if pr.is_del or pr.is_refskip or pr.query_position is None:
                continue
            if r.flag & 0xF04:
                continue
            out[r.query_name] = (r.query_sequence[pr.query_position], r.query_qualities[pr.query_position],
                                 r.mapping_quality, 'committed' if r.has_tag('LO') else 'deferred')
    return out


def work(args):
    pair, lib, items = args
    direct, lifted = pair.split('__vs__')
    cd = pysam.AlignmentFile(f'{W}/{direct}/bams/{lib}.bam'); cl = pysam.AlignmentFile(f'{W}/{lifted}/bams/{lib}.bam')
    fd = pysam.AlignmentFile(f'{B}/{lib}/{lib}.{FULL[direct]}.bam'); fl = pysam.AlignmentFile(f'{B}/{lib}/{lib}.{FULL[lifted]}.bam')
    rows = []
    for key, cls, chrom, pos, ref, alt in items:
        p0 = pos - 1
        al = lambda b: 'ref' if b == ref else 'alt' if b == alt else 'other'
        D_ = {k: v for k, v in reads_at(cd, chrom, p0, 25).items() if v[1] >= 30 and v[2] >= 25}
        L_ = {k: v for k, v in reads_at(cl, chrom, p0, 25).items() if v[1] >= 30 and v[2] >= 25}
        need_fl = set(D_) - set(L_); need_fd = set(L_) - set(D_)
        FL = reads_at(fl, chrom, p0, 0) if need_fl else {}
        FD = reads_at(fd, chrom, p0, 0) if need_fd else {}
        c = {}
        def add(*k):
            c[k] = c.get(k, 0) + 1
        for n, v in D_.items():
            a = al(v[0])
            if n in L_:
                add('kept', a, al(L_[n][0]), L_[n][3])
            else:
                f = FL.get(n)
                fate = 'not_at_site' if f is None else ('mapq_below_25' if f[2] < 25 else 'dedup_other_representative')
                add('lost', a, fate, f[3] if f else 'na')
        for n, v in L_.items():
            if n in D_:
                continue
            a = al(v[0]); f = FD.get(n)
            fate = 'not_at_site' if f is None else ('mapq_below_25' if f[2] < 25 else 'dedup_other_representative')
            add('gained', a, fate, v[3])
        for (kind, a, x, st), n in c.items():
            rows.append((pair, key, lib, cls, kind, a, x, st, n))
    return rows


if __name__ == '__main__':
    npr = int(sys.argv[1]); pairs = sys.argv[2:]
    for pair in pairs:
        if os.path.exists(f'{D}/work/t15_readfate_{pair}.tsv.gz'):
            continue
        g = pd.read_csv(f'{D}/work/t15_gt_{pair}.tsv.gz', sep='\t', dtype={'chrom': str})
        g = g[g.vtype != 'indel']
        parts = [g[g.cls.isin(['het_to_hom', 'hom_to_het'])]]
        for cc in ('conc_het', 'conc_hom'):
            s = g[g.cls == cc]
            parts.append(s.sample(n=min(3000, len(s)), random_state=7))
        g = pd.concat(parts)
        jobs = [(pair, lib, list(zip(s.key, s.cls, s.chrom, s.pos, s.ref, s.alt))) for lib, s in g.groupby('sample')]
        rows = []
        with Pool(npr) as p:
            for r in p.imap_unordered(work, jobs):
                rows += r
        pd.DataFrame(rows, columns=['pair', 'key', 'sample', 'cls', 'kind', 'allele', 'fate_or_lifted_allele', 'lift_status', 'n']
                     ).to_csv(f'{D}/work/t15_readfate_{pair}.partial.tsv.gz', sep='\t', index=False)
        os.replace(f'{D}/work/t15_readfate_{pair}.partial.tsv.gz', f'{D}/work/t15_readfate_{pair}.tsv.gz')
        print(pair, len(rows), flush=True)
