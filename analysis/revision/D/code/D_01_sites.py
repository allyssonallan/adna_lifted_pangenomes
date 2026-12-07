#!/usr/bin/env python3
"""Step 1: 1240K autosomal SNPs -> GRCh37 (native, checked against hs37d5) and flank sequences for mapping
to GRCh38, CHM13 and CN1.

Input : dl/aadr/v66.p1_1240K.aadr.patch.PUB.snp (AADR v66.p1, EIGENSTRAT .snp, GRCh37 positions)
Output: work/sites37.tsv.gz   sid chrom pos a1 a2 ref37 alt37 tv(0/1)   (ref37 = hs37d5 base; alt37 = other allele)
        work/flanks.fa        >sid  121 bp = 60 bp + ref37 + 60 bp from hs37d5
        work/sites37_qc.tsv   counts per filter step
"""
import sys, os, gzip, collections
import pysam

D = '/home/test1/adna_clinical/revision_tracks/D'
FA37 = '/home/test1/adna_clinical/leviosam2_experiments/refs/hs37d5/hs37d5.fa'
SNP = f'{D}/dl/aadr/v66.p1_1240K.aadr.patch.PUB.snp'
FL = 60
TS = {frozenset('AG'), frozenset('CT')}
fa = pysam.FastaFile(FA37)
qc = collections.Counter()
out = gzip.open(f'{D}/work/sites37.tsv.gz', 'wt')
out.write('sid\tchrom\tpos\tsnp_id\ta1\ta2\tref37\talt37\ttv\n')
ff = open(f'{D}/work/flanks.fa', 'w')
sid = 0
seen = set()
for l in open(SNP):
    p = l.split()
    qc['snp_rows'] += 1
    chrom, pos, a1, a2 = p[1], int(p[3]), p[4].upper(), p[5].upper()
    if chrom not in [str(i) for i in range(1, 23)]:
        qc['drop_not_autosome'] += 1; continue
    if a1 not in 'ACGT' or a2 not in 'ACGT' or len(a1) != 1 or len(a2) != 1 or a1 == a2:
        qc['drop_not_biallelic_snv'] += 1; continue
    if (chrom, pos) in seen:
        qc['drop_duplicate_position'] += 1; continue
    seen.add((chrom, pos))
    b = fa.fetch(chrom, pos - 1, pos).upper()
    if b not in (a1, a2):
        qc['drop_hs37d5_base_not_an_allele'] += 1; continue
    alt = a2 if b == a1 else a1
    tv = 0 if frozenset((a1, a2)) in TS else 1
    s = fa.fetch(chrom, pos - 1 - FL, pos + FL).upper()
    if len(s) != 2 * FL + 1 or s.count('N') > 5:
        qc['drop_flank_N_or_edge'] += 1; continue
    sid += 1
    qc['kept_autosomal'] += 1; qc['kept_transversion'] += tv
    out.write(f'{sid}\t{chrom}\t{pos}\t{p[0]}\t{a1}\t{a2}\t{b}\t{alt}\t{tv}\n')
    ff.write(f'>{sid}\n{s}\n')
out.close(); ff.close()
with open(f'{D}/work/sites37_qc.tsv', 'w') as f:
    for k, v in qc.items():
        f.write(f'{k}\t{v}\n')
print(dict(qc))
