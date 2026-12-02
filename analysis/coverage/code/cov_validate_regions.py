#!/usr/bin/env python
"""Independent cross-check of the region statistics: `samtools depth -b <BED>` on the deduplicated BAM vs out/cov_strata.tsv and
out/cov_cmrg_genes.tsv (bp >=1x, >=3x, >=10x and aligned bases). Writes out/cov_validation.tsv."""
import subprocess, pandas as pd, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cov_common import *
s = pd.read_csv(f'{W}/out/cov_strata.tsv', sep='\t'); k = pd.read_csv(f'{W}/out/cov_cmrg_genes.tsv', sep='\t')
def sd(bam, bed, th=1):
    out = subprocess.run(f"samtools depth -b {bed} {bam} | awk -v t={th} '$3>=t{{n++; s+=$3}} END{{print n+0, s+0}}'", shell=True, capture_output=True, text=True).stdout.split()
    return int(out[0]), int(out[1])
rows = []
for lib, arm in [('Lindo163', 'hs37d5'), ('Lindo163', 'cn1_to_hs37d5'), ('Lindo386', 'chm13_to_grch38'), ('Lindo386', 'chm13'), ('Lindo412', 'grch38'), ('Lindo125', 'cn1')]:
    b = ARMS[arm][1]; bam = f'{W}/scratch/dedup/{lib}.{arm}.dedup.bam'
    regs = [('strata', 'cds', f'{PACK}/{b}/strata/cds.bed')]
    if b != 'cn1': regs += [('strata', 'segdups', f'{PACK}/{b}/strata/segdups.bed'), ('strata_cds', 'cds_x_lowmappability', f'{PACK}/{b}/strata_cds/cds_x_lowmappability.bed')]
    else: regs += [('strata', 'absent_from_hs37d5', f'{PACK}/{b}/strata/absent_from_hs37d5.bed')]
    for rs, reg, bed in regs:
        r = s[(s.library == lib) & (s.arm == arm) & (s.region == reg)].iloc[0]
        n1, a = sd(bam, bed); n3, _ = sd(bam, bed, 3); n10, _ = sd(bam, bed, 10)
        rows.append(dict(library=lib, arm=arm, region=reg, samtools_bp_ge1x=n1, samtools_bp_ge3x=n3, samtools_bp_ge10x=n10, samtools_aligned_bases=a, table_bp_ge1x=r.bp_ge1x,
                         table_bp_ge3x=r.bp_ge3x, table_bp_ge10x=r.bp_ge10x, table_aligned_bases=r.aligned_bases_bp,
                         identical=(n1, n3, n10, a) == (r.bp_ge1x, r.bp_ge3x, r.bp_ge10x, r.aligned_bases_bp)))
    for j in (5, 100, 200):
        g = pd.read_csv(f'{PACK}/{b}/cmrg_genes.bed', sep='\t', header=None, dtype={0: str}).iloc[j]
        open(f'{W}/scratch/_g.bed', 'w').write(f'{g[0]}\t{g[1]}\t{g[2]}\n'); n1, a = sd(bam, f'{W}/scratch/_g.bed'); n3, _ = sd(bam, f'{W}/scratch/_g.bed', 3); n10, _ = sd(bam, f'{W}/scratch/_g.bed', 10)
        r = k[(k.library == lib) & (k.arm == arm) & (k.gene == g[3]) & (k.feature == 'gene_span')].iloc[0]
        rows.append(dict(library=lib, arm=arm, region='CMRG gene span ' + g[3], samtools_bp_ge1x=n1, samtools_bp_ge3x=n3, samtools_bp_ge10x=n10, samtools_aligned_bases=a, table_bp_ge1x=r.bp_ge1x,
                         table_bp_ge3x=r.bp_ge3x, table_bp_ge10x=r.bp_ge10x, table_aligned_bases=r.aligned_bases_bp,
                         identical=(n1, n3, n10, a) == (r.bp_ge1x, r.bp_ge3x, r.bp_ge10x, r.aligned_bases_bp)))
v = pd.DataFrame(rows); v.to_csv(f'{W}/out/cov_validation.tsv', sep='\t', index=False)
print(len(v), 'checks; identical:', int(v.identical.sum()))
