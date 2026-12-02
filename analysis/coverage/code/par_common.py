"""Shared definitions for the chrX PAR / chrY lift-over loss analysis (follow-up, part 2)."""
import os, gzip
from cov_common import *
XY = f'{W}/scratch/xy'          # GIAB stratifications v3.6 XY BEDs (downloaded from the NCBI GIAB FTP release)
XN = {'hs37d5': 'X', 'grch38': 'chrX', 'chm13': 'chrX', 'cn1': 'chrX'}; YN = {'hs37d5': 'Y', 'grch38': 'chrY', 'chm13': 'chrY', 'cn1': 'chrY'}
GI = {'hs37d5': 'GRCh37', 'grch38': 'GRCh38', 'chm13': 'CHM13'}
def bed(path):
    op = gzip.open if path.endswith('.gz') else open
    return [(l.split('\t')[0], int(l.split('\t')[1]), int(l.split('\t')[2])) for l in op(path, 'rt').read().strip().split('\n') if l.strip()]
def xpar(build):
    """chrX PAR1 and PAR2 as (start, end) spans (PAR1 pieces merged across the assembly gaps inside PAR1)."""
    if build == 'cn1': return None
    iv = bed(f'{PACK}/{build}/strata/chrX_PAR.bed')
    p1 = [x for x in iv if x[1] < 10_000_000]; p2 = [x for x in iv if x[1] >= 10_000_000]
    return {'PAR1': (min(x[1] for x in p1), max(x[2] for x in p1)), 'PAR2': (min(x[1] for x in p2), max(x[2] for x in p2))}
def ycats(build):
    """chrY categories as lists of (start, end): PAR1, PAR2, XTR, ampliconic (GIAB XY BEDs; CN1: PAR from the project's derived BED only)."""
    o = {}
    if build == 'cn1':
        iv = bed(f'{R}/refs/cn1/CN1_v1.0.1_chrY_PAR.derived.bed'); o['PAR1'] = [(iv[0][1], iv[0][2])]; o['PAR2'] = [(iv[1][1], iv[1][2])]; return o
    g = GI[build]; par = bed(f'{XY}/{g}_chrY_PAR.bed.gz')
    p1 = [x for x in par if x[1] < 10_000_000]; p2 = [x for x in par if x[1] >= 10_000_000]
    o['PAR1'] = [(min(x[1] for x in p1), max(x[2] for x in p1))]; o['PAR2'] = [(min(x[1] for x in p2), max(x[2] for x in p2))]
    o['XTR'] = [(x[1], x[2]) for x in bed(f'{XY}/{g}_chrY_XTR.bed.gz')]
    if os.path.exists(f'{XY}/{g}_chrY_ampliconic.bed.gz') and os.path.getsize(f'{XY}/{g}_chrY_ampliconic.bed.gz') > 30:
        o['ampliconic'] = [(x[1], x[2]) for x in bed(f'{XY}/{g}_chrY_ampliconic.bed.gz')]
    return o
GRC_ARMS = ['hs37d5', 'chm13_to_hs37d5', 'cn1_to_hs37d5', 'grch38', 'chm13_to_grch38', 'cn1_to_grch38']
