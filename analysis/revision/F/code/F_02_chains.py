#!/usr/bin/env python3
"""Step 2. Expand the six pairwise chains into ungapped blocks (both directions), same method as
analysis/variants/code/var_chainlift.py (validated there against CrossMap). Contig names are converted to the names of
the references used here (hs37d5: 1..22,X,Y; GRCh38/CHM13/CN1: chr*). For the UCSC hg19ToHg38 chain only primary
chromosomes are kept (chrM/hg19 random contigs dropped; hs37d5 MT is rCRS, not hg19 chrM)."""
import sys, os, gzip, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from F_lib import *

OUT = f'{WORK}/chains'; os.makedirs(OUT, exist_ok=True)


def opener(p):
    return gzip.open(p, 'rt') if p.endswith('.gz') else open(p)


def build(src_chain, prefix, rename_t=None, rename_q=None):
    src, tgt = open(prefix + '.by_source.unsorted', 'w'), open(prefix + '.by_target.unsorted', 'w')
    keep = False
    for l in opener(src_chain):
        p = l.split()
        if not p:
            continue
        if p[0] == 'chain':
            score, tn, ts, tstr, t0 = p[1], p[2], int(p[3]), p[4], int(p[5])
            qn, qs, qstr, q0, cid = p[7], int(p[8]), p[9], int(p[10]), p[12]
            assert tstr == '+'
            if rename_t: tn = rename_t(tn)
            if rename_q: qn = rename_q(qn)
            keep = tn is not None and qn is not None
            sign = 1 if qstr == '+' else -1
            continue
        size = int(p[0])
        if keep:
            if sign == 1:
                qa = q0; qf0, qf1, ta = q0, q0 + size, t0
            else:
                qa = qs - 1 - q0; qf0, qf1 = qs - (q0 + size), qs - q0; ta = t0 + size - 1
            src.write(f'{tn}\t{t0}\t{t0 + size}\t{qn}\t{qa}\t{sign}\t{cid}\t{score}\n')
            tgt.write(f'{qn}\t{qf0}\t{qf1}\t{tn}\t{ta}\t{sign}\t{cid}\t{score}\n')
        if len(p) == 3:
            t0 += size + int(p[1]); q0 += size + int(p[2])
    src.close(); tgt.close()
    for s in ('by_source', 'by_target'):
        subprocess.run(f'LC_ALL=C sort -k1,1 -k2,2n {prefix}.{s}.unsorted > {prefix}.{s}.bed && rm {prefix}.{s}.unsorted',
                       shell=True, check=True)


def hg19(n):
    return n[3:] if n in {f'chr{i}' for i in list(range(1, 23)) + ['X', 'Y']} else None


def hg38(n):
    return n if n in MAIN else None


if __name__ == '__main__':
    for (a, b), path in CHAINSRC.items():
        if (a, b) == ('grch37', 'grch38'):
            build(path, f'{OUT}/{a}__{b}', hg19, hg38)
        else:
            build(path, f'{OUT}/{a}__{b}')
        print(a, b, sh(f'wc -l < {OUT}/{a}__{b}.by_source.bed').strip(), 'blocks', flush=True)
