#!/usr/bin/env python3
"""All-allele read counts at a fixed list of positions, on the calling BAMs of one arm, with the SAME read filters as
the caller (bcftools mpileup -q 25 -Q 30 --max-depth 2000, BAQ on, deduplicated + 3 bp end-clipped reads).
Unlike the call step (which keeps variant sites only) this reports every listed position, so coverage of a panel site
and reference-only evidence are visible.
Usage: var_25_site_pileup.py <bamlist> <fasta> <positions.tsv: chrom<TAB>pos(1-based)> <out.tsv.gz> <threads>
Output (long): chrom pos library base count_fwd count_rev   (one row per library x base with count > 0), plus
               a row with base='DP0' count 0 for libraries without any read is NOT written: absence = no coverage.
"""
import sys, os, subprocess, gzip, collections
from concurrent.futures import ThreadPoolExecutor
bamlist, fa, posf, out, T = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
by = collections.defaultdict(list)
for l in open(posf):
    c, p = l.split()[:2]; by[c].append(int(p))
samples = [os.path.basename(b.strip()).split('.')[0] for b in open(bamlist)]
tmpd = out + '.tmp'; os.makedirs(tmpd, exist_ok=True)
jobs = []
for c, ps in by.items():
    ps = sorted(set(ps))
    for i in range(0, len(ps), 1500):
        f = f'{tmpd}/{c}.{i}.pos'
        open(f, 'w').write(''.join(f'{c}\t{p}\n' for p in ps[i:i + 1500]))
        jobs.append(f)
def run(f):
    cmd = (f"bcftools mpileup -f {fa} -b {bamlist} -R {f} -q 25 -Q 30 --max-depth 2000 -I -a FORMAT/ADF,FORMAT/ADR -Ou 2>/dev/null"
           f" | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%ADF:%ADR]\\n'")
    r = subprocess.run(['bash', '-o', 'pipefail', '-c', cmd], capture_output=True, text=True, check=True).stdout
    rows = []
    for l in r.splitlines():
        p = l.split('\t'); alleles = [p[2]] + [a for a in p[3].split(',')]
        for s, g in zip(samples, p[4:]):
            adf, adr = g.split(':')
            if adf == '.':
                continue
            for a, x, y in zip(alleles, adf.split(','), adr.split(',')):
                if a != '<*>' and (int(x) or int(y)):
                    rows.append(f'{p[0]}\t{p[1]}\t{s}\t{a}\t{x}\t{y}\n')
    return rows
with ThreadPoolExecutor(T) as ex, gzip.open(out, 'wt') as o:
    o.write('chrom\tpos\tlibrary\tbase\tcount_fwd\tcount_rev\n')
    for rows in ex.map(run, jobs):
        o.writelines(rows)
for f in jobs:
    os.remove(f)
os.rmdir(tmpd)
print('pileup done', out, len(jobs), 'chunks')
