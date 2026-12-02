#!/usr/bin/env python
"""Part 2, step A (index-based, cheap): per library, names of all primary MAPQ>=25 reads placed in chrX PAR1/PAR2 or on chrY by any of
the six GRC-coordinate arms (2 direct + 4 lifted) -> scratch/par/names/<lib>.txt; and 10-kb window read/MAPQ profiles of the T2T direct
BAMs over chrX (first 3.2 Mb, last 0.6 Mb) and chrY (first 6.8 Mb, last 0.6 Mb) -> scratch/par/win/<lib>.<ref>.tsv."""
import sys, os, subprocess, time
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from par_common import *
def run(lib):
    t0 = time.time(); tmp = f'{W}/scratch/par/names/{lib}.tmp'
    open(tmp, 'w').close()
    for arm in GRC_ARMS:
        b = ARMS[arm][1]; xp = xpar(b)
        regs = ' '.join(f'{XN[b]}:{s + 1}-{e}' for s, e in xp.values()) + ' ' + YN[b]
        subprocess.run(f"samtools view -F 0x904 -q 25 {R}/full/bams/{lib}/{lib}.{ARMS[arm][0]} {regs} | cut -f1 >> {tmp}", shell=True, check=True)
    subprocess.run(f"LC_ALL=C sort -u {tmp} > {W}/scratch/par/names/{lib}.txt && rm {tmp}", shell=True, check=True)
    for ref in ('chm13', 'cn1'):
        L = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(f'{PACK}/{ref}/genome.txt')}
        regs = f"chrX:1-3200000 chrX:{L['chrX'] - 600000}-{L['chrX']} chrY:1-6800000 chrY:{L['chrY'] - 600000}-{L['chrY']}"
        subprocess.run(f"samtools view -F 0x904 {R}/full/bams/{lib}/{lib}.{ref}.bam {regs} | "
                       "awk -F'\\t' '{w=int(($4-1)/10000); k=$3\"\\t\"w*10000; n[k]++; if($5==0)z[k]++; if($5>=25)q[k]++} END{for(k in n) print k\"\\t\"n[k]\"\\t\"z[k]+0\"\\t\"q[k]+0}' "
                       f"| sort -k1,1 -k2,2n > {W}/scratch/par/win/{lib}.{ref}.tsv", shell=True, check=True)
    n = sum(1 for _ in open(f'{W}/scratch/par/names/{lib}.txt'))
    return lib, n, round(time.time() - t0)
with ThreadPoolExecutor(12) as ex:
    for lib, n, t in ex.map(run, libraries()): print(lib, n, 'names', t, 's', flush=True)
