#!/usr/bin/env python
"""Stage a for one library x arm: confident, deduplicated reads.
  dd (O_DIRECT, full sequential scan) | samtools view -F 0x904 -q 25 (mapped, primary, MAPQ>=25)
     | samtools markdup -r (duplicates removed: same 5' unclipped coordinate + strand for these single-end/collapsed reads)
     | dd (O_DIRECT) -> scratch/dedup/<lib>.<arm>.dedup.bam  (+ markdup statistics)
Usage: cov_one.py <library> <arm> [view_threads]"""
import sys, os, subprocess, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cov_common import *
lib, arm = sys.argv[1:3]; T = int(sys.argv[3]) if len(sys.argv) > 3 else 1
bam = f'{R}/full/bams/{lib}/{lib}.{ARMS[arm][0]}'
os.makedirs(f'{W}/scratch/dedup', exist_ok=True)
dd = f'{W}/scratch/dedup/{lib}.{arm}.dedup.bam'; st = f'{W}/scratch/dedup/{lib}.{arm}.markdup_stats.txt'; t0 = time.time()
if not os.path.exists(dd + '.done'):
    cmd = (f"set -euo pipefail; dd if={bam} bs=16M iflag=direct status=none | samtools view -@ {T} -u -F 0x904 -q 25 - | "
           f"samtools markdup -@ 1 -r -f {st} -T {dd}.mdtmp --output-fmt-option level=1 - - | "
           f"dd of={dd}.tmp.bam bs=16M iflag=fullblock oflag=direct status=none && mv {dd}.tmp.bam {dd} && touch {dd}.done")
    subprocess.run(cmd, shell=True, check=True, executable='/bin/bash')
print(lib, arm, 'stage a done', round(time.time() - t0, 1), 's', flush=True)
