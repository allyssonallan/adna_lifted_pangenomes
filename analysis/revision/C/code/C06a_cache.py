#!/usr/bin/env python3
"""Read every BAM of one simulated read set once into per-read arrays (sim/cache/reads.*.npz); run under io_slot.
C06_sim_analysis.py then works from the cache. Usage: C06a_cache.py <sample>"""
import sys, os, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import C_lib as L
S = sys.argv[1]; B = f"{L.C}/sim/bams/{S}"; n = len(L.truth(S))
# restart 2: only the BAMs C06_sim_analysis.py reads (not wrapper intermediates such as *-unliftable.bam)
fl = [f"{B}/{S}.{r}.bam" for r in ("hs37d5", "grch38", "chm13", "cn1")] + glob.glob(f"{B}/{S}.*_to_*-final.bam") + \
     glob.glob(f"{B}/{S}.*_to_hs37d5.nosplit.bam") + [f"{B}/{S}.hs37d5.bwamem.bam"] + glob.glob(f"{B}/upstream/*.upstream-final.bam")
for f in sorted(set(fl)):
    if not os.path.exists(f + ".bai"): continue
    dam = f.endswith(".nosplit.bam")
    L.read_bam(f, n, want_dam=dam, procs=32); print("cached", f, flush=True)
