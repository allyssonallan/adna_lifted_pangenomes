#!/usr/bin/env python3
"""MHC track, step 2: genome-wide lookup, by read name, of every read that is confidently placed in the MHC by at least one arm
but is not present in the MHC +/- 1 Mb window of another arm (so it is unmapped there or mapped elsewhere).

For each library: U = read names with primary MAPQ>=25 alignment overlapping the MHC interval in >=1 of the 8 arms (before duplicate
removal). For each arm, the names of U absent from that arm's window table are searched in the full BAM:
    samtools view -@1 -F 0x900 -N <names> <bam> | cut -f1-6      (full scan of the coordinate-sorted BAM, unmapped reads included)
Output: <out>/<lib>/<arm>.scan.tsv (name, flag, chrom, pos1, mapq, cigar) and <arm>.scan.done (n requested, n found).
Usage: mhc_02_name_scan.py <stage1_dir> <out> <workers> [lib ...]
"""
import os, subprocess, sys, time
from multiprocessing import Pool
import pandas as pd
R = __import__("os").environ.get("LEVIOSAM2_ADNA_ROOT", ".")
ARMS = ["hs37d5", "grch38", "chm13", "cn1", "chm13_to_hs37d5", "cn1_to_hs37d5", "chm13_to_grch38", "cn1_to_grch38"]
def bam_path(lib, arm): return f"{R}/full/bams/{lib}/{lib}.{arm}{'-final' if '_to_' in arm else ''}.bam"
def prep(args):
    lib, s1, out = args
    os.makedirs(f"{out}/{lib}", exist_ok=True)
    names = {a: pd.read_parquet(f"{s1}/{lib}/{a}.reads.parquet", columns=["name", "mapq", "in_mhc"]) for a in ARMS}
    U = set()
    for a, d in names.items(): U.update(d.name[(d.mapq >= 25) & d.in_mhc].values)
    n = {}
    for a, d in names.items():
        miss = U - set(d.name.values); n[a] = len(miss)
        with open(f"{out}/{lib}/{a}.names", "w") as f: f.write("\n".join(sorted(miss)) + ("\n" if miss else ""))
    return lib, len(U), n
def scan(args):
    lib, arm, out = args
    t0 = time.time(); p = f"{out}/{lib}/{arm}"
    if os.path.exists(p + ".scan.done"): return f"{lib} {arm} cached"
    nreq = sum(1 for _ in open(p + ".names"))
    if nreq:
        subprocess.run(f"set -o pipefail; samtools view -@1 -F 0x900 -N {p}.names {bam_path(lib, arm)} | cut -f1-6 > {p}.scan.tsv",
                       shell=True, check=True, executable="/bin/bash")
    else: open(p + ".scan.tsv", "w").close()
    nfound = sum(1 for _ in open(p + ".scan.tsv"))
    open(p + ".scan.done", "w").write(f"{nreq}\t{nfound}\t{time.time() - t0:.0f}\n")
    return f"{lib} {arm} requested={nreq} found={nfound} {time.time() - t0:.0f}s"
if __name__ == "__main__":
    s1, out, nw = sys.argv[1], sys.argv[2], int(sys.argv[3])
    libs = sys.argv[4:] or sorted(os.listdir(f"{R}/full/bams"))
    with Pool(nw) as p:
        for lib, nu, n in p.imap_unordered(prep, [(l, s1, out) for l in libs]): print("prep", lib, "U=", nu, n, flush=True)
        tasks = sorted([(l, a, out) for l in libs for a in ARMS], key=lambda t: -os.path.getsize(bam_path(t[0], t[1])))
        for m in p.imap_unordered(scan, tasks, chunksize=1): print(m, flush=True)
