#!/usr/bin/env python3
"""Run the repository's per-read extractor (analysis/review_checks/code/extract.py, imported unchanged) over
samples x arms x 6 chromosome groups. Adds 'yao' and 'hg002' to extract.DIRECT so that the new references get the
same per-read records (MAPQ, 5' position, damage-type/other mismatches, indels) as the four original references.
Usage: B_extract.py <bams_dir> <out_arr_dir> <processes> <samples,comma> <arms,comma>"""
import os, sys, time, multiprocessing as mp
bams, outd, nproc, samples, arms = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4].split(","), sys.argv[5].split(",")
os.environ["BAMS_DIR"] = bams
sys.dont_write_bytecode = True  # never write __pycache__ into the repository
sys.path.insert(0, "/home/test1/adna_clinical/adna_lifted_pangenomes/analysis/review_checks/code")
import extract
extract.FULL = bams
extract.DIRECT = ("hs37d5", "grch38", "chm13", "cn1", "yao", "hg002")
def job(t):
    S, arm, g = t
    out = f"{outd}/{S}.{arm}.{g}.npz"
    if os.path.exists(out): return (S, arm, g, -1, 0)
    t0 = time.time()
    try: n = extract.main(S, arm, g, out)
    except Exception as e: return (S, arm, g, "ERR " + repr(e)[:200], time.time() - t0)
    return (S, arm, g, n, time.time() - t0)
if __name__ == "__main__":
    os.makedirs(outd, exist_ok=True)
    tasks = []
    for S in samples:
        for arm in arms:
            sz = os.path.getsize(f"{bams}/{S}/{S}.{arm}.bam")
            for g in range(6): tasks.append((sz, (S, arm, g)))
    tasks.sort(reverse=True)
    with mp.Pool(nproc) as pool:
        for k, r in enumerate(pool.imap_unordered(job, [t for _, t in tasks])):
            print(k + 1, len(tasks), *r, flush=True)
    print("ALLDONE", flush=True)
