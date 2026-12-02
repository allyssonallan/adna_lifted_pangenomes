
"""Run extract.py over 24 libraries x 8 arms x 6 chromosome groups.
Usage: drive_extract.py <processes> [comma-separated samples]"""
import os, sys, time, subprocess, multiprocessing as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import extract
FULL = extract.FULL
ARMS = ["hs37d5","grch38","chm13","cn1","chm13_to_hs37d5","cn1_to_hs37d5","chm13_to_grch38","cn1_to_grch38"]
EXCL = {"Brazil2","Brazil12"}
ROOT_ = os.environ.get("LEVIOSAM2_ADNA_ROOT_", ".")
OUT = os.path.join(os.environ.get("REVIEW_OUT", os.path.join(ROOT_, "results", "review_checks")), "arr")
def job(t):
    S, arm, g = t
    out = f"{OUT}/{S}.{arm}.{g}.npz"
    if os.path.exists(out): return (S, arm, g, -1, 0)
    t0 = time.time()
    try:
        n = extract.main(S, arm, g, out)
    except Exception as e:
        return (S, arm, g, "ERR " + repr(e)[:200], time.time()-t0)
    return (S, arm, g, n, time.time()-t0)
if __name__ == "__main__":
    only = sys.argv[2].split(",") if len(sys.argv) > 2 else None
    libs = sorted(s for s in os.listdir(FULL) if s not in EXCL and (only is None or s in only))
    tasks = []
    for S in libs:
        for arm in ARMS:
            p = f"{FULL}/{S}/{S}.{arm}.bam" if arm in extract.DIRECT else f"{FULL}/{S}/{S}.{arm}-final.bam"
            sz = os.path.getsize(p)
            for g in range(6): tasks.append((sz, (S, arm, g)))
    tasks.sort(reverse=True)
    os.makedirs(OUT, exist_ok=True)
    with mp.Pool(int(sys.argv[1])) as pool:
        for k, r in enumerate(pool.imap_unordered(job, [t for _, t in tasks])):
            print(k+1, len(tasks), *r, flush=True)
    print("ALLDONE", flush=True)
