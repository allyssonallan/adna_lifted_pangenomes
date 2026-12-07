"""Run G20_extract_clip.py over libraries x 4 direct arms x 6 chromosome groups in a process pool.
Usage: G21_drive_extract.py <bams_dir> <out_arr_dir> <processes> <comma-separated samples>"""
import os, sys, time, multiprocessing as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib; X = importlib.import_module("G20_extract_clip")
FULL, OUT, NP, LIBS = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4].split(",")
ARMS = ["hs37d5", "grch38", "chm13", "cn1"]
def job(t):
    S, arm, g = t; out = f"{OUT}/{S}.{arm}.{g}.npz"
    if os.path.exists(out): return (S, arm, g, -1, 0)
    t0 = time.time()
    try: n = X.main(FULL, S, arm, g, out, 10)
    except Exception as e: return (S, arm, g, "ERR " + repr(e)[:200], time.time() - t0)
    return (S, arm, g, n, round(time.time() - t0))
if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    tasks = sorted(((os.path.getsize(f"{FULL}/{S}/{S}.{a}.bam"), (S, a, g)) for S in LIBS for a in ARMS for g in range(6)), reverse=True)
    with mp.Pool(NP) as pool:
        for k, r in enumerate(pool.imap_unordered(job, [t for _, t in tasks])):
            print(k + 1, len(tasks), *r, flush=True)
    print("ALLDONE", flush=True)
